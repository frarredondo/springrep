//! Whether a point lies inside a solid, by the parity of a ray's crossings of its exact faces. A
//! ray that passes through an edge, grazes a surface or starts on a face is ambiguous and the next
//! direction is tried. A piece of face whose point lies on the solid's boundary, touching it, is
//! decided by the contact instead, since no ray from there has a parity.

use super::{
    Op, contact,
    csi::{foot, ray_surface, signed_distance},
    domain::{Domain, OnBoundary, Where},
    face_bbox, face_domain,
    ssi::analytic,
};
use crate::{
    geom::Surface,
    math::{Aabb, Point3, Vec3},
    mesh::bvh::point_gap,
    tol,
    topo::{Brep, FaceId},
};

/// A gap between a point of one surface and another surface that is no rounding of a touch: a
/// thousand times what evaluating both leaves at [`tol::MODEL_SIZE`], and a thousandth of the
/// tolerance.
const CLEAR: f64 = tol::LINEAR * 1e-3;

/// Certify that the patch misses the interior of a ring torus
/// shrunk by a tenth of a tolerance. The quartic is the product
/// of the squared meridian distances to the two tube centres less
/// r². The factor for the far centre is strictly positive.
pub(super) fn outside_tube(n: &crate::geom::NurbsSurface, t: &crate::geom::Torus) -> bool {
    use crate::geom::{bernstein::Net, nets};
    let r = t.minor - 0.1 * tol::LINEAR;
    if n.weights().is_some() || t.major <= t.minor || r <= 0. {
        return false;
    }
    fn positive(f: &Net, guard: f64, left: usize) -> bool {
        let (lo, hi) = f.range();
        if lo > guard {
            return true;
        }
        if left == 0 || hi <= guard {
            return false;
        }
        let change = |u| {
            let (a, b) = f.derivative_range(u);
            a.abs().max(b.abs())
        };
        f.halves(change(true) > change(false))
            .iter()
            .all(|g| positive(g, guard, left - 1))
    }
    n.beziers().iter().all(|b| {
        let bb = b.bbox();
        if t.frame.origin.dist(bb.min) > bb.diagonal() + t.major + t.minor {
            return true;
        }
        let (rows, cols, points) = nets::partial(b, 0, 0);
        let [x, y, z] = [0, 1, 2].map(|k| Net {
            rows,
            cols,
            c: points.iter().map(|&p| t.frame.to_local(p)[k]).collect(),
        });
        let radial = x.times(&x).plus(&y.times(&y));
        let mut sum = radial.plus(&z.times(&z));
        for v in &mut sum.c {
            *v += t.major * t.major - r * r
        }
        let ones = Net {
            rows: sum.rows,
            cols: sum.cols,
            c: vec![1.; sum.c.len()],
        };
        let f = sum
            .times(&sum)
            .minus(&radial.times(&ones).scaled(4. * t.major * t.major));
        let scale = t.major + t.minor + bb.diagonal();
        let guard = 1024. * f64::EPSILON * scale.powi(3) * (scale + t.frame.origin.norm());
        positive(&f, guard, 24)
    })
}

#[test]
fn a_wall_clear_at_its_ends_and_middle_can_still_enter_the_tube() {
    use crate::geom::{NurbsSurface, Torus};
    use crate::math::Frame;
    let ring = Torus {
        frame: Frame::WORLD,
        major: 2.,
        minor: 1.,
    };
    // x = 3 + (u − 1/4)² − depth, y = u − 1/4, z = v − 1/2.
    // At u = 1/4, v = 1/2 the wall touches or enters the tube.
    let wall = |depth: f64| {
        let points = [(1., -0.25), (-3., 0.25), (9., 0.75)]
            .into_iter()
            .flat_map(|(x, y)| [-0.5, 0.5].map(|z| Vec3::new(3. + x / 16. - depth, y, z)))
            .collect();
        NurbsSurface::new(
            (2, 1),
            (vec![0., 0., 0., 1., 1., 1.], vec![0., 0., 1., 1.]),
            (3, 2),
            points,
            None,
        )
        .unwrap()
    };
    assert!(outside_tube(&wall(0.), &ring));
    assert!(!outside_tube(&wall(2. * tol::LINEAR), &ring));
}

/// Directions with no simple relation to the axes or each other; each is normalised before use.
pub(crate) const DIRECTIONS: [[f64; 3]; 9] = [
    [0.5773, 0.6129, 0.5395],
    [-0.4219, 0.7064, 0.5675],
    [0.8123, -0.3311, 0.4801],
    [-0.2672, -0.5345, 0.8018],
    [0.6247, 0.2179, -0.7499],
    [-0.7064, -0.3963, -0.5857],
    [0.1302, -0.9129, 0.3869],
    [0.9411, 0.1903, -0.2793],
    [-0.3517, 0.1491, -0.9241],
];

/// The stretch of the line `p + t·d` inside `bb`, a little widened, where the ray from `p`
/// reaches it.
pub(crate) fn ray_box(p: Point3, d: Vec3, bb: &Aabb) -> Option<(f64, f64)> {
    let pad = 1e-6 * (1.0 + bb.diagonal());
    let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
    for k in 0..3 {
        let (mn, mx) = (bb.min[k] - pad, bb.max[k] + pad);
        if d[k].abs() < 1e-300 {
            if p[k] < mn || p[k] > mx {
                return None;
            }
            continue;
        }
        let (a, b) = ((mn - p[k]) / d[k], (mx - p[k]) / d[k]);
        lo = lo.max(a.min(b));
        hi = hi.min(a.max(b));
    }
    (hi >= lo && hi >= 0.0).then_some((lo, hi))
}

/// The crossings of one ray, or `None` when the ray is ambiguous.
fn crossings(faces: &[(&Domain, Aabb)], p: Point3, d: Vec3) -> Option<usize> {
    let mut count = 0;
    for (dom, bb) in faces {
        let Some((lo, hi)) = ray_box(p, d, bb) else {
            continue;
        };
        let mut previous: Option<f64> = None;
        let mut hit = |t: f64, at: Option<crate::math::Vec2>| {
            if t < lo - tol::LINEAR || t > hi + tol::LINEAR {
                return Some(());
            }
            let q = p + d * t;
            let near = t.abs() <= tol::LINEAR;
            let place = if let Some(uv) = at {
                // A height root at a singularity need not give a point on
                // the patch. Such a ray cannot decide the parity.
                if dom.surface.eval(uv.x, uv.y).dist(q) > tol::LINEAR {
                    return None;
                }
                if dom.on_boundary(q) && !near {
                    return None;
                }
                dom.inside_point(q, uv)
                    .map_or(Where::Outside, Where::Inside)
            } else {
                dom.locate(q)
            };
            let uv = match place {
                Where::Outside => return Some(()),
                Where::Inside(uv) => uv,
                // A piece within the tolerance of another solid's face is a sliver cut along that
                // face's edges, so the exact side of the hit stands for the whole piece.
                Where::Boundary if near => match dom.exact_side(q) {
                    Some(uv) => uv,
                    None => return Some(()),
                },
                Where::Boundary => return None,
            };
            if t == 0.0 {
                return None;
            }
            if t < 0.0 {
                return Some(());
            }
            if dom.outward(uv).dot(d).abs() < tol::TANGENT {
                return None;
            }
            // Coalesce roots on a shared patch side as in csi::line_spline,
            // but only after the face has accepted the crossing.
            if at.is_some() {
                if previous.is_some_and(|last| (last - t).abs() <= 1e-3 * tol::LINEAR) {
                    return Some(());
                }
                previous = Some(t);
            }
            count += 1;
            Some(())
        };
        if let Surface::Nurbs(n) = &dom.surface {
            // Projecting again can put two nearby crossings on the same
            // sheet. A ray running along the surface has no reliable parity.
            for (t, uv) in super::csi::spline_parameters(p, d, &dom.surface, n, (0., hi.max(0.)))? {
                hit(t, Some(uv))?;
            }
        } else {
            for t in ray_surface(&dom.surface, p, d, hi.max(0.0)) {
                hit(t, None)?;
            }
        }
    }
    Some(count)
}

#[test]
fn a_ray_counts_only_the_sheet_inside_the_trim() {
    use super::domain::{Trim, UvMap};
    use crate::{geom::NurbsSurface, math::Vec2};
    // (u², v, h u) has two roots on each vertical line through
    // (x, 1/2), x > 0. The two halves each own exactly one.
    let h = tol::LINEAR / 2.;
    let points = [(1., -h), (-2., h / 2.), (4., 2. * h)]
        .into_iter()
        .flat_map(|(x, z)| [0., 1.].map(|y| Vec3::new(x, y, z)))
        .collect();
    let knots = (vec![-1., -1., -1., 2., 2., 2.], vec![0., 0., 1., 1.]);
    let n = NurbsSurface::new((2, 1), knots, (3, 2), points, None).unwrap();
    let bb = n.hull_box();
    for (lo, hi) in [(-1., 0.), (0., 2.)] {
        let corners = [
            Vec2::new(lo, 0.),
            Vec2::new(hi, 0.),
            Vec2::new(hi, 1.),
            Vec2::new(lo, 1.),
        ];
        let trims = (0..4)
            .map(|i| {
                let j = (i + 1) % 4;
                let (a, b) = (corners[i], corners[j]);
                Trim {
                    piece: i,
                    forward: true,
                    curve: None,
                    pole: Vec3::ZERO,
                    t0: 0.,
                    t1: 1.,
                    map: UvMap::Affine {
                        origin: a,
                        dir: b - a,
                    },
                    uv0: a,
                    uv1: b,
                    v0: i,
                    v1: j,
                }
            })
            .collect();
        let dom = Domain::new(Surface::Nurbs(Box::new(n.clone())), false, vec![trims]);
        // A space point midway between the sheets lies within tolerance
        // of both. Only one image is in the face, even when the initial
        // projection chose the other one.
        let outside = Vec2::new(if lo < 0. { 0.5 } else { -0.5 }, 0.5);
        let p = Vec3::new(0.25, 0.5, 0.);
        assert!(dom.inside_point(p, outside).is_none());
        let inside = dom.inside_projection(p, outside).unwrap();
        assert!(inside.x > lo && inside.x < hi);
        assert!(n.eval(inside.x, inside.y).dist(p) <= tol::LINEAR);
        for x in [0.125, 0.25, 0.5, 0.75] {
            for d in [Vec3::Z, -Vec3::Z] {
                let p = Vec3::new(x, 0.5, 0.) - d;
                assert_eq!(
                    crossings(&[(&dom, bb)], p, d),
                    Some(1),
                    "{lo}..{hi} {x} {d:?}"
                );
            }
        }
    }
}

/// Whether a piece of `surface` that touches the solid bounded by `faces` at `p`, without crossing
/// it, lies inside. A point on the solid's boundary has no parity, but every other point of the
/// piece lies on one side of it, which the contact decides: on a face, the side of it the piece's
/// surface bends to (the gap between the two surfaces); on an edge, whether the piece's tangent
/// plane, which holds the edge, runs into the wedge of material the edge's faces bound. `None` where
/// `p` touches nothing, or the contact does not decide (a corner, surfaces that osculate or cross).
pub(crate) fn touching(surface: &Surface, faces: &[(&Domain, Aabb)], p: Point3) -> Option<bool> {
    let mut on_face = Vec::new();
    let mut on_edge = Vec::new();
    for (dom, bb) in faces {
        if !(0..3).all(|k| p[k] >= bb.min[k] - tol::LINEAR && p[k] <= bb.max[k] + tol::LINEAR) {
            continue;
        }
        match dom.locate(p) {
            Where::Outside => {}
            Where::Boundary => match dom.boundary_at(p) {
                Some(OnBoundary::Seam) => on_face.push(*dom),
                Some(OnBoundary::Edge(along)) => on_edge.push((*dom, along)),
                _ => return None,
            },
            Where::Inside(_) => on_face.push(*dom),
        }
    }
    match (on_face.as_slice(), on_edge.as_slice()) {
        ([], []) => None,
        ([dom], []) => {
            // A piece cut where it crosses the face at a small angle lies within the tolerance
            // of it for some way, a sliver's wall between two crossings all over, and still
            // stands clear of it by more than rounding: on the side `p` stands on. Only a piece
            // that touches the face without a gap is left to how the two bend.
            // The face's own parameters: a surface of revolution whose meridian crosses its axis
            // gives the point a pair from the other half too, where its normal is the other way.
            let uv = dom.own_uv(p);
            let out = dom.outward(uv);
            let gap = (p - dom.surface.eval(uv.x, uv.y)).dot(out);
            if gap.abs() > CLEAR {
                return Some(gap < 0.0);
            }
            let above = contact::side_of(surface, &dom.surface, p, out)?;
            Some(!above)
        }
        ([], &[a, b]) => in_wedge(surface, a, b, p),
        _ => None,
    }
}

/// Whether the plane tangent to `surface` at `p`, which holds the edge between faces `a` and `b`
/// of a solid, runs into the solid on both sides of the edge; `None` where it runs in on one side
/// only (it crosses the solid). Along a face it is tangent to, the gap decides that face's side.
fn in_wedge(
    surface: &Surface,
    (a, along): (&Domain, Vec3),
    (b, _): (&Domain, Vec3),
    p: Point3,
) -> Option<bool> {
    // Each face's normal at its own parameters: a surface of revolution whose meridian crosses its
    // axis gives the point a pair from the other half too, where its normal is the other way.
    let (ua, ub) = (a.own_uv(p), b.own_uv(p));
    let (na, nb) = (a.outward(ua), b.outward(ub));
    // The loops keep the material on their left, seen from outside.
    let ta = na.cross(along).unit_or_zero();
    let w = surface.project(p);
    let normal = surface.normal(w.x, w.y);
    let clear = |x: f64| x.abs() > tol::TANGENT;
    if clear(normal.dot(along)) {
        return None;
    }
    let across = normal.cross(along).unit()?;
    if !clear(ta.dot(nb)) {
        return None;
    }
    let convex = ta.dot(nb) < 0.0;
    // Whether a step along `d` enters the material behind face `dom`; along the face, the side
    // its surface bends the piece's to.
    let behind = |dom: &Domain, n: Vec3, d: Vec3| -> Option<bool> {
        let s = d.dot(n);
        if clear(s) {
            return Some(s < 0.0);
        }
        let above = contact::side_of(surface, &dom.surface, p, n)?;
        Some(!above)
    };
    let into = |d: Vec3| -> Option<bool> {
        let (ia, ib) = (behind(a, na, d)?, behind(b, nb, d)?);
        Some(if convex { ia && ib } else { ia || ib })
    };
    let (fwd, back) = (into(across)?, into(-across)?);
    if fwd == back {
        return Some(fwd);
    }
    // The plane runs into the solid on one side of the edge only. The edge was cut into the piece,
    // so the piece lies on one side, the side of `b`'s surface `p` is on: exact however near the
    // edge, where a piece thinner than twice the tolerance always is.
    // Signed along `b`'s outward normal: the signed distance reads the natural normal where `foot`
    // places the point, which on a surface of revolution that covers it twice may be the other
    // half's, the other way.
    let f = foot(&b.surface, p);
    let off = signed_distance(&b.surface, p) * b.surface.normal(f.x, f.y).dot(nb).signum();
    let tilt = across.dot(nb);
    if off.abs() <= 1e-3 * tol::LINEAR || !clear(tilt) {
        return None;
    }
    Some(if (tilt < 0.0) == (off < 0.0) {
        fwd
    } else {
        back
    })
}

/// Whether `p` is inside the solid bounded by `faces`, or `None` when every ray was ambiguous.
/// Every unambiguous ray gives the same parity, so the directions are tried cheapest first: by
/// how far each runs through the boxes of faces whose crossings are found by sampling.
pub(crate) fn contains(faces: &[(&Domain, Aabb)], p: Point3) -> Option<bool> {
    let sampled = |s: &Surface| {
        !matches!(
            s,
            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Sphere(_) | Surface::Cone(_)
        )
    };
    let cost = |d: Vec3| -> f64 {
        faces
            .iter()
            .filter(|(dom, _)| sampled(&dom.surface))
            .filter_map(|(_, bb)| ray_box(p, d, bb))
            .map(|(lo, hi)| hi - lo.max(0.0))
            .sum()
    };
    let mut order: Vec<(f64, Vec3)> = DIRECTIONS
        .iter()
        .map(|d| {
            let d = Vec3::from_array(*d).unit_or_zero();
            (cost(d), d)
        })
        .collect();
    order.sort_by(|a, b| a.0.total_cmp(&b.0));
    order
        .into_iter()
        .find_map(|(_, d)| crossings(faces, p, d).map(|n| n % 2 == 1))
}

/// Whether any of `points` lies outside the closed shell that `faces` of `b` make, by the parity
/// of a ray's crossings. A point within the tolerance of one of them is on the boundary, not
/// outside.
pub(crate) fn any_outside(b: &Brep, faces: &[FaceId], points: &[Point3]) -> bool {
    let doms: Vec<Domain> = faces.iter().map(|&f| face_domain(b, f)).collect();
    let faces: Vec<(&Domain, Aabb)> = doms.iter().map(|d| (d, face_bbox(d))).collect();
    let on = |p: Point3| {
        doms.iter().any(|d| {
            signed_distance(&d.surface, p).abs() <= tol::LINEAR
                && !matches!(d.locate(p), Where::Outside)
        })
    };
    points
        .iter()
        .any(|&p| !on(p) && contains(&faces, p) == Some(false))
}

/// Whether solids `a` and `b` share material that an empty result of `op` leaves out: a vertex or
/// the middle of an edge of one lies farther than the tolerance from every surface of the other's
/// faces, and inside it for an intersection, or a point of `a` outside `b` for a difference. A
/// point of one solid's boundary that far inside the other has the first solid's material beside
/// it inside the other. Only such points are read, so overlaps they miss are not found.
pub(crate) fn material_lost(a: &Brep, b: &Brep, op: Op) -> bool {
    let points = |x: &Brep| -> Vec<Point3> {
        let mids = x.edge_ids().filter_map(|e| {
            let e = x.edge(e);
            let c = e.curve.as_ref()?;
            Some(c.eval(0.5 * (e.range.0 + e.range.1)))
        });
        x.vertex_ids()
            .map(|v| x.vertex(v).point)
            .chain(mids)
            .collect()
    };
    let deep = |from: &Brep, of: &Brep, inside: bool| {
        let doms: Vec<Domain> = of.face_ids().map(|f| face_domain(of, f)).collect();
        let faces: Vec<(&Domain, Aabb)> = doms.iter().map(|d| (d, face_bbox(d))).collect();
        points(from).into_iter().any(|p| {
            let clear = |d: &Domain| signed_distance(&d.surface, p).abs() > tol::LINEAR;
            // Most points are not in the solid, and a projection onto a spline is slow. Thus a
            // projection comes before the ray only if the point is in the box of the face.
            let late =
                |(d, bb): &(&Domain, Aabb)| !analytic(&d.surface) && point_gap(bb, p) > tol::LINEAR;
            faces.iter().all(|f| late(f) || clear(f.0))
                && contains(&faces, p) == Some(inside)
                && faces.iter().all(|f| !late(f) || clear(f.0))
        })
    };
    match op {
        Op::Union => false,
        Op::Intersection => deep(a, b, true) || deep(b, a, true),
        Op::Difference => deep(a, b, false),
    }
}
