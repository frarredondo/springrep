//! Integration over a face that covers a doubly periodic surface once.

use super::*;

// If all edges are seams, the face has no boundary on the periodic
// surface. Determine its signed covering number in the parameter plane.
// Choose one lift per vertex, then collapse the vertices to the same
// point modulo periods. Opposite edge uses still cancel on the surface.
// Replacing each lifted edge by its chord changes the signed area by
// equal and opposite amounts on the two uses. The remaining polygon's
// coordinates are integer periods, so its area gives the degree.
fn period_degree(b: &Brep, f: FaceId, u: f64, v: f64) -> Option<i64> {
    use crate::hash::HashMap;
    let mut vertices = HashMap::<VertexId, Vec2>::default();
    let mut edges = HashMap::default();
    let mut twice = 0i64;
    let tables = pcurve_tables(b, f);
    for (&lp, tables) in b.face(f).loops.iter().zip(tables) {
        let mut first = None;
        let mut last = None;
        for (&id, table) in b.lp(lp).coedges.iter().zip(tables) {
            let h = b.coedge(id);
            let edge = b.edge(h.edge);
            edge.curve.as_ref()?;
            let mut ends = [edge.start, edge.end];
            if h.reversed {
                ends.reverse();
            }
            let affine;
            let uv = if table.is_empty() {
                affine = b.coedge_uvs(id, &coedge_params(b, id, 1));
                &affine
            } else {
                table
            };
            let mut lift = |vertex, q: Vec2| {
                let delta = q - *vertices.entry(vertex).or_insert(q);
                let count = |x: f64| {
                    let n = x.round();
                    (n.abs() <= i32::MAX as f64 && (x - n).abs() < 0.25).then_some(n as i64)
                };
                Some([count(delta.x / u)?, count(delta.y / v)?])
            };
            let a = lift(ends[0], *uv.first()?)?;
            let z = lift(ends[1], *uv.last()?)?;
            first.get_or_insert((ends[0], a));
            if last.is_some_and(|p| p != (ends[0], a)) {
                return None;
            }
            last = Some((ends[1], z));
            let step = [z[0] - a[0], z[1] - a[1]];
            let entry = edges.entry(h.edge).or_insert([None; 2]);
            if entry[usize::from(h.reversed)].replace(step).is_some() {
                return None;
            }
            twice = twice.checked_add(a[0] * z[1] - a[1] * z[0])?;
        }
        if first != last {
            return None;
        }
    }
    for [a, z] in edges.into_values() {
        let [x, y] = a?;
        if z? != [-x, -y] {
            return None;
        }
    }
    matches!(twice, -2 | 2).then_some(twice / 2)
}

pub(super) fn full_period<const K: usize>(
    b: &Brep,
    f: FaceId,
    inner_v: bool,
    inner: &dyn Fn(f64, f64) -> [f64; K],
    tol: [f64; K],
    rel: f64,
    halted: &dyn Fn() -> bool,
) -> Option<[f64; K]> {
    let s = &b.face(f).surface;
    let (u, v) = (s.u_period()?, s.v_period()?);
    if !(u > 0. && v > 0. && u.is_finite() && v.is_finite()) {
        return None;
    }
    let degree = period_degree(b, f, u, v)?;
    let (_, lo, (a, _)) = inner_start(b, f)?;
    let (width, height) = if inner_v { (v, u) } else { (u, v) };
    let end = a + height;
    if !(end > a && lo + width > lo) {
        return None;
    }
    let mut cuts = vec![a];
    let knots = if inner_v {
        s.u_breakpoints(a, end)
    } else {
        s.v_breakpoints(a, end)
    };
    cuts.extend(knots.into_iter().filter(|&x| x > a && x < end));
    cuts.push(end);
    let result = integrate_pieces(&|at| inner(at, lo + width), &cuts, tol, rel, halted);

    Some(result.map(|x| degree as f64 * x))
}

#[test]
fn a_closed_periodic_face_with_a_bowed_seam_keeps_its_flux() {
    use crate::{
        geom::{BSpline, Circle, Torus},
        topo::CoedgeSpec,
    };
    let (major, minor) = (1., 0.015);
    let area = TAU * TAU * major * minor;
    for reversed in [false, true] {
        let mut b = Brep::new();
        let face = b.add_face(
            Surface::Torus(Torus {
                frame: Frame::WORLD,
                major,
                minor,
            }),
            reversed,
            [],
        );
        let v = b.add_vertex(Vec3::X * (major + minor));
        let mut circle =
            |frame, radius| b.add_edge(Curve::Circle(Circle { frame, radius }), (0., TAU), v, v);
        let equator = circle(Frame::WORLD, major + minor);
        let meridian = circle(
            Frame::new(Vec3::X * major, -Vec3::Y, Vec3::X).unwrap(),
            minor,
        );
        let side = |edge, reversed, origin, dir| CoedgeSpec {
            edge,
            reversed,
            pcurve: PCurve::Affine { origin, dir },
        };
        let x = Vec2::new(1., 0.);
        let y = Vec2::new(0., 1.);
        let zero = Vec2::new(0., 0.);
        let uv = BSpline::new(
            2,
            vec![0., 0., 0., TAU, TAU, TAU],
            vec![
                Vec3::new(0., TAU, 0.),
                Vec3::new(TAU / 2., TAU - tol::LINEAR / minor, 0.),
                Vec3::new(TAU, TAU, 0.),
            ],
        )
        .unwrap();
        let mut sides = vec![
            side(equator, false, zero, x),
            side(meridian, false, x * TAU, y),
            CoedgeSpec {
                edge: equator,
                reversed: true,
                pcurve: PCurve::Spline { uv },
            },
            side(meridian, true, zero, y),
        ];
        if reversed {
            sides.reverse();
            for h in &mut sides {
                h.reversed = !h.reversed;
            }
        }
        b.add_loop(face, sides);
        let sign = if reversed { -1. } else { 1. };
        assert_eq!(period_degree(&b, face, TAU, TAU), Some(sign as i64));
        let vol = sign * area * minor / 2.;
        for apex in [Vec3::ZERO, Vec3::X, Vec3::Y, Vec3::Z] {
            let got = face_volume(&b, face, apex);
            assert!((got - vol).abs() < 1e-12 * vol.abs(), "{got} {vol}");
        }
        assert!((face_area(&b, face) - area).abs() < 1e-12 * area);
        assert!(face_centroid(&b, face).norm() < 1e-12);
        assert!(
            (face_moments_anew(&b, face, Vec3::ZERO, major, None)[0] - vol).abs()
                < 1e-12 * vol.abs()
        );
    }
}
