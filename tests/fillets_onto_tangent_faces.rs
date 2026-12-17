//! Fillets wider than the face they roll on, where that face runs on tangentially into the next:
//! a wall under a roof slab whose rim is rounded, so near the rim that the ball leaves the slab's
//! flat underside for the rim's round. The ball carries on rolling, its contact sliding over the
//! tangent edge. Each result is held to the curve the ball's centre runs on and to a volume
//! worked by hand from the body's sections.

mod common;
use std::f64::consts::{FRAC_PI_2, PI};

use springrep::{
    blend::fillet,
    boolean::union,
    check,
    geom::Surface,
    math::{Frame, Transform, Vec2, Vec3},
    measure,
    mesh::{self, MeshOptions},
    profile::{NamedSegment, Profile},
    sweep::extrude,
    topo::{Brep, FaceId},
};

/// The fillet's radius.
const R: f64 = 0.75;
/// The radius of the round on the roof's rim.
const RIM: f64 = 0.4;
/// The rim round's axis beside the wall: the line x = `AXIS.0`, z = `AXIS.1`, along y.
const AXIS: (f64, f64) = (-4.6, 3.4);
/// The roof's underside.
const UNDER: f64 = 3.0;

fn up(z: f64) -> Frame {
    Frame::new(Vec3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

/// A 10 × 10 × 3 roof slab on the plane z = 3 with its four bottom edges rounded 0.4, on a house
/// 3 high whose wall `house.a` runs from (`x0`, −3) to (`x1`, 3), 0.4 to 2 from the roof's edge
/// x = −5. The wall's top edge is concave, its ends on the planes y = ∓3 of the walls `b` and `d`.
fn eaves(x0: f64, x1: f64) -> Brep {
    let roof = extrude(
        &Profile::rect(Vec2::ZERO, 10.0, 10.0),
        &up(UNDER),
        3.0,
        "roof",
    )
    .unwrap();
    let rim = ["u_min", "u_max", "v_min", "v_max"].map(|side| format!("roof.{side}"));
    let edges = rim.each_ref().map(|side| ("roof.start", side.as_str()));
    let roof = fillet(&roof, &edges, RIM, "rim").unwrap();
    let corners = [
        Vec2::new(x1, 3.0),
        Vec2::new(x0, -3.0),
        Vec2::new(3.0, -3.0),
        Vec2::new(3.0, 3.0),
    ];
    let house = Profile::polygon(&corners, &["a", "b", "c", "d"]);
    union(&roof, &extrude(&house, &up(0.0), UNDER, "house").unwrap()).unwrap()
}

fn watertight(b: &Brep) -> bool {
    let opt = MeshOptions::new(0.01, 0.2);
    let mesh = mesh::tessellate(b, &opt).expect("the result meshes");
    let solid = b.solid_ids().next().expect("one solid");
    mesh::report(b, &mesh, solid).watertight()
}

fn rounds(b: &Brep) -> Vec<FaceId> {
    b.face_ids()
        .filter(|&f| b.face(f).names.iter().any(|n| n.feature == "eave"))
        .collect()
}

/// The wall from (`x0`, −3) to (`x1`, 3): its unit normal out of the house, and the centre of the
/// ball of radius `R` against it and the roof at `y`, with the centre's first two derivatives in
/// `y`. The centre lies `R` from the wall's plane, so over (x(y), y) with x linear in y; and `R`
/// under the underside while x ≥ `AXIS.0`, where the ball touches the flat, or `RIM + R` from the
/// rim round's axis past there, where it touches the round.
fn centre(x0: f64, x1: f64, y: f64) -> (Vec3, [Vec3; 3]) {
    let len = (x1 - x0).hypot(6.0);
    let n = Vec3::new(-6.0 / len, (x1 - x0) / len, 0.0);
    let slope = -n.y / n.x;
    let x = x0 + (R - n.y * (y + 3.0)) / n.x;
    let (u, a) = (x - AXIS.0, RIM + R);
    if u >= 0.0 {
        let c = Vec3::new(x, y, UNDER - R);
        return (n, [c, Vec3::new(slope, 1.0, 0.0), Vec3::ZERO]);
    }
    let q = (a * a - u * u).sqrt();
    (
        n,
        [
            Vec3::new(x, y, AXIS.1 - q),
            Vec3::new(slope, 1.0, u * slope / q),
            Vec3::new(0.0, 0.0, slope * slope * a * a / (q * q * q)),
        ],
    )
}

/// How far `p` lies from the curve the ball's centre runs on, searched either side of `p`'s own y.
fn from_centres(x0: f64, x1: f64, p: Vec3) -> f64 {
    let d = |y: f64| centre(x0, x1, y).1[0].dist(p);
    let (mut lo, mut hi) = (p.y - 0.5, p.y + 0.5);
    for _ in 0..200 {
        let (a, c) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if d(a) < d(c) {
            hi = c;
        } else {
            lo = a;
        }
    }
    d(0.5 * (lo + hi))
}

/// The `n` nodes and weights of Gauss–Legendre quadrature on [−1, 1], each node by Newton steps
/// on the Legendre polynomial from the usual cosine estimate (Abramowitz and Stegun 1964, 25.4.29).
fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let mut x = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
            let mut dp = 1.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let k = k as f64;
                    (p0, p1) = (p1, ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k);
                }
                dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
                let step = p1 / dp;
                x -= step;
                if step.abs() <= 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// Where `kind` changes between `lo` and `hi`, whose kinds are `at_lo` and `at_hi`: every change
/// halving finds, each to within 1e-13.
fn changes<K: PartialEq>(
    kind: &impl Fn(f64) -> K,
    (lo, at_lo): (f64, K),
    (hi, at_hi): (f64, K),
    out: &mut Vec<f64>,
) {
    if at_lo == at_hi {
        return;
    }
    let mid = 0.5 * (lo + hi);
    if hi - lo <= 1e-13 {
        out.push(mid);
        return;
    }
    changes(kind, (lo, at_lo), (mid, kind(mid)), out);
    changes(kind, (mid, kind(mid)), (hi, at_hi), out);
}

/// `∫ f` over [`a`, `b`] cut wherever `kind` changes, looked for between each of `steps` even
/// steps, each piece by `rule` on `panels` panels: `f` is smooth where `kind` is constant.
fn pieced<K: PartialEq>(
    (a, b): (f64, f64),
    steps: usize,
    panels: usize,
    rule: &[(f64, f64)],
    kind: impl Fn(f64) -> K,
    f: impl Fn(f64) -> f64,
) -> f64 {
    let at = |m: usize| a + (b - a) * m as f64 / steps as f64;
    let mut cuts = vec![a];
    for m in 0..steps {
        changes(
            &kind,
            (at(m), kind(at(m))),
            (at(m + 1), kind(at(m + 1))),
            &mut cuts,
        );
    }
    cuts.push(b);
    let mut sum = 0.0;
    for w in cuts.windows(2) {
        let h = (w[1] - w[0]) / panels as f64;
        for p in 0..panels {
            let mid = w[0] + h * (p as f64 + 0.5);
            sum += rule
                .iter()
                .map(|&(x, wt)| 0.5 * h * wt * f(mid + 0.5 * h * x))
                .sum::<f64>();
        }
    }
    sum
}

/// What bounds a ray from the ball's centre: the ball, the wall, the roof's flat underside, its
/// rim round, or one of the planes y = ±3 the wall ends on.
#[derive(Clone, Copy, PartialEq)]
enum Bound {
    Ball,
    Wall,
    Flat,
    Round,
    End,
}

/// The volume the fillet adds beside the wall from (`x0`, −3) to (`x1`, 3), between the planes
/// y = ±3: what lies between the wall, the roof and the ball's sweep.
///
/// The ball's contacts are its centre's feet on the wall and the roof, both square to the path
/// the centre runs on, so the plane square to the path at each centre `c` holds the ball's arc
/// between them, and those planes fill the added volume once over. In the plane at `c`, with `b`
/// the unit direction to the wall and `m` the path's unit normal in its own plane (the path lies
/// in the plane `R` from the wall), the added material is the points `c + ρ(b cos θ + m sin θ)`
/// for `θ` from the wall's contact to the roof's and `ρ` from `R` out to the wall or the roof,
/// kept between y = ±3. The path's curvature `κ` towards `m` spreads the planes by
/// `1 − κρ sin θ`, so the volume is `∫ |c′| ∫ ∫ (1 − κρ sin θ) ρ dρ dθ dy`: in `ρ` in closed
/// form, in `θ` and `y` by Gauss–Legendre quadrature on pieces cut wherever what bounds the ray
/// changes, and in `y` where the ball leaves the flat for the round.
fn added_volume(x0: f64, x1: f64) -> f64 {
    let rule = gauss_legendre(16);
    // The plane square to the path at the centre over `y`: the centre, the directions to the
    // wall and along the path's normal, the path's speed in `y` and curvature, and the angle of
    // the roof's contact.
    let plane = |y: f64| -> (Vec3, Vec3, Vec3, f64, f64, f64) {
        let (n, [c, d1, d2]) = centre(x0, x1, y);
        let speed = d1.norm();
        let b = -n;
        let m = b.cross(d1 / speed);
        let m = if m.z < 0.0 { -m } else { m };
        let to_roof = if c.x >= AXIS.0 {
            Vec3::Z
        } else {
            Vec3::new(AXIS.0 - c.x, 0.0, AXIS.1 - c.z).unit().unwrap()
        };
        let last = to_roof.dot(m).atan2(to_roof.dot(b));
        (c, b, m, speed, d2.dot(m) / (speed * speed), last)
    };
    // The ray at `theta` in that plane: where it starts and ends, and what bounds it at each.
    let ray = |(c, b, m): (Vec3, Vec3, Vec3), theta: f64| -> ((f64, Bound), (f64, Bound)) {
        let d = b * theta.cos() + m * theta.sin();
        let mut far = (R / theta.cos().max(1e-300), Bound::Wall);
        if d.z > 0.0 {
            let flat = (UNDER - c.z) / d.z;
            if c.x + flat * d.x >= AXIS.0 {
                if flat < far.0 {
                    far = (flat, Bound::Flat);
                }
            } else {
                // The first point of the ray on the circle about the round's axis.
                let (px, pz) = (c.x - AXIS.0, c.z - AXIS.1);
                let (qa, qb) = (d.x * d.x + d.z * d.z, px * d.x + pz * d.z);
                let disc = qb * qb - qa * (px * px + pz * pz - RIM * RIM);
                if disc >= 0.0 && (-qb - disc.sqrt()) / qa < far.0 {
                    far = ((-qb - disc.sqrt()) / qa, Bound::Round);
                }
            }
        }
        let mut near = (R, Bound::Ball);
        if d.y != 0.0 {
            let (ra, rb) = ((-3.0 - c.y) / d.y, (3.0 - c.y) / d.y);
            if ra.min(rb) > near.0 {
                near = (ra.min(rb), Bound::End);
            }
            if ra.max(rb) < far.0 {
                far = (ra.max(rb), Bound::End);
            }
        } else if c.y.abs() > 3.0 {
            far = (0.0, Bound::End);
        }
        (near, far)
    };
    let kind = |at: (Vec3, Vec3, Vec3), theta: f64| {
        let (near, far) = ray(at, theta);
        (near.1, far.1, far.0 > near.0)
    };
    const STEPS: usize = 256;
    let slice = |y: f64| -> f64 {
        let (c, b, m, speed, curvature, last) = plane(y);
        let across = |theta: f64| {
            let ((lo, _), (hi, _)) = ray((c, b, m), theta);
            if hi <= lo {
                return 0.0;
            }
            let part = |rho: f64| rho * rho / 2.0 - curvature * theta.sin() * rho.powi(3) / 3.0;
            part(hi) - part(lo)
        };
        let kind = |theta: f64| kind((c, b, m), theta);
        speed * pieced((0.0, last), STEPS, 2, &rule, kind, across)
    };
    // The slice is smooth in `y` while the same bounds follow one another round its plane, and
    // the ball stays on the flat or on the round.
    let bounds = |y: f64| {
        let (c, b, m, .., last) = plane(y);
        let mut all: Vec<_> = (0..=STEPS)
            .map(|i| kind((c, b, m), last * i as f64 / STEPS as f64))
            .collect();
        all.dedup();
        (all, c.x >= AXIS.0)
    };
    pieced((-4.5, 4.5), 90, 8, &rule, bounds, slice)
}

/// The area between a wall `gap` from the rim round's tangent edge, the roof and the ball, in
/// the section square to a wall that runs along the roof's edge, where `gap < R`: the ball
/// touches the wall and the round.
///
/// With the round's centre `A`, the ball's centre `C` lies `R` from the wall and `RIM + R` from
/// `A`, so `h = √((RIM + R)² − (R − gap)²)` below it. The area is the pentagon through the
/// tangent edge's point, the wall's top, the ball's contact on the wall, `C` and `A`, less the
/// ball's sector between its contacts and the round's sector from the tangent edge to its
/// contact. The line of centres leans `φ = asin((R − gap)/(RIM + R))` from the vertical, so the
/// round's sector turns `φ` and the ball's `π/2 − φ`.
fn slid_section(gap: f64) -> f64 {
    let reach = R - gap;
    let h = ((RIM + R).powi(2) - reach * reach).sqrt();
    let phi = (reach / (RIM + R)).asin();
    // The pentagon: the rectangle `gap` wide from the underside down to the contact on the wall,
    // and the triangle beside it under the line of centres.
    let pentagon = gap * (h - RIM) + 0.5 * reach * h;
    pentagon - 0.5 * R * R * (FRAC_PI_2 - phi) - 0.5 * RIM * RIM * phi
}

/// Points of face `f`'s surface over the box of parameters its edges span, each with the
/// surface's unit normal there: a cylinder's as a fitted surface's.
fn spread(b: &Brep, f: FaceId) -> Vec<(Vec3, Vec3)> {
    let s = &b.face(f).surface;
    let (mut lo, mut hi) = (Vec2::new(f64::MAX, f64::MAX), Vec2::new(f64::MIN, f64::MIN));
    for &lp in &b.face(f).loops {
        for &c in &b.lp(lp).coedges {
            let (t0, t1) = b.edge(b.coedge(c).edge).range;
            let ts: Vec<f64> = (0..=16).map(|i| t0 + (t1 - t0) * i as f64 / 16.0).collect();
            for uv in b.coedge_uvs(c, &ts) {
                lo = Vec2::new(lo.x.min(uv.x), lo.y.min(uv.y));
                hi = Vec2::new(hi.x.max(uv.x), hi.y.max(uv.y));
            }
        }
    }
    let mut out = Vec::new();
    for i in 0..=64 {
        for j in 0..=8 {
            let (u, v) = (
                lo.x + (hi.x - lo.x) * i as f64 / 64.0,
                lo.y + (hi.y - lo.y) * j as f64 / 8.0,
            );
            out.push((s.eval(u, v), s.normal(u, v)));
        }
    }
    out
}

/// Face `f`'s outward unit normal at its point nearest `p`.
fn normal_at(b: &Brep, f: FaceId, p: Vec3) -> Vec3 {
    let s = &b.face(f).surface;
    let uv = s.project(p);
    let n = s.normal(uv.x, uv.y);
    if b.face(f).reversed { -n } else { n }
}

/// Whether face `f` carries the name `feature.face`, or any face of `feature` where `face` is
/// empty.
fn named(b: &Brep, f: FaceId, feature: &str, face: &str) -> bool {
    b.face(f)
        .names
        .iter()
        .any(|n| n.feature == feature && (face.is_empty() || n.face == face))
}

/// The fillet face `f` meets the wall `house.<wall>`, the roof's underside and its rim's rounds
/// tangentially all along the edges between them, and meets the wall and a round or the
/// underside somewhere.
fn assert_tangent_to_wall_and_roof_of(b: &Brep, f: FaceId, wall: &str) {
    let mut met = [false; 2];
    for &lp in &b.face(f).loops {
        for &c in &b.lp(lp).coedges {
            let e = b.coedge(c).edge;
            let x = b.edge(e);
            let Some(curve) = &x.curve else { continue };
            let other = b
                .coedge_ids()
                .find(|&o| o != c && b.coedge(o).edge == e)
                .map(|o| b.coedge_face(o))
                .expect("every edge has two faces");
            let on_wall = named(b, other, "house", wall);
            let on_roof = named(b, other, "rim", "") || named(b, other, "roof", "start");
            if !(on_wall || on_roof) {
                continue;
            }
            met[0] |= on_wall;
            met[1] |= on_roof;
            for i in 1..34 {
                let p = curve.eval(x.range.0 + (x.range.1 - x.range.0) * i as f64 / 34.0);
                let (n, m) = (normal_at(b, f, p), normal_at(b, other, p));
                let crease = n.cross(m).norm();
                assert!(
                    crease < 1e-6 && n.dot(m) > 0.0,
                    "a crease of {crease} at {p:?}"
                );
            }
        }
    }
    assert!(met[0] && met[1]);
}

/// [`assert_tangent_to_wall_and_roof_of`] every fillet face.
fn assert_tangent_to_wall_and_roof(b: &Brep, wall: &str) {
    for f in rounds(b) {
        assert_tangent_to_wall_and_roof_of(b, f, wall);
    }
}

/// Every point of each fillet face lies `R` from the centres' path beside the wall `house.a`
/// from (`x0`, −3) to (`x1`, 3), and the fillet is tangent to the wall and the roof where it
/// meets them.
fn assert_rolled(b: &Brep, x0: f64, x1: f64) {
    for f in rounds(b) {
        for (p, _) in spread(b, f) {
            assert!((from_centres(x0, x1, p) - R).abs() < 1e-7, "{p:?}");
        }
    }
    assert_tangent_to_wall_and_roof(b, "a");
}

#[test]
fn a_contact_crosses_onto_the_rim_and_back_between_two_steps() {
    // The centre runs on a circle in plan, radius 3 + R. It passes just
    // 0.0001 beyond the rim axis, halfway between two steps of the scan.
    let reach = 3.0 + R;
    let x = AXIS.0 + reach - 0.0001;
    let p = |a: f64| Vec2::new(x - 3.0 * a.cos(), -3.0 * a.sin());
    let (a, b) = (-0.80, 0.78);
    let lo = Vec2::new(2.0, -3.0);
    let hi = Vec2::new(2.0, 3.0);
    let profile = Profile::outline(vec![
        NamedSegment::arc(Vec2::new(x, 0.0), 3.0, PI + a, b - a, "bow"),
        NamedSegment::line(p(b), lo, "b"),
        NamedSegment::line(lo, hi, "c"),
        NamedSegment::line(hi, p(a), "d"),
    ]);
    let house = extrude(&profile, &up(0.0), UNDER, "house").unwrap();
    let roof = extrude(
        &Profile::rect(Vec2::ZERO, 10.0, 10.0),
        &up(UNDER),
        3.0,
        "roof",
    )
    .unwrap();
    let roof = fillet(&roof, &[("roof.start", "roof.u_min")], RIM, "rim").unwrap();
    let body = union(&house, &roof).unwrap();
    let out = fillet(&body, &[("house.bow", "roof.start")], R, "eave").unwrap();
    assert!(check::check(&out).is_empty());
    assert!(watertight(&out));
    assert_eq!(rounds(&out).len(), 3);
    assert_tangent_to_wall_and_roof(&out, "bow");
    // At each crossing the ball is directly under the axis, so its
    // contact is on the tangent edge at the circle's own ordinate.
    let y = (reach * reach - (x - AXIS.0).powi(2)).sqrt();
    for at in [-y, y] {
        let q = Vec3::new(AXIS.0, at, UNDER);
        assert!(out.vertex_ids().any(|v| out.vertex(v).point.dist(q) < 1e-7));
    }
}

#[test]
fn a_fillet_too_wide_for_the_flat_beside_a_round_rolls_on_onto_the_round() {
    // The wall stands 0.4 from the tangent edge between the roof's flat underside and its rim's
    // round, and the fillet would touch the flat 0.75 from the wall: there is no flat there. The
    // ball rolls on the round instead, all along the wall, and the flat strip between is covered.
    let plain = eaves(-4.2, -4.2);
    let b = fillet(&plain, &[("house.a", "roof.start")], R, "eave").unwrap();
    assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
    assert!(watertight(&b));
    // One section sweeps it, the ball against the wall and the round: a cylinder, exactly.
    let [f] = rounds(&b)[..] else {
        panic!("one face");
    };
    let Surface::Cylinder(c) = &b.face(f).surface else {
        panic!("a cylinder");
    };
    assert!((c.radius - R).abs() < 1e-12);
    assert_rolled(&b, -4.2, -4.2);

    let added = measure::volume(&b) - measure::volume(&plain);
    assert!((added - 6.0 * slid_section(0.4)).abs() < 1e-8, "{added}");
    // The quadrature the skewed walls are held to gives the closed form here.
    assert!((added_volume(-4.2, -4.2) - 6.0 * slid_section(0.4)).abs() < 1e-9);
}

#[test]
fn a_fillet_that_fits_on_the_flat_beside_a_round_is_swept_as_before() {
    // 1.1 from the tangent edge the fillet lies on the flat: a quarter cylinder, exactly.
    let plain = eaves(-3.5, -3.5);
    let b = fillet(&plain, &[("house.a", "roof.start")], R, "eave").unwrap();
    assert!(check::check(&b).is_empty());
    let [f] = rounds(&b)[..] else {
        panic!("one face");
    };
    assert_eq!(b.face(f).surface.kind(), "cylinder");
    let added = measure::volume(&b) - measure::volume(&plain);
    assert!(
        (added - 6.0 * (1.0 - PI / 4.0) * R * R).abs() < 1e-9,
        "{added}"
    );
    assert!((added_volume(-3.5, -3.5) - added).abs() < 1e-9);
}

#[test]
fn a_fillet_beside_a_skewed_wall_rolls_from_the_flat_onto_the_round_partway() {
    // The wall closes on the roof's edge as it goes: at its near end the fillet lies on the
    // flat, at its far end the flat is too narrow and it lies on the round. Where the ball's
    // centre passes under the tangent edge the contact crosses it, and the fillet is cut there:
    // a cylinder's worth beside the flat, and the ball's sweep along the round past it.
    for (x0, x1) in [(-3.0, -4.3), (-3.8, -4.3), (-4.3, -3.4)] {
        let plain = eaves(x0, x1);
        let b = fillet(&plain, &[("house.a", "roof.start")], R, "eave").unwrap();
        assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
        assert!(watertight(&b));
        assert_eq!(rounds(&b).len(), 2, "{x0} {x1}");
        assert_rolled(&b, x0, x1);

        let added = measure::volume(&b) - measure::volume(&plain);
        let expected = added_volume(x0, x1);
        assert!((added - expected).abs() < 1e-8, "{added} {expected}");
        // Less than the fillet takes on a flat with no round beside it, along the same wall.
        let flat = (1.0 - PI / 4.0) * R * R * (x1 - x0).hypot(6.0);
        assert!(added < flat - 1e-3);
    }
}

/// The roof of [`eaves`] turned `tilt` about the y axis through its underside, so the underside
/// climbs along x, on a house whose wall `house.v_min` stands on the plane y = `wall_y`, turned
/// `lean` about the line `about` through (0, `wall_y`, 3), where it meets the underside: with the
/// planes of the walls its top edge ends on, x = ∓3 before the turn. The house stands into the
/// roof, which takes its top.
fn tilted_eaves(tilt: f64, lean: f64, about: Vec3, wall_y: f64) -> Brep {
    let roof = extrude(
        &Profile::rect(Vec2::ZERO, 10.0, 10.0),
        &up(UNDER),
        3.0,
        "roof",
    )
    .unwrap();
    let rim = ["u_min", "u_max", "v_min", "v_max"].map(|side| format!("roof.{side}"));
    let edges = rim.each_ref().map(|side| ("roof.start", side.as_str()));
    let mut roof = fillet(&roof, &edges, RIM, "rim").unwrap();
    roof.transform(&tilting(tilt));
    let footprint = Profile::rect(Vec2::new(0.0, 0.5 * (wall_y + 3.0)), 6.0, 3.0 - wall_y);
    let mut house = extrude(&footprint, &up(0.0), 3.6, "house").unwrap();
    house.transform(&Transform::rotation(
        Vec3::new(0.0, wall_y, UNDER),
        about,
        lean,
    ));
    union(&roof, &house).unwrap()
}

/// The turn of the roof by `tilt`.
fn tilting(tilt: f64) -> Transform {
    Transform::rotation(Vec3::new(0.0, 0.0, UNDER), Vec3::Y, tilt)
}

/// Every point of each fillet face lies on a ball of radius `R` that touches the wall, the plane
/// through `wall.0` with the unit normal `wall.1` out of the house, and the roof turned by
/// `roof`: its flat underside or, past the tangent edge, its rim's round. The ball's centre lies
/// `R` along the face's normal from the point. The fillet is tangent to the wall `house.v_min`
/// and the roof where it meets them.
fn assert_ball_touches(b: &Brep, wall: (Vec3, Vec3), roof: &Transform) {
    let back = roof.inverse();
    for f in rounds(b) {
        for (p, nrm) in spread(b, f) {
            // The centre on the side of the face away from the wall.
            let off = |c: &Vec3| (*c - wall.0).dot(wall.1);
            let c = [p + nrm * R, p - nrm * R]
                .into_iter()
                .max_by(|x, y| off(x).total_cmp(&off(y)))
                .unwrap();
            assert!((off(&c) - R).abs() < 1e-6, "{p:?}");
            // In the roof's own frame, the centre under the flat or beside the round: this
            // wall runs along x, so the round's axis is the line y = `AXIS.0`, z = `AXIS.1`.
            let c = back.point(c);
            if c.y >= AXIS.0 {
                assert!((UNDER - c.z - R).abs() < 1e-6, "{p:?}");
            } else {
                let from_axis = (c.y - AXIS.0).hypot(c.z - AXIS.1);
                assert!((from_axis - RIM - R).abs() < 1e-6, "{p:?}");
            }
        }
    }
    assert_tangent_to_wall_and_roof(b, "v_min");
}

/// The area between a wall, the roof and the ball in the section square to a wall that runs
/// along the roof's edge and leans: [`slid_section`] for a wall through the point `gap` from the
/// tangent edge whose unit normal out of the house is `n` in the section, x from the tangent
/// edge along the flat and y up into the roof.
///
/// The ball's centre `C` lies `R` off the wall's line, a way `t` down it, and `RIM + R` from the
/// round's centre `A`: a quadratic in `t`, whose lower root is the ball under the roof.
fn leaning_section(gap: f64, n: Vec2) -> f64 {
    let (a, top) = (Vec2::new(0.0, RIM), Vec2::new(gap, 0.0));
    let down = if n.perp().y < 0.0 {
        n.perp()
    } else {
        -n.perp()
    };
    let d = top + n * R - a;
    let half = down.dot(d);
    let t = -half + (half * half - d.dot(d) + (RIM + R).powi(2)).sqrt();
    let c = top + n * R + down * t;
    let on_wall = c - n * R;
    let ring = [Vec2::ZERO, top, on_wall, c, a];
    let twice: f64 = (0..5).map(|i| ring[i].cross(ring[(i + 1) % 5])).sum();
    let turn = |x: Vec2, y: Vec2| x.cross(y).abs().atan2(x.dot(y));
    0.5 * twice.abs()
        - 0.5 * R * R * turn(on_wall - c, a - c)
        - 0.5 * RIM * RIM * turn(Vec2::ZERO - a, c - a)
}

#[test]
fn a_fillet_under_a_tilted_roof_rolls_on_the_round_beside_a_leaning_wall() {
    // The roof climbs 5.5° along the wall, and the wall leans about its own top edge: the edge
    // still runs along the rim's round, so one section sweeps the fillet, the ball against the
    // wall and the round. Its ends lie on the planes of the walls either side, 6 apart and
    // turned with the house about the edge, which they cross at the roof's tilt from square:
    // the fillet is 6/cos 5.5° long between them.
    let tilt = 5.5f64.to_radians();
    let along = tilting(tilt).vector(Vec3::X);
    let into_roof = tilting(tilt).vector(Vec3::Z);
    assert!((leaning_section(0.4, Vec2::new(-1.0, 0.0)) - slid_section(0.4)).abs() < 1e-15);
    for lean in [0.0f64, 4.0, -4.0] {
        let lean = lean.to_radians();
        let plain = tilted_eaves(tilt, lean, along, -4.2);
        let b = fillet(&plain, &[("house.v_min", "roof.start")], R, "eave").unwrap();
        assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
        assert!(watertight(&b));
        let [f] = rounds(&b)[..] else {
            panic!("one face");
        };
        assert_eq!(b.face(f).surface.kind(), "cylinder");
        let foot = Vec3::new(0.0, -4.2, UNDER);
        let out = Transform::rotation(foot, along, lean).vector(-Vec3::Y);
        assert_ball_touches(&b, (foot, out), &tilting(tilt));

        let section = leaning_section(0.4, Vec2::new(out.y, out.dot(into_roof)));
        let added = measure::volume(&b) - measure::volume(&plain);
        assert!((added - section * 6.0 / tilt.cos()).abs() < 1e-8, "{added}");
    }
}

#[test]
fn a_fillet_under_a_tilted_roof_crosses_onto_the_round_beside_a_wall_leaning_askew() {
    // The wall leans about the x axis instead, so under the tilted roof its top edge no longer
    // runs along the rim: the flat beside it narrows along the wall, and 0.7 from the tangent
    // edge at its middle the fillet leaves the flat for the round partway.
    let (tilt, lean) = (5.5f64.to_radians(), 4f64.to_radians());
    let plain = tilted_eaves(tilt, lean, Vec3::X, -3.9);
    let b = fillet(&plain, &[("house.v_min", "roof.start")], R, "eave").unwrap();
    assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
    assert!(watertight(&b));
    assert_eq!(rounds(&b).len(), 2);
    let foot = Vec3::new(0.0, -3.9, UNDER);
    let out = Transform::rotation(foot, Vec3::X, lean).vector(-Vec3::Y);
    assert_ball_touches(&b, (foot, out), &tilting(tilt));
    let added = measure::volume(&b) - measure::volume(&plain);
    assert!(added > 0.0);
}

/// The four wall tops of a box house under the roof, in the order its fillets are named.
const WALLS: [&str; 4] = ["u_min", "v_min", "u_max", "v_max"];

/// The roof of [`eaves`], turned `tilt` about the y axis through its underside, on a box house
/// from (`x.0`, `y.0`) to (`x.1`, `y.1`) that stands into it: every wall top is an eave, and at
/// each corner of the house two of them meet across the sharp edge between their walls.
fn house_under_roof(tilt: f64, x: (f64, f64), y: (f64, f64)) -> Brep {
    let roof = extrude(
        &Profile::rect(Vec2::ZERO, 10.0, 10.0),
        &up(UNDER),
        3.0,
        "roof",
    )
    .unwrap();
    let rim = ["u_min", "u_max", "v_min", "v_max"].map(|side| format!("roof.{side}"));
    let edges = rim.each_ref().map(|side| ("roof.start", side.as_str()));
    let mut roof = fillet(&roof, &edges, RIM, "rim").unwrap();
    roof.transform(&tilting(tilt));
    let centre = Vec2::new(0.5 * (x.0 + x.1), 0.5 * (y.0 + y.1));
    let footprint = Profile::rect(centre, x.1 - x.0, y.1 - y.0);
    union(&roof, &extrude(&footprint, &up(0.0), 3.6, "house").unwrap()).unwrap()
}

/// A wall's fillet in the section square to its top edge, which runs along the roof's rim: x
/// from the rim round's tangent edge along the flat underside to the wall, y up into the roof.
/// The wall's line passes through (`gap`, 0) with the unit normal `n` out of the house.
struct Eave {
    gap: f64,
    n: Vec2,
}

impl Eave {
    /// The wall's direction down from its top.
    fn down(&self) -> Vec2 {
        if self.n.perp().y < 0.0 {
            self.n.perp()
        } else {
            -self.n.perp()
        }
    }

    /// The ball's centre, its contact on the wall and its contact on the roof. The centre lies
    /// `R` off the wall's line and `RIM + R` from the round's centre (0, `RIM`), the lower of
    /// the two such points; or, where that lies on the flat's side of the tangent edge, `R`
    /// under the flat.
    fn ball(&self) -> (Vec2, Vec2, Vec2) {
        let (a, top, down) = (Vec2::new(0.0, RIM), Vec2::new(self.gap, 0.0), self.down());
        let from = top + self.n * R;
        let d = from - a;
        let half = down.dot(d);
        let t = -half + (half * half - d.dot(d) + (RIM + R).powi(2)).sqrt();
        let c = from + down * t;
        if c.x < 0.0 {
            return (c, c - self.n * R, a + (c - a) * (RIM / (RIM + R)));
        }
        let c = from + down * ((-R - from.y) / down.y);
        (c, c - self.n * R, Vec2::new(c.x, 0.0))
    }

    /// The section's area: the polygon through the wall's top, the contact on the wall, the
    /// ball's centre and the contact on the flat, less the ball's sector between its contacts;
    /// where the ball touches the round, the polygon runs on through the round's centre and the
    /// tangent edge instead, and the round's sector to its contact goes too.
    fn area(&self) -> f64 {
        let (c, on_wall, on_roof) = self.ball();
        let (a, top) = (Vec2::new(0.0, RIM), Vec2::new(self.gap, 0.0));
        let turn = |x: Vec2, y: Vec2| x.cross(y).abs().atan2(x.dot(y));
        let mut ring = vec![top, on_wall, c];
        let mut sectors = 0.5 * R * R * turn(on_wall - c, on_roof - c);
        if c.x < 0.0 {
            ring.extend([a, Vec2::ZERO]);
            sectors += 0.5 * RIM * RIM * turn(Vec2::ZERO - a, c - a);
        } else {
            ring.push(on_roof);
        }
        let k = ring.len();
        let twice: f64 = (0..k).map(|i| ring[i].cross(ring[(i + 1) % k])).sum();
        0.5 * twice.abs() - sectors
    }

    /// How wide the section is at the height `y`, and how wide it is carried on into the roof:
    /// from the ball's arc to the wall's line, the first only out to the round above the flat,
    /// the second from the roof's contact above it.
    fn widths(&self, y: f64) -> (f64, f64) {
        let (c, on_wall, on_roof) = self.ball();
        let down = self.down();
        let wall = self.gap + y * down.x / down.y;
        if y < on_wall.y {
            return (0.0, 0.0);
        }
        if y > on_roof.y {
            return (0.0, wall - on_roof.x);
        }
        let arc = c.x + (R * R - (y - c.y).powi(2)).max(0.0).sqrt();
        let round = -(RIM * RIM - (y - RIM).powi(2)).max(0.0).sqrt();
        (if y > 0.0 { round - arc } else { wall - arc }, wall - arc)
    }
}

/// The volume two eaves add past the corner of the house between their walls, which stand
/// square to each other in plan: what lies past both walls, outside both balls and under the
/// roof, within each fillet's width of its wall.
///
/// At the height `y` over the flat, the sections carried on into the roof cross in a rectangle
/// `La × Lb`, and the roof takes the part of it over both rounds, `(La − la) × (Lb − lb)` with
/// `la`, `lb` the sections' own widths: `∫ la·Lb + lb·La − la·lb dy`, by Gauss–Legendre
/// quadrature between the heights of the contacts, its nodes drawn to each piece's ends, where
/// the widths' square roots start.
fn corner_volume(a: &Eave, b: &Eave) -> f64 {
    let rule = gauss_legendre(16);
    let mut cuts = vec![0.0];
    for e in [a, b] {
        let (_, on_wall, on_roof) = e.ball();
        cuts.extend([on_wall.y, on_roof.y]);
    }
    cuts.sort_by(f64::total_cmp);
    let mut sum = 0.0;
    for w in cuts.windows(2) {
        for p in 0..32 {
            for &(x, wt) in &rule {
                let t = (p as f64 + 0.5 + 0.5 * x) / 32.0;
                // y = lo + (hi − lo)·t²(3 − 2t), so dy = 6t(1 − t)(hi − lo) dt.
                let y = w[0] + (w[1] - w[0]) * t * t * (3.0 - 2.0 * t);
                let ((la, wide_a), (lb, wide_b)) = (a.widths(y), b.widths(y));
                let slice = la * wide_b + lb * wide_a - la * lb;
                sum += slice * 6.0 * t * (1.0 - t) * (w[1] - w[0]) * 0.5 * wt / 32.0;
            }
        }
    }
    sum
}

/// The eaves of [`house_under_roof`] in the order of [`WALLS`], each with its length between
/// the corners. In the roof's own frame the walls along x stand upright, their tops as long as
/// the house is across the tilt; the walls along y lean with the tilt, and meet the underside
/// 1/cos `tilt` as far from the middle as they stand.
fn eaves_of(tilt: f64, x: (f64, f64), y: (f64, f64)) -> [(Eave, f64); 4] {
    let (sin, cos) = tilt.sin_cos();
    let upright = |gap: f64| Eave {
        gap,
        n: Vec2::new(-1.0, 0.0),
    };
    [
        (
            Eave {
                gap: x.0 / cos - AXIS.0,
                n: Vec2::new(-cos, -sin),
            },
            y.1 - y.0,
        ),
        (upright(y.0 - AXIS.0), (x.1 - x.0) / cos),
        (
            Eave {
                gap: -AXIS.0 - x.1 / cos,
                n: Vec2::new(-cos, sin),
            },
            y.1 - y.0,
        ),
        (upright(-AXIS.0 - y.1), (x.1 - x.0) / cos),
    ]
}

/// All four eaves of [`house_under_roof`] filleted in one call: valid and watertight, one round
/// to each wall, each an exact cylinder of radius `R` whose axis lies `R` from its wall and `R`
/// under the flat or `RIM + R` from the axis of the rim's round beside it, tangent to the wall
/// and the roof all along; and the volume added is each section's area along its wall, with
/// each corner's.
fn assert_house_eaves(tilt: f64, x: (f64, f64), y: (f64, f64), slid: [bool; 4]) {
    let plain = house_under_roof(tilt, x, y);
    let pairs = WALLS.map(|w| format!("house.{w}"));
    let pairs = pairs.each_ref().map(|w| (w.as_str(), "roof.start"));
    let mitered = fillet(&plain, &pairs, R, "eave").unwrap();
    assert!(check::check(&mitered).is_empty());
    assert_eq!(rounds(&mitered).len(), 4);
    let added = measure::volume(&mitered) - measure::volume(&plain);
    assert!((added - eaves_volume(tilt, x, y, false)).abs() < 1e-7);
    let b = common::swept(&plain, &pairs, R, "eave").unwrap();
    assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
    assert!(watertight(&b));
    // One round to each wall, and the patch of each corner the ball swings round.
    let sides = eaves_of(tilt, x, y);
    let swung = (0..4)
        .filter(|&i| swings(tilt, &sides[i].0, &sides[(i + 1) % 4].0))
        .count();
    assert_eq!(rounds(&b).len(), 4 + swung);

    let back = tilting(tilt).inverse();
    // Each wall's plane in the roof's frame, by a point and its normal out of the house, and
    // the rim round's axis beside it, by a point and its direction.
    let walls = [
        (
            Vec3::new(x.0, 0.0, UNDER),
            -Vec3::X,
            Vec3::new(AXIS.0, 0.0, AXIS.1),
            Vec3::Y,
        ),
        (
            Vec3::new(0.0, y.0, UNDER),
            -Vec3::Y,
            Vec3::new(0.0, AXIS.0, AXIS.1),
            Vec3::X,
        ),
        (
            Vec3::new(x.1, 0.0, UNDER),
            Vec3::X,
            Vec3::new(-AXIS.0, 0.0, AXIS.1),
            Vec3::Y,
        ),
        (
            Vec3::new(0.0, y.1, UNDER),
            Vec3::Y,
            Vec3::new(0.0, -AXIS.0, AXIS.1),
            Vec3::X,
        ),
    ];
    for (i, (at, out, on_axis, along)) in walls.into_iter().enumerate() {
        let (at, out) = (back.point(at), back.vector(out));
        // A swung corner's patch carries both its eaves' names: the wall's own round is the
        // cylinder.
        let [f] = b
            .face_ids()
            .filter(|&f| named(&b, f, "eave", &format!("round_{i}")))
            .filter(|&f| matches!(b.face(f).surface, Surface::Cylinder(_)))
            .collect::<Vec<_>>()[..]
        else {
            panic!("one round to a wall");
        };
        let Surface::Cylinder(c) = &b.face(f).surface else {
            panic!("a cylinder");
        };
        assert!((c.radius - R).abs() < 1e-9);
        let (centre, axis) = (back.point(c.frame.origin), back.vector(c.frame.z));
        assert!(axis.cross(along).norm() < 1e-9);
        assert!(((centre - at).dot(out) - R).abs() < 1e-9, "wall {i}");
        let off = centre - on_axis;
        let from_axis = (off - along * off.dot(along)).norm();
        if slid[i] {
            assert!((from_axis - RIM - R).abs() < 1e-9, "wall {i}: {from_axis}");
        } else {
            assert!((UNDER - centre.z - R).abs() < 1e-9, "wall {i}");
        }
        assert_tangent_to_wall_and_roof_of(&b, f, WALLS[i]);
    }

    for (i, (eave, _)) in eaves_of(tilt, x, y).iter().enumerate() {
        assert_eq!(eave.ball().0.x < 0.0, slid[i], "wall {i}");
    }
    let added = measure::volume(&b) - measure::volume(&plain);
    let expected = eaves_volume(tilt, x, y, true);
    assert!((added - expected).abs() < 1e-7, "{added} {expected}");
}

/// The volume the four eaves of [`house_under_roof`] add: each section's area along its wall,
/// and each corner's volume. With `sweep`, two eaves on the flat at a corner square to it
/// swing round the house's upright edge there ([`swung_corner`]), as the rolling ball does.
///
/// The default miter adds what both rounds add past the corner ([`corner_volume`]).
/// A leaning corner or one on the rim's round still crosses this way under `Sweep`.
fn eaves_volume(tilt: f64, x: (f64, f64), y: (f64, f64), sweep: bool) -> f64 {
    let sides = eaves_of(tilt, x, y);
    (0..4)
        .map(|i| {
            let ((eave, length), (next, _)) = (&sides[i], &sides[(i + 1) % 4]);
            let corner = if sweep && swings(tilt, eave, next) {
                swung_corner()
            } else {
                corner_volume(eave, next)
            };
            eave.area() * length + corner
        })
        .sum()
}

/// Where `Sweep` gives a swept patch: both eaves on the flat of a level roof.
fn swings(tilt: f64, a: &Eave, b: &Eave) -> bool {
    tilt == 0.0 && a.ball().0.x >= 0.0 && b.ball().0.x >= 0.0
}

/// What two eaves on the flat add swinging round a square corner: the ball rolls round the
/// house's upright edge touching it, and the quarter turn of the eave's section about that edge
/// adds, by Pappus, the section's first moment about the edge, R³(5/6 − π/4), times π/2.
fn swung_corner() -> f64 {
    FRAC_PI_2 * R.powi(3) * (5.0 / 6.0 - PI / 4.0)
}

#[test]
fn eaves_round_a_house_meet_at_its_corners_where_one_rolls_onto_the_rim() {
    // One wall stands 0.4 from the rim's round, the other three 1.6: its eave rolls on the
    // round and theirs on the flat, and at its two corners the rounds cross where the flat
    // gives way to the round under one of them only.
    assert!(
        (Eave {
            gap: 0.4,
            n: Vec2::new(-1.0, 0.0)
        }
        .area()
            - slid_section(0.4))
        .abs()
            < 1e-15
    );
    let flat = Eave {
        gap: 1.6,
        n: Vec2::new(-1.0, 0.0),
    };
    assert!((flat.area() - (1.0 - PI / 4.0) * R * R).abs() < 1e-15);
    // Two fillets on a flat cross past a square corner in what the cube of their radius keeps
    // outside both quarter cylinders: at the height t under the flat, a square of side
    // R − √(R² − t²), and ∫ (R − √(R² − t²))² dt over the cube's height is R³(5/3 − π/2).
    let crossed = R.powi(3) * (5.0 / 3.0 - PI / 2.0);
    assert!((corner_volume(&flat, &flat) - crossed).abs() < 1e-9);
    assert_house_eaves(0.0, (-4.2, 3.0), (-3.0, 3.0), [true, false, false, false]);
}

#[test]
fn eaves_round_a_house_meet_at_its_corners_where_all_roll_onto_the_rim() {
    // Every wall stands near the rim, 0.4 or 0.3 from its round: no flat is left along any
    // eave, and at each corner two rounds cross under the corner of the roof, each tangent to
    // its own rim's round.
    assert_house_eaves(0.0, (-4.2, 4.2), (-4.2, 4.2), [true; 4]);
    assert_house_eaves(0.0, (-4.3, 4.2), (-4.2, 4.3), [true; 4]);
}

#[test]
fn eaves_round_a_house_under_a_tilted_roof_meet_at_its_corners() {
    // Under a roof that climbs 5.5° the walls across the climb lean to it, and their eaves'
    // sections with them.
    let tilt = 5.5f64.to_radians();
    assert_house_eaves(tilt, (-4.15, 4.15), (-4.2, 4.2), [true; 4]);
    assert_house_eaves(tilt, (-4.15, 3.0), (-4.2, 3.0), [true, true, false, false]);
}

#[test]
fn eaves_made_one_after_another_cross_at_the_corners_whatever_the_order() {
    // Each eave made alone ends on the planes of the walls either side. The next one's edge
    // runs out to that end, and crosses the earlier round past the corner: whatever the order,
    // the house's eaves come out the same as in one call at the defaults.
    let houses = [
        (0.0, (-3.0, 3.0), (-3.0, 3.0)),
        (0.0, (-4.2, 3.0), (-3.0, 3.0)),
        (0.0, (-4.3, 4.2), (-4.2, 4.3)),
        (5.5f64.to_radians(), (-4.15, 3.0), (-4.2, 3.0)),
    ];
    for (tilt, x, y) in houses {
        let plain = house_under_roof(tilt, x, y);
        let expected = eaves_volume(tilt, x, y, false);
        for order in [[0, 1, 2, 3], [0, 2, 1, 3], [3, 2, 1, 0], [1, 3, 0, 2]] {
            let mut b = plain.clone();
            for i in order {
                let wall = format!("house.{}", WALLS[i]);
                b = fillet(&b, &[(wall.as_str(), "roof.start")], R, "eave")
                    .unwrap_or_else(|e| panic!("{x:?} {y:?} {order:?} at {i}: {e}"));
            }
            assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
            assert!(watertight(&b));
            let made = rounds(&b);
            assert_eq!(made.len(), 4);
            for f in made {
                let Surface::Cylinder(c) = &b.face(f).surface else {
                    panic!("a cylinder");
                };
                assert!((c.radius - R).abs() < 1e-9);
            }
            let added = measure::volume(&b) - measure::volume(&plain);
            assert!(
                (added - expected).abs() < 1e-7,
                "{order:?}: {added} {expected}"
            );
        }
    }
}
