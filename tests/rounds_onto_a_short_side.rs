//! The corners at the two ends of a short side AB, rounded one call after the other. The second
//! round's contact on AB reaches past AB's smooth edge with the first round, which curves the same
//! way across it: the second keeps its radius, as if AB ran on, and meets the first along a
//! crease where their circles cross. Each round takes the region between its circle and its sharp
//! corner, so the order does not matter. Worked in the profile: the outline is the polygon
//! through the rounds' tangent points and the circles' crossing, and each arc adds or takes its
//! circular segment.

use springrep::{
    blend::fillet_edges,
    boolean::difference,
    check,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::block,
    profile::{NamedSegment, Profile},
    sweep::extrude,
    topo::Brep,
};

/// AB's length.
const L: f64 = 2.5;
/// The sides' length beside AB.
const SIDE: f64 = 12.5;
/// The solid's height.
const HEIGHT: f64 = 5.0;

fn near(what: &str, got: f64, want: f64) {
    let err = (got - want).abs() / want.abs().max(1.0);
    assert!(
        err <= 1e-9,
        "{what}: {got} against {want}, relative error {err:.1e}"
    );
}

/// The rectangle from A = (0, 0) along AB to B = (L, 0) and up SIDE, extruded HEIGHT from
/// z = `z0`.
fn rectangle(z0: f64, height: f64) -> Brep {
    let q = Vec2::new;
    let pts = [q(0.0, 0.0), q(L, 0.0), q(L, SIDE), q(0.0, SIDE)];
    let sides = (0..4)
        .map(|i| NamedSegment::line(pts[i], pts[(i + 1) % 4], &format!("s{i}")))
        .collect();
    extrude(
        &Profile::outline(sides),
        &Frame::new(Vec3::new(0.0, 0.0, z0), Vec3::Z, Vec3::X).unwrap(),
        height,
        "prism",
    )
    .unwrap()
}

/// The rectangle cut as a pocket through a block 4 clear of it all round.
fn pocket() -> Brep {
    let outer = block(
        &Frame::new(Vec3::new(-4.0, -4.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        Vec3::new(L + 8.0, SIDE + 8.0, HEIGHT),
        "block",
    )
    .unwrap();
    difference(&outer, &rectangle(-1.0, HEIGHT + 2.0)).unwrap()
}

/// The rectangle's outline once A is rounded `ra` and B `rb`, the circles crossing between the
/// two: its area, its arcs' circular segments together, and its length. The outline runs from
/// B's tangent point on BC up round C and D, down DA to A's tangent point, along A's arc to the
/// crossing X nearer AB, and along B's arc back.
fn outline(ra: f64, rb: f64) -> (f64, f64, f64) {
    let (ca, cb) = (Vec2::new(ra, ra), Vec2::new(L - rb, rb));
    // The circles' crossing nearer AB: `along` from A's centre toward B's, `aside` square to it.
    let d = cb - ca;
    let dist = d.norm();
    let along = (ra * ra - rb * rb + dist * dist) / (2.0 * dist);
    let aside = (ra * ra - along * along).sqrt();
    let u = d * (1.0 / dist);
    let side = Vec2::new(u.y, -u.x) * aside;
    let (x0, x1) = (ca + u * along + side, ca + u * along - side);
    let x = if x0.y < x1.y { x0 } else { x1 };
    assert!(
        x.y < rb && x.x > L - rb && x.x < ra,
        "the circles cross between the rounds"
    );
    let poly = [
        Vec2::new(L, rb),
        Vec2::new(L, SIDE),
        Vec2::new(0.0, SIDE),
        Vec2::new(0.0, ra),
        x,
    ];
    let shoelace = (0..poly.len())
        .map(|i| {
            let (p, q) = (poly[i], poly[(i + 1) % poly.len()]);
            p.x * q.y - p.y * q.x
        })
        .sum::<f64>()
        / 2.0;
    let turn = |c: Vec2, p: Vec2, q: Vec2| {
        let (a, b) = (p - c, q - c);
        (a.x * b.y - a.y * b.x).abs().atan2(a.x * b.x + a.y * b.y)
    };
    let (ta, tb) = (
        turn(ca, Vec2::new(0.0, ra), x),
        turn(cb, x, Vec2::new(L, rb)),
    );
    let segment = |r: f64, t: f64| r * r / 2.0 * (t - t.sin());
    let length = (SIDE - rb) + L + (SIDE - ra) + ra * ta + rb * tb;
    (shoelace, segment(ra, ta) + segment(rb, tb), length)
}

/// `body` with A rounded `ra` and B `rb`, A first where `a_first`.
fn rounded(body: &Brep, ra: f64, rb: f64, a_first: bool) -> Brep {
    let a = (Point3::new(0.0, 0.0, 2.0), ra);
    let b = (Point3::new(L, 0.0, 2.0), rb);
    let order = if a_first { [a, b] } else { [b, a] };
    order
        .iter()
        .enumerate()
        .fold(body.clone(), |b, (i, &(p, r))| {
            let (edge, d) = measure::edge_at(&b, p).unwrap();
            assert!(d < 1e-9);
            let out = fillet_edges(&b, &[edge], r, &format!("round{i}")).unwrap();
            assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
            out
        })
}

#[test]
fn convex_rounds_at_a_short_side_s_ends_cross_whatever_the_order() {
    // The prism's corners: each round takes the material between its circle and its corner.
    let (ra, rb) = (2.0, 1.0);
    let (poly, segments, length) = outline(ra, rb);
    // Each arc bulges past its chord toward its corner.
    let area = poly + segments;
    for a_first in [true, false] {
        let out = rounded(&rectangle(0.0, HEIGHT), ra, rb, a_first);
        near("volume", measure::volume(&out), area * HEIGHT);
        near("area", measure::area(&out), 2.0 * area + length * HEIGHT);
    }
}

#[test]
fn concave_rounds_at_a_pocket_s_short_side_cross_whatever_the_order() {
    // The pocket's corners: each round fills the air between its circle and its corner.
    let (ra, rb) = (1.9, 0.8);
    let (poly, segments, length) = outline(ra, rb);
    // The air left has the prism's outline: each arc bulges past its chord toward its corner.
    let hole = poly + segments;
    let outer = (L + 8.0) * (SIDE + 8.0);
    let rim = 2.0 * (L + 8.0 + SIDE + 8.0);
    for a_first in [true, false] {
        let out = rounded(&pocket(), ra, rb, a_first);
        near("volume", measure::volume(&out), (outer - hole) * HEIGHT);
        near(
            "area",
            measure::area(&out),
            2.0 * (outer - hole) + (rim + length) * HEIGHT,
        );
    }
}
