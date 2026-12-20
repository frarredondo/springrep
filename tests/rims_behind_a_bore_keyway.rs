//! Blends of the top rim of a bore of radius `R` = 6 with a keyway through it (issue #682). The
//! keyway lies between y = ±3 and is cut back to x = 6.5, so its corners lie √(6.5² + 3²) = 7.159
//! from the axis. It is turned `turn` about the axis, so the bore's seam lies in its mouth, or in
//! the arc the blend runs round and splits it in two. A blend `d` wide reaches the radius `R + d`
//! on the top face. Short of the corners, what it would take behind the keyway's back is a patch
//! apart from the rest, and it ends on the keyway's sides. Past them that patch joins the rest
//! round the corners, and the blend closes behind the keyway as one ring.
//!
//! The keyway's mouth takes the angle `2·asin(3/q)` from the circle of radius `q`, and a blend
//! closed behind a back at x = `b` takes `2·acos(b/q)` of that again, up to the whole turn. A
//! blend cuts `t` deep at `u` out from the rim, so it takes the integral of `q·A(q)·t(u)` over
//! `u` from 0 to `d`, where `q = R + u` and `A` is the angle left, by the midpoint rule.

use std::f64::consts::PI;

use springrep::{
    Error,
    blend::{chamfer_edges, chamfer_two_edges, fillet_edges},
    boolean::{difference, union},
    check,
    math::{Frame, Vec3},
    measure::{edge_at, face_at, volume},
    primitive::{block, cylinder},
    topo::{Brep, EdgeId},
};

const R: f64 = 6.0;
const TOP: f64 = 12.0;
const BACK: f64 = 6.5;

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::WORLD.translated(Vec3::new(x, y, z))
}

fn plate() -> Brep {
    block(&at(-15.0, -15.0, 0.0), Vec3::new(30.0, 30.0, TOP), "plate").unwrap()
}

fn bore() -> Brep {
    cylinder(&at(0.0, 0.0, -1.0), R, TOP + 2.0, "bore").unwrap()
}

/// `stock` less the bore and a keyway from the axis back to x = `back`, between y = ±3, from the
/// height `floor` up through the top, all turned `turn` about the axis.
fn keyed(stock: &Brep, back: f64, floor: f64, turn: f64) -> Brep {
    let (c, s) = (turn.cos(), turn.sin());
    let corner = Vec3::new(3.0 * s, -3.0 * c, floor);
    let frame = Frame::new(corner, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    let key = block(&frame, Vec3::new(back, 6.0, TOP + 1.0 - floor), "key").unwrap();
    difference(&difference(stock, &bore()).unwrap(), &key).unwrap()
}

/// The rim's arc at angle `at`.
fn arc(body: &Brep, at: f64) -> EdgeId {
    edge_at(body, Vec3::new(R * at.cos(), R * at.sin(), TOP))
        .unwrap()
        .0
}

/// The angle a blend takes of the circle of radius `q` past a keyway back to x = `back`: all but
/// the keyway's mouth, and where the blend has `closed` behind the keyway, what lies behind its
/// back too.
fn angle(q: f64, back: f64, closed: bool) -> f64 {
    let mouth = 2.0 * (3.0 / q).asin();
    let behind = if closed && q > back {
        2.0 * (back / q).acos()
    } else {
        0.0
    };
    2.0 * PI - (mouth - behind).max(0.0)
}

/// What a blend `d` wide takes where it cuts `depth(u)` deep at `u` out from the rim, over the
/// angle `angle(q)` of the circle of radius `q` there.
fn takes(d: f64, depth: impl Fn(f64) -> f64, angle: impl Fn(f64) -> f64) -> f64 {
    const STEPS: usize = 200_000;
    let du = d / STEPS as f64;
    (0..STEPS)
        .map(|i| {
            let u = (i as f64 + 0.5) * du;
            (R + u) * angle(R + u) * depth(u) * du
        })
        .sum()
}

fn chamfer_takes(d: f64, angle: impl Fn(f64) -> f64) -> f64 {
    takes(d, |u| d - u, angle)
}

fn fillet_takes(r: f64, angle: impl Fn(f64) -> f64) -> f64 {
    takes(r, |u| r - (2.0 * r * u - u * u).sqrt(), angle)
}

fn ends(q: f64) -> f64 {
    angle(q, BACK, false)
}

fn closes(q: f64) -> f64 {
    angle(q, BACK, true)
}

/// `out` is sound and takes `want` from `body`.
fn took(body: &Brep, out: &Brep, want: f64) {
    let issues = check::check(out);
    assert!(issues.is_empty(), "{issues:?}");
    let got = volume(body) - volume(out);
    assert!((got - want).abs() <= 1e-6 * want, "{got} vs {want}");
}

// A blend 1 wide ends on the keyway's sides, as it did. One 2 wide was refused as leaving part of
// the rim sharp, or with the seam in the arc stopped on the keyway's sides as one 1.5 wide did,
// leaving what lies behind the keyway's back and a step past each corner.
#[test]
fn a_blend_past_the_corners_of_a_keyway_closes_behind_it() {
    assert!((chamfer_takes(1.0, ends) - 16.770783).abs() <= 1e-6);
    assert!((fillet_takes(1.0, ends) - 7.047738).abs() <= 1e-6);
    assert!((chamfer_takes(2.0, closes) - 76.437848).abs() <= 1e-6);
    assert!((fillet_takes(2.0, closes) - 30.642478).abs() <= 1e-6);
    for turn in [0.0, 0.5, 2.0] {
        let body = keyed(&plate(), BACK, -1.0, turn);
        let rim = [arc(&body, turn + PI)];
        let out = chamfer_edges(&body, &rim, 1.0, "c").unwrap();
        took(&body, &out, chamfer_takes(1.0, ends));
        let out = fillet_edges(&body, &rim, 1.0, "f").unwrap();
        took(&body, &out, fillet_takes(1.0, ends));
        for d in [1.5, 2.0] {
            let out = chamfer_edges(&body, &rim, d, "c").unwrap();
            took(&body, &out, chamfer_takes(d, closes));
            let out = fillet_edges(&body, &rim, d, "f").unwrap();
            took(&body, &out, fillet_takes(d, closes));
        }
    }
}

// The patch behind the keyway joins the rest only round the corners: a blend 0.001 short of them
// ends on the keyway's sides, as it did, and one 0.001 past them closes.
#[test]
fn a_blend_closes_behind_a_keyway_only_past_its_corners() {
    let corner = BACK.hypot(3.0) - R;
    let body = keyed(&plate(), BACK, -1.0, 0.0);
    let rim = [arc(&body, PI)];
    for (d, closed) in [(corner - 1e-3, false), (corner + 1e-3, true)] {
        let left = |q: f64| angle(q, BACK, closed);
        let out = chamfer_edges(&body, &rim, d, "c").unwrap();
        took(&body, &out, chamfer_takes(d, left));
        let out = fillet_edges(&body, &rim, d, "f").unwrap();
        took(&body, &out, fillet_takes(d, left));
    }
}

// A chamfer 2 along the top and 1 down the bore passes the corners and cuts half as deep as an
// even one. One 1 along the top and 2 down stops short of them and cuts twice as deep.
#[test]
fn a_chamfer_of_two_distances_closes_behind_a_keyway_by_its_width_on_the_top() {
    let body = keyed(&plate(), BACK, -1.0, 0.0);
    let top = face_at(&body, Vec3::new(-10.0, 0.0, TOP)).unwrap().0;
    let out = chamfer_two_edges(&body, arc(&body, PI), top, 2.0, 1.0, "c").unwrap();
    took(&body, &out, 0.5 * chamfer_takes(2.0, closes));
    let out = chamfer_two_edges(&body, arc(&body, PI), top, 1.0, 2.0, "c").unwrap();
    took(&body, &out, 2.0 * chamfer_takes(1.0, ends));
}

// A round hub's outside keeps farther from the axis than the blend reaches, all the way round, and
// so do bolt holes 11 out.
#[test]
fn a_blend_closes_behind_the_keyway_of_a_round_hub() {
    let mut hub = cylinder(&Frame::WORLD, 15.0, TOP, "hub").unwrap();
    for k in 0..6 {
        let a = PI / 3.0 * k as f64;
        let hole = cylinder(
            &at(11.0 * a.cos(), 11.0 * a.sin(), -1.0),
            1.5,
            TOP + 2.0,
            "bolt",
        );
        hub = difference(&hub, &hole.unwrap()).unwrap();
    }
    let body = keyed(&hub, BACK, -1.0, 0.0);
    let rim = [arc(&body, PI)];
    let out = chamfer_edges(&body, &rim, 2.0, "c").unwrap();
    took(&body, &out, chamfer_takes(2.0, closes));
    let out = fillet_edges(&body, &rim, 2.0, "f").unwrap();
    took(&body, &out, fillet_takes(2.0, closes));
}

// Opposite keyways leave two arcs, and a blend of both closes behind each. Where one is cut back
// to x = 9, its corners 9.49 out, the blend closes behind the other and ends on that one's sides.
#[test]
fn a_blend_of_both_arcs_closes_behind_each_keyway_it_passes() {
    for back in [BACK, 9.0] {
        let body = keyed(&keyed(&plate(), BACK, -1.0, 0.0), back, -1.0, PI);
        let rim = [arc(&body, PI / 2.0), arc(&body, -PI / 2.0)];
        let left = |q: f64| closes(q) + angle(q, back, true) - 2.0 * PI;
        let out = chamfer_edges(&body, &rim, 2.0, "c").unwrap();
        took(&body, &out, chamfer_takes(2.0, left));
        let out = fillet_edges(&body, &rim, 2.0, "f").unwrap();
        took(&body, &out, fillet_takes(2.0, left));
    }
}

// A keyway cut 3 down from the top is deeper than a blend 2 wide, which closes behind it as behind
// one cut through. One cut 1 down has its floor in the ring's way, and a hole drilled down behind
// the keyway, 7.3 out, has its wall there. Each is refused, as it was.
#[test]
fn a_blend_closes_behind_a_keyway_with_nothing_else_in_its_way() {
    let body = keyed(&plate(), BACK, TOP - 3.0, 0.0);
    let rim = [arc(&body, PI)];
    let out = chamfer_edges(&body, &rim, 2.0, "c").unwrap();
    took(&body, &out, chamfer_takes(2.0, closes));
    let out = fillet_edges(&body, &rim, 2.0, "f").unwrap();
    took(&body, &out, fillet_takes(2.0, closes));

    let short = keyed(&plate(), BACK, TOP - 1.0, 0.0);
    let pin = cylinder(&at(7.3, 0.0, 5.0), 0.3, TOP, "pin").unwrap();
    let drilled = difference(&keyed(&plate(), BACK, -1.0, 0.0), &pin).unwrap();
    for body in [short, drilled] {
        let rim = [arc(&body, PI)];
        let out = chamfer_edges(&body, &rim, 2.0, "c");
        assert!(matches!(out, Err(Error::Unsupported(_))), "{out:?}");
        let out = fillet_edges(&body, &rim, 2.0, "f");
        assert!(matches!(out, Err(Error::Unsupported(_))), "{out:?}");
    }
}

// A lug across the bore from x = 4.5 leaves a flat there with the hub solid behind it, where a
// ring closed past the flat would cut a trench across the lug's top. The blend ends on the flat,
// as it did, which takes the angle `2·acos(4.5/q)` from the circle of radius `q`.
#[test]
fn a_blend_of_a_bore_rim_ends_on_a_flat_across_the_bore() {
    let lug = block(&at(4.5, -8.0, 0.0), Vec3::new(5.0, 16.0, TOP), "lug").unwrap();
    let body = union(&difference(&plate(), &bore()).unwrap(), &lug).unwrap();
    let rim = [arc(&body, PI)];
    let left = |q: f64| 2.0 * PI - 2.0 * (4.5 / q).acos();
    let out = chamfer_edges(&body, &rim, 2.0, "c").unwrap();
    took(&body, &out, chamfer_takes(2.0, left));
    let out = fillet_edges(&body, &rim, 2.0, "f").unwrap();
    took(&body, &out, fillet_takes(2.0, left));
}
