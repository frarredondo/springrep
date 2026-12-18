//! Blends of the top rim of a shaft of radius `R` = 8 with a flat or keyways cut only partway down
//! (issue #678). The flat x = 6 is milled 1 down, and a keyway between y = ±2 is cut back to x = 5
//! and 0.8 down. Each cut is turned `turn` about the axis, so the cylinder's seam lies in its own
//! opening, or in the arc the blend runs round and splits it in two. A blend of the rim reaches
//! deeper than the cut, and below the cut's floor the shaft is round again, so the blend closes
//! there as one ring.
//!
//! A blend `d` wide cuts `t(q)` deep at radius `q`, where `a = R − d`. The flat takes the angle
//! `2·acos(6/q)` and a keyway `2·asin(2/q)` from the circle of radius `q` down to its floor `h`
//! below the top, and the keyway's back lies inside the circle of radius `a` at y = ±2. So the
//! blend takes the integral of `q·(2π·t − n·A(q)·min(t, h))` from `a` to `R` past `n` such cuts.

use std::f64::consts::PI;

use springrep::{
    blend::{chamfer_edges, fillet_edges},
    boolean::difference,
    check,
    math::{Frame, Vec3},
    measure::{edge_at, volume},
    primitive::{block, cylinder},
    topo::{Brep, EdgeId},
};

const R: f64 = 8.0;
const TOP: f64 = 20.0;

/// `body` less a block from (`x`, −`y`) out past the shaft, 2·`y` wide and `h` down from the top,
/// all turned `turn` about the axis.
fn cut(body: &Brep, turn: f64, x: f64, y: f64, h: f64) -> Brep {
    let (c, s) = (turn.cos(), turn.sin());
    let corner = Vec3::new(x * c + y * s, x * s - y * c, TOP - h);
    let at = Frame::new(corner, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    let block = block(&at, Vec3::new(12.0 - x, 2.0 * y, 2.0 + h), "cut").unwrap();
    difference(body, &block).unwrap()
}

fn shaft() -> Brep {
    cylinder(&Frame::WORLD, R, TOP, "shaft").unwrap()
}

/// The rim's arc at angle `at`.
fn arc(body: &Brep, at: f64) -> EdgeId {
    edge_at(body, Vec3::new(R * at.cos(), R * at.sin(), TOP))
        .unwrap()
        .0
}

/// What a chamfer `d` wide takes past `n` cuts that each take the angle `2·f(c/q)` down to `h`: it
/// cuts `q − a` deep, which is `h` at `b = a + h`. With `s = √(q² − c²)`, `F` and `G` are
/// `∫ q·f(c/q)` and `∫ q²·f(c/q)`: for acos, `q²/2·acos(c/q) − c·s/2` and
/// `q³/3·acos(c/q) − c/6·(q·s + c²·ln(q + s))`; for asin, `q²/2·asin(c/q) + c·s/2` and
/// `q³/3·asin(c/q) + c/6·(q·s + c²·ln(q + s))`.
fn chamfer_takes(d: f64, h: f64, (c, acos): (f64, bool), n: f64) -> f64 {
    let a = R - d;
    let b = a + h;
    let sign = if acos { -1.0 } else { 1.0 };
    let f = |q: f64| if acos { (c / q).acos() } else { (c / q).asin() };
    let s = |q: f64| (q * q - c * c).sqrt();
    let first = |q: f64| q * q / 2.0 * f(q) + sign * c * s(q) / 2.0;
    let second =
        |q: f64| q.powi(3) / 3.0 * f(q) + sign * c / 6.0 * (q * s(q) + c * c * (q + s(q)).ln());
    let poly = |q: f64| q.powi(3) / 3.0 - a * q * q / 2.0;
    let shallow = second(b) - second(a) - a * (first(b) - first(a));
    let deep = h * (first(R) - first(b));
    2.0 * PI * (poly(R) - poly(a)) - 2.0 * n * (shallow + deep)
}

/// What a fillet of radius `f` takes past cuts that take the angle `angle(q)` in all down to `h`:
/// it cuts `f − √(f² − (q − a)²)` deep, integrated by the midpoint rule.
fn fillet_takes(f: f64, h: f64, angle: impl Fn(f64) -> f64) -> f64 {
    const STEPS: usize = 200_000;
    let a = R - f;
    let dq = f / STEPS as f64;
    (0..STEPS)
        .map(|i| {
            let q = a + (i as f64 + 0.5) * dq;
            let x = q - a;
            let t = f - (f * f - x * x).sqrt();
            q * (2.0 * PI * t - angle(q) * t.min(h)) * dq
        })
        .sum()
}

const FLAT: (f64, bool) = (6.0, true);
const KEY: (f64, bool) = (2.0, false);

fn flat(q: f64) -> f64 {
    2.0 * (6.0 / q).acos()
}

fn key(q: f64) -> f64 {
    2.0 * (2.0 / q).asin()
}

/// `out` is sound, takes `want` from `body`, and leaves no unnamed plane: the walls' planes carried
/// on below the floor left a step at each end.
fn took(body: &Brep, out: &Brep, want: f64) {
    let issues = check::check(out);
    assert!(issues.is_empty(), "{issues:?}");
    let steps = out
        .face_ids()
        .filter(|&f| out.face(f).names.is_empty() && out.face(f).surface.kind() == "plane")
        .count();
    assert_eq!(steps, 0);
    let got = volume(body) - volume(out);
    assert!((got - want).abs() <= 1e-6 * want, "{got} vs {want}");
}

// Each end of the chamfer or fillet 1.5 wide was trimmed by the flat's plane, carried on below the
// floor. Turned 2 rad, the seam splits the rim and one arc is picked. At 2 wide the section reaches
// the flat's plane, and the blend was refused.
#[test]
fn a_blend_closes_below_a_short_flat() {
    let h = 1.0;
    assert!((chamfer_takes(1.5, h, FLAT, 1.0) - 43.574015).abs() <= 1e-6);
    assert!((fillet_takes(1.5, h, flat) - 18.456293).abs() <= 1e-6);
    for turn in [0.0, 2.0] {
        let body = cut(&shaft(), turn, 6.0, 12.0, h);
        let rim = [arc(&body, turn + PI)];
        for d in [1.5, 2.0] {
            let out = chamfer_edges(&body, &rim, d, "c").unwrap();
            took(&body, &out, chamfer_takes(d, h, FLAT, 1.0));
            let out = fillet_edges(&body, &rim, d, "f").unwrap();
            took(&body, &out, fillet_takes(d, h, flat));
        }
    }
}

// Each end was trimmed by the plane of its keyway wall, carried on below the floor. At 2 wide the
// blend was refused unturned, and left steps turned.
#[test]
fn a_blend_closes_below_a_short_keyway() {
    let h = 0.8;
    assert!((chamfer_takes(1.2, h, KEY, 1.0) - 31.790662).abs() <= 1e-6);
    assert!((fillet_takes(1.2, h, key) - 13.799124).abs() <= 1e-6);
    for turn in [0.0, 2.0] {
        let body = cut(&shaft(), turn, 5.0, 2.0, h);
        let rim = [arc(&body, turn + PI)];
        for d in [1.2, 2.0] {
            let out = chamfer_edges(&body, &rim, d, "c").unwrap();
            took(&body, &out, chamfer_takes(d, h, KEY, 1.0));
            let out = fillet_edges(&body, &rim, d, "f").unwrap();
            took(&body, &out, fillet_takes(d, h, key));
        }
    }
}

// Opposite keyways leave two arcs, and a blend of both closes below each keyway.
#[test]
fn a_blend_of_both_arcs_closes_below_two_short_keyways() {
    let (d, h) = (1.2, 0.8);
    let body = cut(&cut(&shaft(), 0.0, 5.0, 2.0, h), PI, 5.0, 2.0, h);
    let rim = [arc(&body, PI / 2.0), arc(&body, -PI / 2.0)];
    let out = chamfer_edges(&body, &rim, d, "c").unwrap();
    took(&body, &out, chamfer_takes(d, h, KEY, 2.0));
    let out = fillet_edges(&body, &rim, d, "f").unwrap();
    took(&body, &out, fillet_takes(d, h, |q| 2.0 * key(q)));
}
