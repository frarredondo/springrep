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
    Error,
    blend::{chamfer_edges, fillet_edges},
    boolean::{difference, union},
    check,
    math::{Frame, Vec2, Vec3},
    measure::{edge_at, volume},
    primitive::{block, cylinder},
    profile::{NamedSegment, Profile},
    rays::Rays,
    sweep::extrude,
    tol,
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

// A wall through the axis ends the arc squarely, with no plane to trim it, and the ring closes past
// it all the same. Half the keyway, from y = 0 to 2, has one such wall and takes half the keyway's
// angle. A quarter cut away, x and y from 0, has two and takes a quarter turn at every radius.
#[test]
fn a_blend_closes_below_a_short_cut_with_a_wall_through_the_axis() {
    let (d, h) = (1.2, 0.8);
    let half = slab(5.0, 0.0, TOP - h, Vec3::new(7.0, 2.0, 2.0));
    let body = difference(&shaft(), &half).unwrap();
    let rim = [arc(&body, PI)];
    let out = chamfer_edges(&body, &rim, d, "c").unwrap();
    took(&body, &out, chamfer_takes(d, h, KEY, 0.5));
    let out = fillet_edges(&body, &rim, d, "f").unwrap();
    took(&body, &out, fillet_takes(d, h, |q| key(q) / 2.0));

    let quarter = slab(0.0, 0.0, TOP - h, Vec3::new(12.0, 12.0, 2.0));
    let body = difference(&shaft(), &quarter).unwrap();
    let rim = [arc(&body, PI)];
    let out = chamfer_edges(&body, &rim, d, "c").unwrap();
    took(&body, &out, chamfer_takes(d, h, (0.0, true), 0.5));
    let out = fillet_edges(&body, &rim, d, "f").unwrap();
    took(&body, &out, fillet_takes(d, h, |_| PI / 2.0));
}

// A disc 3 thick, tilted in space, with the keyway: its base lies 1.8 below the rim, just under the
// blend, and the ring closes below the keyway as it does upright.
#[test]
fn a_blend_closes_below_a_short_keyway_in_a_tilted_disc() {
    let (d, h, thick) = (1.2, 0.8, 3.0);
    let axis = Vec3::new(1.0, 1.0, 1.0);
    let tilt = Frame::new(Vec3::new(1.0, 2.0, 3.0), axis, Vec3::new(1.0, -1.0, 0.0)).unwrap();
    let disc = cylinder(&tilt, R, thick, "disc").unwrap();
    let at = tilt.translated(tilt.x * 5.0 - tilt.y * 2.0 + tilt.z * (thick - h));
    let slot = block(&at, Vec3::new(7.0, 4.0, 2.0), "cut").unwrap();
    let body = difference(&disc, &slot).unwrap();
    let rim = [edge_at(&body, tilt.origin - tilt.x * R + tilt.z * thick)
        .unwrap()
        .0];
    let out = chamfer_edges(&body, &rim, d, "c").unwrap();
    took(&body, &out, chamfer_takes(d, h, KEY, 1.0));
    let out = fillet_edges(&body, &rim, d, "f").unwrap();
    took(&body, &out, fillet_takes(d, h, key));
}

/// A block from (`x`, `y`, `z`) of the given `size`.
fn slab(x: f64, y: f64, z: f64, size: Vec3) -> Brep {
    block(&Frame::WORLD.translated(Vec3::new(x, y, z)), size, "slab").unwrap()
}

/// `out` is sound, and holds each of `kept` and none of `taken`.
fn holds(out: &Brep, kept: &[Vec3], taken: &[Vec3]) {
    let issues = check::check(out);
    assert!(issues.is_empty(), "{issues:?}");
    let rays = Rays::new(out).unwrap();
    for &p in kept {
        assert_eq!(rays.holds(p), Some(true), "{p:?}");
    }
    for &p in taken {
        assert_eq!(rays.holds(p), Some(false), "{p:?}");
    }
}

// The ring closes only where it runs on past the cut's walls through air. A post on the flat's
// floor, a wall standing on a base past the flat, and a rib on the keyway's floor against its back
// keep all their material.
#[test]
fn a_blend_leaves_what_stands_in_a_short_cut() {
    let flat = cut(&shaft(), 0.0, 6.0, 12.0, 1.0);
    let post = slab(7.0, -0.4, TOP - 1.0, Vec3::new(0.8, 0.8, 3.0));
    let body = union(&flat, &post).unwrap();
    let rim = [arc(&body, PI)];
    let inside = [Vec3::new(7.75, 0.0, TOP - 0.4)];
    let out = chamfer_edges(&body, &rim, 1.5, "c").unwrap();
    holds(&out, &inside, &[]);
    let out = fillet_edges(&body, &rim, 1.5, "f").unwrap();
    holds(&out, &inside, &[]);

    let base = slab(-12.0, -12.0, -2.0, Vec3::new(24.0, 24.0, 2.0));
    let wall = slab(7.2, -2.0, -2.0, Vec3::new(0.6, 4.0, TOP + 2.0));
    let body = union(&union(&flat, &base).unwrap(), &wall).unwrap();
    let out = chamfer_edges(&body, &[arc(&body, PI)], 1.5, "c").unwrap();
    holds(&out, &[Vec3::new(7.5, 0.0, TOP - 0.3)], &[]);

    let key = cut(&shaft(), 0.0, 5.0, 2.0, 0.8);
    let rib = slab(5.0, -0.5, TOP - 0.8, Vec3::new(2.8, 1.0, 0.6));
    let body = union(&key, &rib).unwrap();
    let out = chamfer_edges(&body, &[arc(&body, PI)], 1.2, "c").unwrap();
    holds(&out, &[Vec3::new(7.5, 0.0, TOP - 0.4)], &[]);

    let above = Frame::WORLD.translated(Vec3::new(0.0, 0.0, TOP));
    let round = cylinder(&above, R, 0.5, "boss").unwrap();
    let boss = difference(
        &round,
        &slab(-10.0, -10.0, TOP - 0.1, Vec3::new(16.0, 20.0, 1.0)),
    );
    let body = union(&shaft(), &boss.unwrap()).unwrap();
    let out = chamfer_edges(&body, &[arc(&body, PI)], 1.5, "c").unwrap();
    holds(&out, &[Vec3::new(7.9, 0.0, TOP - 0.1)], &[]);
}

// With a post in one of two opposite keyways, the ring closes below the other alone. The steps
// left below the post's keyway lie on the planes of the other keyway's walls too.
#[test]
fn a_blend_of_both_arcs_closes_below_the_keyway_with_no_post_in_it() {
    let (d, h) = (1.2, 0.8);
    let keys = cut(&cut(&shaft(), 0.0, 5.0, 2.0, h), PI, 5.0, 2.0, h);
    let post = slab(7.0, -0.4, TOP - h, Vec3::new(0.8, 0.8, 2.0));
    let body = union(&keys, &post).unwrap();
    let rim = [arc(&body, PI / 2.0), arc(&body, -PI / 2.0)];
    let post = [Vec3::new(7.4, 0.0, TOP - 0.4)];
    let below = [Vec3::new(-7.98, 0.0, TOP - 0.85)];
    let out = chamfer_edges(&body, &rim, d, "c").unwrap();
    holds(&out, &post, &below);
    let out = fillet_edges(&body, &rim, d, "f").unwrap();
    holds(&out, &post, &below);
}

// Below the cut's floor the ring closes only through the shaft. Where a plate the shaft stands in
// comes up to the flat's floor, or to just below it, the ring would cut a moat into the plate. A
// plate up to the floor that starts short of the flat's plane is refused, as it was.
#[test]
fn a_blend_leaves_a_plate_below_a_short_flat() {
    let flat = cut(&shaft(), 0.0, 6.0, 12.0, 1.0);
    for top in [TOP - 1.0, TOP - 1.1] {
        let plate = slab(6.0, -10.0, 0.0, Vec3::new(10.0, 20.0, top));
        let body = union(&flat, &plate).unwrap();
        let out = chamfer_edges(&body, &[arc(&body, PI)], 1.5, "c").unwrap();
        holds(&out, &[Vec3::new(7.9, 0.0, TOP - 1.2)], &[]);
    }
    let plate = slab(5.5, -10.0, 0.0, Vec3::new(10.5, 20.0, TOP - 1.0));
    let body = union(&flat, &plate).unwrap();
    let out = chamfer_edges(&body, &[arc(&body, PI)], 1.5, "c");
    assert!(matches!(out, Err(Error::Unsupported(_))), "{out:?}");
}

// The rim of a bore runs round air, and past a flat or a lug that fills the bore's top the hub is
// solid: a ring closed there would cut a trench across the hub's top.
#[test]
fn a_blend_of_a_bore_rim_leaves_the_hub_past_a_short_flat_or_lug() {
    let hub = slab(-14.0, -14.0, 0.0, Vec3::new(28.0, 28.0, TOP));
    let below = Frame::WORLD.translated(Vec3::new(0.0, 0.0, -1.0));
    let inside = [
        Vec3::new(8.15, 0.0, TOP - 0.1),
        Vec3::new(8.5, 0.0, TOP - 0.3),
    ];

    let t = (6.0 / R).acos();
    let y = R * t.sin();
    let d = Profile::outline(vec![
        NamedSegment::arc(Vec2::ZERO, R, t, 2.0 * (PI - t), "arc"),
        NamedSegment::line(Vec2::new(6.0, -y), Vec2::new(6.0, y), "flat"),
    ]);
    let round = cylinder(&below, R, TOP + 0.2, "bore").unwrap();
    let at = Frame::WORLD.translated(Vec3::new(0.0, 0.0, TOP - 0.8));
    let flatted = extrude(&d, &at, 2.0, "bore").unwrap();
    let body = difference(&difference(&hub, &round).unwrap(), &flatted).unwrap();
    let out = chamfer_edges(&body, &[arc(&body, PI)], 1.2, "c").unwrap();
    holds(&out, &inside, &[]);

    let bore = cylinder(&below, R, TOP + 2.0, "bore").unwrap();
    let lug = slab(5.0, -2.0, TOP - 0.8, Vec3::new(5.0, 4.0, 0.8));
    let body = union(&difference(&hub, &bore).unwrap(), &lug).unwrap();
    let out = chamfer_edges(&body, &[arc(&body, PI)], 1.2, "c").unwrap();
    holds(&out, &inside, &[]);
}

// A cut that takes half the rim or more leaves an arc whose ends face each other across less than
// a half turn of shaft, not of cut. Such a blend ends on the cut's walls, as it did.
#[test]
fn a_blend_past_a_cut_of_half_the_rim_or_more_ends_on_its_walls() {
    let body = cut(&shaft(), 0.0, -2.0, 12.0, 1.0);
    let rim = [arc(&body, PI)];
    let blended = [Vec3::new(-7.9, 0.0, TOP - 0.05)];
    let out = chamfer_edges(&body, &rim, 1.5, "c").unwrap();
    holds(&out, &[], &blended);
    let out = fillet_edges(&body, &rim, 1.5, "f").unwrap();
    holds(&out, &[], &blended);

    // A flat y = 1 leaves the rim from 7.2° to 172.8°, and a keyway at 120° splits it in two.
    let wide = slab(-12.0, -12.0, TOP - 0.8, Vec3::new(24.0, 13.0, 2.0));
    let body = difference(&shaft(), &wide).unwrap();
    let body = cut(&body, 2.0 * PI / 3.0, 5.0, 1.5, 0.8);
    let at = [PI / 4.0, 5.0 * PI / 6.0];
    let rim = at.map(|a| arc(&body, a));
    let blended = at.map(|a| Vec3::new(7.9 * a.cos(), 7.9 * a.sin(), TOP - 0.05));
    let out = chamfer_edges(&body, &rim, 1.2, "c").unwrap();
    holds(&out, &[], &blended);
    let out = fillet_edges(&body, &rim, 1.2, "f").unwrap();
    holds(&out, &[], &blended);
}

// A keyway 8 wide floored one tolerance above the blend's contact on the shaft's side is as deep
// as the blend, to the tolerance, and the blend ends on its walls. The shaft is tilted and stands
// 500 from the cutter's corner, where the floor's plane has its origin, so the floor's height
// rounds a little differently at either end of the keyway. Taken as short of the blend at one end
// alone, the blend was refused, and at both, the ring closed under a floor it does not pass below
// and its ends missed the keyway's corners.
#[test]
fn a_blend_ends_on_the_walls_of_a_keyway_as_deep_as_it_to_the_tolerance() {
    let d = R - 4.0_f64.hypot(4.0) - tol::LINEAR;
    let h = d - tol::LINEAR;
    for (about_z, about_x) in [(2.34, 4.22), (3.89, 7.07), (10.09, 18.47)] {
        let ((s, c), (u, v)) = (f64::sin_cos(about_z), f64::sin_cos(about_x));
        let x = Vec3::new(c, s, 0.0);
        let y = Vec3::new(-s * v, c * v, u);
        let z = Vec3::new(s * u, -c * u, v);
        let at = Frame::new(x * 500.0 + z * (h - TOP), z, x).unwrap();
        let shaft = cylinder(&at, R, TOP, "shaft").unwrap();
        let at = Frame::new(-y * 4.0, z, x).unwrap();
        let cutter = block(&at, Vec3::new(496.0, 8.0, h + 1.0), "cut").unwrap();
        let body = difference(&shaft, &cutter).unwrap();
        let rim = [edge_at(&body, x * 500.0 + y * R + z * h).unwrap().0];
        let out = chamfer_edges(&body, &rim, d, "c").unwrap();
        took(&body, &out, chamfer_takes(d, h, (4.0, false), 1.0));
        let out = fillet_edges(&body, &rim, d, "f").unwrap();
        took(&body, &out, fillet_takes(d, h, |q| 2.0 * (4.0 / q).asin()));
    }
}

// A keyway down to a wider collar, and a flat or keyway through a disc thinner than the blend, have
// no round shaft below them for the ring to close through. Each is refused, as it was.
#[test]
fn a_blend_past_a_cut_with_no_shaft_below_it_is_refused() {
    let collar = cylinder(&Frame::WORLD, 11.0, TOP - 0.8, "collar").unwrap();
    let body = cut(&union(&shaft(), &collar).unwrap(), 0.0, 5.0, 2.0, 0.8);
    let out = chamfer_edges(&body, &[arc(&body, PI)], 1.2, "c");
    assert!(matches!(out, Err(Error::Unsupported(_))), "{out:?}");

    let disc = cylinder(&Frame::WORLD, R, 1.0, "disc").unwrap();
    let rim = |body: &Brep| [edge_at(body, Vec3::new(-R, 0.0, 1.0)).unwrap().0];
    let body = difference(&disc, &slab(6.0, -12.0, -1.0, Vec3::new(6.0, 24.0, 3.0))).unwrap();
    let out = chamfer_edges(&body, &rim(&body), 1.5, "c");
    assert!(matches!(out, Err(Error::InvalidInput(_))), "{out:?}");
    let body = difference(&disc, &slab(5.0, -2.0, -1.0, Vec3::new(7.0, 4.0, 3.0))).unwrap();
    let out = fillet_edges(&body, &rim(&body), 1.5, "f");
    assert!(matches!(out, Err(Error::Unsupported(_))), "{out:?}");
}
