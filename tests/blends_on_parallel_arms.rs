//! Two parallel edges of a C-shaped plate, one at the foot of each arm, blended together. Both
//! strips on the sloping top run the same way, into their own arm, so they stay apart however
//! narrow the slot between the arms is.

use springrep::{
    blend::{EdgeName, chamfer_two_named, fillet_named},
    boolean::split,
    check::check,
    math::{Frame, Vec2, Vec3},
    measure::volume,
    profile::Profile,
    sweep::extrude,
    topo::Brep,
};
use std::f64::consts::FRAC_PI_2;

const LO: EdgeName<'static> = EdgeName {
    a: "half.start",
    b: "b.low",
    exact: true,
};
const HI: EdgeName<'static> = EdgeName {
    a: "b.high",
    b: "half.start",
    exact: true,
};

/// The plate 12 by 7 with a slot from y = 1.3 to `h` cut 10 in from x = 12, its top the plane
/// z = 5 + 0.1y, and its volume.
fn plate(h: f64) -> (Brep, f64) {
    let outline = [
        (0.0, 0.0),
        (12.0, 0.0),
        (12.0, 1.3),
        (2.0, 1.3),
        (2.0, h),
        (12.0, h),
        (12.0, 7.0),
        (0.0, 7.0),
    ]
    .map(|(x, y)| Vec2::new(x, y));
    let names = ["low", "r", "a", "spine", "high", "s", "back", "left"];
    let profile = Profile::polygon(&outline, &names);
    let blank = extrude(&profile, &Frame::WORLD, 20.0, "b").unwrap();
    let plate = split(&blank, Vec3::Z * 5.0, Vec3::new(0.0, -0.1, 1.0))
        .unwrap()
        .1;
    let under = |y: f64| 5.0 * y + 0.05 * y * y;
    (plate, 12.0 * under(7.0) - 10.0 * (under(h) - under(1.3)))
}

fn assert_cut(out: &Brep, want: f64, h: f64) {
    let v = volume(out);
    assert!((v - want).abs() < 1e-9 * want, "{h}: {v} {want}");
    assert!(check(out).is_empty(), "{h}: {:?}", check(out));
}

/// The edge at y = 0 bevelled 1 on the top and √1.01/0.9 down its wall, the edge at y = `h` 1
/// down its wall and √1.01/0.9 on the top. Each corner's angle has the sine 1/√1.01, so each
/// removes a triangle of area 1/1.8, half the product of its setbacks times that sine, along 12
/// and 10.
#[test]
fn bevels_on_the_arms_of_a_narrow_slot_stay_apart() {
    for h in [1.55, 1.75] {
        let (plate, uncut) = plate(h);
        let out = chamfer_two_named(&plate, &[LO, HI], 1.0, 1.01_f64.sqrt() / 0.9, "c").unwrap();
        assert_cut(&out, uncut - (12.0 + 10.0) / 1.8, h);
    }
}

/// Both edges rounded 1: each corner's angle is π/2 + atan 0.1, whose half has the cotangent
/// √1.01 − 0.1, so each strip is √1.01 − 0.1 wide, the two together wider than the slot. The walls
/// past the edges face the same way, so the ball fits beside each, and each round removes
/// r²(√1.01 − 0.1 − (π/2 − atan 0.1)/2) across, along 12 and 10.
#[test]
fn rounds_on_the_arms_of_a_narrow_slot_stay_apart() {
    let across = 1.01_f64.sqrt() - 0.1 - (FRAC_PI_2 - 0.1_f64.atan()) / 2.0;
    for h in [1.55, 1.75] {
        let (plate, uncut) = plate(h);
        let out = fillet_named(&plate, &[LO, HI], 1.0, "f").unwrap();
        assert_cut(&out, uncut - (12.0 + 10.0) * across, h);
    }
}
