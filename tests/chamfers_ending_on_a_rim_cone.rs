//! A chamfer of a notch's edges on the end face of a turned flange whose rim is itself chamfered.
//! The notch is a wedge between two radial walls and a floor, cut in from the rim, so each radial
//! edge ends on the rim's cone, well inside it: the cone's far side lies the flange's whole width
//! back along the edge, and the trim there must reach only as far as the bevel does.
//!
//! The bevels take, at height `h` above the end face, what lies within `d − h` of the notch and
//! inside the flange: the notch grown by `d − h` with mitered corners, a disc cut by the floor's
//! line and the two walls' lines. Half of it, right of the axis of symmetry, is a quadrilateral
//! and a circular segment, so its area is a closed form, and the volume is its integral over the
//! bevel's height, taken by Simpson's rule on each stretch the rim's radius is smooth over.

use std::f64::consts::TAU;

use springrep::{
    blend::{EdgeName, chamfer_named},
    boolean, check,
    math::{Frame, Vec2, Vec3},
    measure,
    profile::Profile,
    sweep::{extrude, revolve},
    topo::Brep,
};

const R: f64 = 35.0;
const FLOOR: f64 = 28.0;
const HEIGHT: f64 = 16.0;

fn half_angle() -> f64 {
    10f64.to_radians()
}

/// A flange about z on the plane z = 0, its lower rim chamfered by `rim`, with the notch cut.
fn notched(rim: f64) -> Brep {
    let pts = [
        Vec2::new(0.0, 0.0),
        Vec2::new(R - rim, 0.0),
        Vec2::new(R, rim),
        Vec2::new(R, HEIGHT),
        Vec2::new(0.0, HEIGHT),
    ];
    let xz = Frame::new(Vec3::ZERO, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    let flange = revolve(
        &Profile::polygon(&pts, &["start", "rim", "wall", "end", "axis"]),
        &xz,
        Vec3::ZERO,
        Vec3::Z,
        TAU,
        "body",
    )
    .unwrap();
    let t = half_angle().tan();
    let wedge = [
        Vec2::new(-FLOOR * t, FLOOR),
        Vec2::new(FLOOR * t, FLOOR),
        Vec2::new(1.5 * FLOOR * t, 1.5 * FLOOR),
        Vec2::new(-1.5 * FLOOR * t, 1.5 * FLOOR),
    ];
    let notch = extrude(
        &Profile::polygon(&wedge, &["floor", "right", "outer", "left"]),
        &Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap(),
        10.0,
        "notch",
    )
    .unwrap();
    boolean::difference(&flange, &notch).unwrap()
}

/// The area inside the circle of radius `r` of the notch grown by `d`.
fn grown(d: f64, r: f64) -> f64 {
    let (s, c) = half_angle().sin_cos();
    let floor = FLOOR - d;
    // The right wall's line leaves the axis at `apex` along `(s, c)`.
    let apex = -d / s;
    let corner = Vec2::new((floor - apex) * s / c, floor);
    let along = -apex * c + (apex * apex * c * c - apex * apex + r * r).sqrt();
    let on_rim = Vec2::new(along * s, apex + along * c);
    let quad = [Vec2::new(0.0, floor), corner, on_rim, Vec2::new(0.0, r)];
    let shoelace: f64 = (0..4)
        .map(|i| {
            let (a, b) = (quad[i], quad[(i + 1) % 4]);
            a.x * b.y - b.x * a.y
        })
        .sum();
    let turn = on_rim.x.atan2(on_rim.y);
    shoelace + r * r * (turn - turn.sin())
}

fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    const N: usize = 2000;
    let h = (b - a) / N as f64;
    let sum: f64 = (1..N)
        .map(|i| f(a + h * i as f64) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (f(a) + sum + f(b)) * h / 3.0
}

/// What bevels of `d` take from the notch's edges on the end face of a flange with rim `rim`.
fn taken(d: f64, rim: f64) -> f64 {
    let slice = |h: f64| {
        let r = R - (rim - h).max(0.0);
        grown(d - h, r) - grown(0.0, r)
    };
    let knee = rim.min(d);
    simpson(slice, 0.0, knee) + simpson(slice, knee, d)
}

fn chamfered(rim: f64, d: f64) {
    let body = notched(rim);
    let pairs = ["notch.floor", "notch.left", "notch.right"].map(|a| EdgeName {
        a,
        b: "body.start",
        exact: false,
    });
    let out = chamfer_named(&body, &pairs, d, "bevel").unwrap();
    assert!(check::check(&out).is_empty());
    let (got, want) = (
        measure::volume(&body) - measure::volume(&out),
        taken(d, rim),
    );
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{got:.12} against {want:.12}: off by {:e}",
        got - want
    );
}

#[test]
fn a_notch_s_bevels_end_on_a_rim_cone_lower_than_they_are() {
    chamfered(0.8, 1.0);
}

#[test]
fn a_notch_s_bevels_end_on_a_rim_cone_higher_than_they_are() {
    chamfered(2.0, 1.0);
}
