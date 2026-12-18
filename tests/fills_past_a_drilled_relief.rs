//! A chamfer or fillet of a pocket's round floor edge whose strip runs on past a short bevel to a
//! corner relief. The pocket is a circle of radius 6 cut by a flat at x = 4.8 and two short bevels
//! from the flat's ends at y = ±2 out to the circle at ±0.65 rad. A relief of radius 0.3 is drilled
//! at the corner where the flat meets the upper bevel, down to the floor or on through it. The
//! floor edge round the circle is blended 1.15: past each end of its arc the strip runs over the
//! bevel and the relief onto the flat, which it crosses at y = ±√(4.85² − 4.8²).
//!
//! Either way the blend adds the same: on the floor, inside the pocket and outside the relief, a
//! point `u = 6 − r` in from the circle takes the height `1.15 − u` of the chamfer or
//! `1.15 − √(2.3u − u²)` of the fillet, out to `u = 1.15`. On the circle of radius `r` that is
//! all but the turn the flat or the bevels cut off either side of the x-axis, and the stretch the
//! relief takes inside the pocket. That turn is a closed form, and the volume is the integral of
//! the height times the turn times `r` over `r`, by Simpson's rule on each stretch the turn is
//! smooth over; where the relief's circle or the fillet's height comes in as a square root, `r`
//! is taken by the square of the distance from there.

use std::f64::consts::TAU;

use springrep::{
    blend::{chamfer_edges, fillet_edges},
    boolean::difference,
    check,
    math::{Frame, Vec2, Vec3},
    measure,
    primitive::{block, cylinder},
    profile::{NamedSegment, Profile},
    sweep::extrude,
    topo::Brep,
};

/// The pocket's radius, the turn of each bevel's outer end off the x-axis, and the relief's
/// centre, where the flat meets the upper bevel.
const R: f64 = 6.0;
const A: f64 = 0.65;
const P: Vec2 = Vec2::new(4.8, 2.0);
/// The relief's radius and the blend's size.
const DRILL: f64 = 0.3;
const SIZE: f64 = 1.15;

/// The pocket in a plate, its floor at z = 0, with the relief drilled from `start` up.
fn relieved(start: f64) -> Brep {
    let q = Vec2::new(R * A.cos(), R * A.sin());
    let profile = Profile::outline(vec![
        NamedSegment::line(Vec2::new(q.x, -q.y), Vec2::new(P.x, -P.y), "lower"),
        NamedSegment::line(Vec2::new(P.x, -P.y), P, "flat"),
        NamedSegment::line(P, q, "upper"),
        NamedSegment::arc(Vec2::ZERO, R, A, TAU - 2.0 * A, "arc"),
    ]);
    let at = |x, y, z| Frame::WORLD.translated(Vec3::new(x, y, z));
    let shaft = extrude(&profile, &Frame::WORLD, 20.0, "s").unwrap();
    let plate = block(&at(-18.0, -18.0, -2.0), Vec3::new(36.0, 36.0, 10.0), "p").unwrap();
    let pocket = difference(&plate, &shaft).unwrap();
    let drill = cylinder(&at(P.x, P.y, start), DRILL, 25.0, "d").unwrap();
    difference(&pocket, &drill).unwrap()
}

/// Simpson's rule for `f` from `a` to `b`.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    const N: usize = 2000;
    let step = (b - a) / N as f64;
    (0..=N)
        .map(|k| {
            let weight = match k {
                0 | N => 1.0,
                k if k % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * f(a + k as f64 * step)
        })
        .sum::<f64>()
        * step
        / 3.0
}

/// What the blend whose height `u` in from the circle is `height(u)` adds to the floor.
fn added(height: impl Fn(f64) -> f64) -> f64 {
    let q = Vec2::new(R * A.cos(), R * A.sin());
    let d = P.norm();
    let along = (q - P) / (q - P).norm();
    // The turn off the x-axis at which the circle of radius `r` leaves the pocket for the flat,
    // or past the relief's centre for the upper bevel.
    let cut = |r: f64| {
        if r <= d {
            (P.x / r).acos()
        } else {
            let b = P.dot(along);
            let t = -b + (b * b - d * d + r * r).sqrt();
            let x = P + along * t;
            x.y.atan2(x.x)
        }
    };
    let centre = P.y.atan2(P.x);
    let turn = |r: f64| {
        let cut = cut(r);
        let mut turn = TAU - 2.0 * cut;
        if (r - d).abs() < DRILL {
            let half = ((r * r + d * d - DRILL * DRILL) / (2.0 * r * d)).acos();
            turn -= (centre + half - cut.max(centre - half)).max(0.0);
        }
        turn
    };
    let f = |r: f64| height(R - r) * turn(r) * r;
    // Where the relief's circle first meets the circle of radius r, crosses the flat, and leaves
    // the pocket across the upper bevel.
    let near = d - DRILL;
    let flat = Vec2::new(P.x, P.y - DRILL).norm();
    let bevel = (P + along * DRILL).norm();
    assert!(R - SIZE < near && flat < d && d < bevel && bevel < d + DRILL);
    simpson(&f, R - SIZE, near)
        + simpson(|s| f(near + s * s) * 2.0 * s, 0.0, (flat - near).sqrt())
        + simpson(&f, flat, d)
        + simpson(&f, d, bevel)
        + simpson(|s| f(R - s * s) * 2.0 * s, 0.0, (R - bevel).sqrt())
}

#[test]
fn a_floor_blend_runs_past_a_relief_drilled_through_the_floor() {
    let chamfer = added(|u| SIZE - u);
    let fillet = added(|u| SIZE - (2.0 * SIZE * u - u * u).max(0.0).sqrt());
    for start in [0.0, -3.0] {
        let body = relieved(start);
        let edge = measure::edge_at(&body, Vec3::new(-R, 0.0, 0.0)).unwrap().0;
        for (blend, want) in [chamfer_edges, fillet_edges]
            .into_iter()
            .zip([chamfer, fillet])
        {
            let out = blend(&body, &[edge], SIZE, "q").unwrap();
            let issues = check::check(&out);
            assert!(issues.is_empty(), "{issues:?}");
            let got = measure::volume(&out) - measure::volume(&body);
            assert!(
                (got - want).abs() < 1e-6,
                "relief from {start}: added {got}, want {want}"
            );
        }
    }
}
