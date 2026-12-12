//! An L prism's concave inner corner and the convex corner at the far end of the short step
//! beside it, rounded one call after the other, the step shorter than the two rounds reach along
//! it. The later round's contact on the step reaches past the step's smooth edge with the earlier
//! round, which curves the other way across it: the ball rolls over onto the earlier round, and
//! the two make an S-curve, the later circle touching the earlier one from outside. Worked in the
//! profile by Green's theorem along the outline's lines and arcs.

use std::f64::consts::{PI, TAU};

use springrep::{
    blend::fillet_edges,
    check,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    profile::{NamedSegment, Profile},
    sweep::extrude,
    topo::Brep,
};

/// The L's width along x.
const W: f64 = 9.0;
/// The L's foot's thickness.
const T: f64 = 6.0;
/// The L's arm's width, and its height above the foot.
const ARM: f64 = 5.5;
/// The prism's height.
const HEIGHT: f64 = 5.0;
/// The convex round's radius at the step's outer end: with [`RI`], wider than the step,
/// W − ARM = 3.5.
const RO: f64 = 1.5;
/// The concave round's radius at the inner corner.
const RI: f64 = 2.6;

fn near(what: &str, got: f64, want: f64) {
    let err = (got - want).abs() / want.abs().max(1.0);
    assert!(
        err <= 1e-9,
        "{what}: {got} against {want}, relative error {err:.1e}"
    );
}

/// The L prism: its outline from the origin along x, up the foot's end, back along the step to
/// the arm, up the arm and back down the far side.
fn l_prism() -> Brep {
    let q = Vec2::new;
    let pts = [
        q(0.0, 0.0),
        q(W, 0.0),
        q(W, T),
        q(ARM, T),
        q(ARM, T + ARM),
        q(0.0, T + ARM),
    ];
    let n = pts.len();
    let sides = (0..n)
        .map(|i| NamedSegment::line(pts[i], pts[(i + 1) % n], &format!("s{i}")))
        .collect();
    extrude(
        &Profile::outline(sides),
        &Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap(),
        HEIGHT,
        "l",
    )
    .unwrap()
}

/// The outline once both corners are rounded, the concave one first where `concave_first`: its
/// area and length. The earlier round's circle touches both sides at its corner; the later one's
/// touches its other side and the earlier circle from outside. The outline runs up the foot's
/// end to the convex circle, round it to where the circles touch, round the concave circle to
/// the arm, and on round the rest of the L.
fn outline(concave_first: bool) -> (f64, f64) {
    let reach = |dx: f64| ((RO + RI).powi(2) - dx * dx).sqrt();
    let dx = (ARM + RI) - (W - RO);
    let (convex, concave) = if concave_first {
        let concave = Vec2::new(ARM + RI, T + RI);
        (Vec2::new(W - RO, concave.y - reach(dx)), concave)
    } else {
        let convex = Vec2::new(W - RO, T - RO);
        (convex, Vec2::new(ARM + RI, convex.y + reach(dx)))
    };
    let touch = convex + (concave - convex) * (RO / (RO + RI));
    let angle = |c: Vec2, p: Vec2| (p.y - c.y).atan2(p.x - c.x);
    // Round the convex circle counter-clockwise from the foot's end, round the concave one
    // clockwise to the arm.
    let convex_sweep = angle(convex, touch).rem_euclid(TAU);
    let from = angle(concave, touch);
    let concave_sweep = -(from - PI).rem_euclid(TAU);
    let start = Vec2::new(W, convex.y);
    let end = Vec2::new(ARM, concave.y);
    // ½∮(x dy − y dx): along a line, ½(x0·y1 − x1·y0); along an arc of radius r about c from θ0
    // turning by s, ½(r(c_x(sin θ1 − sin θ0) − c_y(cos θ1 − cos θ0)) + r²s).
    let lines = [
        end,
        Vec2::new(ARM, T + ARM),
        Vec2::new(0.0, T + ARM),
        Vec2::new(0.0, 0.0),
        Vec2::new(W, 0.0),
        start,
    ];
    let straight: f64 = lines
        .windows(2)
        .map(|w| 0.5 * (w[0].x * w[1].y - w[1].x * w[0].y))
        .sum();
    let straight_length: f64 = lines.windows(2).map(|w| (w[1] - w[0]).norm()).sum();
    let arc = |c: Vec2, r: f64, t0: f64, s: f64| {
        let t1 = t0 + s;
        0.5 * (r * (c.x * (t1.sin() - t0.sin()) - c.y * (t1.cos() - t0.cos())) + r * r * s)
    };
    let area =
        straight + arc(convex, RO, 0.0, convex_sweep) + arc(concave, RI, from, concave_sweep);
    let length = straight_length + RO * convex_sweep.abs() + RI * concave_sweep.abs();
    (area, length)
}

#[test]
fn a_round_onto_an_earlier_round_bent_the_other_way_rolls_onto_it_in_an_s_curve() {
    for concave_first in [true, false] {
        let inner = (Point3::new(ARM, T, 2.0), RI);
        let outer = (Point3::new(W, T, 2.0), RO);
        let order = if concave_first {
            [inner, outer]
        } else {
            [outer, inner]
        };
        let out = order.iter().enumerate().fold(l_prism(), |b, (i, &(p, r))| {
            let (edge, d) = measure::edge_at(&b, p).unwrap();
            assert!(d < 1e-9);
            let out = fillet_edges(&b, &[edge], r, &format!("round{i}")).unwrap();
            assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
            out
        });
        let (area, length) = outline(concave_first);
        near("volume", measure::volume(&out), area * HEIGHT);
        near("area", measure::area(&out), 2.0 * area + length * HEIGHT);
    }
}
