//! Rounds of the rims of a pipe swept along a bent path: a disc of radius `R` swept along a cubic
//! B-spline whose first span runs straight up the z axis and whose last runs straight on at 45°,
//! bending between. The pipe's side closes round the profile, in its surface's second parameter
//! rather than its first as a surface of revolution's does, and its seam runs from one cap to the
//! other. The round of a cap's rim crosses that seam once, and a round wide enough that its
//! search for the crossing starts past the side's far half crosses it there too.
//!
//! By each cap the pipe is a cylinder for longer than the round reaches, so each round is a ring
//! of quarter-circle section: the section between the ball's arc and the corner it rounds is the
//! square of side `r` less a quarter disc, of area `A = r²·(1 − π/4)`, its centroid
//! `x̄ = r·(10 − 3π)/(12 − 3π)` from the corner along each side. By Pappus the round takes
//! `2π·(R − x̄)·A` from a convex rim and adds `2π·(R + x̄)·A` at the concave foot on a plate. Its
//! face, the arc swept round the axis, has the area `2π·r·(ρ·π/2 ± r)`, `ρ` the radius the arc's
//! center sweeps, in place of a band `r` wide on the side and a ring `r` wide on the cap or plate.
//!
//! The side is fitted, and the round fitted to it, each within the linear tolerance of 1e-7 mm of
//! the true surface: so the volume the round takes lies within that tolerance times its face's
//! area of the closed form's. Nearness in place does not bound the area, which turns on the
//! surfaces' slopes too; it is held to the same figure, a part in 10⁷ of the face's area.

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

use springrep::{
    blend::fillet_edges,
    boolean::union,
    check,
    geom::{BSpline, Curve, Surface},
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::block,
    profile::{NamedSegment, Profile, Segment},
    sweep::along_curve,
    topo::Brep,
};

const R: f64 = 2.0;
const ROUND: f64 = 0.5;

/// The path's control points: the first four up the z axis, the last four on at 45° in the xz
/// plane, so its first and last spans are straight.
const PATH: [[f64; 3]; 8] = [
    [0.0, 0.0, 0.0],
    [0.0, 0.0, 1.0],
    [0.0, 0.0, 2.5],
    [0.0, 0.0, 4.0],
    [2.0, 0.0, 8.0],
    [3.0, 0.0, 9.0],
    [4.5, 0.0, 10.5],
    [6.0, 0.0, 12.0],
];

fn pipe() -> Brep {
    let ctrl = PATH.map(|[x, y, z]| Vec3::new(x, y, z)).to_vec();
    let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0, 5.0, 5.0];
    let path = BSpline::new(3, knots, ctrl).unwrap();
    let disc = Profile::outline(vec![NamedSegment::new(
        Segment::Circle {
            center: Vec2::ZERO,
            radius: R,
            ccw: true,
        },
        "rim",
    )]);
    let sketch = Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap();
    let out = along_curve(
        &disc,
        &sketch,
        &Curve::BSpline(path),
        (0.0, 5.0),
        0.0,
        "pipe",
    )
    .unwrap();
    assert!(check::check(&out).is_empty());
    // The side closes in its second parameter, not its first.
    assert!(out.face_ids().any(|f| matches!(
        &out.face(f).surface,
        Surface::Nurbs(s) if s.u_period().is_none() && s.v_period().is_some()
    )));
    out
}

/// What the round of the rim through `p` takes from `body`'s volume and adds to its area, the
/// round checked valid.
fn change(body: &Brep, p: Point3, r: f64) -> (f64, f64) {
    let (e, d) = measure::edge_at(body, p).unwrap();
    assert!(d <= 1e-9, "{d}");
    let out = fillet_edges(body, &[e], r, "round").unwrap();
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
    (
        measure::volume(body) - measure::volume(&out),
        measure::area(&out) - measure::area(body),
    )
}

/// The section's area `A` and its centroid's distance `x̄` from the corner, for a round of `r`.
fn spandrel(r: f64) -> (f64, f64) {
    (
        r * r * (1.0 - FRAC_PI_4),
        r * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI),
    )
}

/// `got` within the linear tolerance times the round's face's area `face` of `want`.
fn close(got: f64, want: f64, face: f64, what: &str) {
    let off = (got - want).abs();
    assert!(off <= 1e-7 * face, "{what} {got} against {want}: {off:.2e}");
}

/// Of a convex round of `r` of a cap's rim: what it takes from the volume, what it adds to the
/// area, and its face's area.
fn convex(r: f64) -> (f64, f64, f64) {
    let (a, x) = spandrel(r);
    let band = TAU * R * r;
    let ring = PI * (R * R - (R - r) * (R - r));
    let face = TAU * r * ((R - r) * FRAC_PI_2 + r);
    (TAU * (R - x) * a, face - band - ring, face)
}

#[test]
fn a_round_of_a_bent_pipes_start_rim_crosses_its_seam() {
    // The search for the crossing reaches four radii either side of the rim's vertex on its seam:
    // round a pipe of radius 2, past the far half of the side for a round of 1.7.
    for r in [ROUND, 1.7] {
        let (volume, area) = change(&pipe(), Point3::new(R * 0.6, -R * 0.8, 0.0), r);
        let (want_volume, want_area, face) = convex(r);
        close(volume, want_volume, face, "volume");
        close(area, want_area, face, "area");
    }
}

#[test]
fn a_round_of_a_bent_pipes_end_rim_crosses_its_seam() {
    // The end cap is square to the last span, (1, 0, 1)/√2, about its last control point.
    let end = Vec3::new(6.0, 0.0, 12.0);
    let (across, d) = (Vec3::new(1.0, 0.0, -1.0) * (0.5f64.sqrt()), Vec3::Y);
    let p = end + across * (R * -0.8) + d * (R * 0.6);
    let (volume, area) = change(&pipe(), p, ROUND);
    let (want_volume, want_area, face) = convex(ROUND);
    close(volume, want_volume, face, "volume");
    close(area, want_area, face, "area");
}

#[test]
fn a_round_of_a_bent_pipes_foot_on_a_plate_crosses_its_seam() {
    let r = ROUND;
    let plate = block(
        &Frame::new(Vec3::new(-6.0, -6.0, -3.0), Vec3::Z, Vec3::X).unwrap(),
        Vec3::new(12.0, 12.0, 3.0),
        "plate",
    )
    .unwrap();
    let body = union(&pipe(), &plate).unwrap();
    let (volume, area) = change(&body, Point3::new(-R * 0.6, -R * 0.8, 0.0), r);
    let (a, x) = spandrel(r);
    let band = TAU * R * r;
    let ring = PI * ((R + r) * (R + r) - R * R);
    let face = TAU * r * ((R + r) * FRAC_PI_2 - r);
    close(-volume, TAU * (R + x) * a, face, "volume");
    close(area, face - band - ring, face, "area");
}
