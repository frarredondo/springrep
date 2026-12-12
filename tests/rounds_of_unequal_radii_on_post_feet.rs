//! A square post standing on a plate, the feet of its walls, concave edges, rounded at radii of
//! their own in one call. A concave round adds a fill, so rounds of different radii are added to
//! the solid, never taken in common: where two feet meet at the post's corner, the corner is
//! rounded at the smaller radius and the larger round runs on beside it to where it ends, as a
//! lone round's end does.
//!
//! On a plate each foot's round is a cylinder adding `r²(1 − π/4)` per length, ending flush with
//! the walls beside it. Where two rounded feet meet, the ball swings round the post's upright
//! edge: a quarter turn of the round's section about the edge, adding by Pappus `(π/2)·m`, `m`
//! the section's first moment about the edge, `r³(5/6 − π/4)`: the square `r` wide, `r³/2`, less
//! the quarter disc, `(πr²/4)(r − 4r/3π)`.

use std::f64::consts::PI;

use springrep::{
    blend::fillet_radii,
    boolean::union,
    check,
    math::{Frame, Point3, Vec3},
    measure,
    primitive::block,
    topo::{Brep, EdgeId},
};

const SIDE: f64 = 4.0;
const PLATE: f64 = 2.0;
const RA: f64 = 0.5;
const RB: f64 = 0.8;

/// The post on its plate, and the feet of its walls at y = 0, x = SIDE, y = SIDE and x = 0.
fn post() -> (Brep, [EdgeId; 4]) {
    let at = |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let plate = block(&at(-8.0, -8.0, 0.0), Vec3::new(20.0, 20.0, PLATE), "plate").unwrap();
    let post = block(&at(0.0, 0.0, PLATE), Vec3::new(SIDE, SIDE, 5.0), "post").unwrap();
    let body = union(&plate, &post).unwrap();
    let h = SIDE / 2.0;
    let feet = [(h, 0.0), (SIDE, h), (h, SIDE), (0.0, h)]
        .map(|(x, y)| measure::edge_at(&body, Point3::new(x, y, PLATE)).unwrap().0);
    (body, feet)
}

fn fill(r: f64) -> f64 {
    SIDE * r * r * (1.0 - PI / 4.0)
}

fn swing(r: f64) -> f64 {
    PI / 2.0 * r.powi(3) * (5.0 / 6.0 - PI / 4.0)
}

fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "{got:.12} against {want:.12}: off by {:e}",
        got - want
    );
}

#[test]
fn rounds_of_two_radii_on_a_post_s_opposite_feet_both_add_their_fills() {
    let (body, feet) = post();
    let out = fillet_radii(&body, &[(feet[0], RA), (feet[2], RB)], "f").unwrap();
    assert!(check::check(&out).is_empty());
    close(
        measure::volume(&out),
        measure::volume(&body) + fill(RA) + fill(RB),
    );
}

#[test]
fn rounds_of_two_radii_on_all_a_post_s_feet_swing_round_its_corners_at_the_smaller() {
    let (body, feet) = post();
    let out = fillet_radii(
        &body,
        &[(feet[0], RB), (feet[1], RA), (feet[2], RB), (feet[3], RA)],
        "f",
    )
    .unwrap();
    assert!(check::check(&out).is_empty());
    close(
        measure::volume(&out),
        measure::volume(&body) + 2.0 * (fill(RA) + fill(RB)) + 4.0 * swing(RA),
    );
}

#[test]
fn a_convex_round_in_the_same_call_takes_its_own_away_beside_the_fills() {
    // The post's top edge over the foot at y = 0, convex, rounded at its own radius: a lone round
    // along a straight edge between planes, taking `r²(1 − π/4)` per length away.
    let (body, feet) = post();
    let top = measure::edge_at(&body, Point3::new(SIDE / 2.0, 0.0, PLATE + 5.0))
        .unwrap()
        .0;
    let rc = 0.3;
    let out = fillet_radii(&body, &[(top, rc), (feet[0], RA), (feet[2], RB)], "f").unwrap();
    assert!(check::check(&out).is_empty());
    close(
        measure::volume(&out),
        measure::volume(&body) - fill(rc) + fill(RA) + fill(RB),
    );
}
