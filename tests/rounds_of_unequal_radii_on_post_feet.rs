//! A square post standing on a plate, the feet of its walls, concave edges, rounded at radii of
//! their own in one call. A concave round adds a fill, so rounds of different radii are added to
//! the solid, never taken in common: where two feet meet at the post's corner, the corner is
//! rounded at the smaller radius and the larger round runs on beside it to where it ends, as a
//! lone round's end does.
//!
//! On a plate each foot's round is a cylinder adding `r²(1 − π/4)` per length, ending flush with
//! the walls beside it. Where the feet meet, the smaller radius makes a miter.

use std::f64::consts::PI;

use springrep::{
    blend::{EdgeName, Edges, FilletOptions, Radius, fillet_radii, fillet_with},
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
fn rounds_of_two_radii_on_all_a_post_s_feet_miter_at_the_smaller_radius() {
    let (body, feet) = post();
    let out = fillet_radii(
        &body,
        &[(feet[0], RB), (feet[1], RA), (feet[2], RB), (feet[3], RA)],
        "f",
    )
    .unwrap();
    let names = ["post.v_min", "post.u_max", "post.v_max", "post.u_min"].map(|a| EdgeName {
        a,
        b: "plate.end",
        exact: true,
    });
    let named = fillet_with(
        &body,
        Edges::Names(&names),
        Radius::PerEdge(&[RB, RA, RB, RA]),
        &FilletOptions::default(),
        "f",
    )
    .unwrap();
    // At height z the miter adds a square of side w = a - √(2az-z²). Integrate
    // w² in height, and 2w along the smaller arc for the extra cylinder area.
    // The larger round exposes the difference of the end sections at each corner.
    let (a, b) = (RA, RB);
    let square = a.powi(3) * (5. / 3. - PI / 2.);
    let corner = a * a * (PI - 2.) - a * a + (b * b - a * a) * (1. - PI / 4.);
    let volume = 20. * 20. * PLATE + SIDE * SIDE * 5. + 2. * (fill(a) + fill(b)) + 4. * square;
    let area = 2. * 20. * 20.
        + 80. * PLATE
        + 4. * SIDE * 5.
        + 2. * SIDE * (a + b) * (PI / 2. - 2.)
        + 4. * corner;
    for result in [out, named] {
        assert!(check::check(&result).is_empty());
        close(measure::volume(&result), volume);
        close(measure::area(&result), area);
    }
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
