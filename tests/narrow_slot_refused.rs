//! A fillet of both edges beside a face too narrow for its ball, between parallel faces closer
//! than twice its radius, is refused as invalid input: the faces past the narrow one never meet,
//! so the ball cannot bridge over it, and there is no room for it between them (api.md, the
//! swallow rule). A slot's floor edges, the same slot cut through a pocket's end wall so that its
//! floor is the pocket's, and a thin plate's edges, each with a control that fits.

use springrep::{
    Error, blend, boolean,
    math::{Frame, Point3, Vec3},
    measure, primitive,
    topo::Brep,
};
use std::f64::consts::PI;

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    let frame = Frame::new(Vec3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
    primitive::block(&frame, Vec3::new(s[0], s[1], s[2]), "b").unwrap()
}

fn edges(body: &Brep, at: &[[f64; 3]]) -> Vec<springrep::topo::EdgeId> {
    at.iter()
        .map(|p| {
            measure::edge_at(body, Point3::new(p[0], p[1], p[2]))
                .unwrap()
                .0
        })
        .collect()
}

fn refused(body: &Brep, at: &[[f64; 3]], r: f64) {
    match blend::fillet_edges(body, &edges(body, at), r, "f") {
        Err(Error::InvalidInput(why)) => assert!(why.contains("does not fit"), "{why}"),
        other => panic!("expected a refusal, got {:?}", other.map(|_| ())),
    }
}

/// A slot 3 wide and 4 deep along a block 20 long: rounded 2 it is refused; rounded 1 each floor
/// edge fills a spandrel of `r²(1 − π/4)` along the whole slot.
#[test]
fn a_slot_narrower_than_the_ball_is_refused() {
    let body = boolean::difference(
        &block([0.0; 3], [20.0, 20.0, 10.0]),
        &block([-1.0, 8.5, 6.0], [22.0, 3.0, 5.0]),
    )
    .unwrap();
    let floor = [[10.0, 8.5, 6.0], [10.0, 11.5, 6.0]];
    refused(&body, &floor, 2.0);
    let out = blend::fillet_edges(&body, &edges(&body, &floor), 1.0, "f").unwrap();
    let want = 4000.0 - 240.0 + 2.0 * (1.0 - PI / 4.0) * 20.0;
    let v = measure::volume(&out);
    assert!((v - want).abs() < 1e-9 * want, "{v} {want}");
}

/// The slot cut through a pocket's end wall, its floor the pocket's: the floor face between the
/// slot's walls is no face of its own, and the walls are still too close.
#[test]
fn a_slot_through_a_pocket_wall_narrower_than_the_ball_is_refused() {
    let base = block([0.0; 3], [20.0, 20.0, 10.0]);
    let pocketed = boolean::difference(&base, &block([5.0, 4.0, 5.0], [10.0, 12.0, 6.0])).unwrap();
    let body = boolean::difference(&pocketed, &block([-1.0, 8.5, 5.0], [6.5, 3.0, 6.0])).unwrap();
    let floor = [[2.0, 8.5, 5.0], [2.0, 11.5, 5.0]];
    refused(&body, &floor, 2.0);
    assert!(blend::fillet_edges(&body, &edges(&body, &floor), 1.0, "f").is_ok());
}

/// A plate 3 thick, both edges of one side rounded: back to back, its faces leave the ball no
/// room either.
#[test]
fn a_plate_thinner_than_the_ball_is_refused() {
    let plate = block([0.0; 3], [20.0, 20.0, 3.0]);
    let side = [[10.0, 0.0, 0.0], [10.0, 0.0, 3.0]];
    refused(&plate, &side, 2.0);
    assert!(blend::fillet_edges(&plate, &edges(&plate, &side), 1.0, "f").is_ok());
}
