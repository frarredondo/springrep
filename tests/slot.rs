use springrep::boolean::{difference, intersection};
use springrep::math::{Frame, Vec3};
use springrep::primitive::{block, cylinder};
use springrep::sweep::{Motion, solid};
use springrep::topo::Brep;
use springrep::{check, measure};
use std::f64::consts::PI;

/// A drum of radius 1, x from 0 to 4 at the level z = 0, pushed along (`e`, `ty`, 1) from z = -5
/// to 5, cut from the block (2, -4, -1) to (7, 4, 1), which only the drum's far end crosses.
fn cut_by_one_end(ty: f64, e: f64) {
    let d = Vec3::new(e, ty, 1.0) * 10.0;
    let end = Frame::new(-d * 0.5, Vec3::X, Vec3::Y).unwrap();
    let drum = cylinder(&end, 1.0, 4.0, "drum").unwrap();
    let slot: Brep = solid(&drum, &Motion::Slide(d), "slot").unwrap();
    assert!(check::check(&slot).is_empty());
    // |d|·(shadow of the drum square to d) + the drum
    let v = 4.0 * PI + 10.0 * (8.0 * (1.0 + ty * ty).sqrt() + PI * e);
    assert!(
        (measure::volume(&slot) / v - 1.0).abs() < 1e-9,
        "the sweep is sound"
    );

    let lo = Vec3::new(2.0, -4.0, -1.0);
    let frame = Frame::new(lo, Vec3::Z, Vec3::X).unwrap();
    let plate = block(&frame, Vec3::new(5.0, 8.0, 2.0), "plate").unwrap();
    let left = difference(&plate, &slot).unwrap();
    assert!(check::check(&left).is_empty());
    let v = 80.0 - 8.0 * (1.0 + ty * ty).sqrt() - PI * e;
    let a = 132.0 - PI * e; // to O(e² ln e)
    assert!((measure::volume(&left) / v - 1.0).abs() < 1e-6);
    assert!((measure::area(&left) / a - 1.0).abs() < 1e-6);
    let common = intersection(&plate, &slot).unwrap();
    assert!(check::check(&common).is_empty());
    assert!((measure::volume(&common) / (80.0 - v) - 1.0).abs() < 1e-6);
}

#[test]
fn a_plate_cut_by_one_thin_oblique_slot_end() {
    cut_by_one_end(0.1, 1e-6);
    cut_by_one_end(0.5, 1e-6);
    cut_by_one_end(0.0, 1e-7);
    cut_by_one_end(0.5, 1e-9);
    cut_by_one_end(0.1, 1e-5);
    cut_by_one_end(0.5, 1e-5);
}
