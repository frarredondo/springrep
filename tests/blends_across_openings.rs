//! A cut along the intact front edge runs across an opening in the top.
use springrep::{
    blend::{chamfer, fillet},
    boolean::{difference, union},
    check,
    math::{Frame, Vec3},
    measure,
    primitive::{block, cylinder},
    step,
    topo::Brep,
};
use std::f64::consts::PI;

const FRONT: &[(&str, &str)] = &[("stock.v_min", "stock.end")];

fn stock() -> Brep {
    block(&Frame::WORLD, Vec3::new(40., 30., 20.), "stock").unwrap()
}

fn verify(body: &Brep, volume: f64, mouth: &[Vec3]) {
    let text = step::write(body, "part").unwrap();
    let back = step::read_part(text.as_bytes(), "in").unwrap();
    for b in [body, &back] {
        let issues = check::check(b);
        assert!(issues.is_empty(), "{issues:?}");
        assert_eq!(b.solid_ids().count(), 1);
        let v = measure::volume(b);
        assert!((v - volume).abs() < 1e-9 * volume, "{v} vs {volume}");
        for &p in mouth {
            assert!(measure::edge_at(b, p).unwrap().1 < 1e-7, "{p:?}");
        }
    }
}

#[test]
fn a_bevel_crosses_the_bore_in_an_ellipse() {
    let at = Frame::WORLD.translated(Vec3::new(20., 6., -1.));
    let drill = cylinder(&at, 4., 22., "bore").unwrap();
    let bored = difference(&stock(), &drill).unwrap();
    let out = chamfer(&bored, FRONT, 5., "bevel").unwrap();
    // Block less the wedge and the bore, adding back their overlap:
    // integrate (5-y) times the chord of the bore from y=2 to 5.
    let dx = 15_f64.sqrt();
    let overlap = 11. * dx - 16. * 0.25_f64.acos();
    verify(
        &out,
        23500. - 320. * PI + overlap,
        &[
            Vec3::new(20. - dx, 5., 20.),
            Vec3::new(20., 2., 17.),
            Vec3::new(20. + dx, 5., 20.),
        ],
    );
}

#[test]
fn a_round_crosses_a_square_opening() {
    let at = Frame::WORLD.translated(Vec3::new(16., 2., -1.));
    let punch = block(&at, Vec3::new(8., 8., 22.), "hole").unwrap();
    let pierced = difference(&stock(), &punch).unwrap();
    let out = fillet(&pierced, FRONT, 6., "round").unwrap();
    // Over the opening the height is 14 + sqrt(36-(6-y)^2) for y=2..6,
    // then 20 for y=6..10. Subtract that integral times the hole width.
    let q = 4. * 5_f64.sqrt() + 18. * (2_f64 / 3.).asin();
    let v = 24000. - 1440. * (1. - PI / 4.) - 8. * (136. + q);
    verify(
        &out,
        v,
        &[
            Vec3::new(20., 2., 14. + 2. * 5_f64.sqrt()),
            Vec3::new(16., 3., 14. + 27_f64.sqrt()),
            Vec3::new(24., 6., 20.),
        ],
    );
}

#[test]
fn a_boss_is_not_an_opening() {
    let at = Frame::WORLD.translated(Vec3::new(20., 6., 20.));
    let boss = cylinder(&at, 4., 8., "boss").unwrap();
    let raised = union(&stock(), &boss).unwrap();
    assert!(matches!(
        chamfer(&raised, FRONT, 5., "bevel"),
        Err(springrep::Error::InvalidInput(_))
    ));
}

#[test]
fn a_cut_across_a_hole_still_has_to_fit_the_outer_boundary() {
    let plate = block(&Frame::WORLD, Vec3::new(40., 12., 20.), "stock").unwrap();
    let at = Frame::WORLD.translated(Vec3::new(20., 6., -1.));
    let drill = cylinder(&at, 4., 22., "bore").unwrap();
    let bored = difference(&plate, &drill).unwrap();
    for result in [
        chamfer(&bored, FRONT, 13., "bevel"),
        fillet(&bored, FRONT, 13., "round"),
    ] {
        assert!(matches!(result, Err(springrep::Error::InvalidInput(_))));
    }
}
