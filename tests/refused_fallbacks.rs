//! Rounds made with `Fallback::Refuse`: where the ball has a rim to ride and cannot, the round
//! that would run straight on and be cut is refused as an input no ball answers. Where it rides,
//! or has no rim in reach, the round is the default's.

use springrep::{
    Error, Result,
    blend::{
        Edges, Fallback, FilletOptions, FilletSection, Measure, Radius, RimOther, fillet_with,
    },
    boolean::union,
    check, codec,
    math::{Frame, Point3, Vec3},
    measure,
    primitive::{block, cylinder},
    topo::{Brep, EdgeId},
};

/// A cube of 10 with a rod of radius `rod` standing out of its side x = 10, its axis `high`
/// above the bottom, and the side's bottom edge.
fn rodded(rod: f64, high: f64) -> (Brep, EdgeId) {
    let cube = block(&Frame::WORLD, Vec3::new(10.0, 10.0, 10.0), "b").unwrap();
    let axis = Frame::from_axis(Point3::new(8.0, 5.0, high), Vec3::X).unwrap();
    let body = union(&cube, &cylinder(&axis, rod, 5.0, "rod").unwrap()).unwrap();
    let (e, off) = measure::edge_at(&body, Point3::new(10.0, 1.0, 0.0)).unwrap();
    assert!(off <= 1e-9);
    (body, e)
}

fn round(body: &Brep, e: EdgeId, radius: Radius, fallback: Fallback) -> Result<Brep> {
    let options = FilletOptions::default().fallback(fallback);
    fillet_with(body, Edges::Ids(&[e]), radius, &options, "f")
}

fn bytes(b: Result<Brep>) -> Vec<u8> {
    codec::to_bytes(&[b.unwrap()])
}

#[test]
fn a_ball_that_cannot_ride_a_rim_is_refused() {
    // A rod of radius ½ whose axis stands 1 above the edge: the ball of radius 1 touching the
    // side at the rod's middle would lean off onto the whole of the rod's foot at once, a rim
    // that turns more tightly than the ball. Left to cut, the round runs straight on.
    let (body, e) = rodded(0.5, 1.0);
    for radius in [Radius::Constant(1.0), Radius::PerEdge(&[1.0])] {
        let cut = round(&body, e, radius, Fallback::Cut).unwrap();
        assert!(check::check(&cut).is_empty());
        let refused = round(&body, e, radius, Fallback::Refuse);
        assert!(
            matches!(refused, Err(Error::InvalidInput(_))),
            "{refused:?}"
        );
    }
}

#[test]
fn a_ball_that_rides_its_rim_is_the_default_s() {
    // A rod of radius 2 whose foot the ball of radius 1 rides, and a ball of 0.3 that reaches no
    // rim at all.
    let (body, e) = rodded(2.0, 2.5);
    for radius in [
        Radius::Constant(1.0),
        Radius::PerEdge(&[1.0]),
        Radius::Constant(0.3),
    ] {
        assert!(
            bytes(round(&body, e, radius, Fallback::Refuse))
                == bytes(round(&body, e, radius, Fallback::Cut))
        );
    }
}

#[test]
fn a_round_of_varying_radius_says_where_it_cannot_tell() {
    // Along a straight edge between planes a round whose radius varies is the cone its balls
    // leave, which rides no rim: with one in its reach it cannot say whether a ball could.
    let (body, e) = rodded(2.0, 2.5);
    let varies = |r_to| Radius::Variable {
        from: Point3::new(10.0, 0.0, 0.0),
        r_from: 0.2,
        r_to,
    };
    let past_the_rim = round(&body, e, varies(1.2), Fallback::Refuse);
    assert!(
        matches!(&past_the_rim, Err(Error::Unsupported(why)) if why.contains("fallback")),
        "{past_the_rim:?}"
    );
    assert!(
        bytes(round(&body, e, varies(0.4), Fallback::Refuse))
            == bytes(round(&body, e, varies(0.4), Fallback::Cut))
    );
}

#[test]
fn a_section_that_no_ball_makes_takes_no_fallback() {
    let (body, e) = rodded(2.0, 2.5);
    let conic = FilletSection::Conic {
        rho: 0.5,
        measure: Measure::Straight,
    };
    let options = FilletOptions::default()
        .section(conic)
        .fallback(Fallback::Refuse);
    let got = fillet_with(
        &body,
        Edges::Ids(&[e]),
        Radius::Constant(0.3),
        &options,
        "f",
    );
    assert!(
        matches!(&got, Err(Error::Unsupported(why)) if why.contains("fallback")),
        "{got:?}"
    );
}

#[test]
fn a_face_run_on_past_its_rim_has_no_ball_to_refuse() {
    // With the side run on under the rod, no ball rides its foot or fails to: the round is the
    // one made without the fallback, whether the foot is tighter than the ball or not.
    for (rod, high) in [(0.5, 1.0), (2.0, 2.5)] {
        let (body, e) = rodded(rod, high);
        let run_on = |fallback| {
            let options = FilletOptions::default()
                .rim_other(RimOther::Extend)
                .fallback(fallback);
            fillet_with(
                &body,
                Edges::Ids(&[e]),
                Radius::Constant(1.0),
                &options,
                "f",
            )
        };
        assert!(bytes(run_on(Fallback::Refuse)) == bytes(run_on(Fallback::Cut)));
    }
}

#[test]
fn a_set_back_corner_answers_alike_under_either_fallback() {
    // A cube's corner rounded 1 and set back 2: with no rim in reach, the default's. With a rod
    // under one of its edges its rounds are not built at all, cut or refused, and say so alike.
    let corner = |body: &Brep, fallback| {
        let ids: Vec<EdgeId> = [
            Point3::new(10.0, 2.0, 10.0),
            Point3::new(2.0, 10.0, 10.0),
            Point3::new(10.0, 10.0, 2.0),
        ]
        .iter()
        .map(|&p| measure::edge_at(body, p).unwrap().0)
        .collect();
        let size = Radius::Setback {
            radius: 1.0,
            setbacks: &[2.0, 2.0, 2.0],
        };
        let options = FilletOptions::default().fallback(fallback);
        fillet_with(body, Edges::Ids(&ids), size, &options, "f")
    };
    let cube = block(&Frame::WORLD, Vec3::new(10.0, 10.0, 10.0), "b").unwrap();
    assert!(bytes(corner(&cube, Fallback::Refuse)) == bytes(corner(&cube, Fallback::Cut)));
    let under = Frame::new(Point3::new(8.0, 4.0, 9.0), Vec3::X, Vec3::Y).unwrap();
    let rodded = union(&cube, &cylinder(&under, 0.5, 4.0, "rod").unwrap()).unwrap();
    for fallback in [Fallback::Cut, Fallback::Refuse] {
        let got = corner(&rodded, fallback);
        assert!(matches!(got, Err(Error::Unsupported(_))), "{got:?}");
    }
}
