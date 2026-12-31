use std::f64::consts::FRAC_PI_4;

use super::*;
use crate::{
    geom::{BSpline, Circle},
    sew::Span,
};

/// The counter-clockwise arc of `radius` about the z axis at `height`, from angle `a` to `b`.
fn arc(radius: f64, height: f64, a: f64, b: f64) -> Span {
    let frame = at(0.0, 0.0, height);
    Span::new(Curve::Circle(Circle { frame, radius }), a, b)
}

#[test]
fn quarter_circles_ruled_are_a_quarter_of_a_cone_facing_out() {
    let (low, high) = (
        [arc(10.0, 0.0, 0.0, FRAC_PI_2)],
        [arc(5.0, 10.0, 0.0, FRAC_PI_2)],
    );
    let s = sheet::loft(&[&low, &high], true, "l").unwrap();
    assert_eq!(named(&s, &["l.side"]).len(), 1);
    // A frustum's side is π(r₁ + r₂) times its slant height.
    let slant = 125.0_f64.sqrt();
    close(measure::area(&s), 15.0 * PI / 4.0 * slant);
    let n = Vec3::new(FRAC_1_SQRT_2, FRAC_1_SQRT_2, 0.5) * (10.0 / slant);
    front(
        &s,
        Vec3::new(FRAC_1_SQRT_2, FRAC_1_SQRT_2, 0.0) * 7.5 + Vec3::Z * 5.0,
        n,
    );
    let (low, high) = ([arc(10.0, 0.0, 0.0, TAU)], [arc(5.0, 10.0, 0.0, TAU)]);
    let s = sheet::loft(&[&low, &high], true, "l").unwrap();
    assert_eq!((s.face_count(), boundary(&s)), (1, 2));
    close(measure::area(&s), 15.0 * PI * slant);
}

#[test]
fn quarter_circles_lofted_smooth_follow_a_parabola() {
    let runs = [
        [arc(2.0, 0.0, 0.0, FRAC_PI_2)],
        [arc(3.0, 5.0, 0.0, FRAC_PI_2)],
        [arc(2.0, 10.0, 0.0, FRAC_PI_2)],
    ];
    let runs: Vec<&[Span]> = runs.iter().map(|r| &r[..]).collect();
    let s = sheet::loft(&runs, false, "l").unwrap();
    assert_eq!(s.face_count(), 1);
    let surface = &s.face(s.face_ids().next().unwrap()).surface;
    for i in 0..=8 {
        for j in 0..=8 {
            let p = surface.eval(i as f64 / 8.0, j as f64 / 8.0);
            let z = p.z;
            let radius = (p.x * p.x + p.y * p.y).sqrt();
            assert!(
                (radius - (2.0 + 0.4 * z - 0.04 * z * z)).abs() < 1e-9,
                "{p:?}"
            );
        }
    }
}

// A quarter circle between two of its chord, evenly spaced: slice v is the chord's P(u) and the
// arc's C(u) mixed by 4v(1 − v), each at its own parameter.
#[test]
fn a_quarter_circle_between_chords_lofts_smooth_through_their_points() {
    let line = |z: f64| [Span::line(Vec3::new(5.0, 0.0, z), Vec3::new(0.0, 5.0, z)).unwrap()];
    let (low, middle, high) = (line(0.0), [arc(5.0, 4.0, 0.0, FRAC_PI_2)], line(8.0));
    let s = sheet::loft(&[&low, &middle, &high], false, "l").unwrap();
    assert_eq!(s.face_count(), 1);
    let surface = &s.face(s.face_ids().next().unwrap()).surface;
    for i in 0..=8 {
        let u = i as f64 / 8.0;
        let q = SQRT_2 * u * (1.0 - u);
        let w = (1.0 - u).powi(2) + q + u * u;
        let round = Vec3::new((1.0 - u).powi(2) + q, q + u * u, 0.0) * (5.0 / w);
        let chord = Vec3::new(1.0 - u, u, 0.0) * 5.0;
        for j in 0..=8 {
            let v = j as f64 / 8.0;
            let share = 4.0 * v * (1.0 - v);
            let want = round * share + chord * (1.0 - share) + Vec3::Z * (8.0 * v);
            let got = surface.eval(u, v);
            assert!(got.dist(want) < 1e-12, "{got:?} vs {want:?}");
        }
    }
}

#[test]
fn runs_of_a_line_and_an_arc_give_two_faces_in_span_order() {
    let run = |z: f64| {
        let quarter = Circle {
            frame: at(4.0, 3.0, z),
            radius: 3.0,
        };
        [
            Span::line(Vec3::new(0.0, 0.0, z), Vec3::new(4.0, 0.0, z)).unwrap(),
            Span::new(Curve::Circle(quarter), -FRAC_PI_2, 0.0),
        ]
    };
    let (low, high) = (run(0.0), run(5.0));
    let s = sheet::loft(&[&low, &high], true, "l").unwrap();
    let faces: Vec<FaceId> = s.face_ids().collect();
    assert_eq!(faces.len(), 2);
    assert!(matches!(s.face(faces[0]).surface, Surface::Plane(_)));
    assert!(!matches!(s.face(faces[1]).surface, Surface::Plane(_)));
    let shared = s.edge_ids().filter(|&e| s.edge_uses(e).len() == 2).count();
    assert_eq!(shared, 1);
    close(measure::area(&s), 20.0 + 7.5 * PI);
    front(&s, Vec3::new(2.0, 0.0, 2.5), -Vec3::Y);
}

#[test]
fn runs_must_join_and_pair_up() {
    let quarter = [arc(10.0, 0.0, 0.0, FRAC_PI_2)];
    let whole = [arc(5.0, 10.0, 0.0, TAU)];
    let halves = [
        arc(5.0, 10.0, 0.0, FRAC_PI_4),
        arc(5.0, 10.0, FRAC_PI_4, FRAC_PI_2),
    ];
    let gap = [
        arc(5.0, 10.0, 0.0, FRAC_PI_4),
        arc(5.0, 10.0, FRAC_PI_4 + 0.1, FRAC_PI_2),
    ];
    for runs in [
        &[&quarter[..], &[]][..],
        &[&quarter, &gap],
        &[&quarter],
        &[&quarter, &whole],
    ] {
        let result = sheet::loft(runs, true, "l");
        assert!(matches!(result, Err(Error::InvalidInput(_))), "{result:?}");
    }
    let result = sheet::loft(&[&quarter, &halves], true, "l");
    assert!(matches!(result, Err(Error::Unsupported(_))), "{result:?}");
}

#[test]
fn spans_must_be_finite_stretches_of_their_curves() {
    let quarter = [arc(10.0, 0.0, 0.0, FRAC_PI_2)];
    let line = BSpline::new(
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![Vec3::new(0.0, 0.0, 10.0), Vec3::new(5.0, 0.0, 10.0)],
    )
    .unwrap();
    for span in [
        arc(5.0, 10.0, 0.0, f64::INFINITY),
        arc(5.0, 10.0, f64::NAN, 1.0),
        arc(5.0, 10.0, 1.0, 1.0),
        arc(5.0, 10.0, 0.0, 2.0 * TAU),
        Span::new(Curve::BSpline(line), 0.0, 2.0),
    ] {
        let result = sheet::loft(&[&quarter, &[span]], true, "l");
        assert!(matches!(result, Err(Error::InvalidInput(_))), "{result:?}");
    }
}

#[test]
fn circles_paired_to_collapse_between_runs_are_refused() {
    let low = [arc(5.0, 0.0, 0.0, TAU)];
    // A half turn pinches the sheet to a point halfway up; the other way round, to a line.
    for high in [[arc(5.0, 10.0, PI, PI + TAU)], [arc(5.0, 10.0, TAU, 0.0)]] {
        let result = sheet::loft(&[&low, &high], true, "l");
        assert!(matches!(result, Err(Error::InvalidResult(_))), "{result:?}");
    }
}
