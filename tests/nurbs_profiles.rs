//! A rational or higher-degree B-spline as one profile segment, one edge however many spans it
//! has: a circle of four rational spans and a quartic bump. Each solid is checked valid and
//! measured against closed forms; a segment that crosses its loop or itself is refused.

use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};

use springrep::{
    Error, check,
    geom::{Circle, Curve, NurbsCurve},
    loft::{Section, loft},
    math::{Frame, Vec2, Vec3},
    measure,
    profile::{NamedSegment, Profile, Segment},
    sweep::{along_curve, extrude, revolve},
    topo::Brep,
};

fn circle(center: Vec2, radius: f64) -> Profile {
    let ctrl = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ]
    .map(|(x, y)| Vec3::new(center.x + radius * x, center.y + radius * y, 0.0));
    let weights = (0..ctrl.len())
        .map(|i| if i % 2 == 0 { 1.0 } else { FRAC_1_SQRT_2 })
        .collect();
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    let curve = NurbsCurve::new(2, knots, ctrl.to_vec(), Some(weights)).unwrap();
    let segment = Segment::Nurbs {
        curve,
        reversed: true,
    };
    Profile::outline(vec![NamedSegment::new(segment, "rim")])
}

fn bump() -> NamedSegment {
    // (t, 16t²(1 − t)²), the quartic with ordinates [0, 0, 8/3, 0, 0] and 1/2 inserted.
    let ctrl = [
        (0.0, 0.0),
        (0.125, 0.0),
        (0.375, 4.0 / 3.0),
        (0.625, 4.0 / 3.0),
        (0.875, 0.0),
        (1.0, 0.0),
    ]
    .map(|(x, y)| Vec3::new(x, y, 0.0));
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0, 1.0];
    let curve = NurbsCurve::new(4, knots, ctrl.to_vec(), None).unwrap();
    NamedSegment::new(
        Segment::Nurbs {
            curve,
            reversed: false,
        },
        "bump",
    )
}

fn volume(solid: &Brep, want: f64) {
    let issues = check::check(solid);
    assert!(issues.is_empty(), "{issues:?}");
    let got = measure::volume(solid);
    assert!((got - want).abs() <= 1e-9 * want, "{got} vs {want}");
}

#[test]
fn a_four_span_circle_sweeps_as_one_segment() {
    let disk = circle(Vec2::ZERO, 5.0);
    let cylinder = extrude(&disk, &Frame::WORLD, 4.0, "cylinder").unwrap();
    volume(&cylinder, 4.0 * PI * 5.0_f64.powi(2));
    assert_eq!(cylinder.face_count(), 3);

    let offset = circle(Vec2::new(10.0, 0.0), 5.0);
    let torus = revolve(&offset, &Frame::WORLD, Vec3::ZERO, Vec3::Y, TAU, "torus").unwrap();
    volume(&torus, TAU * 10.0 * PI * 5.0_f64.powi(2));
    assert_eq!(torus.face_count(), 1);

    let top = Frame::new(Vec3::Z * 10.0, Vec3::Z, Vec3::X).unwrap();
    let sections = [
        Section::new(disk.clone(), Frame::WORLD),
        Section::new(disk, top),
    ];
    for ruled in [true, false] {
        let solid = loft(&sections, ruled, "loft").unwrap();
        volume(&solid, 10.0 * PI * 5.0_f64.powi(2));
        assert_eq!(solid.face_count(), 3);
    }

    let path = Curve::Circle(Circle {
        frame: Frame::WORLD,
        radius: 20.0,
    });
    let sketch = Frame::new(Vec3::X * 20.0, Vec3::Y, Vec3::X).unwrap();
    let disk = circle(Vec2::ZERO, 2.0);
    let bend = along_curve(&disk, &sketch, &path, (0.0, FRAC_PI_2), 0.0, "bend").unwrap();
    volume(&bend, FRAC_PI_2 * 20.0 * PI * 2.0_f64.powi(2));
}

#[test]
fn a_quartic_bump_sweeps_and_splits_at_its_axis_touch() {
    let profile = Profile::outline(vec![
        bump(),
        NamedSegment::line(Vec2::new(1.0, 0.0), Vec2::ZERO, "base"),
    ]);
    let area = 16.0 / 30.0; // ∫y dx = 16·2!²/5!
    let square = 256.0 / 630.0; // ∫y² dx = 256·4!²/9!
    let prism = extrude(&profile, &Frame::WORLD, 3.0, "prism").unwrap();
    volume(&prism, 3.0 * area);
    assert_eq!(prism.face_count(), 4);

    let turned = revolve(&profile, &Frame::WORLD, Vec3::ZERO, Vec3::X, TAU, "base").unwrap();
    volume(&turned, PI * square);
    assert_eq!(turned.face_count(), 1);

    let half = revolve(&profile, &Frame::WORLD, Vec3::Y, Vec3::X, PI, "peak").unwrap();
    volume(&half, PI * (area - square / 2.0));
    assert_eq!(half.face_count(), 5);
}

#[test]
fn a_nurbs_segment_cannot_cross_its_loop_or_itself() {
    let right = Vec2::new(1.0, 0.5);
    let left = Vec2::new(0.0, 0.5);
    let crossing = Profile::outline(vec![
        bump(),
        NamedSegment::line(Vec2::new(1.0, 0.0), right, "right"),
        NamedSegment::line(right, left, "top"),
        NamedSegment::line(left, Vec2::ZERO, "left"),
    ]);
    let error = crossing.normalized().unwrap_err();
    assert!(
        matches!(&error, Error::InvalidInput(m) if m.starts_with("profile segments bump and top meet")),
        "{error}"
    );

    // The first and third legs meet at (6/5, 6/5).
    let ctrl = [
        Vec3::ZERO,
        Vec3::new(3.0, 3.0, 0.0),
        Vec3::X * 3.0,
        Vec3::Y * 2.0,
        Vec3::ZERO,
    ];
    let knots = vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0];
    let curve =
        NurbsCurve::new(1, knots, ctrl.to_vec(), Some(vec![1.0, 2.0, 1.0, 2.0, 1.0])).unwrap();
    let self_crossing = Profile::outline(vec![NamedSegment::new(
        Segment::Nurbs {
            curve,
            reversed: false,
        },
        "bowtie",
    )]);
    let error = self_crossing.normalized().unwrap_err();
    assert!(
        matches!(&error, Error::InvalidInput(m) if m.starts_with("profile segment bowtie meets itself")),
        "{error}"
    );
}
