use super::*;
use crate::{
    geom::{BSpline, Circle, Line},
    sweep::{FrameMode, SweepOptions},
};

fn along(dir: Vec3) -> Curve {
    Curve::Line(Line {
        origin: Vec3::ZERO,
        dir,
    })
}

/// `(t, 0, t²)` for `t` from 0 to 2, over `[0, 1]`.
fn parabola() -> Curve {
    let ctrl = vec![Vec3::ZERO, Vec3::X, Vec3::new(2.0, 0.0, 4.0)];
    Curve::BSpline(BSpline::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], ctrl).unwrap())
}

/// A fitted wall's normal at `p` is `n` to well within its fit.
fn leans(s: &Brep, p: Vec3, n: Vec3) {
    let got = measure::normal_at(s, p, tol::LINEAR).unwrap();
    assert!(got.dist(n) < 1e-6, "{got:?} against {n:?}");
}

fn along_curve(run: &[NamedSegment], sketch: &Frame, path: &Curve, range: (f64, f64)) -> Brep {
    let options = SweepOptions::default();
    sheet::along_curve(run, sketch, path, range, &options, "s").unwrap()
}

#[test]
fn run_swept_straight_ahead_or_back_is_its_extrusion() {
    let p = Vec2::new;
    let run = [
        NamedSegment::line(Vec2::ZERO, p(4.0, 0.0), "line"),
        NamedSegment::arc(p(4.0, 3.0), 3.0, -FRAC_PI_2, FRAC_PI_2, "arc"),
    ];
    for d in [5.0_f64, -5.0] {
        let s = along_curve(
            &run,
            &Frame::WORLD,
            &along(Vec3::Z * d.signum()),
            (0.0, 5.0),
        );
        let e = sheet::extrude(&run, &Frame::WORLD, d, "s").unwrap();
        assert!(matches!(wall(&s, "s.line"), Surface::Plane(_)));
        assert!(matches!(wall(&s, "s.arc"), Surface::Cylinder(_)));
        assert_eq!(
            (s.face_count(), boundary(&s)),
            (e.face_count(), boundary(&e))
        );
        close(measure::area(&s), 20.0 + 7.5 * PI);
        front(&s, Vec3::new(2.0, 0.0, d / 2.0), -Vec3::Y);
        let n = (Vec3::X - Vec3::Y) * FRAC_1_SQRT_2;
        front(&s, Vec3::new(4.0, 3.0, d / 2.0) + n * 3.0, n);
    }
}

#[test]
fn circle_swept_along_a_parabola_twisted_or_not() {
    let circle = Profile::circle(Vec2::ZERO, 0.5);
    let sketch = Frame::new(Vec3::ZERO, Vec3::X, Vec3::Y).unwrap();
    // The tube's area is its circumference times the length of (t, t²) from 0 to 2.
    let length = 17.0_f64.sqrt() + 4.0_f64.asinh() / 4.0;
    for twist in [0.0, PI] {
        let options = SweepOptions::default().twist(twist);
        let run = &circle.loops[0].segments;
        let s = sheet::along_curve(run, &sketch, &parabola(), (0.0, 1.0), &options, "s").unwrap();
        assert_eq!(s.face_count(), 1);
        assert_eq!(named(&s, &["s.side"]).len(), 1);
        close(measure::area(&s), 0.5 * PI * length);
    }
}

#[test]
fn line_swept_with_a_twist_is_a_helicoid() {
    let run = [NamedSegment::line(
        Vec2::new(1.0, 0.0),
        Vec2::new(3.0, 0.0),
        "l",
    )];
    let options = SweepOptions::default().twist(FRAC_PI_2);
    let s = sheet::along_curve(
        &run,
        &Frame::WORLD,
        &along(Vec3::Z),
        (0.0, 10.0),
        &options,
        "s",
    )
    .unwrap();
    assert_eq!(s.face_count(), 1);
    // (r cos kz, r sin kz, z) has |∂r × ∂z| = √(1 + k²r²).
    let k = PI / 20.0;
    let strip = |r: f64| r * (1.0 + k * k * r * r).sqrt() / 2.0 + (k * r).asinh() / (2.0 * k);
    close(measure::area(&s), 10.0 * (strip(3.0) - strip(1.0)));
    let (c, n) = (FRAC_1_SQRT_2, (1.0 + 4.0 * k * k).sqrt());
    leans(
        &s,
        Vec3::new(2.0 * c, 2.0 * c, 5.0),
        Vec3::new(c, -c, 2.0 * k) * (1.0 / n),
    );
}

#[test]
fn half_circle_swept_to_half_scale_is_half_a_frustum() {
    let run = [NamedSegment::arc(Vec2::ZERO, 2.0, 0.0, PI, "half")];
    let options = SweepOptions::default().scale(0.5);
    let s = sheet::along_curve(
        &run,
        &Frame::WORLD,
        &along(Vec3::Z),
        (0.0, 10.0),
        &options,
        "s",
    )
    .unwrap();
    close(measure::area(&s), 1.5 * PI * 101.0_f64.sqrt());
    leans(
        &s,
        Vec3::new(0.0, 1.5, 5.0),
        Vec3::new(0.0, 1.0, 0.1) * (1.0 / 1.01_f64.sqrt()),
    );
}

#[test]
fn run_swept_with_the_sketch_facing_back_keeps_its_front() {
    let back = Frame::new(Vec3::ZERO, -Vec3::Z, Vec3::X).unwrap();
    let half = [NamedSegment::arc(Vec2::ZERO, 2.0, 0.0, PI, "half")];
    let options = SweepOptions::default().scale(0.5);
    let s = sheet::along_curve(&half, &back, &along(Vec3::Z), (0.0, 10.0), &options, "s").unwrap();
    close(measure::area(&s), 1.5 * PI * 101.0_f64.sqrt());
    let n = Vec3::new(0.0, -1.0, 0.1) * (1.0 / 1.01_f64.sqrt());
    leans(&s, Vec3::new(0.0, -1.5, 5.0), n);

    let line = [NamedSegment::line(
        Vec2::new(1.0, 0.0),
        Vec2::new(3.0, 0.0),
        "l",
    )];
    let options = SweepOptions::default().twist(FRAC_PI_2);
    let s = sheet::along_curve(&line, &back, &along(Vec3::Z), (0.0, 10.0), &options, "s").unwrap();
    let k = PI / 20.0;
    let strip = |r: f64| r * (1.0 + k * k * r * r).sqrt() / 2.0 + (k * r).asinh() / (2.0 * k);
    close(measure::area(&s), 10.0 * (strip(3.0) - strip(1.0)));
    let (c, n) = (FRAC_1_SQRT_2, (1.0 + 4.0 * k * k).sqrt());
    let normal = Vec3::new(-c, c, -2.0 * k) * (1.0 / n);
    leans(&s, Vec3::new(2.0 * c, 2.0 * c, 5.0), normal);

    // Any point a quarter off the parabola square to its plane lies on the tube.
    let circle = Profile::circle(Vec2::ZERO, 0.5);
    let back = Frame::new(Vec3::ZERO, -Vec3::X, Vec3::Y).unwrap();
    let options = SweepOptions::default();
    let run = &circle.loops[0].segments;
    let s = sheet::along_curve(run, &back, &parabola(), (0.0, 1.0), &options, "s").unwrap();
    let length = 17.0_f64.sqrt() + 4.0_f64.asinh() / 4.0;
    close(measure::area(&s), 0.5 * PI * length);
    leans(&s, Vec3::new(1.0, 0.25, 1.0), Vec3::Y);
}

#[test]
fn run_swept_round_an_axis_in_its_plane_is_its_revolve() {
    let run = [NamedSegment::line(
        Vec2::new(-1.0, 0.0),
        Vec2::new(1.0, 0.0),
        "l",
    )];
    let path = Curve::Circle(Circle {
        frame: Frame::new(Vec3::ZERO, -Vec3::Y, Vec3::X).unwrap(),
        radius: 2.0,
    });
    let s = along_curve(&run, &at(2.0, 0.0, 0.0), &path, (0.0, FRAC_PI_2));
    assert!(matches!(wall(&s, "s.l"), Surface::Plane(_)));
    close(measure::area(&s), 2.0 * PI);
    front(&s, Vec3::new(2.0, 0.0, 2.0) * FRAC_1_SQRT_2, -Vec3::Y);
}

#[test]
fn run_and_path_must_be_valid() {
    let p = Vec2::new;
    let line = |a, b| NamedSegment::line(a, b, "l");
    let run = [line(p(-1.0, 0.0), p(1.0, 0.0))];
    let gap = [
        line(p(-1.0, 0.0), p(1.0, 0.0)),
        line(p(1.0, 1.0), p(2.0, 1.0)),
    ];
    let z = along(Vec3::Z);
    let sketch = Frame::new(Vec3::ZERO, Vec3::X, Vec3::Y).unwrap();
    let stalled = Curve::BSpline(
        BSpline::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![Vec3::ZERO, Vec3::ZERO, Vec3::Z],
        )
        .unwrap(),
    );
    let wide = Profile::circle(Vec2::ZERO, 1.5);
    let o = SweepOptions::default();
    let world = Frame::WORLD;
    for (run, sketch, path, range, options) in [
        (&[][..], &world, &z, (0.0, 1.0), o),
        (&gap[..], &world, &z, (0.0, 1.0), o),
        (&run[..], &world, &z, (0.0, 1.0), o.twist(f64::NAN)),
        (&run[..], &world, &z, (0.0, 1.0), o.scale(0.0)),
        (
            &run[..],
            &world,
            &z,
            (0.0, 1.0),
            o.frame(FrameMode::Fixed).twist(1.0),
        ),
        (&run[..], &world, &z, (1.0, 0.0), o),
        (&run[..], &world, &stalled, (0.0, 1.0), o),
        (&run[..], &world, &along(Vec3::X), (0.0, 1.0), o),
        (&run[..], &world, &z, (0.0, 1.0), o.frame(FrameMode::Frenet)),
        (
            &wide.loops[0].segments[..],
            &sketch,
            &parabola(),
            (0.0, 1.0),
            o,
        ),
    ] {
        let result = sheet::along_curve(run, sketch, path, range, &options, "s");
        assert!(matches!(result, Err(Error::InvalidInput(_))), "{result:?}");
    }
}
