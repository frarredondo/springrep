//! The inward parallel of a prolate spheroid after its tips close.
use super::*;

pub(super) fn cavity(ctx: &Ctx, s: &Brep, d: f64, feature: &str) -> Result<Option<Brep>> {
    if s.face_count() != 1 || s.solid_ids().count() != 1 {
        return Ok(None);
    }
    let Some(Surface::Revolution(rev)) = s.face_ids().next().map(|f| &s.face(f).surface) else {
        return Ok(None);
    };
    let Curve::Ellipse(e) = &rev.curve else {
        return Ok(None);
    };
    let (a, c) = (e.minor, e.major);
    let o = e.frame.origin;
    if c <= a
        || d <= a * a / c
        || d >= a - tol::LINEAR
        || e.frame.x.cross(rev.axis).norm() > tol::ANGULAR
        || (o - rev.origin).cross(rev.axis).norm() > tol::LINEAR
    {
        return Ok(None);
    }
    // At latitude u the unit normal is (c cos u, a sin u)/w.
    // Opposite meridians meet where the offset radius first vanishes,
    // w = dc/a. Beyond it the opposite side is closer than d.
    let limit = (((a - d) * (a + d) / (c * c - a * a)).sqrt() * c / a)
        .min(1.)
        .asin();
    let at = |u: f64| {
        let (sin, cos) = u.sin_cos();
        let k = d / (c * cos).hypot(a * sin);
        let radius = if u.abs() == limit {
            0.
        } else {
            (a - k * c) * cos
        };
        Vec3::new(radius, (c - k * a) * sin, 0.)
    };
    let curve = tweak::fit_offset_curve_in(ctx, &at, (-limit, limit), None, &[])?;
    let h = at(limit).y;
    let profile = Profile::outline(vec![
        named(
            Segment::Spline {
                curve,
                reversed: false,
            },
            FaceName::INNER,
        ),
        NamedSegment::line(Vec2::new(0., h), Vec2::new(0., -h), "axis"),
    ]);
    let plane = Frame::new(o, e.frame.z, -e.frame.y)?;
    revolve(&profile, &plane, o, e.frame.x, TAU, feature).map(Some)
}

#[test]
fn inward_parallel_stops_at_the_first_axis_meeting() {
    let profile = Profile::outline(vec![
        named(
            Segment::Ellipse {
                center: Vec2::ZERO,
                rotation: PI / 2.,
                major: 10.,
                minor: 4.,
                start: PI,
                sweep: PI,
            },
            "skin",
        ),
        NamedSegment::line(Vec2::new(0., 10.), Vec2::new(0., -10.), "axis"),
    ]);
    let body = revolve(&profile, &Frame::WORLD, Vec3::ZERO, Vec3::Y, TAU, "body").unwrap();
    for d in [1.6000016, 2., 3.5] {
        let out = shell(&body, &[], d, Wall::Inward, "wall").unwrap();
        // At the pole w=dc/a, hence z²=(c²-a²)(1-d²/a²).
        let z = (84. * (1. - d * d / 16.)).sqrt();
        for sign in [-1., 1.] {
            assert!(
                out.vertex_ids()
                    .any(|v| out.vertex(v).point.dist(Vec3::Y * (sign * z)) < tol::LINEAR)
            );
        }
    }
}
