//! The outlines of curved faces in a hidden-line drawing.

use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};

use springrep::{
    Error,
    blend::{EdgeName, fillet, fillet_edges},
    boolean::{difference, union},
    check::{check, check_sheet},
    draw::{Drawing, Kind, Piece, Source, hidden_lines, scene},
    geom::{
        BSpline, Circle, Curve, IntersectionCurve, Line, NurbsCurve, NurbsSurface, Plane, Ruled,
        Surface,
    },
    loft::{Section, loft},
    math::{Frame, Point3, Vec2, Vec3},
    measure::edge_at,
    pick::{edges_named, faces_named},
    primitive::{block, cone, cylinder, horn_torus, sphere, spindle_torus, torus},
    profile::{NamedSegment, Profile, Segment},
    sew::{Piece as SewPiece, Span, sew},
    sheet::{self, fill, flipped, from_faces},
    sweep::{extrude, revolve},
    tol,
    topo::{Brep, EdgeId},
};

#[path = "common/creased.rs"]
mod creased;

#[test]
fn a_side_view_shows_both_generators_of_a_cylinder() {
    let (radius, height) = (5.0, 2.0);
    let b = cylinder(&Frame::WORLD, radius, height, "post").unwrap();
    let drawing = hidden_lines(&b, Vec3::Y, 0.1).unwrap();
    let generators: Vec<_> = drawing
        .visible
        .iter()
        .filter(|line| {
            let Some((a, z)) = line.first().zip(line.last()) else {
                return false;
            };
            ((a.z - z.z).abs() - height).abs() <= tol::LINEAR
        })
        .collect();
    assert_eq!(generators.len(), 2);
    // Looking along y, the grazing points lie at (±r, 0) all the way up the cylinder.
    for x in [-radius, radius] {
        let foot = Point3::new(x, 0.0, 0.0);
        let tip = Point3::new(x, 0.0, height);
        assert!(generators.iter().any(|line| {
            let (a, z) = (line[0], line[line.len() - 1]);
            (a.dist(foot) <= tol::LINEAR && z.dist(tip) <= tol::LINEAR)
                || (z.dist(foot) <= tol::LINEAR && a.dist(tip) <= tol::LINEAR)
        }));
    }
}

fn assert_generator_stops_at_slot(body: &Brep, top_radius: f64) {
    let slot = block(
        &Frame::WORLD.translated(Vec3::new(3.5, -0.2, 0.85)),
        Vec3::new(1.0, 0.4, 0.05),
        "slot",
    )
    .unwrap();
    let cut = difference(body, &slot).unwrap();
    let drawing = hidden_lines(&cut, Vec3::Y, CHORD).unwrap();
    let at = |z| Point3::new(4.0 + (top_radius - 4.0) * z / 5.0, 0.0, z);
    let mut spans: Vec<_> = drawing
        .visible
        .iter()
        .filter(|line| line.iter().all(|p| p.dist(at(p.z)) <= tol::LINEAR))
        .map(|line| {
            let (a, b) = (line[0].z, line[line.len() - 1].z);
            (a.min(b), a.max(b))
        })
        .collect();
    spans.sort_by(|a, b| a.0.total_cmp(&b.0));
    assert_eq!(spans.len(), 2, "visible generator spans: {spans:?}");
    for ((a, b), (start, end)) in spans.into_iter().zip([(0.0, 0.85), (0.9, 5.0)]) {
        assert!(
            (a - start).abs() <= tol::LINEAR && (b - end).abs() <= tol::LINEAR,
            "expected {start} to {end}, got {a} to {b}"
        );
    }
}

#[test]
fn a_cylinder_generator_stops_at_a_short_slot() {
    let body = cylinder(&Frame::WORLD, 4.0, 5.0, "can").unwrap();
    assert_generator_stops_at_slot(&body, 4.0);
}

#[test]
fn a_frustum_generator_stops_at_a_short_slot() {
    let body = cone(&Frame::WORLD, 4.0, 3.0, 5.0, "cone").unwrap();
    assert_generator_stops_at_slot(&body, 3.0);
}

fn elliptic_boss() -> Brep {
    let halves = [PI / 4.0, 5.0 * PI / 4.0].map(|start| {
        NamedSegment::new(
            Segment::Ellipse {
                center: Vec2::ZERO,
                rotation: 0.0,
                major: 4.0,
                minor: 2.0,
                start,
                sweep: PI,
            },
            "wall",
        )
    });
    extrude(&Profile::outline(halves.into()), &Frame::WORLD, 5.0, "boss").unwrap()
}

fn assert_generator(lines: &[Vec<Point3>], foot: Point3, height: f64) {
    let tip = foot + Vec3::Z * height;
    let count = lines
        .iter()
        .filter(|line| {
            let (a, b) = (line[0], line[line.len() - 1]);
            let matches =
                |a: Point3, b: Point3| a.dist(foot) <= tol::LINEAR && b.dist(tip) <= tol::LINEAR;
            matches(a, b) || matches(b, a)
        })
        .count();
    assert_eq!(count, 1, "generator from {foot:?} to {tip:?}");
}

#[test]
fn an_elliptic_extrusion_draws_its_generators_across_the_axis() {
    let body = elliptic_boss();
    let axial = hidden_lines(&body, Vec3::Z, CHORD).unwrap();
    assert!(axial.visible.iter().chain(&axial.hidden).all(|line| {
        let z = line[0].z;
        line.iter().all(|p| (p.z - z).abs() <= tol::LINEAR)
    }));

    // For the diagonal view, d(4 cos t − 2 sin t)/dt = 0 gives tan t = −1/2.
    for (view, foot) in [
        (Vec3::Y, Point3::new(4.0, 0.0, 0.0)),
        (
            Vec3::new(1.0, 1.0, 0.0),
            Point3::new(8.0, -2.0, 0.0) / 5.0_f64.sqrt(),
        ),
    ] {
        let drawing = hidden_lines(&body, view, CHORD).unwrap();
        for p in [foot, -foot] {
            assert_generator(&drawing.visible, p, 5.0);
        }
    }
}

#[test]
fn an_elliptic_generator_stops_at_a_short_slot() {
    assert_generator_stops_at_slot(&elliptic_boss(), 4.0);
}

fn bezier(ctrl: Vec<Vec2>, weights: Vec<f64>) -> Segment {
    Segment::Bezier { ctrl, weights }
}

fn spline(degree: usize, knots: Vec<f64>, ctrl: &[Vec2]) -> Segment {
    Segment::Spline {
        curve: BSpline::new(
            degree,
            knots,
            ctrl.iter().map(|p| Point3::new(p.x, p.y, 0.0)).collect(),
        )
        .unwrap(),
        reversed: false,
    }
}

fn extruded_profile(side: Segment, via: &[Vec2], height: f64) -> Brep {
    let (start, end) = (side.start(), side.end());
    let mut segments = vec![NamedSegment::new(side, "wall")];
    segments.extend(
        std::iter::once(end)
            .chain(via.iter().copied())
            .zip(via.iter().copied().chain(std::iter::once(start)))
            .enumerate()
            .map(|(i, (a, b))| NamedSegment::line(a, b, &format!("edge{i}"))),
    );
    extrude(&Profile::outline(segments), &Frame::WORLD, height, "part").unwrap()
}

fn arch(weights: Vec<f64>) -> Brep {
    let ctrl = vec![
        Vec2::new(1.0, 0.0),
        Vec2::new(0.0, 2.0),
        Vec2::new(-1.0, 0.0),
    ];
    extruded_profile(bezier(ctrl, weights), &[], 3.0)
}

#[test]
fn a_parabolic_extrusion_draws_its_grazing_generator() {
    let drawing = hidden_lines(&arch(vec![1.0; 3]), Vec3::new(1.0, -1.0, 0.0), CHORD).unwrap();
    // x + y = x + 1 − x² has its maximum at x = 1/2.
    assert_generator(&drawing.visible, Point3::new(0.5, 0.75, 0.0), 3.0);
}

#[test]
fn a_parabolic_generator_divides_the_visible_and_hidden_rim() {
    let drawing = hidden_lines(&arch(vec![1.0; 3]), Vec3::new(1.0, -1.0, -1.0), CHORD).unwrap();
    let foot = Point3::new(0.5, 1.0 - 0.5_f64.powi(2), 0.0);
    let ends = |line: &Vec<Point3>, at: Point3| {
        let (a, b) = (line[0], line[line.len() - 1]);
        (a.dist(foot) <= tol::LINEAR && b.dist(at) <= tol::LINEAR)
            || (b.dist(foot) <= tol::LINEAR && a.dist(at) <= tol::LINEAR)
    };
    assert!(
        drawing.hidden.iter().any(|line| ends(line, Vec3::X)),
        "the lower rim should be hidden from the generator to (1, 0, 0)"
    );
    assert!(drawing.visible.iter().any(|line| ends(line, -Vec3::X)));
}

#[test]
fn an_extrusion_draws_both_folds_inside_one_spline_span() {
    let (a, b) = (0.51, 0.58);
    let (c1, c2, c3) = (300.0 * a * b, -150.0 * (a + b), 100.0);
    let ctrl: Vec<_> = [0.0, c1 / 3.0, (2.0 * c1 + c2) / 3.0, c1 + c2 + c3]
        .into_iter()
        .enumerate()
        .map(|(i, x)| Vec2::new(x, i as f64))
        .collect();
    let via = [Vec2::new(-5.0, 3.0), Vec2::new(-5.0, 0.0)];
    for side in [
        bezier(ctrl.clone(), vec![1.0; 4]),
        spline(3, [vec![0.0; 4], vec![1.0; 4]].concat(), &ctrl),
    ] {
        let drawing = hidden_lines(&extruded_profile(side, &via, 2.0), Vec3::Y, CHORD).unwrap();
        // Integrate x′(u) = 300(u − a)(u − b), with x(0) = 0.
        let foot = |u| Point3::new(u * (c1 + u * (c2 + u * c3)), 3.0 * u, 0.0);
        assert_generator(&drawing.visible, foot(a), 2.0);
        assert_generator(&drawing.hidden, foot(b), 2.0);
    }
}

#[test]
fn an_extrusion_draws_folds_on_both_halving_cuts() {
    let ctrl = [0.0, 21.0, 7.0, 14.0]
        .into_iter()
        .enumerate()
        .map(|(i, x)| Vec2::new(x, i as f64))
        .collect();
    let side = bezier(ctrl, vec![1.0; 4]);
    let via = [Vec2::new(-5.0, 3.0), Vec2::new(-5.0, 0.0)];
    let drawing = hidden_lines(&extruded_profile(side, &via, 2.0), Vec3::Y, CHORD).unwrap();
    // x′(u) = 21(2u − 1)(4u − 3), so x = 56u³ − 105u² + 63u.
    let foot = |u| Point3::new(u * (63.0 + u * (-105.0 + u * 56.0)), 3.0 * u, 0.0);
    assert_generator(&drawing.visible, foot(0.5), 2.0);
    assert_generator(&drawing.hidden, foot(0.75), 2.0);
}

#[test]
fn the_outline_of_a_rational_extrusion_is_independent_of_weight_scale() {
    // At u = 1/2 the weighted basis is (1/4, 1, 1/4).
    let foot = Point3::new(0.0, 2.0 / (0.25 + 1.0 + 0.25), 0.0);
    for scale in [1.0, 1e155, 1e-170] {
        let body = arch(vec![scale, 2.0 * scale, scale]);
        let drawing = hidden_lines(&body, Vec3::X, CHORD).unwrap();
        assert_generator(&drawing.visible, foot, 3.0);
    }
}

#[test]
fn an_extrusion_draws_its_outline_at_a_spline_knot() {
    // A linear spline's corner, and a quadratic's top at its knot a on the level middle leg.
    let a = 0.3;
    for (side, top) in [
        (
            spline(
                1,
                vec![0.0, 0.0, 0.5, 1.0, 1.0],
                &[
                    Vec2::new(1.0, 0.0),
                    Vec2::new(0.0, 1.0),
                    Vec2::new(-1.0, 0.0),
                ],
            ),
            Vec3::Y,
        ),
        (
            spline(
                2,
                vec![0.0, 0.0, 0.0, a, 1.0, 1.0, 1.0],
                &[
                    Vec2::new(2.0, 0.0),
                    Vec2::new(1.0, 2.0),
                    Vec2::new(-1.0, 2.0),
                    Vec2::new(-2.0, 0.0),
                ],
            ),
            Point3::new(1.0 - 2.0 * a, 2.0, 0.0),
        ),
    ] {
        let drawing = hidden_lines(&extruded_profile(side, &[], 2.0), Vec3::X, CHORD).unwrap();
        assert_generator(&drawing.visible, top, 2.0);
    }
}

#[test]
fn an_extrusion_draws_a_quadratic_spline_corner_and_the_fold_beside_it() {
    let side = spline(
        2,
        vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
        &[
            Vec2::ZERO,
            Vec2::new(0.5, 1.0),
            Vec2::new(-1.0, 2.0),
            Vec2::new(-0.5, 3.0),
            Vec2::new(0.0, 4.0),
        ],
    );
    let via = [Vec2::new(-5.0, 4.0), Vec2::new(-5.0, 0.0)];
    let drawing = hidden_lines(&extruded_profile(side, &via, 2.0), Vec3::Y, CHORD).unwrap();
    // The first span has x = s − 2s² and y = 2s, with its fold at s = 1/4.
    let s = 0.25;
    assert_generator(
        &drawing.visible,
        Point3::new(s - 2.0 * s * s, 2.0 * s, 0.0),
        2.0,
    );
    assert_generator(&drawing.hidden, Point3::new(-1.0, 2.0, 0.0), 2.0);
}

#[test]
fn a_stationary_inflection_and_an_edge_on_wall_draw_no_outlines() {
    // x = (2u − 1)³ and x = 0, respectively, with y = 3u on both.
    for xs in [[-1.0, 1.0, -1.0, 1.0], [0.0; 4]] {
        let ctrl = xs
            .into_iter()
            .enumerate()
            .map(|(i, x)| Vec2::new(x, i as f64))
            .collect();
        let via = [Vec2::new(-4.0, 3.0), Vec2::new(-4.0, 0.0)];
        let side = bezier(ctrl, vec![1.0; 4]);
        let drawing = hidden_lines(&extruded_profile(side, &via, 2.0), Vec3::Y, CHORD).unwrap();
        assert!(drawing.visible.iter().chain(&drawing.hidden).all(|line| {
            let mid = line[line.len() / 2];
            !(mid.y > tol::LINEAR
                && mid.y < 3.0 - tol::LINEAR
                && mid.z > tol::LINEAR
                && mid.z < 2.0 - tol::LINEAR)
        }));
    }
}

#[test]
fn a_thin_foreground_block_hides_a_short_arc_of_a_rim() {
    use std::f64::consts::PI;

    let radius = 100.0;
    let half_width = 2.0;
    let mut scene = cylinder(&Frame::WORLD, radius, 1.0, "rim").unwrap();
    let radial = Frame::WORLD.radial(PI / 64.0);
    let tangent = Vec3::Z.cross(radial);
    let origin = radial * (radius - 0.06) - tangent * half_width + Vec3::Z * 4.0;
    let frame = Frame::new(origin, Vec3::Z, radial).unwrap();
    let foreground =
        springrep::primitive::block(&frame, Vec3::new(0.16, 2.0 * half_width, 1.0), "bar").unwrap();
    scene.append(&foreground);

    let drawing = hidden_lines(&scene, -Vec3::Z, 0.5).unwrap();
    let hidden: Vec<_> = drawing
        .hidden
        .iter()
        .filter(|line| (line[0].z - 1.0).abs() <= tol::LINEAR)
        .collect();
    assert_eq!(hidden.len(), 1, "{hidden:?}");
    let line = hidden[0];
    let along_radial = (radius * radius - half_width * half_width).sqrt();
    for side in [-1.0, 1.0] {
        let crossing = radial * along_radial + tangent * (side * half_width) + Vec3::Z;
        assert!(
            [line[0], *line.last().unwrap()]
                .into_iter()
                .any(|p| p.dist(crossing) <= tol::LINEAR),
            "{line:?} should end at {crossing:?}"
        );
    }
}

#[test]
fn a_foreground_pin_hides_an_arc_between_two_rims_seen_obliquely() {
    use std::f64::consts::PI;

    let radius = 100.0;
    let pin_radius = 0.8;
    let centre_distance = radius + pin_radius - 0.08;
    let radial = Frame::WORLD.radial(PI / 64.0);
    let tangent = Vec3::Z.cross(radial);
    let viewer = Vec3::Z - radial * 0.25;
    let mut scene = cylinder(&Frame::WORLD, radius, 1.0, "rim").unwrap();
    let frame = Frame::new(
        radial * centre_distance + Vec3::Z + viewer * 3.0,
        Vec3::Z,
        Vec3::X,
    )
    .unwrap();
    scene.append(&cylinder(&frame, pin_radius, 1.0, "pin").unwrap());

    let drawing = hidden_lines(&scene, -viewer, 0.5).unwrap();
    let hidden: Vec<_> = drawing
        .hidden
        .iter()
        .filter(|line| line.iter().all(|p| (p.z - 1.0).abs() <= tol::LINEAR))
        .collect();
    assert_eq!(hidden.len(), 1, "{hidden:?}");
    let x = (radius * radius + centre_distance * centre_distance - pin_radius * pin_radius)
        / (2.0 * centre_distance);
    let y = (radius * radius - x * x).sqrt();
    let line = hidden[0];
    for side in [-1.0, 1.0] {
        let crossing = radial * x + tangent * (side * y) + Vec3::Z;
        assert!(
            [line[0], *line.last().unwrap()]
                .into_iter()
                .any(|p| p.dist(crossing) <= tol::LINEAR),
            "{line:?} should end at {crossing:?}"
        );
    }
}

#[test]
fn a_cylinder_rim_hides_the_inner_end_of_a_straight_edge() {
    let radius = 100.0;
    let half_width = 2.0;
    let inner_radius = radius - 0.06;
    let radial = Frame::WORLD.radial(std::f64::consts::PI / 64.0);
    let tangent = Vec3::Z.cross(radial);
    let origin = radial * inner_radius - tangent * half_width - Vec3::Z * 4.0;
    let frame = Frame::new(origin, Vec3::Z, radial).unwrap();
    let strip =
        springrep::primitive::block(&frame, Vec3::new(0.16, 2.0 * half_width, 1.0), "strip")
            .unwrap();
    let mut scene = cylinder(&Frame::WORLD, radius, 1.0, "rim").unwrap();
    scene.append(&strip);

    let drawing = hidden_lines(&scene, -Vec3::Z, 0.5).unwrap();
    let inner = origin + Vec3::Z;
    let rim_radius = (radius * radius - half_width * half_width).sqrt();
    let crossing = inner + radial * (rim_radius - inner_radius);
    assert!(
        drawing.hidden.iter().any(|line| {
            let (a, z) = (line[0], *line.last().unwrap());
            (a.dist(inner) <= tol::LINEAR && z.dist(crossing) <= tol::LINEAR)
                || (z.dist(inner) <= tol::LINEAR && a.dist(crossing) <= tol::LINEAR)
        }),
        "expected a hidden edge from {inner:?} to {crossing:?}, got {:?}",
        drawing.hidden
    );
}

/// The arc about `centre` of radius `radius`, from `x` toward `y` (perpendicular unit vectors)
/// through `sweep`.
struct Arc {
    centre: Point3,
    x: Vec3,
    y: Vec3,
    radius: f64,
    sweep: f64,
}

impl Arc {
    fn circle(centre: Point3, x: Vec3, y: Vec3, radius: f64) -> Arc {
        Arc {
            centre,
            x,
            y,
            radius,
            sweep: TAU,
        }
    }

    fn points(&self) -> impl Iterator<Item = Point3> + '_ {
        (0..=32).map(|k| {
            let angle = self.sweep * f64::from(k) / 32.0;
            self.centre + (self.x * angle.cos() + self.y * angle.sin()) * self.radius
        })
    }

    fn holds(&self, p: Point3) -> bool {
        let q = p - self.centre;
        let (u, v) = (q.dot(self.x), q.dot(self.y));
        let off_plane = (q - self.x * u - self.y * v).norm();
        let angle = v.atan2(u).rem_euclid(TAU);
        let slack = tol::ANGULAR;
        off_plane <= tol::LINEAR
            && (u.hypot(v) - self.radius).abs() <= tol::LINEAR
            && (angle <= self.sweep + slack || angle >= TAU - slack)
    }
}

const CHORD: f64 = 0.01;

fn distance(lines: &[Vec<Point3>], p: Point3) -> f64 {
    lines
        .iter()
        .flat_map(|line| line.windows(2))
        .map(|w| {
            let along = w[1] - w[0];
            let t = ((p - w[0]).dot(along) / along.norm2()).clamp(0.0, 1.0);
            p.dist(w[0] + along * t)
        })
        .fold(f64::INFINITY, f64::min)
}

fn assert_covered(lines: &[Vec<Point3>], arcs: &[Arc]) {
    for p in arcs.iter().flat_map(Arc::points) {
        assert!(distance(lines, p) <= CHORD, "{p:?} is not drawn");
    }
}

fn assert_drawn(lines: &[Vec<Point3>], arcs: &[Arc]) {
    for p in lines.iter().flatten() {
        assert!(
            arcs.iter().any(|arc| arc.holds(*p)),
            "{p:?} lies on no expected arc"
        );
    }
    assert_covered(lines, arcs);
}

fn assert_seen_along_its_axis(frame: &Frame, major: f64, minor: f64, d: Vec3) {
    let ring = torus(frame, major, minor, "ring").unwrap();
    let drawing = hidden_lines(&ring, d, CHORD).unwrap();
    let rim = |radius| Arc::circle(frame.origin, frame.x, frame.y, radius);
    assert_eq!(drawing.visible.len(), 2);
    assert_drawn(&drawing.visible, &[rim(major + minor), rim(major - minor)]);
    assert!(drawing.hidden.is_empty(), "{:?}", drawing.hidden);
}

/// The outer and the inner point at spine angle `u` where the line of sight along `d` grazes a
/// torus about `frame`.
fn grazing_points(frame: &Frame, major: f64, minor: f64, d: Vec3, u: f64) -> [Point3; 2] {
    let spine = frame.origin + frame.radial(u) * major;
    let across = frame.radial(u + FRAC_PI_2).cross(d).unit().unwrap() * minor;
    let outward = across * across.dot(frame.radial(u)).signum();
    [spine + outward, spine - outward]
}

/// The spine angle from `x` of the first cusp of the inner outline of a ring torus about the world
/// `z` axis seen along `d`, square to `x`: where the spine, an ellipse of semi-axes `a` and `b` in
/// projection, has radius of curvature `(a²·sin²ψ + b²·cos²ψ)^(3/2) / (a·b) = minor`.
fn cusp_angle(major: f64, minor: f64, d: Vec3) -> f64 {
    let (a, b) = (major, major * d.z.abs());
    (((a * b * minor).cbrt().powi(2) - b * b) / (a * a - b * b))
        .sqrt()
        .asin()
}

fn ends_at(lines: &[Vec<Point3>], p: Point3) -> bool {
    lines.iter().any(|line| {
        [line[0], line[line.len() - 1]]
            .iter()
            .any(|end| end.dist(p) <= tol::LINEAR)
    })
}

fn assert_seen_obliquely(frame: &Frame, major: f64, minor: f64, d: Vec3) -> Vec<Vec<Point3>> {
    let d = d.unit().unwrap();
    let ring = torus(frame, major, minor, "ring").unwrap();
    let drawing = hidden_lines(&ring, d, CHORD).unwrap();
    let lines = [drawing.visible, drawing.hidden].concat();
    for p in lines.iter().flatten() {
        let local = frame.to_local(*p);
        let from_spine = local - Vec3::new(local.x, local.y, 0.0).unit().unwrap() * major;
        assert!((from_spine.norm() - minor).abs() <= tol::LINEAR, "{p:?}");
        let grazing = from_spine.unit().unwrap().dot(frame.dir_to_local(d));
        assert!(grazing.abs() < 1e-14, "{p:?}");
    }
    for k in 0..64 {
        let u = TAU * f64::from(k) / 64.0;
        for p in grazing_points(frame, major, minor, d, u) {
            assert!(distance(&lines, p) <= CHORD, "{p:?} is not drawn");
        }
    }
    lines
}

fn assert_seen_square_to_its_axis(frame: &Frame, major: f64, minor: f64, d: Vec3) {
    let ring = torus(frame, major, minor, "ring").unwrap();
    let drawing = hidden_lines(&ring, d, CHORD).unwrap();
    let axis = frame.z;
    let across = axis.cross(d).unit().unwrap();
    let rim = |side: f64| {
        Arc::circle(
            frame.origin + axis * (side * minor),
            frame.x,
            frame.y,
            major,
        )
    };
    // The tube circle where the spine runs along d, from its top through its outer or inner side.
    let tube_half = |side: f64, outward: f64| Arc {
        centre: frame.origin + across * (side * major),
        x: axis,
        y: across * (side * outward),
        radius: minor,
        sweep: PI,
    };
    assert_eq!((drawing.visible.len(), drawing.hidden.len()), (4, 2));
    assert_drawn(
        &drawing.visible,
        &[
            rim(-1.0),
            rim(1.0),
            tube_half(-1.0, 1.0),
            tube_half(1.0, 1.0),
        ],
    );
    assert_drawn(
        &drawing.hidden,
        &[tube_half(-1.0, -1.0), tube_half(1.0, -1.0)],
    );
}

#[test]
fn a_ring_torus_seen_along_its_axis_draws_its_outer_and_inner_rims() {
    assert_seen_along_its_axis(&Frame::WORLD, 10.0, 2.0, -Vec3::Z);
}

#[test]
fn a_rim_behind_a_ring_on_the_line_of_its_outline_is_hidden_all_the_way_round() {
    // Every sightline from the disc's rims touches the ring's outer rim, whichever way the disc
    // is turned about the axis they share.
    let (major, minor) = (10.0, 2.0);
    let ring = torus(&Frame::WORLD, major, minor, "ring").unwrap();
    for degrees in [0.0f64, 35.0, 160.0] {
        let x = Frame::WORLD.radial(degrees.to_radians());
        let at = Frame::new(Vec3::new(0.0, 0.0, -9.0), Vec3::Z, x).unwrap();
        let disc = cylinder(&at, major + minor, 1.0, "disc").unwrap();
        let pieces = scene(&[&ring, &disc], -Vec3::Z, CHORD, false).unwrap();
        let shown = pieces.iter().filter(|p| p.body == 1 && p.visible).count();
        assert_eq!(shown, 0, "disc turned {degrees} degrees");
        assert!(pieces.iter().any(|p| p.body == 1));
    }
}

#[test]
fn a_ring_torus_seen_square_to_its_axis_hides_the_inner_halves_of_its_tube() {
    assert_seen_square_to_its_axis(&Frame::WORLD, 10.0, 2.0, Vec3::X);
    assert_seen_square_to_its_axis(&Frame::WORLD, 10.0, 2.0, Frame::WORLD.radial(0.3));
}

#[test]
fn a_ring_torus_off_the_world_frame_draws_its_outlines_in_its_own_frame() {
    let frame = Frame::new(
        Point3::new(3.0, -2.0, 5.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::X,
    )
    .unwrap();
    assert_seen_along_its_axis(&frame, 6.0, 1.5, frame.z);
    assert_seen_square_to_its_axis(&frame, 6.0, 1.5, frame.radial(0.3));
    assert_seen_obliquely(&frame, 6.0, 1.5, frame.radial(0.3) - frame.z * 2.0);
}

fn below_the_world_plane(degrees: f64) -> Vec3 {
    let tilt = degrees.to_radians();
    Vec3::new(0.0, tilt.cos(), -tilt.sin())
}

#[test]
fn a_ring_torus_seen_obliquely_draws_both_branches_of_its_outline() {
    let (major, minor) = (10.0, 2.0);
    assert_seen_obliquely(&Frame::WORLD, major, minor, below_the_world_plane(30.0));
    let d = below_the_world_plane(20.0);
    let lines = assert_seen_obliquely(&Frame::WORLD, major, minor, d);
    let cusp = cusp_angle(major, minor, d);
    for u in [-cusp, cusp, PI - cusp, PI + cusp] {
        let [_, inner] = grazing_points(&Frame::WORLD, major, minor, d, u);
        assert!(ends_at(&lines, inner), "{inner:?} is not a stroke's end");
    }

    let ring = torus(&Frame::WORLD, major, minor, "ring").unwrap();
    assert!(check(&ring).is_empty());
    let pieces = scene(&[&ring], d, CHORD, false).unwrap();
    assert!(!pieces.is_empty());
    assert!(pieces.iter().all(|p| matches!(p.source, Source::Outline(_))
        && p.kind == Kind::Outline
        && p.points.len() >= 2
        && p.curve.is_none()));
    let (seen, hidden): (Vec<_>, Vec<_>) = pieces.into_iter().partition(|p| p.visible);
    let legacy = hidden_lines(&ring, d, CHORD).unwrap();
    assert_eq!(
        seen.into_iter().map(|p| p.points).collect::<Vec<_>>(),
        legacy.visible
    );
    assert_eq!(
        hidden.into_iter().map(|p| p.points).collect::<Vec<_>>(),
        legacy.hidden
    );
}

#[test]
fn a_bar_crossing_a_torus_outline_beside_a_cusp_hides_it_from_there() {
    let major = 10.0;
    for (minor, degrees) in [(2.0, 20.0), (7.0, 50.0)] {
        let d = below_the_world_plane(degrees);
        let u = -cusp_angle(major, minor, d) - 1e-3;
        let [_, crossing] = grazing_points(&Frame::WORLD, major, minor, d, u);
        // Seen along d, the bar's lower edge passes over the crossing and the bar covers the inner
        // branch from there to the cusp.
        let in_front = Frame::new(crossing - d * 30.0 + Vec3::X, d, -Vec3::X).unwrap();
        let mut scene = torus(&Frame::WORLD, major, minor, "ring").unwrap();
        scene.append(&block(&in_front, Vec3::new(2.0, 1.0, 1.0), "bar").unwrap());
        let drawing = hidden_lines(&scene, d, CHORD).unwrap();
        assert!(ends_at(&drawing.visible, crossing), "{degrees}°");
        assert!(ends_at(&drawing.hidden, crossing), "{degrees}°");
    }
}

#[test]
fn a_view_just_outside_aligned_draws_what_one_just_inside_draws_with_about_as_many_points() {
    let ring = torus(&Frame::WORLD, 10.0, 2.0, "ring").unwrap();
    let views = |tilt: f64| {
        [
            Vec3::new(tilt.sin(), 0.0, -tilt.cos()),
            Vec3::new(tilt.cos(), 0.0, tilt.sin()),
        ]
    };
    let points = |drawing: &Drawing| -> usize {
        drawing
            .visible
            .iter()
            .chain(&drawing.hidden)
            .map(Vec::len)
            .sum()
    };
    for (inside, outside) in views(0.5 * tol::ANGULAR)
        .into_iter()
        .zip(views(2.0 * tol::ANGULAR))
    {
        let [inside, outside] = [inside, outside].map(|d| hidden_lines(&ring, d, CHORD).unwrap());
        for (a, b) in [
            (&inside.visible, &outside.visible),
            (&inside.hidden, &outside.hidden),
            (&outside.visible, &inside.visible),
            (&outside.hidden, &inside.hidden),
        ] {
            for p in a.iter().flatten() {
                assert!(distance(b, *p) <= CHORD, "{p:?} is drawn on one side only");
            }
        }
        assert!(2 * points(&outside) <= 3 * points(&inside));
    }
}

/// The solid torus about `frame` whose tube reaches the axis or passes it.
fn dimpled(frame: &Frame, major: f64, minor: f64) -> Brep {
    if major == minor {
        horn_torus(frame, major, "tyre").unwrap()
    } else {
        spindle_torus(frame, major, minor, "tyre").unwrap()
    }
}

/// Tubes as wide as their centre circle, and wider.
const DIMPLED: [(f64, f64); 3] = [(3.0, 3.0), (2.0, 3.0), (0.5, 4.0)];

fn tilted() -> Frame {
    let origin = Point3::new(3.0, -2.0, 5.0);
    Frame::new(origin, Vec3::new(1.0, 2.0, 3.0), Vec3::X).unwrap()
}

#[test]
fn a_torus_that_reaches_its_axis_seen_along_it_draws_its_outer_rim() {
    for (major, minor) in DIMPLED {
        for frame in [Frame::WORLD, tilted()] {
            let drawing = hidden_lines(&dimpled(&frame, major, minor), frame.z, CHORD).unwrap();
            let rim = Arc::circle(frame.origin, frame.x, frame.y, major + minor);
            assert_drawn(&drawing.visible, &[rim]);
            assert!(drawing.hidden.is_empty(), "{:?}", drawing.hidden);
        }
    }
}

#[test]
fn a_torus_that_reaches_its_axis_seen_square_to_it_hides_the_sides_of_its_dimples() {
    for (major, minor) in DIMPLED {
        for (frame, turn) in [(Frame::WORLD, 0.0), (Frame::WORLD, 0.3), (tilted(), 1.2)] {
            let d = frame.radial(turn);
            let drawing = hidden_lines(&dimpled(&frame, major, minor), d, CHORD).unwrap();
            let across = frame.z.cross(d).unit().unwrap();
            let (mut seen, mut unseen) = (Vec::new(), Vec::new());
            for up in [-1.0, 1.0] {
                let top = frame.origin + frame.z * (up * minor);
                seen.push(Arc::circle(top, frame.x, frame.y, major));
                for side in [-1.0, 1.0] {
                    // From the tube's top: down its outside to its widest, and inward to the axis.
                    let quarter = |outward: f64, sweep: f64| Arc {
                        centre: frame.origin + across * (side * major),
                        x: frame.z * up,
                        y: across * (side * outward),
                        radius: minor,
                        sweep,
                    };
                    seen.push(quarter(1.0, FRAC_PI_2));
                    unseen.push(quarter(-1.0, (major / minor).asin()));
                }
            }
            assert_drawn(&drawing.visible, &seen);
            assert_drawn(&drawing.hidden, &unseen);
        }
    }
}

#[test]
fn a_torus_that_reaches_its_axis_seen_obliquely_draws_the_outline_of_its_outer_sheet() {
    for (major, minor) in DIMPLED {
        for (frame, degrees) in [(Frame::WORLD, 20.0), (Frame::WORLD, 50.0), (tilted(), 80.0)] {
            let d = frame.dir_to_world(below_the_world_plane(degrees));
            let drawing = hidden_lines(&dimpled(&frame, major, minor), d, CHORD).unwrap();
            let lines = [drawing.visible, drawing.hidden].concat();
            for p in lines.iter().flatten() {
                let local = frame.to_local(*p);
                let rho = local.x.hypot(local.y);
                assert!(((rho - major).hypot(local.z) - minor).abs() <= tol::LINEAR);
            }
            for k in 0..64 {
                let u = TAU * f64::from(k) / 64.0;
                for p in grazing_points(&frame, major, minor, d, u) {
                    // Past the axis the tube is inside the solid.
                    let out = (p - frame.origin).dot(frame.radial(u));
                    let gap = distance(&lines, p);
                    assert!(
                        out < CHORD || gap <= CHORD,
                        "{major} {minor} {degrees}: {p:?}"
                    );
                    assert!(
                        out > -3.0 * CHORD || gap > CHORD,
                        "{major} {minor}: {p:?} is inside"
                    );
                }
            }
        }
    }
}

#[test]
fn a_post_whose_dome_turns_an_arc_centred_just_off_its_axis_draws_the_domes_outline() {
    // The dome runs up from the post's side at radius 3 to a small flat of radius 0.2.
    let (major, minor) = (1e-3, 5.0);
    let up = |x: f64| (minor * minor - (x - major) * (x - major)).sqrt();
    let angle = |x: f64| up(x).atan2(x - major);
    let (foot, rim, flat) = (-9.0, Vec2::new(3.0, up(3.0)), Vec2::new(0.2, up(0.2)));
    let at = Vec2::new;
    let half = Profile::outline(vec![
        NamedSegment::line(at(0.0, foot), at(3.0, foot), "foot"),
        NamedSegment::line(at(3.0, foot), rim, "side"),
        NamedSegment::arc(
            at(major, 0.0),
            minor,
            angle(3.0),
            angle(0.2) - angle(3.0),
            "dome",
        ),
        NamedSegment::line(flat, at(0.0, flat.y), "flat"),
        NamedSegment::line(at(0.0, flat.y), at(0.0, foot), "axis"),
    ]);
    let upright = Frame::new(Point3::ZERO, -Vec3::Y, Vec3::X).unwrap();
    let post = revolve(&half, &upright, Point3::ZERO, Vec3::Z, TAU, "post").unwrap();
    let dome = |piece: &&Piece| match piece.source {
        Source::Outline(f) => matches!(post.face(f).surface, Surface::Torus(_)),
        _ => false,
    };

    let pieces = scene(&[&post], Vec3::Y, CHORD, false).unwrap();
    let lines: Vec<_> = pieces
        .iter()
        .filter(dome)
        .map(|p| p.points.clone())
        .collect();
    assert!(pieces.iter().filter(dome).all(|p| p.visible));
    let sides = [-1.0, 1.0].map(|side| Arc {
        centre: Vec3::X * (side * major),
        x: Vec3::X * (side * angle(3.0).cos()) + Vec3::Z * angle(3.0).sin(),
        y: Vec3::X * (side * -angle(3.0).sin()) + Vec3::Z * angle(3.0).cos(),
        radius: minor,
        sweep: angle(0.2) - angle(3.0),
    });
    assert_drawn(&lines, &sides);

    // Seen from above, the line of sight grazes the dome across its back only, between two points
    // of its rim.
    let d = Vec3::new(-1.0, 1.0, -1.0).unit().unwrap();
    let pieces = scene(&[&post], d, CHORD, false).unwrap();
    let lines: Vec<_> = pieces
        .iter()
        .filter(dome)
        .map(|p| p.points.clone())
        .collect();
    assert_eq!(lines.len(), 1);
    assert!(pieces.iter().filter(dome).all(|p| p.visible));
    assert!(lines.iter().flatten().all(|p| p.z > rim.y - tol::LINEAR));
    let mut grazed = 0;
    for k in 0..720 {
        let u = TAU * f64::from(k) / 720.0;
        let [p, _] = grazing_points(&Frame::WORLD, major, minor, d, u);
        if p.z > rim.y {
            assert!(distance(&lines, p) <= CHORD, "{p:?} is not drawn");
            grazed += 1;
        }
    }
    // A line of sight down at the slope of a cube's diagonal grazes the tube at `tan v = √2 cos u`.
    let half_width = (angle(3.0).tan() / 2f64.sqrt()).acos();
    let expected = 2.0 * half_width * 720.0 / TAU;
    assert!((f64::from(grazed) - expected).abs() <= 1.0, "{grazed}");
}

#[test]
fn a_screw_seen_from_any_side_draws_both_generators_of_its_rod_and_head() {
    // A boolean leaves a round side's seam a rounding away from where its angle starts, and a
    // generator may lie on either.
    let head = cylinder(&Frame::WORLD, 9.0, 5.0, "head").unwrap();
    let up = Frame::new(Vec3::new(0.0, 0.0, 5.0), Vec3::Z, Vec3::X).unwrap();
    let screw = union(&head, &cylinder(&up, 5.0, 20.0, "rod").unwrap()).unwrap();
    for quarters in 0..4 {
        let d = Frame::WORLD.radial(f64::from(quarters) * FRAC_PI_2);
        let across = Vec3::Z.cross(d);
        let drawing = hidden_lines(&screw, d, CHORD).unwrap();
        for (radius, from, to) in [(9.0, 0.0, 5.0), (5.0, 5.0, 25.0)] {
            for side in [-1.0, 1.0] {
                let at = |z: f64| across * (side * radius) + Vec3::Z * z;
                let is_whole = |line: &Vec<Point3>| {
                    let (a, z) = (line[0], line[line.len() - 1]);
                    let near = |p: Point3, q: Point3| p.dist(q) <= tol::LINEAR;
                    near(a, at(from)) && near(z, at(to)) || near(a, at(to)) && near(z, at(from))
                };
                let drawn = drawing.visible.iter().filter(|line| is_whole(line)).count();
                assert_eq!(drawn, 1, "{quarters} {radius} {side}");
            }
        }
    }
}

fn filleted_can() -> Brep {
    let can = cylinder(&Frame::WORLD, 10.0, 10.0, "can").unwrap();
    fillet(&can, &[("can.side", "can.end")], 2.0, "round").unwrap()
}

fn at_height(lines: &[Vec<Point3>], z: f64) -> Vec<Vec<Point3>> {
    lines
        .iter()
        .filter(|line| line.iter().all(|p| (p.z - z).abs() <= tol::LINEAR))
        .cloned()
        .collect()
}

#[test]
fn a_filleted_can_seen_from_the_side_draws_its_round_and_its_top() {
    let drawing = hidden_lines(&filleted_can(), Vec3::Y, CHORD).unwrap();
    let right = Arc {
        centre: Point3::new(8.0, 0.0, 8.0),
        x: Vec3::X,
        y: Vec3::Z,
        radius: 2.0,
        sweep: FRAC_PI_2,
    };
    let left = Arc {
        centre: Point3::new(-8.0, 0.0, 8.0),
        x: Vec3::Z,
        y: -Vec3::X,
        ..right
    };
    assert_covered(&drawing.visible, &[right, left]);
    // One stroke, seen along Y as the line from (-8, 0, 10) to (8, 0, 10): the top's edge with the
    // round, not also the round's outline along it.
    let top = at_height(&drawing.visible, 10.0);
    assert_eq!(top.len(), 1, "{top:?}");
    assert_drawn(
        &top,
        &[Arc::circle(
            Point3::new(0.0, 0.0, 10.0),
            Vec3::X,
            Vec3::Y,
            8.0,
        )],
    );
    assert!(at_height(&drawing.hidden, 10.0).is_empty());
}

#[test]
fn a_filleted_can_seen_from_above_draws_the_rim_of_its_round_once() {
    let drawing = hidden_lines(&filleted_can(), -Vec3::Z, CHORD).unwrap();
    assert!(at_height(&drawing.visible, 10.0).is_empty());
    assert!(at_height(&drawing.hidden, 10.0).is_empty());
    let rim = at_height(&drawing.visible, 8.0);
    assert_eq!(rim.len(), 1, "{rim:?}");
    assert_drawn(
        &rim,
        &[Arc::circle(
            Point3::new(0.0, 0.0, 8.0),
            Vec3::X,
            Vec3::Y,
            10.0,
        )],
    );
}

#[test]
fn a_filleted_can_seen_obliquely_draws_the_outline_of_its_round() {
    let d = below_the_world_plane(30.0);
    let drawing = hidden_lines(&filleted_can(), d, CHORD).unwrap();
    let spine = Frame::WORLD.translated(Vec3::Z * 8.0);
    // From (10, 0, 8) over (0, 9, 8 + √3) to (−10, 0, 8).
    for k in 0..=32 {
        let u = PI * f64::from(k) / 32.0;
        let [outer, _] = grazing_points(&spine, 8.0, 2.0, d, u);
        assert!(
            distance(&drawing.visible, outer) <= CHORD,
            "{outer:?} is not drawn"
        );
    }
}

fn filleted_boss() -> Brep {
    let plate = cylinder(&Frame::WORLD, 20.0, 5.0, "plate").unwrap();
    let boss_frame = Frame::new(Point3::new(0.0, 0.0, 5.0), Vec3::Z, Vec3::X).unwrap();
    let boss = cylinder(&boss_frame, 8.0, 10.0, "boss").unwrap();
    let body = union(&plate, &boss).unwrap();
    fillet(&body, &[("plate.end", "boss.side")], 2.0, "round").unwrap()
}

#[test]
fn a_concave_round_seen_from_the_side_draws_its_tube_arcs() {
    let rounded = filleted_boss();
    assert!(rounded.face_ids().any(|f| {
        let face = rounded.face(f);
        face.reversed && matches!(face.surface, Surface::Torus(_))
    }));
    let drawing = hidden_lines(&rounded, Vec3::Y, CHORD).unwrap();
    let right = Arc {
        centre: Point3::new(10.0, 0.0, 7.0),
        x: -Vec3::X,
        y: -Vec3::Z,
        radius: 2.0,
        sweep: FRAC_PI_2,
    };
    let left = Arc {
        centre: Point3::new(-10.0, 0.0, 7.0),
        x: -Vec3::Z,
        y: Vec3::X,
        ..right
    };
    assert_covered(&drawing.visible, &[right, left]);
}

#[test]
fn a_concave_round_seen_obliquely_draws_its_outline() {
    let d = below_the_world_plane(30.0);
    let drawing = hidden_lines(&filleted_boss(), d, CHORD).unwrap();
    let lines = [drawing.visible, drawing.hidden].concat();
    let spine = Frame::WORLD.translated(Vec3::Z * 7.0);
    // The round is the quarter of the tube inside and below the spine, where the inner branch runs
    // from u = 0 to π.
    for k in 1..32 {
        let u = PI * f64::from(k) / 32.0;
        let [_, inner] = grazing_points(&spine, 10.0, 2.0, d, u);
        assert!(distance(&lines, inner) <= CHORD, "{inner:?} is not drawn");
    }
}

#[test]
fn an_edge_along_part_of_a_generator_leaves_the_rest_of_it_drawn() {
    let can = cylinder(&Frame::WORLD, 10.0, 10.0, "can").unwrap();
    let lug_frame = Frame::new(Point3::new(0.0, -5.0, 4.0), Vec3::Z, Vec3::X).unwrap();
    let lug = block(&lug_frame, Vec3::new(12.0, 5.0, 2.0), "lug").unwrap();
    let drawing = hidden_lines(&union(&can, &lug).unwrap(), Vec3::Y, CHORD).unwrap();
    for z in [0.0, 2.0, 4.0, 6.0, 8.0, 10.0] {
        let p = Point3::new(10.0, 0.0, z);
        assert!(
            distance(&drawing.visible, p) <= tol::LINEAR,
            "{p:?} is not drawn"
        );
    }
}

#[test]
fn a_smooth_edge_seen_end_on_is_not_drawn() {
    let plate = block(&Frame::WORLD, Vec3::new(20.0, 20.0, 10.0), "box").unwrap();
    let corners = [
        ("box.u_min", "box.v_min"),
        ("box.v_min", "box.u_max"),
        ("box.u_max", "box.v_max"),
        ("box.v_max", "box.u_min"),
    ];
    let rounded = fillet(&plate, &corners, 2.0, "round").unwrap();
    let drawing = hidden_lines(&rounded, -Vec3::Z, CHORD).unwrap();
    for line in drawing.visible.iter().chain(&drawing.hidden) {
        let a = line[0];
        let reach = line
            .iter()
            .map(|p| (p.x - a.x).hypot(p.y - a.y))
            .fold(0.0, f64::max);
        assert!(reach > CHORD, "{line:?}");
    }
}

fn revolved(segments: Vec<NamedSegment>) -> Brep {
    let sketch = Frame::new(Point3::ZERO, -Vec3::Y, Vec3::X).unwrap();
    let profile = Profile::outline(segments);
    let body = revolve(&profile, &sketch, Point3::ZERO, Vec3::Z, TAU, "part").unwrap();
    assert!(check(&body).is_empty());
    body
}

fn assert_only_two_edges(body: &Brep, direction: Vec3) {
    let mut edges: Vec<_> = scene(&[body], direction, CHORD, false)
        .unwrap()
        .into_iter()
        .map(|piece| match piece.source {
            Source::Edge(edge) => edge,
            source => panic!("unexpected {source:?}"),
        })
        .collect();
    edges.sort_unstable();
    edges.dedup();
    assert_eq!(edges.len(), 2);
}

fn barrel() -> Brep {
    let [a, b, c, d] =
        [(0.0, 0.0), (3.0, 0.0), (3.0, 6.0), (0.0, 6.0)].map(|(x, y)| Vec2::new(x, y));
    revolved(vec![
        NamedSegment::line(a, b, "bottom"),
        NamedSegment::new(
            bezier(vec![b, Vec2::new(6.0, 3.0), c], vec![1.0; 3]),
            "wall",
        ),
        NamedSegment::line(c, d, "top"),
        NamedSegment::line(d, a, "axis"),
    ])
}

fn points(drawing: &Drawing) -> usize {
    drawing
        .visible
        .iter()
        .chain(&drawing.hidden)
        .map(Vec::len)
        .sum()
}

fn assert_draws_alike(a: &Drawing, b: &Drawing) {
    for (from, to) in [
        (&a.visible, &b.visible),
        (&a.hidden, &b.hidden),
        (&b.visible, &a.visible),
        (&b.hidden, &a.hidden),
    ] {
        for p in from.iter().flatten() {
            assert!(distance(to, *p) <= CHORD, "{p:?} is drawn in one only");
        }
    }
}

#[test]
fn a_revolved_barrel_draws_near_its_aligned_views_what_it_draws_on_them() {
    let body = barrel();
    let meridians = |view, radial| {
        let drawing = hidden_lines(&body, view, CHORD).unwrap();
        for side in [-1.0, 1.0] {
            for k in 0..=12 {
                let z = 0.5 * f64::from(k);
                let p = radial * (side * (3.0 + z - z * z / 6.0)) + Vec3::Z * z;
                assert!(distance(&drawing.visible, p) <= CHORD, "{p:?} is not drawn");
            }
        }
    };
    // r = 3 + 6t − 6t² turns at t = 1/2, where z = 6t = 3.
    let widest = Arc::circle(Vec3::Z * 3.0, Vec3::X, Vec3::Y, 4.5);
    for k in [0.0, 0.5, 1.0] {
        let (sin, cos) = (k * tol::ANGULAR).sin_cos();
        let axial = hidden_lines(&body, Vec3::new(sin, 0.0, -cos), CHORD).unwrap();
        assert_covered(&axial.visible, std::slice::from_ref(&widest));
        meridians(Vec3::new(0.0, cos, sin), Vec3::X);
    }
    meridians(Vec3::X + Vec3::Y, (Vec3::X - Vec3::Y) / 2.0_f64.sqrt());

    let (sin, cos) = (2.0 * tol::ANGULAR).sin_cos();
    for (aligned, tilted) in [
        (-Vec3::Z, Vec3::new(sin, 0.0, -cos)),
        (Vec3::Y, Vec3::new(0.0, cos, sin)),
    ] {
        let [aligned, tilted] = [aligned, tilted].map(|d| hidden_lines(&body, d, CHORD).unwrap());
        assert_draws_alike(&aligned, &tilted);
        assert!(2 * points(&tilted) <= 3 * points(&aligned));
    }

    let slot = checked_block(
        Vec3::new(3.3, -0.2, 0.85),
        Vec3::new(2.0, 0.4, 0.05),
        "slot",
    );
    let cut = difference(&body, &slot).unwrap();
    assert!(check(&cut).is_empty());
    let mut spans: Vec<_> = scene(&[&cut], Vec3::Y, CHORD, false)
        .unwrap()
        .into_iter()
        .filter(|p| matches!(p.source, Source::Outline(_)) && p.points[0].x > 0.0)
        .map(|p| {
            assert!(p.visible);
            let (a, b) = (p.points[0].z, p.points.last().unwrap().z);
            (a.min(b), a.max(b))
        })
        .collect();
    spans.sort_by(|a, b| a.0.total_cmp(&b.0));
    assert_eq!(spans.len(), 2, "{spans:?}");
    for ((a, b), (lo, hi)) in spans.into_iter().zip([(0.0, 0.85), (0.9, 6.0)]) {
        assert!(
            (a - lo).abs() <= tol::LINEAR && (b - hi).abs() <= tol::LINEAR,
            "{a} to {b}"
        );
    }
}

fn outline_lines(body: &Brep, direction: Vec3) -> Vec<Vec<Point3>> {
    scene(&[body], direction, CHORD, false)
        .unwrap()
        .into_iter()
        .filter(|piece| matches!(piece.source, Source::Outline(_)))
        .map(|piece| piece.points)
        .collect()
}

#[test]
fn a_revolved_barrel_seen_obliquely_draws_its_outline() {
    let lines = outline_lines(&barrel(), Vec3::new(-1.0, 1.0, -1.0));
    // Along (−1, 1, −1), z′ c(u) = r′ d_z for r = 3 + 6t − 6t², z = 6t gives
    // sin(u − π/4) = (2t − 1)/√2.
    let radius = |t: f64| 3.0 + 6.0 * t - 6.0 * t * t;
    for p in lines.iter().flatten() {
        let t = p.z / 6.0;
        let u = p.y.atan2(p.x);
        assert!((p.x.hypot(p.y) - radius(t)).abs() <= 1e-9, "{p:?}");
        assert!(
            ((u - PI / 4.0).sin() - (2.0 * t - 1.0) / 2.0_f64.sqrt()).abs() <= 1e-9,
            "{p:?}"
        );
    }
    for k in 0..=12 {
        let t = f64::from(k) / 12.0;
        let turn = ((2.0 * t - 1.0) / 2.0_f64.sqrt()).asin();
        for u in [PI / 4.0 + turn, 5.0 * PI / 4.0 - turn] {
            let p = Point3::new(radius(t) * u.cos(), radius(t) * u.sin(), 6.0 * t);
            assert!(distance(&lines, p) <= CHORD, "{p:?} is not drawn");
        }
    }
    let widest = 4.5 / 2.0_f64.sqrt();
    for p in [
        Point3::new(widest, widest, 3.0),
        Point3::new(-widest, -widest, 3.0),
    ] {
        assert!(distance(&lines, p) <= CHORD, "{p:?} is not drawn");
    }
}

#[test]
fn a_revolved_wall_seen_near_its_axis_draws_its_outline_through_a_short_inflection() {
    // The wall r = 3 − 1.8x + 80x³ at height z = 6x + 1.2, x from −0.2 to 0.11, seen 0.3 rad off
    // its axis: its normal (cos u, sin u, −r′/6) is square to the view where cos u =
    // −r′/(6 tan 0.3). The outline turns round the axis faster than it runs along the wall but
    // within about 0.002 of the inflection at x = 0.
    let (x0, x1) = (-0.2, 0.11);
    let radius = |x: f64| 3.0 - 1.8 * x + 80.0 * x.powi(3);
    let slope = |x: f64| -1.8 + 240.0 * x * x;
    let at = |x: f64| Vec2::new(radius(x), 6.0 * x + 1.2);
    let step = (x1 - x0) / 3.0;
    let ctrl = [
        at(x0),
        at(x0) + Vec2::new(slope(x0), 6.0) * step,
        at(x1) - Vec2::new(slope(x1), 6.0) * step,
        at(x1),
    ];
    let wall = spline(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], &ctrl);
    let (foot, top) = (Vec2::ZERO, Vec2::new(0.0, at(x1).y));
    let body = revolved(vec![
        NamedSegment::line(foot, at(x0), "bottom"),
        NamedSegment::new(wall, "wall"),
        NamedSegment::line(at(x1), top, "top"),
        NamedSegment::line(top, foot, "axis"),
    ]);
    let tilt = 0.3_f64;
    let d = Vec3::new(tilt.sin(), 0.0, -tilt.cos());
    let lines = outline_lines(&body, d);
    let cosine = |x: f64| -slope(x) / (6.0 * tilt.tan());
    for p in lines.iter().flatten() {
        let x = (p.z - 1.2) / 6.0;
        assert!((p.x.hypot(p.y) - radius(x)).abs() <= 1e-9, "{p:?}");
        let u = p.y.atan2(p.x);
        assert!((u.cos() - cosine(x)).abs() <= 1e-9, "{p:?}");
    }
    for k in 0..=100 {
        let x = x0 + (x1 - x0) * f64::from(k) / 100.0;
        if cosine(x).abs() >= 1.0 {
            continue;
        }
        for u in [cosine(x).acos(), -cosine(x).acos()] {
            let p = Point3::new(radius(x) * u.cos(), radius(x) * u.sin(), 6.0 * x + 1.2);
            assert!(distance(&lines, p) <= CHORD, "{p:?} is not drawn");
        }
    }
}

/// A smooth loft through circles of radius 2, 3 and 2 on z = 0, 5 and 10: its side is one spline
/// face, every point of which lies at radius `2 + 0.4z − 0.04z²`.
fn lofted_barrel() -> Brep {
    let sections: Vec<Section> = [(2.0, 0.0), (3.0, 5.0), (2.0, 10.0)]
        .into_iter()
        .map(|(radius, z)| {
            let frame = Frame::WORLD.translated(Vec3::Z * z);
            Section::new(Profile::circle(Vec2::ZERO, 2.0 * radius), frame)
        })
        .collect();
    let body = loft(&sections, false, "loft").unwrap();
    assert!(check(&body).is_empty());
    let splines = body
        .face_ids()
        .filter(|&f| matches!(body.face(f).surface, Surface::Nurbs(_)))
        .count();
    assert_eq!(splines, 1);
    body
}

fn loft_radius(z: f64) -> f64 {
    2.0 + 0.4 * z - 0.04 * z * z
}

#[test]
fn a_lofted_spline_face_draws_its_outline_from_the_side_and_from_above() {
    let body = lofted_barrel();
    let side = outline_lines(&body, -Vec3::Y);
    for p in side.iter().flatten() {
        assert!(p.y.abs() <= 1e-9, "{p:?}");
        assert!((p.x.abs() - loft_radius(p.z)).abs() <= 1e-9, "{p:?}");
    }
    for k in 0..=20 {
        let z = 0.5 * f64::from(k);
        for side_x in [-1.0, 1.0] {
            let p = Point3::new(side_x * loft_radius(z), 0.0, z);
            assert!(distance(&side, p) <= CHORD, "{p:?} is not drawn");
        }
    }

    let pieces = scene(&[&body], -Vec3::Z, CHORD, false).unwrap();
    let above: Vec<_> = pieces
        .iter()
        .filter(|piece| matches!(piece.source, Source::Outline(_)))
        .collect();
    assert!(!above.is_empty());
    for piece in &above {
        assert!(piece.visible && piece.kind == Kind::Outline && piece.curve.is_none());
        for p in &piece.points {
            assert!((p.z - 5.0).abs() <= 1e-9, "{p:?}");
            assert!((p.x.hypot(p.y) - 3.0).abs() <= 1e-9, "{p:?}");
        }
    }
    let lines: Vec<_> = above.iter().map(|piece| piece.points.clone()).collect();
    assert_covered(&lines, &[Arc::circle(Vec3::Z * 5.0, Vec3::X, Vec3::Y, 3.0)]);
}

#[test]
fn a_lofted_spline_face_seen_obliquely_draws_where_it_grazes_the_view() {
    let d = Vec3::new(-1.0, 1.0, -1.0).unit().unwrap();
    let lines = outline_lines(&lofted_barrel(), d);
    // The face is the turn of r(z) about z, with normal along (cos u, sin u, −r′(z)).
    for p in lines.iter().flatten() {
        let radius = p.x.hypot(p.y);
        assert!((radius - loft_radius(p.z)).abs() <= 1e-9, "{p:?}");
        let normal = Vec3::new(p.x / radius, p.y / radius, 0.08 * p.z - 0.4)
            .unit()
            .unwrap();
        assert!(normal.dot(d).abs() < 1e-9, "{p:?}");
    }
    // cos(u − 3π/4) = d_z·r′ / √(d_x² + d_y²) = −r′/√2.
    for k in 0..=20 {
        let z = 0.5 * f64::from(k);
        let spread = (-(0.4 - 0.08 * z) / 2.0_f64.sqrt()).acos();
        for u in [0.75 * PI - spread, 0.75 * PI + spread] {
            let p = Point3::new(loft_radius(z) * u.cos(), loft_radius(z) * u.sin(), z);
            assert!(distance(&lines, p) <= CHORD, "{p:?} is not drawn");
        }
    }
}

/// A tube through circles of radius 4, 6 and 4 on z = 0, 5 and 10, each cut flat across to leave an
/// arc of `sweeps` degrees about x. The arcs' side is one spline face, cut in two by a knot at y = 0,
/// along which it runs smoothly at the arcs and has a slight crease between them.
fn creased_tube(sweeps: [f64; 3]) -> Brep {
    let arc = |radius: f64, z: f64, sweep: f64| {
        let frame = Frame::WORLD.translated(Vec3::Z * z);
        (frame, radius, sweep)
    };
    let arcs = [
        arc(4.0, 0.0, sweeps[0]),
        arc(6.0, 5.0, sweeps[1]),
        arc(4.0, 10.0, sweeps[2]),
    ];
    creased::creased_tube(arcs, 0.5, "tube")
}

#[test]
fn a_spline_face_draws_its_outline_along_a_crease_in_its_plane_of_symmetry() {
    // On y = 0 every section's control point weighs the same and the middle section lies halfway,
    // so the crease runs along the parabola x = 4 + 0.8z − 0.08z².
    let crease: Vec<Point3> = (0..=100)
        .map(|k| 0.1 * f64::from(k))
        .map(|z| Point3::new(4.0 + 0.8 * z - 0.08 * z * z, 0.0, z))
        .collect();
    // It points outwards on the first tube, where it is the whole outline.
    let drawing = hidden_lines(&creased_tube([150.0, 120.0, 150.0]), Vec3::Y, CHORD).unwrap();
    for &p in &crease {
        assert!(distance(&drawing.visible, p) <= CHORD, "{p:?} is not drawn");
    }
    let lines = outline_lines(&creased_tube([150.0, 120.0, 150.0]), Vec3::Y);
    let drawn: f64 = lines.iter().map(|line| polyline_length(line)).sum();
    let length = (0.8 * 1.64_f64.sqrt() + 0.8_f64.asinh()) / 0.16;
    assert!((drawn - length).abs() <= CHORD, "{drawn}, not {length}");
    // It points inwards on the second, where the wall hides it between two folds that are seen.
    let drawing = hidden_lines(&creased_tube([120.0, 150.0, 120.0]), Vec3::Y, CHORD).unwrap();
    for &p in &crease {
        assert!(distance(&drawing.hidden, p) <= CHORD, "{p:?} is not hidden");
    }
}

#[test]
fn a_lofted_linear_spline_draws_its_outline_along_its_corner() {
    // The roof's ridge is straight between the ruled sections, at the corner of their top edge.
    for slope in [0.1, 3.0, 4.9] {
        let section = |z: f64| {
            let top = [(5.0, 0.0), (0.0, slope), (-5.0, 0.0)].map(|(x, y)| Vec3::new(x, y, 0.0));
            let top = BSpline::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0], top.into()).unwrap();
            let corners = [(-5.0, 0.0), (-5.0, -3.0), (5.0, -3.0), (5.0, 0.0)];
            let corners = corners.map(|(x, y)| Vec2::new(x, y));
            let mut sides = vec![NamedSegment::new(
                Segment::Spline {
                    curve: top,
                    reversed: false,
                },
                "roof",
            )];
            sides.extend(
                corners
                    .windows(2)
                    .map(|w| NamedSegment::line(w[0], w[1], "wall")),
            );
            Section::new(
                Profile::outline(sides),
                Frame::WORLD.translated(Vec3::Z * z),
            )
        };
        let roof = loft(&[section(0.0), section(10.0)], true, "roof").unwrap();
        for tilt in [0.0, 1e-6, 0.01] {
            let lines = outline_lines(&roof, Vec3::new(1.0, tilt, 0.0));
            let drawn: f64 = lines.iter().map(|line| polyline_length(line)).sum();
            assert!((drawn - 10.0).abs() <= 1e-6, "{slope}, {tilt}: {drawn}");
            for z in [0.0, 5.0, 10.0] {
                let gap = distance(&lines, Point3::new(0.0, slope, z));
                assert!(gap <= 1e-6, "{slope}, {tilt}: {gap}");
            }
        }
    }
}

#[test]
fn an_outline_along_a_crease_stops_at_a_small_hole() {
    // The crease passes the hole's middle at z = 2.5, where x = 5.5, and its edge 0.1 away.
    let across = Frame::new(Point3::new(4.5, 0.0, 2.5), Vec3::X, Vec3::Y).unwrap();
    let hole = cylinder(&across, 0.1, 2.0, "hole").unwrap();
    let body = difference(&creased_tube([150.0, 120.0, 150.0]), &hole).unwrap();
    let lines = outline_lines(&body, Vec3::Y);
    for (z, drawn) in [(2.35, true), (2.5, false), (2.65, true)] {
        let p = Point3::new(4.0 + 0.8 * z - 0.08 * z * z, 0.0, z);
        assert_eq!(distance(&lines, p) <= CHORD, drawn, "{p:?}");
    }
}

#[test]
fn a_creased_spline_face_draws_its_whole_outline_from_views_beside_its_plane_of_symmetry() {
    for sweeps in [[150.0, 120.0, 150.0], [120.0, 140.0, 160.0]] {
        let body = creased_tube(sweeps);
        let round = body.face_ids().find_map(|f| match &body.face(f).surface {
            Surface::Nurbs(n) if n.span_counts() == (2, 1) => Some(n),
            _ => None,
        });
        let round = round.unwrap();
        let knot = 0.5 * (round.domain().0.0 + round.domain().0.1);
        for tilt in [0.0, 1e-9, 1e-7, 1e-6, 1e-5, 1e-3, -3e-3, 1e-2, 0.1] {
            let d = Vec3::new(tilt, 1.0, 0.0).unit().unwrap();
            let lines = outline_lines(&body, d);
            let facing = |u: f64, v: f64| {
                let (_, su, sv) = round.d1(u, v);
                su.cross(sv).dot(d) > 0.0
            };
            for k in 1..40 {
                let v = f64::from(k) / 40.0;
                // The wall faces the viewer on one side of its outline and away on the other.
                let (mut from, mut to) = (knot - 0.3, knot + 0.3);
                assert_ne!(facing(from, v), facing(to, v));
                for _ in 0..60 {
                    let middle = 0.5 * (from + to);
                    if facing(middle, v) == facing(from, v) {
                        from = middle;
                    } else {
                        to = middle;
                    }
                }
                let p = round.eval(from, v);
                assert!(
                    distance(&lines, p) <= CHORD,
                    "{sweeps:?} tilted {tilt}: {p:?} is not drawn"
                );
            }
        }
    }
}

#[test]
fn a_spline_sheet_draws_its_outline_across_its_patches_and_along_their_crease() {
    // Two bilinear patches that meet at x = 0, over 0 ≤ y ≤ 10. With v = y / 10 the sheet's height
    // is 3 + (1 − 2v)·x/5 to the left and 3 + (1/2 − 2v)·x/5 to the right, so its normal is square
    // to (4, 1, 0) at v = 1/2 − x/40 and at v = 1/4 − x/40. Between y = 5 and y = 2.5 it leans one
    // way on the left of the crease and the other way on the right.
    let height = |x: f64, y: f64| 3.0 + (if x < 0.0 { 1.0 } else { 0.5 } - 0.2 * y) * x / 5.0;
    let at = |x: f64, y: f64| Point3::new(x, y, height(x, y));
    for scale in [0.1, 1.0, 100.0] {
        let ctrl = [-5.0, 0.0, 5.0]
            .into_iter()
            .flat_map(|x| [0.0, 10.0].map(|y| at(x, y) * scale))
            .collect();
        let knots = (vec![0.0, 0.0, 0.3, 1.0, 1.0], vec![0.0, 0.0, 1.0, 1.0]);
        let patch = NurbsSurface::new((1, 1), knots, (3, 2), ctrl, None).unwrap();
        let sheet = sheet::from_piece(&SewPiece::whole(patch, "roof").unwrap(), "roof").unwrap();
        let corners = [(-5.0, 6.25), (0.0, 5.0), (0.0, 2.5), (5.0, 1.25)];
        // Along y the height bends as a parabola, so the outline is not quite its corners' chords.
        let outline: Vec<Point3> = corners
            .windows(2)
            .flat_map(|w| {
                (0..=200).map(|k| {
                    let s = f64::from(k) / 200.0;
                    let (x, y) = (
                        w[0].0 + (w[1].0 - w[0].0) * s,
                        w[0].1 + (w[1].1 - w[0].1) * s,
                    );
                    at(x, y) * scale
                })
            })
            .collect();
        let chord = CHORD * scale;
        let lines: Vec<Vec<Point3>> = scene(&[&sheet], Vec3::new(4.0, 1.0, 0.0), chord, false)
            .unwrap()
            .into_iter()
            .filter(|piece| matches!(piece.source, Source::Outline(_)))
            .map(|piece| piece.points)
            .collect();
        for &p in &outline {
            assert!(distance(&lines, p) <= chord, "{p:?} is not drawn");
        }
        let drawn: f64 = lines.iter().map(|line| polyline_length(line)).sum();
        let length = polyline_length(&outline);
        assert!((drawn - length).abs() <= chord, "{drawn}, not {length}");
    }
}

/// A sheet with straight rulings 10 long along z over the points `at`, of degree 1 between the
/// knots `at` gives, with z along v, or along u if `turned`.
fn ruled_sheet(at: &[(f64, f64, f64)], turned: bool) -> Brep {
    let point = |i: usize, z: f64| Point3::new(at[i].1, at[i].2, z);
    let last = at.len() - 1;
    let mut knots = vec![at[0].0];
    knots.extend(at.iter().map(|p| p.0));
    knots.push(at[last].0);
    let rulings = vec![0.0, 0.0, 1.0, 1.0];
    let (knots, counts, ctrl) = if turned {
        let ctrl = [0.0, 10.0].map(|z| (0..=last).map(|i| point(i, z)).collect::<Vec<_>>());
        ((rulings, knots), (2, last + 1), ctrl.concat())
    } else {
        let ctrl = (0..=last).flat_map(|i| [0.0, 10.0].map(|z| point(i, z)));
        ((knots, rulings), (last + 1, 2), ctrl.collect())
    };
    let surface = NurbsSurface::new((1, 1), knots, counts, ctrl, None).unwrap();
    sheet::from_piece(&SewPiece::whole(surface, "wall").unwrap(), "wall").unwrap()
}

#[test]
fn a_closed_spline_face_draws_its_outline_beside_a_flat_wall_at_its_seam() {
    // A box's four walls in one face. Its seam lies halfway along the wall at x = 5, or at that
    // wall's corner with one more knot in the wall, and seen along y both side walls are edge on.
    let halfway = [
        (0.0, 5.0, 0.0),
        (0.2, 5.0, 3.0),
        (0.4, -5.0, 3.0),
        (0.6, -5.0, -3.0),
        (0.8, 5.0, -3.0),
        (1.0, 5.0, 0.0),
    ];
    let corner = [
        (0.0, 5.0, 3.0),
        (0.2, -5.0, 3.0),
        (0.4, -5.0, -3.0),
        (0.6, 5.0, -3.0),
        (0.8, 5.0, -1.0),
        (1.0, 5.0, 3.0),
    ];
    for walls in [halfway, corner] {
        for turned in [false, true] {
            let sheet = ruled_sheet(&walls, turned);
            // Views just off the walls, which count as along them: a ray along a wall takes long.
            for d in [Vec3::new(5e-7, 1.0, 0.0), Vec3::new(5e-7, -1.0, 0.0)] {
                let pieces = scene(&[&sheet], d, 1.0, false).unwrap();
                let sides = [-5.0, 5.0].map(|x| {
                    pieces
                        .iter()
                        .filter(|piece| matches!(piece.source, Source::Outline(_)))
                        .filter(|piece| (piece.points[0].x - x).abs() < 1e-6)
                        .map(|piece| polyline_length(&piece.points))
                        .sum::<f64>()
                });
                assert!(
                    sides.iter().all(|length| (length - 10.0).abs() < 1e-6),
                    "{walls:?} {turned} {d:?}: {sides:?}"
                );
            }
        }
    }
}

#[test]
fn a_wall_seen_edge_on_at_the_tangent_tolerance_draws_one_whole_outline() {
    // The view leaves the flat wall by the angle within which it counts as edge on, so rounding
    // decides on which side of it each part of the wall falls.
    let channel = ruled_sheet(
        &[
            (0.0, -2.0, 0.0),
            (1.0 / 3.0, 0.0, 2.0),
            (2.0 / 3.0, 0.0, 8.0),
            (1.0, -2.0, 10.0),
        ],
        false,
    );
    let round = FRAC_1_SQRT_2;
    let arch = [
        (-2.0, -2.0, 1.0),
        (-2.0, 0.0, round),
        (0.0, 0.0, 1.0),
        (2.0, 0.0, 1.0),
        (4.0, 0.0, 1.0),
        (6.0, 0.0, round),
        (6.0, -2.0, 1.0),
    ];
    let ctrl = arch
        .iter()
        .flat_map(|&(x, y, _)| [0.0, 10.0].map(|z| Point3::new(x, y, z)))
        .collect();
    let weights = arch.iter().flat_map(|&(_, _, w)| [w, w]).collect();
    let knots = (
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0],
        vec![0.0, 0.0, 1.0, 1.0],
    );
    let arch = NurbsSurface::new((2, 1), knots, (7, 2), ctrl, Some(weights)).unwrap();
    let arch = sheet::from_piece(&SewPiece::whole(arch, "arch").unwrap(), "arch").unwrap();
    for (sheet, along, across) in [(channel, Vec3::Y, Vec3::X), (arch, Vec3::X, Vec3::Y)] {
        for k in -4..=4 {
            for tilt in [1e-6, -1e-6].map(|t| t * (1.0 + f64::from(k) * 16.0 * f64::EPSILON)) {
                let lines = outline_lines(&sheet, along + across * tilt);
                let lengths: Vec<f64> = lines.iter().map(|line| polyline_length(line)).collect();
                assert!(
                    matches!(lengths[..], [length] if (length - 10.0).abs() < 1e-6),
                    "{along:?} tilted {tilt:e}: {lengths:?}"
                );
            }
        }
    }
}

#[test]
fn a_round_walls_outline_beside_a_knot_lies_where_its_normal_turns() {
    // A half round of radius 4 with a knot at y = 0. Seen `tilt` off y its outline is at
    // y = −4·sin(tilt), between the knot and the end of the band that counts as zero, or past it.
    let half = [
        (0.0, -4.0, 1.0),
        (4.0, -4.0, FRAC_1_SQRT_2),
        (4.0, 0.0, 1.0),
        (4.0, 4.0, FRAC_1_SQRT_2),
        (0.0, 4.0, 1.0),
    ];
    let ctrl = half
        .iter()
        .flat_map(|&(x, y, _)| [0.0, 10.0].map(|z| Point3::new(x, y, z)))
        .collect();
    let weights = half.iter().flat_map(|&(_, _, w)| [w, w]).collect();
    let knots = (
        vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
    );
    let surface = NurbsSurface::new((2, 1), knots, (5, 2), ctrl, Some(weights)).unwrap();
    let sheet = sheet::from_piece(&SewPiece::whole(surface, "s").unwrap(), "s").unwrap();
    for tilt in [5e-7, 7e-7, 1e-6, 1.5e-6] {
        for tilt in [tilt, -tilt] {
            let d = Vec3::new(f64::sin(tilt), f64::cos(tilt), 0.0);
            let lines = outline_lines(&sheet, d);
            assert_eq!(lines.len(), 1, "{tilt}");
            for p in &lines[0] {
                assert!((p.y + 4.0 * f64::sin(tilt)).abs() < 1e-9, "{tilt}: {}", p.y);
            }
        }
    }
}

#[test]
fn a_crease_is_drawn_beside_a_span_that_leaves_it_edge_on() {
    // z = −x to the left of x = 0, and z = kx² to its right. Seen along x the right side is edge on
    // at the crease, and then leans the other way.
    for k in [1e-5, 0.1, 5.0] {
        let columns = [(-1.0, 1.0), (-0.5, 0.5), (0.0, 0.0), (0.5, 0.0), (1.0, k)];
        let ctrl = columns
            .iter()
            .flat_map(|&(x, z)| [0.0, 1.0].map(|y| Point3::new(x, y, -z)))
            .collect();
        let knots = (
            vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
        );
        let surface = NurbsSurface::new((2, 1), knots, (5, 2), ctrl, None).unwrap();
        let sheet = sheet::from_piece(&SewPiece::whole(surface, "s").unwrap(), "s").unwrap();
        let lines = outline_lines(&sheet, Vec3::X);
        let drawn: f64 = lines.iter().map(|line| polyline_length(line)).sum();
        assert!((drawn - 1.0).abs() < 1e-6, "{k}: {drawn}");
        assert!(distance(&lines, Point3::new(0.0, 0.5, 0.0)) < 1e-6, "{k}");
    }
}

fn polyline_length(line: &[Point3]) -> f64 {
    line.windows(2).map(|w| w[0].dist(w[1])).sum()
}

/// The solid under a quadrilateral face, the face's four corners raised from the plane
/// z = −1.
fn under(face: SewPiece, corners: [Point3; 4], name: &str) -> Brep {
    let line = |a: Point3, b: Point3| Span::line(a, b).unwrap();
    let foot = |p: Point3| Point3::new(p.x, p.y, -1.0);
    let flat = |loop_: [Point3; 4], name: &str| {
        let spans = (0..4).map(|k| line(loop_[k], loop_[(k + 1) % 4])).collect();
        SewPiece::planar(vec![spans], name).unwrap()
    };
    let mut pieces = vec![face, flat(corners.map(foot), "bottom")];
    for k in 0..4 {
        let (a, b) = (corners[k], corners[(k + 1) % 4]);
        pieces.push(flat([a, b, foot(b), foot(a)], &format!("wall{k}")));
    }
    let body = sew(&pieces, tol::LINEAR, name).unwrap();
    assert!(check(&body).is_empty());
    body
}

#[test]
fn a_ruled_face_draws_its_outline_where_it_leaves_its_rulings() {
    // (1 − v)(u, 0, 0) + v(u, 10, u): (S_u × S_v)·(1, −1, 0) = u − 10v, so the outline is
    // v = u/10, the parabola (u, u, u²/10).
    let corners = [
        (0.0, 0.0, 0.0),
        (10.0, 0.0, 0.0),
        (10.0, 10.0, 10.0),
        (0.0, 10.0, 0.0),
    ]
    .map(|(x, y, z)| Point3::new(x, y, z));
    let (a, a_len) = Line::through(corners[0], corners[1]).unwrap();
    let (b, b_len) = Line::through(corners[3], corners[2]).unwrap();
    let ruled = Surface::Ruled(Box::new(Ruled {
        a: Curve::Line(a),
        a_range: (0.0, a_len),
        b: Curve::Line(b),
        b_range: (0.0, b_len),
    }));
    let edges = (0..4)
        .map(|k| Span::line(corners[k], corners[(k + 1) % 4]).unwrap())
        .collect();
    let body = under(
        SewPiece::bounded(ruled, vec![edges], "ruled"),
        corners,
        "hypar",
    );
    let lines = outline_lines(&body, Vec3::new(1.0, -1.0, 0.0));
    for p in lines.iter().flatten() {
        assert!((p.x - p.y).abs() <= 1e-9, "{p:?}");
        assert!((p.z - p.x * p.x / 10.0).abs() <= 1e-9, "{p:?}");
    }
    for k in 0..=20 {
        let u = 0.5 * f64::from(k);
        let p = Point3::new(u, u, u * u / 10.0);
        assert!(distance(&lines, p) <= CHORD, "{p:?} is not drawn");
    }
    for end in [Point3::ZERO, Point3::new(10.0, 10.0, 10.0)] {
        assert!(ends_at(&lines, end), "{end:?} is not an end");
    }
}

/// The solid under the face ruled from `a` to `b`, each a curve in a vertical plane over the
/// range of its parameter given, its four corners on the planes x = 0 and x = 10 and its foot
/// on z = −1.
fn ruled_wedge(a: Curve, a_range: (f64, f64), b: Curve, b_range: (f64, f64)) -> Brep {
    let [a0, a1] = [a_range.0, a_range.1].map(|t| a.eval(t));
    let [b0, b1] = [b_range.0, b_range.1].map(|t| b.eval(t));
    let ruled = Surface::Ruled(Box::new(Ruled {
        a: a.clone(),
        a_range,
        b: b.clone(),
        b_range,
    }));
    let foot = |p: Point3| Point3::new(p.x, p.y, -1.0);
    let line = |a, b| Span::line(a, b).unwrap();
    let flat = |corners: [Point3; 4], name: &str| {
        let spans = (0..4)
            .map(|k| line(corners[k], corners[(k + 1) % 4]))
            .collect();
        SewPiece::planar(vec![spans], name).unwrap()
    };
    let wall = |c: &Curve, (t0, t1): (f64, f64), p0, p1, name: &str| {
        let spans = vec![
            Span::new(c.clone(), t0, t1),
            line(p1, foot(p1)),
            line(foot(p1), foot(p0)),
            line(foot(p0), p0),
        ];
        SewPiece::planar(vec![spans], name).unwrap()
    };
    let pieces = [
        SewPiece::bounded(
            ruled,
            vec![vec![
                Span::new(a.clone(), a_range.0, a_range.1),
                line(a1, b1),
                Span::new(b.clone(), b_range.1, b_range.0),
                line(b0, a0),
            ]],
            "ruled",
        ),
        wall(&a, a_range, a0, a1, "front"),
        wall(&b, b_range, b0, b1, "back"),
        flat([a0, b0, foot(b0), foot(a0)], "left"),
        flat([a1, b1, foot(b1), foot(a1)], "right"),
        flat([a0, a1, b1, b0].map(foot), "bottom"),
    ];
    let body = sew(&pieces, tol::LINEAR, "wedge").unwrap();
    assert!(check(&body).is_empty());
    body
}

#[test]
fn a_ruled_face_draws_a_branch_between_two_close_roots_of_an_end() {
    // (1 − v)(10u, 0, 0) + v·10(u, 1, q(u)), q(u) = (u − 0.47)(u − 0.49): along (0.3, 1, 0)
    // (S_u × S_v)·d = −100(0.3·v·q′(u) + q(u)), zero at v = −q / (0.3·q′). On the end v = 0 it
    // vanishes at u = 0.47 and 0.49, and on v = 1 at u = (36 + √3604) / 200, so the outline runs
    // from u = 0 to 0.47 and from there to 0.49.
    let q = |u: f64| (u - 0.47) * (u - 0.49);
    let slope = |u: f64| 2.0 * u - 0.96;
    let on = |u: f64| {
        let v = -q(u) / (0.3 * slope(u));
        Point3::new(10.0 * u, 10.0 * v, 10.0 * v * q(u))
    };
    let (b0, b1) = (
        Point3::new(0.0, 10.0, 10.0 * q(0.0)),
        Point3::new(10.0, 10.0, 10.0 * q(1.0)),
    );
    let middle = Point3::new(5.0, 10.0, 10.0 * (q(0.0) + slope(0.0) / 2.0));
    let b = Curve::BSpline(
        BSpline::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], vec![b0, middle, b1]).unwrap(),
    );
    let (a, a_len) = Line::through(Point3::ZERO, Point3::new(10.0, 0.0, 0.0)).unwrap();
    let body = ruled_wedge(Curve::Line(a), (0.0, a_len), b, (0.0, 1.0));
    let lines = outline_lines(&body, Vec3::new(0.3, 1.0, 0.0));
    for p in lines.iter().flatten() {
        let (u, v) = (p.x / 10.0, p.y / 10.0);
        assert!((p.z - 10.0 * v * q(u)).abs() <= 1e-9, "{p:?}");
        assert!((0.3 * v * slope(u) + q(u)).abs() <= 1e-9, "{p:?}");
    }
    let start = (36.0 + 3604.0_f64.sqrt()) / 200.0;
    for k in 0..=20 {
        let k = f64::from(k) / 20.0;
        for u in [0.47 * k, start + (0.49 - start) * k] {
            assert!(distance(&lines, on(u)) <= CHORD, "{:?} is not drawn", on(u));
        }
    }
}

#[test]
fn a_ruled_face_draws_its_branch_past_a_span_seen_edge_on() {
    // Ruled from (10u, 0, 0) to (10u, 10, 0) up to the knot u = k, and from there from
    // (10u, 0, (u − k) / (1 − k)): along (1, 1, 0) the first span is seen edge on, and on the
    // second (S_u × S_v)·d = 10(u − k − 1 + v) / (1 − k), zero at v = 1 + k − u.
    for k in [0.4, 0.5] {
        let corners = [(0.0, 0.0), (10.0 * k, 0.0), (10.0, 1.0)];
        let a = BSpline::new(
            1,
            vec![0.0, 0.0, k, 1.0, 1.0],
            corners.map(|(x, z)| Point3::new(x, 0.0, z)).to_vec(),
        )
        .unwrap();
        let (b, b_len) =
            Line::through(Point3::new(0.0, 10.0, 0.0), Point3::new(10.0, 10.0, 0.0)).unwrap();
        let body = ruled_wedge(Curve::BSpline(a), (0.0, 1.0), Curve::Line(b), (0.0, b_len));
        let lines = outline_lines(&body, Vec3::new(1.0, 1.0, 0.0));
        let on = |u: f64| Point3::new(10.0 * u, 10.0 * (1.0 + k - u), (u - k).powi(2) / (1.0 - k));
        for p in lines.iter().flatten() {
            let u = p.x / 10.0;
            assert!(p.dist(on(u)) <= 1e-9, "k = {k}: {p:?}");
        }
        for j in 0..=20 {
            let u = k + (1.0 - k) * f64::from(j) / 20.0;
            assert!(
                distance(&lines, on(u)) <= CHORD,
                "k = {k}: {:?} is not drawn",
                on(u)
            );
        }
    }
}

#[test]
fn a_ruled_face_whose_ends_share_no_one_parameter_is_refused() {
    // The line (10u, 0, 0) ruled to the arc (5 − 5 cos πu, 5 sin πu, 4): no one parameter makes
    // both ends polynomial or rational. Seen along d, (S_u × S_v)·d changes sign on the arc at
    // u ≈ 0.423 and 0.437, closer together than a sample's step finds.
    let (bottom, len) = Line::through(Point3::ZERO, Point3::new(10.0, 0.0, 0.0)).unwrap();
    let bottom = Curve::Line(bottom);
    let arc = Curve::Circle(Circle {
        frame: Frame::WORLD.translated(Vec3::new(5.0, 0.0, 4.0)),
        radius: 5.0,
    });
    let side = Surface::Ruled(Box::new(Ruled {
        a: bottom.clone(),
        a_range: (0.0, len),
        b: arc.clone(),
        b_range: (PI, 0.0),
    }));
    let [a0, a1, b0, b1] =
        [(0.0, 0.0), (10.0, 0.0), (0.0, 4.0), (10.0, 4.0)].map(|(x, z)| Point3::new(x, 0.0, z));
    let line = |a, b| Span::line(a, b).unwrap();
    let pieces = [
        SewPiece::bounded(
            side,
            vec![vec![
                Span::new(bottom, 0.0, len),
                line(a1, b1),
                Span::new(arc.clone(), 0.0, PI),
                line(b0, a0),
            ]],
            "side",
        ),
        SewPiece::planar(
            vec![vec![line(a0, a1), line(a1, b1), line(b1, b0), line(b0, a0)]],
            "flat",
        )
        .unwrap(),
        SewPiece::planar(vec![vec![Span::new(arc, 0.0, PI), line(b0, b1)]], "top").unwrap(),
    ];
    let body = sew(&pieces, tol::LINEAR, "wedge").unwrap();
    assert!(check(&body).is_empty());
    let d = Vec3::new(-0.044602, -0.781953, -0.621739);
    let result = scene(&[&body], d, CHORD, false);
    assert!(matches!(result, Err(Error::Numerical(_))), "{result:?}");
}

#[test]
fn a_ruled_half_cylinder_draws_its_grazing_ruling_as_a_line() {
    let (start, end) = (-FRAC_PI_2, FRAC_PI_2);
    let rim = |z: f64| {
        Curve::Circle(Circle {
            frame: Frame::WORLD.translated(Vec3::Z * z),
            radius: 5.0,
        })
    };
    let side = Surface::Ruled(Box::new(Ruled {
        a: rim(0.0),
        a_range: (start, end),
        b: rim(10.0),
        b_range: (start, end),
    }));
    let p = |y: f64, z: f64| Point3::new(0.0, y, z);
    let line = |a, b| Span::line(a, b).unwrap();
    let pieces = [
        SewPiece::bounded(
            side,
            vec![vec![
                Span::new(rim(0.0), start, end),
                line(p(5.0, 0.0), p(5.0, 10.0)),
                Span::new(rim(10.0), end, start),
                line(p(-5.0, 10.0), p(-5.0, 0.0)),
            ]],
            "side",
        ),
        SewPiece::planar(
            vec![vec![
                Span::new(rim(0.0), start, end),
                line(p(5.0, 0.0), p(-5.0, 0.0)),
            ]],
            "bottom",
        )
        .unwrap(),
        SewPiece::planar(
            vec![vec![
                Span::new(rim(10.0), start, end),
                line(p(5.0, 10.0), p(-5.0, 10.0)),
            ]],
            "top",
        )
        .unwrap(),
        SewPiece::planar(
            vec![vec![
                line(p(-5.0, 0.0), p(5.0, 0.0)),
                line(p(5.0, 0.0), p(5.0, 10.0)),
                line(p(5.0, 10.0), p(-5.0, 10.0)),
                line(p(-5.0, 10.0), p(-5.0, 0.0)),
            ]],
            "flat",
        )
        .unwrap(),
    ];
    let body = sew(&pieces, tol::LINEAR, "half").unwrap();
    assert!(check(&body).is_empty());
    let outlines: Vec<_> = scene(&[&body], Vec3::Y, CHORD, false)
        .unwrap()
        .into_iter()
        .filter(|piece| matches!(piece.source, Source::Outline(_)))
        .collect();
    assert_eq!(outlines.len(), 1, "{outlines:?}");
    let piece = &outlines[0];
    let Some((line @ Curve::Line(_), a, z)) = &piece.curve else {
        panic!("{:?}", piece.curve);
    };
    let ends = [line.eval(*a), line.eval(*z)];
    let (bottom, top) = (Point3::new(5.0, 0.0, 0.0), Point3::new(5.0, 0.0, 10.0));
    assert!(
        (ends[0].dist(bottom) <= tol::LINEAR && ends[1].dist(top) <= tol::LINEAR)
            || (ends[1].dist(bottom) <= tol::LINEAR && ends[0].dist(top) <= tol::LINEAR),
        "{ends:?}"
    );
}

#[test]
fn a_spline_hypar_draws_its_outline_through_the_corners_of_its_pieces() {
    // (1 − v)(10u, 0, 0) + v(10u, 10, 10u) as a bilinear patch and raised to biquadratic: along
    // (1, −1, 0) its outline is the parabola (x, x, x²/10), which runs from corner to corner of
    // the patch and of every piece the search halves it into.
    let hypar = |u: f64, v: f64| Point3::new(10.0 * u, 10.0 * v, 10.0 * u * v);
    let corners = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)].map(|(u, v)| hypar(u, v));
    for degree in [1, 2] {
        let step = 1.0 / degree as f64;
        let ctrl = (0..=degree)
            .flat_map(|i| (0..=degree).map(move |j| hypar(i as f64 * step, j as f64 * step)))
            .collect();
        let knots = [vec![0.0; degree + 1], vec![1.0; degree + 1]].concat();
        let counts = (degree + 1, degree + 1);
        let patch = NurbsSurface::new((degree, degree), (knots.clone(), knots), counts, ctrl, None)
            .unwrap();
        let body = under(SewPiece::whole(patch, "top").unwrap(), corners, "hypar");
        let lines = outline_lines(&body, Vec3::new(1.0, -1.0, 0.0));
        for p in lines.iter().flatten() {
            assert!((p.x - p.y).abs() <= 1e-9, "{p:?}");
            assert!((p.z - p.x * p.x / 10.0).abs() <= 1e-9, "{p:?}");
        }
        for k in 0..=20 {
            let x = 0.5 * f64::from(k);
            let p = Point3::new(x, x, x * x / 10.0);
            assert!(
                distance(&lines, p) <= CHORD,
                "degree {degree}: {p:?} is not drawn"
            );
        }
    }
}

#[test]
fn a_spline_hypar_of_many_spans_draws_its_whole_outline() {
    // The bilinear hypar above cut into 140 by 140 spans, each one piece of its search or more.
    let hypar = |u: f64, v: f64| Point3::new(10.0 * u, 10.0 * v, 10.0 * u * v);
    let spans = 140;
    let at = |i: usize| i as f64 / spans as f64;
    let ctrl = (0..=spans)
        .flat_map(|i| (0..=spans).map(move |j| hypar(at(i), at(j))))
        .collect();
    let knots = [vec![0.0], (0..=spans).map(at).collect(), vec![1.0]].concat();
    let counts = (spans + 1, spans + 1);
    let patch = NurbsSurface::new((1, 1), (knots.clone(), knots), counts, ctrl, None).unwrap();
    let corners = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)].map(|(u, v)| hypar(u, v));
    let body = under(SewPiece::whole(patch, "top").unwrap(), corners, "hypar");
    let lines = outline_lines(&body, Vec3::new(1.0, -1.0, 0.0));
    for p in lines.iter().flatten() {
        assert!((p.x - p.y).abs() <= 1e-9, "{p:?}");
        assert!((p.z - p.x * p.x / 10.0).abs() <= 1e-9, "{p:?}");
    }
    for k in 0..=40 {
        let x = 0.25 * f64::from(k);
        let p = Point3::new(x, x, x * x / 10.0);
        assert!(distance(&lines, p) <= CHORD, "{p:?} is not drawn");
    }
}

#[test]
fn a_ruled_cone_draws_its_grazing_ruling_up_to_its_apex() {
    // A quarter circle of radius 5 ruled to the apex (0, 0, 10): along (1, −1, 0) the view
    // grazes the ruling at 45°, from (5/√2, 5/√2, 0) to the apex.
    let rim = Curve::Circle(Circle {
        frame: Frame::WORLD,
        radius: 5.0,
    });
    let apex = Point3::new(0.0, 0.0, 10.0);
    let tip = BSpline::new(1, vec![0.0, 0.0, 1.0, 1.0], vec![apex; 2]).unwrap();
    let side = Surface::Ruled(Box::new(Ruled {
        a: rim.clone(),
        a_range: (0.0, FRAC_PI_2),
        b: Curve::BSpline(tip),
        b_range: (0.0, 1.0),
    }));
    let (x, y) = (Point3::new(5.0, 0.0, 0.0), Point3::new(0.0, 5.0, 0.0));
    let line = |a, b| Span::line(a, b).unwrap();
    let arc = Span::new(rim, 0.0, FRAC_PI_2);
    let pieces = [
        SewPiece::bounded(
            side,
            vec![vec![arc.clone(), line(y, apex), line(apex, x)]],
            "side",
        ),
        SewPiece::planar(
            vec![vec![arc, line(y, Point3::ZERO), line(Point3::ZERO, x)]],
            "bottom",
        )
        .unwrap(),
        SewPiece::planar(
            vec![vec![
                line(Point3::ZERO, x),
                line(x, apex),
                line(apex, Point3::ZERO),
            ]],
            "xz",
        )
        .unwrap(),
        SewPiece::planar(
            vec![vec![
                line(Point3::ZERO, y),
                line(y, apex),
                line(apex, Point3::ZERO),
            ]],
            "yz",
        )
        .unwrap(),
    ];
    let body = sew(&pieces, tol::LINEAR, "cone").unwrap();
    assert!(check(&body).is_empty());
    let lines = outline_lines(&body, Vec3::new(1.0, -1.0, 0.0));
    let foot = Point3::new(5.0, 5.0, 0.0) / 2.0_f64.sqrt();
    for p in lines.iter().flatten() {
        assert!((*p - foot).cross(apex - foot).norm() <= 1e-9, "{p:?}");
    }
    // The face's loop closes across the pole at the apex, so the line stops just short of it.
    for k in 0..=9 {
        let p = foot.lerp(apex, f64::from(k) / 10.0);
        assert!(distance(&lines, p) <= CHORD, "{p:?} is not drawn");
    }
}

#[test]
fn a_flat_spline_face_draws_no_outline_along_its_normal_or_edge_on() {
    // A rational biquadratic patch, flat on z = 10 over [0, 10]².
    let ctrl = (0..3)
        .flat_map(|i| {
            (0..3).map(move |j| Point3::new(5.0 * f64::from(i), 5.0 * f64::from(j), 10.0))
        })
        .collect();
    let weights = vec![1.0, 1.0, 1.0, 1.0, 2.0, 1.0, 1.0, 1.0, 1.0];
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let flat =
        NurbsSurface::new((2, 2), (knots.clone(), knots), (3, 3), ctrl, Some(weights)).unwrap();
    let corners =
        [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)].map(|(x, y)| Point3::new(x, y, 10.0));
    let body = under(SewPiece::whole(flat, "top").unwrap(), corners, "slab");
    for direction in [-Vec3::Z, Vec3::Z, Vec3::X, Vec3::new(1.0, 1.0, 0.0)] {
        let pieces = scene(&[&body], direction, CHORD, false).unwrap();
        let mut edges: Vec<_> = pieces
            .iter()
            .map(|piece| match piece.source {
                Source::Edge(edge) => edge,
                source => panic!("unexpected {source:?}"),
            })
            .collect();
        edges.sort_unstable();
        edges.dedup();
        assert_eq!(edges.len(), 12, "{direction:?}");
    }
}

#[test]
fn a_revolved_ring_draws_its_top_edge_on_and_hides_its_inner_meridians() {
    let (outer, inner) = (Vec2::new(5.0, 0.0), Vec2::new(3.0, 0.0));
    let ring = revolved(vec![
        NamedSegment::new(
            bezier(vec![outer, Vec2::new(4.0, 4.0), inner], vec![1.0; 3]),
            "bump",
        ),
        NamedSegment::line(inner, outer, "base"),
    ]);
    // r = 5 − 2t and z = 8t(1 − t), which turns at t = 1/2, where r = 4.
    let drawing = hidden_lines(&ring, Vec3::Y, CHORD).unwrap();
    let top = Arc::circle(Point3::new(0.0, 0.0, 2.0), Vec3::X, Vec3::Y, 4.0);
    assert_covered(&drawing.visible, &[top]);
    for k in 0..=8 {
        let t = f64::from(k) / 8.0;
        let lines = if t <= 0.5 {
            &drawing.visible
        } else {
            &drawing.hidden
        };
        for side in [-1.0, 1.0] {
            let p = Point3::new(side * (5.0 - 2.0 * t), 0.0, 8.0 * t * (1.0 - t));
            assert!(distance(lines, p) <= CHORD, "{p:?} is not drawn");
        }
    }
    assert_only_two_edges(&ring, -Vec3::Z);
}

#[test]
fn an_elliptic_ring_draws_its_inner_and_outer_parallels_with_either_parameter_axes() {
    // The same ellipse about (0.5, 0) in two halves, its parameter axes as drawn or turned by π.
    for turn in [0.0, PI] {
        let half = |start: f64| {
            let segment = Segment::Ellipse {
                center: Vec2::new(0.5, 0.0),
                rotation: turn,
                major: 0.2,
                minor: 0.1,
                start: start - turn,
                sweep: PI,
            };
            NamedSegment::new(segment, format!("half{start}"))
        };
        let ring = revolved(vec![half(PI / 4.0), half(5.0 * PI / 4.0)]);
        let drawing = hidden_lines(&ring, -Vec3::Z, CHORD).unwrap();
        let circle = |radius| Arc::circle(Point3::ZERO, Vec3::X, Vec3::Y, radius);
        assert_covered(&drawing.visible, &[circle(0.3), circle(0.7)]);
    }
}

#[test]
fn a_spheroid_draws_its_whole_equator_and_both_meridians() {
    let (a, c) = (3.0, 2.0);
    let skin = Segment::Ellipse {
        center: Vec2::ZERO,
        rotation: 0.0,
        major: a,
        minor: c,
        start: -FRAC_PI_2,
        sweep: PI,
    };
    let spheroid = revolved(vec![
        NamedSegment::new(skin, "skin"),
        NamedSegment::line(Vec2::new(0.0, c), Vec2::new(0.0, -c), "axis"),
    ]);
    let axial = hidden_lines(&spheroid, -Vec3::Z, CHORD).unwrap();
    assert_drawn(
        &axial.visible,
        &[Arc::circle(Point3::ZERO, Vec3::X, Vec3::Y, a)],
    );
    assert!(axial.hidden.is_empty());

    let side = hidden_lines(&spheroid, Vec3::Y, CHORD).unwrap();
    assert!(side.hidden.is_empty());
    for k in 0..64 {
        let (sin, cos) = (TAU * f64::from(k) / 64.0).sin_cos();
        let p = Point3::new(a * cos, 0.0, c * sin);
        assert!(distance(&side.visible, p) <= CHORD, "{p:?} is not drawn");
    }
}

#[test]
fn a_meridian_tangent_to_the_axis_at_its_midpoint_is_drawn() {
    let origin = Point3::new(8.0, 0.0, 0.0);
    let sketch = Frame::new(origin, -Vec3::Y, Vec3::X).unwrap();
    let half = |start| {
        NamedSegment::new(
            Segment::Ellipse {
                center: Vec2::new(2.0, 0.0),
                rotation: 0.0,
                major: 2.0,
                minor: 1.0,
                start,
                sweep: PI,
            },
            "skin",
        )
    };
    let profile = Profile::outline(vec![half(3.0 * FRAC_PI_2), half(5.0 * FRAC_PI_2)]);
    let ring = revolve(&profile, &sketch, origin, Vec3::Z, TAU, "ring").unwrap();
    assert!(check(&ring).is_empty());

    let sketch = hidden_lines(&ring, Vec3::Y, CHORD).unwrap();
    // At z = 1/2 the inner and outer radii are 2 ∓ √3.
    for side in [-1.0, 1.0] {
        for (r, lines) in [
            (2.0 - 3.0_f64.sqrt(), &sketch.hidden),
            (2.0 + 3.0_f64.sqrt(), &sketch.visible),
        ] {
            let p = origin + Vec3::new(side * r, 0.0, 0.5);
            assert!(distance(lines, p) <= CHORD, "{p:?} is not drawn");
        }
    }
}

fn sheet_of(body: &Brep, name: &str) -> Brep {
    let faces: Vec<_> = faces_named(body, name).into_iter().collect();
    let sheet = from_faces(body, &faces).unwrap();
    assert!(check_sheet(&sheet).is_empty());
    sheet
}

fn checked_block(at: Point3, size: Vec3, name: &str) -> Brep {
    let block = block(&Frame::WORLD.translated(at), size, name).unwrap();
    assert!(check(&block).is_empty());
    block
}

fn named_edge(body: &Brep, a: &str, b: &str) -> EdgeId {
    let edges = edges_named(body, &EdgeName { a, b, exact: true }).unwrap();
    assert_eq!(edges.len(), 1);
    edges[0]
}

fn assert_spans(
    pieces: &[Piece],
    bodies: &[&Brep],
    body: usize,
    edge: EdgeId,
    expected: &[(bool, f64, f64)],
) {
    let original = bodies[body].edge(edge).curve.as_ref().unwrap();
    let mut spans: Vec<_> = pieces
        .iter()
        .filter(|p| p.body == body && p.source == Source::Edge(edge))
        .map(|p| {
            let (curve, a, z) = p.curve.as_ref().unwrap();
            assert_eq!(p.kind, Kind::Sharp);
            let (lo, hi) = (p.points[0], p.points[p.points.len() - 1]);
            for (t, point) in [(*a, lo), (*z, hi)] {
                assert!(point.dist(curve.eval(t)) <= tol::LINEAR);
                assert!(point.dist(original.eval(t)) <= tol::LINEAR);
            }
            (p.visible, lo.y.min(hi.y), lo.y.max(hi.y))
        })
        .collect();
    spans.sort_by(|a, b| a.1.total_cmp(&b.1));
    assert_eq!(spans.len(), expected.len(), "{spans:?}");
    for (&(visible, a, z), &(want, lo, hi)) in spans.iter().zip(expected) {
        assert_eq!(visible, want, "{spans:?}");
        assert!(
            (a - lo).abs() <= tol::LINEAR && (z - hi).abs() <= tol::LINEAR,
            "{spans:?}"
        );
    }
}

#[test]
fn a_scene_hides_an_edge_behind_a_block_or_a_sheet() {
    let side = 10.0;
    let cube = checked_block(Point3::ZERO, Vec3::new(side, side, side), "cube");
    let front = checked_block(
        Point3::new(-2.0, 4.0, 20.0),
        Vec3::new(4.0, 2.0, 4.0),
        "front",
    );
    let resting = checked_block(
        Point3::new(-2.0, 4.0, side),
        Vec3::new(4.0, 2.0, 4.0),
        "resting",
    );
    let downward = sheet_of(&front, "front.start");
    let upward = sheet_of(&front, "front.end");
    let edge = named_edge(&cube, "cube.end", "cube.u_min");
    let shadow = [(true, 0.0, 4.0), (false, 4.0, 6.0), (true, 6.0, side)];
    for near in [&front, &resting, &downward, &upward] {
        let bodies = [near, &cube];
        let pieces = scene(&bodies, -Vec3::Z, CHORD, false).unwrap();
        assert_spans(&pieces, &bodies, 1, edge, &shadow);
    }

    let contact = sheet_of(&resting, "resting.start");
    let bottom = named_edge(&cube, "cube.start", "cube.u_min");
    for (bodies, i) in [([&cube, &contact], 0), ([&contact, &cube], 1)] {
        let pieces = scene(&bodies, -Vec3::Z, CHORD, false).unwrap();
        assert_spans(&pieces, &bodies, i, bottom, &shadow);
    }

    let side = 100.0;
    let large = checked_block(Point3::ZERO, Vec3::new(side, side, side), "large");
    let narrow = checked_block(
        Point3::new(-0.000005, 4.0, side + 0.000005),
        Vec3::new(0.004, 2.0, 1.0),
        "narrow",
    );
    let close = sheet_of(&narrow, "narrow.start");
    let edge = named_edge(&large, "large.end", "large.u_min");
    let shadow = [(true, 0.0, 4.0), (false, 4.0, 6.0), (true, 6.0, side)];
    for near in [&narrow, &close] {
        let bodies = [near, &large];
        let pieces = scene(&bodies, -Vec3::Z, CHORD, false).unwrap();
        assert_spans(&pieces, &bodies, 1, edge, &shadow);
    }

    let mut arena = cube;
    arena.append(&downward);
    let drawing = hidden_lines(&arena, -Vec3::Z, CHORD).unwrap();
    assert!(drawing.visible.iter().any(|line| {
        line.iter()
            .all(|p| p.x.abs() <= tol::LINEAR && (p.z - 10.0).abs() <= tol::LINEAR)
            && (line[0].y - line[line.len() - 1].y).abs() >= 10.0 - tol::LINEAR
    }));
}

#[test]
fn touching_a_balls_projected_outline_does_not_hide_an_edge() {
    let along = Vec3::new(3.0, 4.0, 0.0) / 5.0;
    let frame = Frame::new(-5.0 * along, Vec3::Z, along).unwrap();
    let block = block(&frame, Vec3::new(10.0, 2.0, 10.0), "block").unwrap();
    let offset = Vec3::new(along.y, -along.x, 0.0);
    let ball = sphere(
        &Frame::WORLD.translated(5.0 * offset + 20.0 * Vec3::Z),
        5.0,
        "ball",
    )
    .unwrap();
    assert!(check(&block).is_empty() && check(&ball).is_empty());
    let pieces = scene(&[&block, &ball], -Vec3::Z, CHORD, false).unwrap();
    let edge = named_edge(&block, "block.end", "block.v_min");
    let matching: Vec<_> = pieces
        .iter()
        .filter(|p| p.body == 0 && p.source == Source::Edge(edge))
        .collect();
    assert_eq!(matching.len(), 1);
    assert!(matching[0].visible);
}

#[test]
fn a_scene_draws_a_sheet_with_its_back_rims_hidden() {
    let can = cylinder(&Frame::WORLD, 10.0, 10.0, "can").unwrap();
    assert!(check(&can).is_empty());
    let sheet = sheet_of(&can, "can.side");
    let reversed = flipped(&sheet).unwrap();
    assert!(check_sheet(&reversed).is_empty());
    for body in [&sheet, &reversed] {
        let face = body.face_ids().next().unwrap();
        let pieces = scene(&[body], Vec3::Y, CHORD, false).unwrap();
        // Seen along Y, the view grazes the wall at x = ±10, where each rim passes behind it.
        let (rims, outlines): (Vec<&Piece>, Vec<&Piece>) = pieces
            .iter()
            .partition(|p| matches!(p.source, Source::Edge(_)));
        assert_eq!(rims.len(), 4, "{rims:?}");
        for rim in rims {
            let (a, z) = (rim.points[0], rim.points[rim.points.len() - 1]);
            assert!([a, z].iter().all(|p| p.y.abs() <= tol::LINEAR));
            assert!((a.x * z.x + 100.0).abs() <= tol::LINEAR);
            assert_eq!(rim.kind, Kind::Sharp);
            assert_eq!(rim.visible, rim.points[rim.points.len() / 2].y < 0.0);
        }
        assert_eq!(outlines.len(), 2, "{outlines:?}");
        for x in [-10.0, 10.0] {
            assert!(outlines.iter().any(|p| {
                let (a, z) = (p.points[0], p.points[p.points.len() - 1]);
                p.source == Source::Outline(face)
                    && p.kind == Kind::Outline
                    && p.visible
                    && [a, z]
                        .iter()
                        .all(|q| (q.x - x).abs() <= tol::LINEAR && q.y.abs() <= tol::LINEAR)
                    && a.z.min(z.z).abs() <= tol::LINEAR
                    && (a.z.max(z.z) - 10.0).abs() <= tol::LINEAR
            }));
        }
    }
}

#[test]
fn a_scene_draws_a_grazed_smooth_edge_as_an_outline_and_the_others_only_when_asked() {
    let can = filleted_can();
    assert!(check(&can).is_empty());
    for smooth in [false, true] {
        let pieces = scene(&[&can], -Vec3::Z, CHORD, smooth).unwrap();
        let circle = |z: f64, radius: f64| -> Vec<&Piece> {
            pieces
                .iter()
                .filter(|p| {
                    p.points.iter().all(|q| {
                        (q.z - z).abs() <= tol::LINEAR
                            && (q.x.hypot(q.y) - radius).abs() <= tol::LINEAR
                    })
                })
                .collect()
        };
        // The round meets the side along the circle of radius 10 at z = 10 − 2, where the view
        // grazes both, and the top along the circle of radius 10 − 2 at z = 10.
        let rim = circle(8.0, 10.0);
        assert_eq!(rim.len(), 1, "{rim:?}");
        assert!(matches!(rim[0].source, Source::Edge(_)));
        assert_eq!((rim[0].kind, rim[0].visible), (Kind::Outline, true));
        let top = circle(10.0, 8.0);
        assert_eq!(top.len(), usize::from(smooth), "{top:?}");
        assert!(top.iter().all(|p| p.kind == Kind::Smooth && p.visible));
    }
}

#[test]
fn a_scene_draws_the_top_edge_of_a_round_along_a_spline_wall_as_an_outline() {
    let end = 33.9183350265452;
    let knots = [
        vec![0.0; 4],
        vec![11.6619037896906, 21.7117794108115],
        vec![end; 4],
    ]
    .concat();
    let ctrl = [
        (0.0, 0.0),
        (3.1381003110177, 2.2897634726722),
        (8.98052046389591, 6.55277578336726),
        (21.2791074422345, 8.50536442719161),
        (26.9111191528308, 3.01254224878074),
        (30.0, 0.0),
    ];
    let curve = BSpline::new(3, knots, ctrl.map(|(x, y)| Point3::new(x, y, 0.0)).to_vec()).unwrap();
    let wall = Segment::Spline {
        curve,
        reversed: true,
    };
    let profile = Profile::outline(vec![
        NamedSegment::new(wall, "wall"),
        NamedSegment::line(Vec2::ZERO, Vec2::new(30.0, 0.0), "front"),
    ]);
    let prism = extrude(&profile, &Frame::WORLD, 10.0, "prism").unwrap();
    let picks = [("prism.end", "prism.wall"), ("prism.end", "prism.front")];
    let rounded = fillet(&prism, &picks, 0.8, "round").unwrap();
    assert!(check(&rounded).is_empty());
    // The round takes 0.8 off the top along each wall and nothing stands above the top, so the
    // view grazes the top and the round all along their edges: seen along −x, the edge on the
    // spline wall across y = 4; seen along y, that edge and the one on the straight wall at
    // y = 0.8 across x = 15.
    for (direction, across, at) in [(-Vec3::X, Vec3::Y, 4.0), (Vec3::Y, Vec3::X, 15.0)] {
        let cut = |q: Point3| q.dot(across) - at;
        for smooth in [false, true] {
            let pieces = scene(&[&rounded], direction, CHORD, smooth).unwrap();
            let crossings: Vec<(&Piece, f64)> = pieces
                .iter()
                .filter_map(|p| {
                    p.points.windows(2).find_map(|w| {
                        let on_top = w.iter().all(|q| (q.z - 10.0).abs() <= tol::LINEAR);
                        (on_top && cut(w[0]) * cut(w[1]) <= 0.0).then_some((p, w[0].y))
                    })
                })
                .collect();
            assert!(!crossings.is_empty(), "{direction:?} {smooth}");
            for (p, _) in &crossings {
                assert!(matches!(p.source, Source::Edge(_)), "{p:?}");
                assert_eq!((p.kind, p.visible), (Kind::Outline, true), "{smooth} {p:?}");
            }
            if direction == Vec3::Y {
                let straight = |y: f64| (y - 0.8).abs() <= tol::LINEAR;
                assert!(crossings.iter().any(|&(_, y)| straight(y)));
                assert!(crossings.iter().any(|&(_, y)| y > 4.0));
            }
        }
    }
}

#[test]
fn a_scene_refuses_a_zero_direction_and_a_tolerance_not_finite_and_above_zero() {
    let cube = block(&Frame::WORLD, Vec3::new(10.0, 10.0, 10.0), "cube").unwrap();
    let refused =
        |d: Vec3, t: f64| matches!(scene(&[&cube], d, t, false), Err(Error::InvalidInput(_)));
    assert!(check(&cube).is_empty());
    let sheet = sheet_of(&cube, "cube.start");
    assert!(matches!(
        scene(&[&sheet], Vec3::ZERO, CHORD, false),
        Err(Error::InvalidInput(_))
    ));
    for t in [0.0, -1.0, f64::INFINITY, f64::NAN] {
        assert!(refused(-Vec3::Z, t), "{t}");
    }
}

#[test]
fn a_scene_hides_a_plates_bottom_edge_from_a_view_that_nearly_grazes_its_side() {
    // Looking along (0, −s, −1), the sightline from (x, 0, 0) on the bottom edge of the side at
    // y = 0 runs through (x, s·t, t): inside the plate for 0 < t < 1, it leaves through the top at
    // y = s however long the plate is. The top edge of that side faces the view.
    for length in [100.0, 500.0] {
        let plate = block(&Frame::WORLD, Vec3::new(length, 10.0, 1.0), "plate").unwrap();
        let at = |z| Point3::new(length / 2.0, 0.0, z);
        let [bottom, top] = [0.0, 1.0].map(|z| edge_at(&plate, at(z)).unwrap().0);
        for slope in [1e-4, 2e-5] {
            let pieces = scene(&[&plate], Vec3::new(0.0, -slope, -1.0), CHORD, false).unwrap();
            for (edge, visible) in [(bottom, false), (top, true)] {
                let seen: Vec<bool> = pieces
                    .iter()
                    .filter(|p| p.source == Source::Edge(edge))
                    .map(|p| p.visible)
                    .collect();
                assert_eq!(seen, [visible], "{length} {slope} {edge:?}");
            }
        }
    }
}

#[test]
fn filleted_boxes_keep_their_pieces_visibility_and_coordinates() {
    let filleted = |offset: Vec3| {
        let b = block(
            &Frame::WORLD.translated(offset),
            Vec3::new(20.0, 20.0, 20.0),
            "box",
        )
        .unwrap();
        let es: Vec<_> = b.edge_ids().collect();
        fillet_edges(&b, &es, 2.0, "fillet").unwrap()
    };

    let dir = Vec3::new(1.0, 1.0, 1.0);
    let tol = 0.05;

    let one = filleted(Vec3::ZERO);
    let single = scene(&[&one], dir, tol, true).unwrap();
    assert_eq!(single.len(), 72);
    assert!(single.iter().all(|p| p.kind != Kind::Sharp && p.body == 0));

    // Along (1, 1, 1), the six silhouette edge cylinders and six silhouette corner spheres each
    // contribute one visible outline, joining into a closed silhouette loop.
    let outlines: Vec<&Piece> = single.iter().filter(|p| p.kind == Kind::Outline).collect();
    assert_eq!(outlines.len(), 12);
    assert!(outlines.iter().all(|p| p.visible));
    let outline_ends: Vec<Point3> = outlines
        .iter()
        .flat_map(|p| [p.points[0], *p.points.last().unwrap()])
        .collect();
    for (k, &end) in outline_ends.iter().enumerate() {
        assert!(
            outline_ends
                .iter()
                .enumerate()
                .any(|(m, &other)| m != k && end.dist(other) <= tol::LINEAR),
            "outline end {end:?} does not join another outline"
        );
    }

    let mut copies = Vec::new();
    for ix in 0..2 {
        for iy in 0..2 {
            copies.push(filleted(Vec3::new(ix as f64 * 30.0, iy as f64 * 30.0, 0.0)));
        }
    }
    let refs: Vec<&_> = copies.iter().collect();
    let four = scene(&refs, dir, tol, true).unwrap();
    assert_eq!(four.len(), 300);

    for p in single.iter().chain(&four) {
        let (c, a, z) = p.curve.as_ref().unwrap();
        assert!(p.points[0].dist(c.eval(*a)) <= tol::LINEAR);
        assert!(p.points.last().unwrap().dist(c.eval(*z)) <= tol::LINEAR);
    }

    // Body 0 sits in front of the other three along (1, 1, 1), so its pieces match the single box.
    let body0: Vec<&Piece> = four.iter().filter(|p| p.body == 0).collect();
    assert_eq!(body0.len(), single.len());
    for (a, b) in body0.iter().zip(&single) {
        assert_eq!((a.source, a.kind, a.visible), (b.source, b.kind, b.visible));
        assert_eq!(a.points.len(), b.points.len());
        for (&pa, &pb) in a.points.iter().zip(&b.points) {
            assert!(pa.dist(pb) <= 1e-12, "{pa:?} vs {pb:?}");
        }
    }

    // Bodies 1 and 2 are symmetric across x = y.
    let swap_xy = |p: Point3| Point3::new(p.y, p.x, p.z);
    let body1: Vec<&Piece> = four.iter().filter(|p| p.body == 1).collect();
    let body2: Vec<&Piece> = four.iter().filter(|p| p.body == 2).collect();
    assert_eq!(body1.len(), body2.len());
    for p in &body1 {
        let (a, z) = (swap_xy(p.points[0]), swap_xy(*p.points.last().unwrap()));
        assert!(
            body2.iter().any(|q| {
                if q.kind != p.kind || q.visible != p.visible {
                    return false;
                }
                let (qa, qz) = (q.points[0], *q.points.last().unwrap());
                (qa.dist(a) <= 1e-6 && qz.dist(z) <= 1e-6)
                    || (qz.dist(a) <= 1e-6 && qa.dist(z) <= 1e-6)
            }),
            "no mirror piece in body 2 for {p:?}"
        );
    }
}

#[test]
fn strokes_whose_sample_boxes_sit_apart_within_tolerance_still_cut_each_other() {
    // Rotate the cylinder so its 64 rim samples at tolerance 0.5 reach x = 100 cos(pi/64) ≈ 99.88,
    // leaving a 0.06 mm gap to the foreground bar at x = 99.94 while the true rim reaches x = 100.
    let radius = 100.0;
    let rim_frame = Frame::new(Point3::ZERO, Vec3::Z, Frame::WORLD.radial(PI / 64.0)).unwrap();
    let rim = cylinder(&rim_frame, radius, 1.0, "rim").unwrap();
    let bar = block(
        &Frame::WORLD.translated(Vec3::new(99.94, -4.0, 4.0)),
        Vec3::new(1.0, 8.0, 1.0),
        "bar",
    )
    .unwrap();
    let pieces = scene(&[&rim, &bar], -Vec3::Z, 0.5, false).unwrap();
    let hidden: Vec<&Piece> = pieces
        .iter()
        .filter(|p| {
            p.body == 0 && !p.visible && p.points.iter().all(|q| (q.z - 1.0).abs() <= tol::LINEAR)
        })
        .collect();
    assert_eq!(hidden.len(), 1, "{hidden:?}");
    let y = (radius * radius - 99.94_f64.powi(2)).sqrt();
    let (a, z) = (hidden[0].points[0], *hidden[0].points.last().unwrap());
    for side in [-1.0, 1.0] {
        let crossing = Point3::new(99.94, side * y, 1.0);
        assert!(
            a.dist(crossing) <= tol::LINEAR || z.dist(crossing) <= tol::LINEAR,
            "expected crossing at {crossing:?}, got {a:?}..{z:?}"
        );
    }

    // A diamond corner touching x = 0 at (0, 5) has edge boxes that meet the back edge's box at
    // x = 0 with zero overlap width and cuts the back edge at y = 5.
    let back = block(&Frame::WORLD, Vec3::new(10.0, 10.0, 1.0), "back").unwrap();
    let diamond_frame = Frame::new(
        Point3::new(0.0, 5.0, 4.0),
        Vec3::Z,
        Vec3::new(1.0, 1.0, 0.0),
    )
    .unwrap();
    let front = block(&diamond_frame, Vec3::new(6.0, 6.0, 1.0), "front").unwrap();
    let cut_pieces = scene(&[&back, &front], -Vec3::Z, 0.05, false).unwrap();
    let back_edge = edge_at(&back, Point3::new(0.0, 2.0, 1.0)).unwrap().0;
    let spans: Vec<&Piece> = cut_pieces
        .iter()
        .filter(|p| p.body == 0 && p.source == Source::Edge(back_edge))
        .collect();
    assert_eq!(spans.len(), 2, "{spans:?}");
    let visible = spans.iter().find(|p| p.visible).unwrap();
    let hidden = spans.iter().find(|p| !p.visible).unwrap();
    let y_range = |p: &Piece| {
        let (a, z) = (p.points[0].y, p.points.last().unwrap().y);
        (a.min(z), a.max(z))
    };
    let (v0, v1) = y_range(visible);
    let (h0, h1) = y_range(hidden);
    assert!(v0.abs() <= tol::LINEAR && (v1 - 5.0).abs() <= tol::LINEAR);
    assert!((h0 - 5.0).abs() <= tol::LINEAR && (h1 - 10.0).abs() <= tol::LINEAR);
}

#[test]
fn a_spline_bump_missed_by_coarse_samples_still_gets_endpoint_cuts() {
    // Every retained sample of the degree-one spline lies on y = 0, while its bump rises to y = 1
    // over x in [32.25, 32.75]. The rotated foreground square hides the plateau between its two
    // corners at x = 32.375 and x = 32.625, which cut the spline solely through endpoint feet.
    let xs = [0.0, 32.125, 32.25, 32.75, 32.875, 64.0];
    let ctrl = xs
        .into_iter()
        .zip([0.0, 0.0, 1.0, 1.0, 0.0, 0.0])
        .map(|(x, y)| Point3::new(x, y, 0.0))
        .collect();
    let knots = [vec![0.0], xs.to_vec(), vec![64.0]].concat();
    let side = Segment::Spline {
        curve: BSpline::new(1, knots, ctrl).unwrap(),
        reversed: false,
    };
    let mut segments = vec![NamedSegment::new(side, "wall")];
    let cap = [
        Vec2::new(64.0, 0.0),
        Vec2::new(64.0, 5.0),
        Vec2::new(0.0, 5.0),
        Vec2::ZERO,
    ];
    for (i, ab) in cap.windows(2).enumerate() {
        segments.push(NamedSegment::line(ab[0], ab[1], &format!("edge{i}")));
    }
    let rear = extrude(&Profile::outline(segments), &Frame::WORLD, 1.0, "rear").unwrap();
    let frame = Frame::new(
        Point3::new(32.375, 1.0, 4.0),
        Vec3::Z,
        Vec3::new(1.0, -1.0, 0.0),
    )
    .unwrap();
    let width = 0.125 * 2.0_f64.sqrt();
    let front = block(&frame, Vec3::new(width, width, 1.0), "front").unwrap();
    assert!(check(&rear).is_empty() && check(&front).is_empty());

    let top_spline = edge_at(&rear, Point3::new(32.5, 1.0, 1.0)).unwrap().0;
    for tol in [0.05, 0.55] {
        let pieces = scene(&[&rear, &front], -Vec3::Z, tol, false).unwrap();
        let spans: Vec<&Piece> = pieces
            .iter()
            .filter(|p| p.body == 0 && p.source == Source::Edge(top_spline))
            .collect();
        assert_eq!(spans.len(), 3, "tol={tol}: {spans:?}");
        let hidden: Vec<&Piece> = spans.iter().copied().filter(|p| !p.visible).collect();
        assert_eq!(hidden.len(), 1, "tol={tol}: {spans:?}");
        let (a, z) = (hidden[0].points[0], *hidden[0].points.last().unwrap());
        let lo = Point3::new(32.375, 1.0, 1.0);
        let hi = Point3::new(32.625, 1.0, 1.0);
        assert!(
            (a.dist(lo) <= tol::LINEAR && z.dist(hi) <= tol::LINEAR)
                || (z.dist(lo) <= tol::LINEAR && a.dist(hi) <= tol::LINEAR),
            "tol={tol}: expected hidden plateau {lo:?}..{hi:?}, got {a:?}..{z:?}"
        );
    }
}

#[test]
fn an_open_spline_extending_past_its_domain_still_gets_hidden_behind_a_block() {
    let a = Point3::ZERO;
    let b = Vec3::X * 20.0;
    let c = b + Vec3::Y * 5.0;
    let d = a + Vec3::Y * 5.0;
    let front = block(
        &Frame::WORLD.translated(Vec3::new(14.0, -1.0, 4.0)),
        Vec3::new(2.0, 2.0, 1.0),
        "front",
    )
    .unwrap();
    let knots = vec![0.0, 0.0, 1.0, 1.0];
    let ctrl = vec![a, Vec3::X * 10.0];
    let curves = [
        Curve::BSpline(BSpline::new(1, knots.clone(), ctrl.clone()).unwrap()),
        Curve::Nurbs(Box::new(
            NurbsCurve::new(1, knots.clone(), ctrl.clone(), None).unwrap(),
        )),
        Curve::Intersection(Box::new(IntersectionCurve {
            approx: BSpline::new(1, knots, ctrl).unwrap(),
            surfaces: [
                Surface::Plane(Plane {
                    frame: Frame::WORLD,
                }),
                Surface::Plane(Plane {
                    frame: Frame::new(a, Vec3::Y, Vec3::X).unwrap(),
                }),
            ],
        })),
    ];
    for curve in curves {
        let rear = fill(
            &[
                Span::new(curve, 0.0, 2.0),
                Span::line(b, c).unwrap(),
                Span::line(c, d).unwrap(),
                Span::line(d, a).unwrap(),
            ],
            "sheet",
        )
        .unwrap();
        assert!(check_sheet(&rear).is_empty() && check(&front).is_empty());
        let edge = rear.edge_ids().next().unwrap();
        let pieces = scene(&[&rear, &front], -Vec3::Z, 0.05, false).unwrap();
        let mut spans: Vec<(bool, f64, f64)> = pieces
            .iter()
            .filter(|p| p.body == 0 && p.source == Source::Edge(edge))
            .map(|p| {
                let (x0, x1) = (p.points[0].x, p.points.last().unwrap().x);
                (p.visible, x0.min(x1), x0.max(x1))
            })
            .collect();
        spans.sort_by(|x, y| x.1.total_cmp(&y.1));
        assert_eq!(spans.len(), 3, "{spans:?}");
        for ((vis, lo, hi), (exp_vis, exp_lo, exp_hi)) in
            spans
                .into_iter()
                .zip([(true, 0.0, 14.0), (false, 14.0, 16.0), (true, 16.0, 20.0)])
        {
            assert_eq!(vis, exp_vis);
            assert!((lo - exp_lo).abs() <= tol::LINEAR && (hi - exp_hi).abs() <= tol::LINEAR);
        }
    }
}

#[test]
fn a_translated_sheet_far_from_the_origin_keeps_its_visibility_cuts() {
    let quad = |origin: Point3, u: Vec3, v: Vec3| {
        let pts = [origin, origin + u, origin + u + v, origin + v, origin];
        let spans: Vec<Span> = pts
            .windows(2)
            .map(|w| Span::line(w[0], w[1]).unwrap())
            .collect();
        fill(&spans, "sheet").unwrap()
    };
    let view = Vec3::new(3.0, 4.0, 0.0);
    let u = Vec3::new(3.0, 4.0, 12.0);
    for shift in [0.0, 2.0_f64.powi(29)] {
        let a = Point3::new(3.0 * shift + 9.0, 4.0 * shift, 0.0);
        let q = a + u * 0.25 - view * 2.0;
        let rear = quad(a, u, Vec3::X * 4.0);
        let front = quad(q, -Vec3::X * 2.0, Vec3::Z * 6.0);
        assert!(check_sheet(&rear).is_empty() && check_sheet(&front).is_empty());
        let edge = rear.edge_ids().next().unwrap();
        let pieces = scene(&[&rear, &front], view, 0.05, false).unwrap();
        let mut spans: Vec<(bool, f64, f64)> = pieces
            .iter()
            .filter(|p| p.body == 0 && p.source == Source::Edge(edge))
            .map(|p| {
                let (z0, z1) = (p.points[0].z, p.points.last().unwrap().z);
                (p.visible, z0.min(z1), z0.max(z1))
            })
            .collect();
        spans.sort_by(|x, y| x.1.total_cmp(&y.1));
        assert_eq!(spans.len(), 3, "shift={shift}: {spans:?}");
        for ((vis, lo, hi), (exp_vis, exp_lo, exp_hi)) in
            spans
                .into_iter()
                .zip([(true, 0.0, 3.0), (false, 3.0, 9.0), (true, 9.0, 12.0)])
        {
            assert_eq!(vis, exp_vis, "shift={shift}");
            assert!(
                (lo - exp_lo).abs() <= tol::LINEAR && (hi - exp_hi).abs() <= tol::LINEAR,
                "shift={shift}: expected {exp_lo}..{exp_hi}, got {lo}..{hi}"
            );
        }
    }
}

#[test]
fn a_short_arc_of_a_large_circle_keeps_its_visibility_cuts() {
    let radius = 2.0_f64.powi(33);
    let angle = 0.0872;
    let frame = Frame::new(-Vec3::X * radius, Vec3::Z, Frame::WORLD.radial(angle)).unwrap();
    let arc = Curve::Circle(Circle { frame, radius });
    let (start, end) = (-angle - 16.0 / radius, -angle + 16.0 / radius);
    let (a, b) = (arc.eval(start), arc.eval(end));
    let back = -Vec3::X * 4.0;
    let rear = fill(
        &[
            Span::new(arc, start, end),
            Span::line(b, b + back).unwrap(),
            Span::line(b + back, a + back).unwrap(),
            Span::line(a + back, a).unwrap(),
        ],
        "rear",
    )
    .unwrap();
    let front = block(
        &Frame::WORLD.translated(Vec3::new(-2.0_f64.powi(-21), -2.0, 4.0)),
        Vec3::new(1.0, 4.0, 1.0),
        "front",
    )
    .unwrap();
    assert!(check_sheet(&rear).is_empty() && check(&front).is_empty());

    let edge = rear.edge_ids().next().unwrap();
    let pieces = scene(&[&rear, &front], -Vec3::Z, 0.05, false).unwrap();
    let mut spans: Vec<(bool, f64, f64)> = pieces
        .iter()
        .filter(|p| p.body == 0 && p.source == Source::Edge(edge))
        .map(|p| {
            let (y0, y1) = (p.points[0].y, p.points.last().unwrap().y);
            (p.visible, y0.min(y1), y0.max(y1))
        })
        .collect();
    spans.sort_by(|x, y| x.1.total_cmp(&y.1));
    assert_eq!(spans.len(), 3, "{spans:?}");
    let (y_min, y_max) = (a.y.min(b.y), a.y.max(b.y));
    for ((vis, lo, hi), (exp_vis, exp_lo, exp_hi)) in
        spans
            .into_iter()
            .zip([(true, y_min, -2.0), (false, -2.0, 2.0), (true, 2.0, y_max)])
    {
        assert_eq!(vis, exp_vis);
        assert!(
            (lo - exp_lo).abs() <= tol::LINEAR && (hi - exp_hi).abs() <= tol::LINEAR,
            "expected {exp_lo}..{exp_hi}, got {lo}..{hi}"
        );
    }
}

/// The lengths drawn visible and hidden, seen along `d`, of `body`'s edges whose curve `is_rim`
/// picks. A point of them must be visible where `turned(p) < 0` and hidden where it is above 0.
fn rim_lengths(
    body: &Brep,
    d: Vec3,
    is_rim: impl Fn(&Curve) -> bool,
    turned: impl Fn(Point3) -> f64,
) -> [f64; 2] {
    let mut lengths = [0.0; 2];
    for piece in scene(&[body], d, CHORD, false).unwrap() {
        let edge = matches!(piece.source, Source::Edge(_));
        if !edge || !piece.curve.as_ref().is_some_and(|(c, ..)| is_rim(c)) {
            continue;
        }
        for &p in &piece.points {
            let past = if piece.visible { turned(p) } else { -turned(p) };
            assert!(past <= 1e-6, "{d:?}: {p:?} is {past} past the turn");
        }
        let length: f64 = piece.points.windows(2).map(|w| w[0].dist(w[1])).sum();
        lengths[usize::from(!piece.visible)] += length;
    }
    lengths
}

#[test]
fn a_coped_posts_rim_is_seen_just_where_the_posts_side_faces_the_viewer() {
    let across = Frame::new(Vec3::new(-40.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let cope = cylinder(&across, 20.0, 80.0, "cope").unwrap();
    for radius in [17.5, 10.0] {
        let post = cylinder(&Frame::WORLD, radius, 60.0, "post").unwrap();
        let coped = difference(&post, &cope).unwrap();
        // The rim is z = √(400 − y²) round the post, alike on either side of any plane through
        // the post's axis, and the sum over whole turns converges faster than any power of n.
        let n = 720;
        let half = (0..n)
            .map(|k| {
                let (sin, cos) = (TAU * f64::from(k) / f64::from(n)).sin_cos();
                let z = (400.0 - (radius * sin).powi(2)).sqrt();
                radius.hypot(radius * radius * sin * cos / z) * PI / f64::from(n)
            })
            .sum::<f64>();
        for (x, y, z) in [
            (-1.0, 1.0, -1.0),
            (2.0, 1.0, -3.0),
            (3.0, -1.0, -4.0),
            (-3.0, -1.0, -4.0),
            (-1.0, -3.0, -6.0),
        ] {
            let d = Vec3::new(x, y, z);
            let turned = |p: Point3| (p.x * x + p.y * y) / x.hypot(y);
            let is_rim = |c: &Curve| matches!(c, Curve::Intersection(_));
            for length in rim_lengths(&coped, d, is_rim, turned) {
                assert!(
                    (length - half).abs() <= CHORD,
                    "radius {radius}, view {d:?}: {length}, not {half}"
                );
            }
            for piece in scene(&[&coped], d, CHORD, false).unwrap() {
                if piece.kind == Kind::Outline && piece.visible {
                    let ends = [piece.points[0], piece.points[piece.points.len() - 1]];
                    let foot = ends.into_iter().min_by(|p, q| p.z.total_cmp(&q.z)).unwrap();
                    let rim = (400.0 - foot.y * foot.y).sqrt();
                    assert!(
                        (foot.z - rim).abs() <= tol::LINEAR,
                        "{foot:?} is off the rim"
                    );
                }
            }
        }
    }
}

#[test]
fn a_sliced_balls_rim_is_seen_just_where_the_ball_faces_the_viewer() {
    let (radius, height) = (12.0, 4.0);
    let ball = sphere(&Frame::WORLD, radius, "ball").unwrap();
    let up = Vec3::new(1.0, 2.0, 3.0).unit().unwrap();
    let slice = Frame::new(up * height, up, up.any_perpendicular()).unwrap();
    let corner = slice.translated((slice.x + slice.y) * -20.0);
    let tool = block(&corner, Vec3::new(40.0, 40.0, 40.0), "tool").unwrap();
    let sliced = difference(&ball, &tool).unwrap();
    let rim = (radius * radius - height * height).sqrt();
    for (x, y, z) in [(1.0, 0.0, 0.5), (3.0, 1.0, 0.0), (-1.0, 0.4, 1.0)] {
        // The flat is turned away, so the rim shows where the ball itself faces the viewer:
        // p·d < 0 at p = height·up + rim·(cos t, sin t), t from where d leans out of the slice.
        let d = Vec3::new(x, y, z).unit().unwrap();
        let cos = d.dot(up);
        assert!(cos > 0.0);
        let turn = (-height * cos / (rim * (1.0 - cos * cos).sqrt())).acos();
        let is_rim = |c: &Curve| matches!(c, Curve::Circle(_));
        let [visible, hidden] = rim_lengths(&sliced, d, is_rim, |p| p.dot(d));
        for (length, angle) in [(visible, PI - turn), (hidden, turn)] {
            let expected = 2.0 * rim * angle;
            assert!(
                (length - expected).abs() <= CHORD,
                "view {d:?}: {length}, not {expected}"
            );
        }
    }
}

/// The pieces of a coped 17.5 mm post's rim seen along `d`: z = √(400 − y²) round the post.
fn coped_rim(d: Vec3) -> Vec<Piece> {
    let across = Frame::new(Vec3::new(-40.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let cope = cylinder(&across, 20.0, 80.0, "cope").unwrap();
    let post = cylinder(&Frame::WORLD, 17.5, 60.0, "post").unwrap();
    let coped = difference(&post, &cope).unwrap();
    let mut rim = scene(&[&coped], d, CHORD, false).unwrap();
    rim.retain(|p| matches!(p.curve, Some((Curve::Intersection(_), ..))));
    rim
}

#[test]
fn a_coped_posts_rim_is_hidden_from_where_it_passes_behind_itself() {
    for up in [0.1, 0.4, 1.0, 2.0] {
        // From P on the far side the line of sight P − s·d runs through the cope until it is back
        // at y² + z² = 400, and P is seen where it has left the post by then. The two come at one s
        // where the rim crosses itself, and the rim turns away from the viewer at (−14, −10.5).
        let d = Vec3::new(-3.0, 4.0, up);
        let at = |t: f64| {
            let (y, x) = (17.5 * t.sin(), 17.5 * t.cos());
            Point3::new(x, y, (400.0 - y * y).sqrt())
        };
        let seen = |t: f64| {
            let p = at(t);
            let leaves_post = 2.0 * (p.x * d.x + p.y * d.y) / 25.0;
            let leaves_cope = 2.0 * (p.y * d.y + p.z * d.z) / (d.y * d.y + d.z * d.z);
            leaves_cope >= leaves_post
        };
        let turn = PI + (10.5_f64 / 14.0).atan();
        let (mut shown, mut covered) = (FRAC_PI_2, PI);
        assert!(seen(shown) && !seen(covered));
        for _ in 0..60 {
            let t = 0.5 * (shown + covered);
            *(if seen(t) { &mut shown } else { &mut covered }) = t;
        }
        let n = 20_000;
        let step = (turn - covered) / f64::from(n);
        let expected: f64 = (0..n)
            .map(|k| at(covered + step * f64::from(k)).dist(at(covered + step * f64::from(k + 1))))
            .sum();

        let rim = coped_rim(d);
        let hidden: Vec<_> = rim.iter().filter(|p| !p.visible).collect();
        let [piece] = hidden[..] else {
            panic!("{up}: {} hidden pieces", hidden.len());
        };
        let length: f64 = piece.points.windows(2).map(|w| w[0].dist(w[1])).sum();
        assert!(
            (length - expected).abs() <= CHORD,
            "{up}: {length}, not {expected}"
        );
        let ends = [piece.points[0], piece.points[piece.points.len() - 1]];
        for end in [at(covered), Point3::new(-14.0, -10.5, at(turn).z)] {
            assert!(
                ends.iter().any(|p| p.dist(end) <= 1e-6),
                "{up}: {ends:?}, not {end:?}"
            );
        }
    }
}

#[test]
fn a_rim_seen_edge_on_is_not_cut_where_it_lies_on_itself() {
    for d in [Vec3::X, Vec3::Y, -Vec3::Y] {
        assert_eq!(coped_rim(d).len(), 1, "{d:?}");
    }
}

/// 10·(u² − 1, u³ − u, u) for |u| ≤ `reach`, moved by 10·`aside` along y and by `ahead` of its own
/// derivative in the plane: seen along z it crosses itself at u = ±1.
fn looped(reach: f64, ahead: f64, aside: f64) -> Span {
    let powers = [
        Vec3::new(-1.0, aside - ahead, 0.0),
        Vec3::new(2.0 * ahead, -1.0, 1.0),
        Vec3::new(1.0, 3.0 * ahead, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    ];
    // Bézier points are the cubic's polar form at the ends of the range.
    let polar = |[r, s, t]: [f64; 3]| {
        let sums = [
            1.0,
            (r + s + t) / 3.0,
            (r * s + s * t + t * r) / 3.0,
            r * s * t,
        ];
        let sum = |k: usize| powers[k] * (10.0 * sums[k]);
        sum(0) + sum(1) + sum(2) + sum(3)
    };
    let ctrl = (0..4)
        .map(|k| polar([0, 1, 2].map(|i| if i < k { reach } else { -reach })))
        .collect();
    let knots = [[-reach; 4], [reach; 4]].concat();
    let curve = BSpline::new(3, knots, ctrl).unwrap();
    Span::new(Curve::BSpline(curve), -reach, reach)
}

/// Asserts that `pieces` draw [`looped`] once and hide it just between `hidden`, in u.
fn assert_hidden_between(hidden: (f64, f64), pieces: &[&Piece], reach: f64) {
    let mut drawn = 0.0;
    for piece in pieces {
        for w in piece.points.windows(2) {
            let u = 0.05 * (w[0].z + w[1].z);
            assert_eq!(!piece.visible, hidden.0 < u && u < hidden.1, "at u = {u}");
            drawn += 0.1 * (w[1].z - w[0].z).abs();
        }
    }
    assert!(
        (drawn - 2.0 * reach).abs() <= 1e-9,
        "{drawn} of {}",
        2.0 * reach
    );
}

#[test]
fn an_edge_that_crosses_itself_is_hidden_from_the_crossing() {
    // The sheet is C(t) + (0, s, 0), 0 ≤ s ≤ 10. Over C(u) lies only t = −u, by
    // y(u) − y(−u) = 20(u³ − u), never 10 apart: seen from above, the edge s = 0 is hidden for
    // −1 < u < 0, and the edge s = 10 for u < −1. From below it is the other way about, for −u.
    let reach = 1.15;
    let (near, far) = ([looped(reach, 0.0, 0.0)], [looped(reach, 0.0, 1.0)]);
    let sheet = sheet::loft(&[&near, &far], true, "ribbon").unwrap();
    for (d, aside, hidden) in [
        (-Vec3::Z, 0.0, (-1.0, 0.0)),
        (-Vec3::Z, 1.0, (-reach, -1.0)),
        (Vec3::Z, 0.0, (1.0, reach)),
        (Vec3::Z, 1.0, (0.0, 1.0)),
    ] {
        let pieces = scene(&[&sheet], d, CHORD, false).unwrap();
        let along = |p: &Point3| {
            let u = 0.1 * p.z;
            (p.y - 10.0 * (u * u * u - u + aside)).abs() <= 1e-6
        };
        let on_edge = |p: &&Piece| p.kind == Kind::Sharp && p.points.iter().all(along);
        let edge: Vec<_> = pieces.iter().filter(on_edge).collect();
        assert_hidden_between(hidden, &edge, reach);
    }
}

#[test]
fn an_outline_that_crosses_itself_is_hidden_from_the_crossing() {
    // The sheet is C(t) + s·C′(t) in the plane, at the height of C(t), −0.1 ≤ s ≤ 1.2, so its
    // outline is C. C(u) lies on the tangent at t where t² + 2ut + 1 = 0: nowhere for |u| < 1, and
    // for u < −1 at t = −u ± √(u² − 1), above it, the lesser at an s from 0 to 1.08.
    let reach = 1.2;
    let (behind, ahead) = ([looped(reach, -0.1, 0.0)], [looped(reach, 1.2, 0.0)]);
    let sheet = sheet::loft(&[&behind, &ahead], true, "tangents").unwrap();
    let pieces = scene(&[&sheet], -Vec3::Z, 1e-3, false).unwrap();
    let outline: Vec<_> = pieces.iter().filter(|p| p.kind == Kind::Outline).collect();
    assert_hidden_between((-reach, -1.0), &outline, reach);
}

#[test]
fn an_edge_that_turns_back_on_its_way_is_still_cut_where_it_crosses_itself() {
    // Seen from above, the first piece is y = 0.001·(1 − 2u⁴), its second control step straight
    // back along x, and the last is y = 0. They cross at u⁴ = 1/2, from where the last piece, at
    // the bottom, is under the sheet between the first piece and its copy at y + 0.5.
    let ctrl = [
        (-0.5, 0.001, 10.0),
        (0.2, 0.001, 10.0),
        (0.0, 0.001, 10.0),
        (-0.2, 0.001, 10.0),
        (2.0, -0.001, 10.0),
        (5.0, 2.0, 8.0),
        (-5.0, 2.0, 5.0),
        (-5.0, 0.0, 3.0),
        (0.0, 0.0, 0.0),
        (0.25, 0.0, 0.0),
        (0.5, 0.0, 0.0),
        (0.75, 0.0, 0.0),
        (1.0, 0.0, 0.0),
    ];
    let rail = |aside: f64| {
        let ctrl = ctrl.map(|(x, y, z)| Point3::new(x, y + aside, z)).to_vec();
        let knots = [vec![0.0; 5], vec![1.0; 4], vec![2.0; 4], vec![3.0; 5]].concat();
        let curve = NurbsCurve::new(4, knots, ctrl, None).unwrap();
        [Span::new(Curve::Nurbs(Box::new(curve)), 0.0, 3.0)]
    };
    let sheet = sheet::loft(&[&rail(0.0), &rail(0.5)], true, "ribbon").unwrap();
    // x over the Bernstein basis of degree 4 at u = 2^(−1/4).
    let u = 0.5_f64.powf(0.25);
    let v = 1.0 - u;
    let crossing = -0.5 * v.powi(4) + 0.8 * v.powi(3) * u - 0.8 * v * u.powi(3) + 2.0 * u.powi(4);
    let pieces = scene(&[&sheet], -Vec3::Z, 1e-4, false).unwrap();
    for (aside, visible) in [(0.0, false), (0.5, true)] {
        let last = pieces.iter().find(|p| {
            let on_line = |q: &Point3| q.z.abs() <= 1e-9 && (q.y - aside).abs() <= 1e-9;
            p.points.iter().all(on_line) && p.points.iter().any(|q| q.x >= 1.0 - 1e-9)
        });
        let last = last.unwrap_or_else(|| panic!("y = {aside} is not cut"));
        let start = last
            .points
            .iter()
            .map(|q| q.x)
            .fold(f64::INFINITY, f64::min);
        assert!((start - crossing).abs() <= 1e-6, "{start}, not {crossing}");
        assert_eq!(last.visible, visible, "y = {aside}");
    }
}

/// The pieces, seen from above, of the front rim at y = 5 of a hole through a wall 20 wide and 5
/// thick, as (visible, first point, last point, length). A disc of `radius` about z lies on top and
/// overhangs the front, so the rim, seen edge on, is hidden just where x < √(radius² − 25).
fn rim_under_a_disc(hole: &Brep, radius: f64) -> Vec<(bool, Point3, Point3, f64)> {
    let wall = block(&Frame::WORLD, Vec3::new(20.0, 5.0, 20.0), "wall").unwrap();
    let top = Frame::WORLD.translated(Vec3::new(0.0, 0.0, 16.0));
    let disc = cylinder(&top, radius, 4.0, "disc").unwrap();
    let body = difference(&union(&wall, &disc).unwrap(), hole).unwrap();
    let mut pieces = scene(&[&body], -Vec3::Z, 1e-4, false).unwrap();
    pieces.retain(|p| {
        let straight = matches!(p.curve, Some((Curve::Line(_), ..)));
        !straight && p.points.iter().all(|q| (q.y - 5.0).abs() <= tol::LINEAR)
    });
    let ends = |p: &Piece| {
        let length = p.points.windows(2).map(|w| w[0].dist(w[1])).sum();
        (p.visible, p.points[0], p.points[p.points.len() - 1], length)
    };
    pieces.iter().map(ends).collect()
}

/// A hole's profile in the wall's plane, x and z, cut right through along y.
fn hole_through(profile: &Profile) -> Brep {
    let sketch = Frame::new(Vec3::new(0.0, 15.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    extrude(profile, &sketch, 20.0, "hole").unwrap()
}

#[test]
fn a_round_holes_rim_seen_edge_on_is_hidden_alike_on_both_halves() {
    // The rim is x = 10 + 4 cos t, hidden for |t − π| < acos((10 − x) / 4) at the disc's edge x.
    let across = Frame::new(Vec3::new(10.0, -5.0, 10.0), Vec3::Y, Vec3::X).unwrap();
    let hole = cylinder(&across, 4.0, 20.0, "hole").unwrap();
    for radius in [10.0, 10.5, 11.5] {
        let x = f64::sqrt(radius * radius - 25.0);
        let covered = 8.0 * ((10.0 - x) / 4.0).acos();
        let up = f64::sqrt(16.0 - (10.0 - x) * (10.0 - x));
        let rim = rim_under_a_disc(&hole, radius);
        let hidden: Vec<_> = rim.iter().filter(|p| !p.0).collect();
        let [&(_, a, b, length)] = hidden[..] else {
            panic!("{radius}: {rim:?}");
        };
        assert!((length - covered).abs() <= 1e-3, "{radius}: {length}");
        for end in [-up, up].map(|up| Point3::new(x, 5.0, 10.0 + up)) {
            assert!(a.dist(end).min(b.dist(end)) <= 1e-6, "{radius}: {rim:?}");
        }
        let seen: f64 = rim.iter().filter(|p| p.0).map(|p| p.3).sum();
        assert!(
            (seen + covered - 8.0 * PI).abs() <= 1e-3,
            "{radius}: {seen}"
        );
    }
}

#[test]
fn a_rim_that_folds_over_itself_is_seen_just_past_the_disc_that_covers_it() {
    // A quadratic from (6, 5) to (8, 15) has x = 6 + 24u − 22u² and z = 5 + 10u, and turns at
    // u = 6/11. An ellipse on an axis turned by `turn` has x = 10 + 5 cos `turn` cos t − 2 sin
    // `turn` sin t = 10 + `reach` cos(t − `first`).
    let bow = |u: f64| Point3::new(6.0 + 24.0 * u - 22.0 * u * u, 5.0, 5.0 + 10.0 * u);
    let ctrl = [(6.0, 5.0), (18.0, 10.0), (8.0, 15.0)].map(|(x, z)| Vec2::new(x, z));
    let bowed = Profile::outline(vec![
        NamedSegment::new(
            Segment::Bezier {
                ctrl: ctrl.to_vec(),
                weights: vec![1.0; 3],
            },
            "bow",
        ),
        NamedSegment::line(ctrl[2], ctrl[0], "back"),
    ]);
    let turn = 0.4_f64;
    let oval = |t: f64| {
        let (a, b) = (5.0 * t.cos(), 2.0 * t.sin());
        let x = 10.0 + a * turn.cos() - b * turn.sin();
        Point3::new(x, 5.0, 10.0 + a * turn.sin() + b * turn.cos())
    };
    let first = -(2.0 * turn.sin()).atan2(5.0 * turn.cos());
    let reach = (5.0 * turn.cos()).hypot(2.0 * turn.sin());
    let halves = [2.0, 2.0 + PI].map(|start| {
        let half = Segment::Ellipse {
            center: Vec2::new(10.0, 10.0),
            rotation: turn,
            major: 5.0,
            minor: 2.0,
            start,
            sweep: PI,
        };
        NamedSegment::new(half, "oval")
    });
    let oval_hole = hole_through(&Profile::outline(halves.into()));
    let bowed_hole = hole_through(&bowed);
    for radius in [10.0, 11.0, 12.0, 13.0] {
        let x = f64::sqrt(radius * radius - 25.0);
        let root = f64::sqrt(576.0 - 88.0 * (x - 6.0));
        let on_bow = [(24.0 - root) / 44.0, (24.0 + root) / 44.0].map(bow);
        let half = ((x - 10.0) / reach).acos();
        let on_oval = [first - half, first + half].map(oval);
        for (name, hole, ends) in [("bow", &bowed_hole, on_bow), ("oval", &oval_hole, on_oval)] {
            let rim = rim_under_a_disc(hole, radius);
            let changes: Vec<Point3> = rim
                .iter()
                .filter(|p| p.0)
                .flat_map(|p| [p.1, p.2])
                .filter(|q| (q.x - x).abs() <= 1e-6)
                .collect();
            assert_eq!(changes.len(), 2, "{name}, {radius}: {rim:?}");
            for end in ends {
                let off = changes.iter().map(|q| q.dist(end)).fold(1.0, f64::min);
                assert!(off <= 1e-6, "{name}, {radius}: {rim:?}, not {end:?}");
            }
            for &(visible, a, b, _) in &rim {
                let farthest = if visible { a.x.min(b.x) } else { a.x.max(b.x) };
                let past = if visible { farthest - x } else { x - farthest };
                assert!(past >= -1e-6, "{name}, {radius}: {rim:?}");
            }
        }
    }
}

#[test]
fn a_disc_that_ends_where_an_edge_on_rim_turns_back_leaves_it_whole() {
    // The seam at a turning point, and away from both.
    for seam in [Vec3::X, Vec3::new(3.0, 0.0, 4.0)] {
        let across = Frame::new(Vec3::new(10.0, -5.0, 10.0), Vec3::Y, seam).unwrap();
        let hole = cylinder(&across, 4.0, 20.0, "hole").unwrap();
        for (x, visible) in [(6.0, true), (14.0, false)] {
            let rim = rim_under_a_disc(&hole, f64::sqrt(x * x + 25.0));
            assert_eq!(rim.len(), 1, "{x}: {rim:?}");
            assert_eq!(rim[0].0, visible, "{x}: {rim:?}");
        }
    }
}

#[test]
fn a_rim_is_hidden_where_a_tilted_disc_covers_less_of_it_than_its_chords_stray() {
    let (radius, tilted_radius) = (100.0, 60.0);
    // Turned about the view, so that no point the rims are sampled at is near the crossings.
    let turn = |x: f64, y: f64, z: f64| {
        let (sin, cos) = f64::sin_cos(1.0);
        Vec3::new(x * cos - y * sin, x * sin + y * cos, z)
    };
    let disc = cylinder(&Frame::WORLD, radius, 5.0, "disc").unwrap();
    for over in [2e-3, 1e-4, 1e-5] {
        // The tilted rim is an ellipse as wide as 4/5 of its circle, its end `over` past the edge
        // of the disc below.
        let width = 0.8 * tilted_radius;
        let center = radius + width - over;
        let origin = turn(center, 0.0, 100.0);
        let axis = turn(0.6, 0.0, 0.8);
        let tilted = Frame::new(origin, axis, axis.any_perpendicular()).unwrap();
        let above = cylinder(&tilted, tilted_radius, 1.0, "above").unwrap();
        // (x - center)² / width² + (radius² - x²) / tilted_radius² = 1, whose root beside the edge
        // is `q / a`, or `c / q` without canceling.
        let (w, r) = (width * width, tilted_radius * tilted_radius);
        let a = 1.0 / w - 1.0 / r;
        let half = center / w;
        let c = center * center / w + radius * radius / r - 1.0;
        let x = c / (half + f64::sqrt(half * half - a * c));
        let y = f64::sqrt((radius - x) * (radius + x));

        let pieces = scene(&[&disc, &above], -Vec3::Z, 0.05, false).unwrap();
        let hidden: Vec<&Piece> = pieces
            .iter()
            .filter(|p| p.body == 0 && !p.visible)
            .collect();
        assert_eq!(hidden.len(), 2, "{over}: the upper rim and the lower one");
        for piece in hidden {
            let z = piece.points[0].z;
            let mut ends = [piece.points[0], piece.points[piece.points.len() - 1]];
            let along = turn(0.0, 1.0, 0.0);
            ends.sort_by(|p, q| p.dot(along).total_cmp(&q.dot(along)));
            for (end, y) in ends.into_iter().zip([-y, y]) {
                let off = end.dist(turn(x, y, z));
                assert!(off <= 1e-6, "{over}: {off} mm off");
            }
        }
    }
}

#[test]
fn a_bar_over_one_row_of_many_blocks_hides_its_width_of_each_block_there() {
    let block_at = |x: f64, y: f64, z: f64, size: Vec3| {
        block(&Frame::WORLD.translated(Vec3::new(x, y, z)), size, "b").unwrap()
    };
    let (side, row) = (12, 5);
    let mut bodies: Vec<Brep> = (0..side * side)
        .map(|k| {
            let (x, y) = ((k % side) as f64 * 4.0, (k / side) as f64 * 4.0);
            block_at(x, y, 0.0, Vec3::new(2.0, 2.0, 1.0))
        })
        .collect();
    let y = row as f64 * 4.0;
    bodies.push(block_at(-1.0, y + 0.5, 5.0, Vec3::new(48.0, 1.0, 1.0)));

    let seen: Vec<&Brep> = bodies.iter().collect();
    let pieces = scene(&seen, -Vec3::Z, 0.05, false).unwrap();
    // Along x, y and z, hidden and visible, of each body's edges.
    let mut lengths = vec![[[0.0; 2]; 3]; bodies.len()];
    for piece in &pieces {
        let along = piece.points[piece.points.len() - 1] - piece.points[0];
        for axis in 0..3 {
            lengths[piece.body][axis][usize::from(piece.visible)] += along[axis].abs();
        }
    }
    for (k, [along_x, along_y, _]) in lengths[..side * side].iter().enumerate() {
        // Each block has four edges along either, two above and two below.
        let hidden = if k / side == row { 4.0 } else { 0.0 };
        for (found, expected) in [(along_x, [0.0, 8.0]), (along_y, [hidden, 8.0 - hidden])] {
            for (f, e) in found.iter().zip(expected) {
                assert!(
                    (f - e).abs() <= 1e-6,
                    "block {k}: {found:?}, not {expected:?}"
                );
            }
        }
    }
}
