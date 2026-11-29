//! The outlines of curved faces in a hidden-line drawing.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use springrep::{
    blend::fillet,
    boolean::union,
    draw::hidden_lines,
    geom::Surface,
    math::{Frame, Point3, Vec3},
    primitive::{block, cylinder, torus},
    tol,
    topo::Brep,
};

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
}

#[test]
fn a_view_just_outside_aligned_draws_no_torus_outline() {
    let ring = torus(&Frame::WORLD, 10.0, 2.0, "ring").unwrap();
    for (tilt, drawn) in [(0.5 * tol::ANGULAR, true), (2.0 * tol::ANGULAR, false)] {
        for d in [
            Vec3::new(tilt.sin(), 0.0, -tilt.cos()),
            Vec3::new(tilt.cos(), 0.0, tilt.sin()),
        ] {
            let drawing = hidden_lines(&ring, d, CHORD).unwrap();
            let blank = drawing.visible.is_empty() && drawing.hidden.is_empty();
            assert_eq!(blank, !drawn, "{d:?}");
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
fn a_concave_round_seen_from_the_side_draws_its_tube_arcs() {
    let plate = cylinder(&Frame::WORLD, 20.0, 5.0, "plate").unwrap();
    let boss_frame = Frame::new(Point3::new(0.0, 0.0, 5.0), Vec3::Z, Vec3::X).unwrap();
    let boss = cylinder(&boss_frame, 8.0, 10.0, "boss").unwrap();
    let body = union(&plate, &boss).unwrap();
    let rounded = fillet(&body, &[("plate.end", "boss.side")], 2.0, "round").unwrap();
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
