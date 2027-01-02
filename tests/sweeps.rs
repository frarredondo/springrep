//! Swept solids against closed-form volume, area and box, each checked valid and watertight.

use std::{
    collections::BTreeSet,
    f64::consts::{FRAC_PI_2, PI, TAU},
};

use springrep::{
    Error, boolean, check,
    geom::{Circle, Curve, Line, Surface},
    math::{Frame, Vec2, Vec3},
    measure,
    mesh::{self, MeshOptions},
    profile::{NamedSegment, PointsInterp, Profile, ProfileLoop, Segment},
    sheet::{self, Corners},
    sweep::{FrameMode, SweepOptions, along_curve, along_curve_with, extrude, revolve},
    tol,
    topo::{Brep, FaceName},
};

const COARSE: MeshOptions = MeshOptions::new(0.05, 0.3);

fn assert_solid(b: &Brep, volume: f64, area: f64, lo: [f64; 3], hi: [f64; 3], rel: f64) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{issues:?}");
    let v = measure::volume(b);
    let a = measure::area(b);
    assert!((v - volume).abs() <= rel * volume, "volume {v} vs {volume}");
    assert!((a - area).abs() <= rel * area, "area {a} vs {area}");
    let bb = measure::bbox(b);
    let d = (bb.min - Vec3::from_array(lo))
        .max_abs()
        .max((bb.max - Vec3::from_array(hi)).max_abs());
    assert!(d < 1e-6, "bbox {bb:?}");
    let m = mesh::tessellate(b, &COARSE).unwrap();
    for s in b.solid_ids() {
        let r = mesh::report(b, &m, s);
        assert!(r.watertight(), "{r:?}");
        assert!(
            (r.volume - volume).abs() < 0.02 * volume,
            "mesh volume {}",
            r.volume
        );
    }
}

fn xz_frame() -> Frame {
    Frame::new(Vec3::ZERO, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap()
}

#[test]
fn box_extrusion_is_exact_and_named() {
    let b = extrude(
        &Profile::rect(Vec2::new(5.0, 2.0), 10.0, 4.0),
        &Frame::WORLD,
        3.0,
        "blk",
    )
    .unwrap();
    assert_solid(
        &b,
        120.0,
        2.0 * (40.0 + 30.0 + 12.0),
        [0.0, 0.0, 0.0],
        [10.0, 4.0, 3.0],
        1e-12,
    );
    let names = b.name_counts();
    for n in [
        "blk.start",
        "blk.end",
        "blk.v_min",
        "blk.u_max",
        "blk.v_max",
        "blk.u_min",
    ] {
        assert_eq!(names.get(n), Some(&1), "{n}");
    }
}

#[test]
fn plate_with_a_hole_either_way_along_its_normal() {
    let hole = Profile::circle(Vec2::new(2.0, 0.0), 2.0).loops.remove(0);
    let p = Profile::rect(Vec2::ZERO, 10.0, 6.0).with_holes([hole]);
    let frame = Frame::new(Vec3::ZERO, Vec3::new(0.0, 0.0, -1.0), Vec3::X).unwrap();
    let b = extrude(&p, &frame, 2.0, "p").unwrap();
    let v = 2.0 * (60.0 - PI);
    let a = 2.0 * (60.0 - PI) + 2.0 * 32.0 + 2.0 * PI * 2.0;
    assert_solid(&b, v, a, [-5.0, -3.0, -2.0], [5.0, 3.0, 0.0], 1e-12);
    let negative = extrude(&p, &Frame::WORLD, -2.0, "p").unwrap();
    assert_solid(&negative, v, a, [-5.0, -3.0, -2.0], [5.0, 3.0, 0.0], 1e-12);
    assert_eq!(negative.name_counts().get("p.start"), Some(&1));
}

#[test]
fn arcs_in_a_profile_sweep_cylinders_both_ways() {
    // A 10 × 10 square with a half-disc bump on the right and a half-disc bite on the left.
    let seg = |segment: Segment, name: &str| NamedSegment::new(segment, name);
    let lp = ProfileLoop {
        segments: vec![
            seg(
                Segment::Line {
                    a: Vec2::new(0.0, 0.0),
                    b: Vec2::new(10.0, 0.0),
                },
                "bottom",
            ),
            seg(
                Segment::Arc {
                    center: Vec2::new(10.0, 5.0),
                    radius: 5.0,
                    start: -PI / 2.0,
                    sweep: PI,
                },
                "bump",
            ),
            seg(
                Segment::Line {
                    a: Vec2::new(10.0, 10.0),
                    b: Vec2::new(0.0, 10.0),
                },
                "top",
            ),
            seg(
                Segment::Arc {
                    center: Vec2::new(0.0, 5.0),
                    radius: 3.0,
                    start: PI / 2.0,
                    sweep: -PI,
                },
                "bite_a",
            ),
        ],
    };
    // The bite's ends must meet the square's: the left side runs (0,10)→(0,8), arc, (0,2)→(0,0).
    let mut segments = lp.segments;
    segments.insert(
        3,
        seg(
            Segment::Line {
                a: Vec2::new(0.0, 10.0),
                b: Vec2::new(0.0, 8.0),
            },
            "l1",
        ),
    );
    segments[4] = seg(
        Segment::Arc {
            center: Vec2::new(0.0, 5.0),
            radius: 3.0,
            start: PI / 2.0,
            sweep: -PI,
        },
        "bite",
    );
    segments.push(seg(
        Segment::Line {
            a: Vec2::new(0.0, 2.0),
            b: Vec2::new(0.0, 0.0),
        },
        "l2",
    ));
    let p = Profile {
        loops: vec![ProfileLoop { segments }],
    };
    let b = extrude(&p, &Frame::WORLD, 4.0, "f").unwrap();
    let area2d = 100.0 + PI * 12.5 - PI * 4.5;
    let perim = 10.0 + PI * 5.0 + 10.0 + 2.0 + PI * 3.0 + 2.0;
    assert_solid(
        &b,
        4.0 * area2d,
        2.0 * area2d + 4.0 * perim,
        [0.0, 0.0, 0.0],
        [15.0, 10.0, 4.0],
        1e-12,
    );
}

#[test]
fn periodic_spline_disc_matches_its_ellipse() {
    let pts: Vec<Vec2> = (0..72)
        .map(|i| {
            let a = 2.0 * PI * i as f64 / 72.0;
            Vec2::new(30.0 * a.cos(), 20.0 * a.sin())
        })
        .collect();
    let p = Profile::points(&pts, PointsInterp::PeriodicSpline, "side").unwrap();
    let b = extrude(&p, &Frame::WORLD, 10.0, "disc").unwrap();
    assert!(check::check(&b).is_empty());
    let v = measure::volume(&b);
    assert!((v / (PI * 6000.0) - 1.0).abs() < 2e-5, "{v}");
    assert_eq!(b.face_count(), 3);
    let bb = measure::bbox(&b);
    assert!((bb.max.x - 30.0).abs() < 1e-3 && (bb.min.y + 20.0).abs() < 1e-3);
}

#[test]
fn partial_revolve_of_a_square() {
    let p = Profile::polygon(
        &[
            Vec2::new(10.0, 0.0),
            Vec2::new(20.0, 0.0),
            Vec2::new(20.0, 10.0),
            Vec2::new(10.0, 10.0),
        ],
        &["bottom", "outer", "top", "inner"],
    );
    let b = revolve(&p, &xz_frame(), Vec3::ZERO, Vec3::Z, PI / 2.0, "rv").unwrap();
    let v = PI * 300.0 * 10.0 / 4.0;
    let a = 200.0 + 2.0 * PI * 300.0 / 4.0 + 2.0 * PI * 200.0 / 4.0 + 2.0 * PI * 100.0 / 4.0;
    assert_solid(&b, v, a, [0.0, 0.0, 0.0], [20.0, 20.0, 10.0], 1e-12);
    assert_eq!(b.name_counts().len(), 6);
}

#[test]
fn partial_revolve_touching_the_axis_has_a_pole() {
    // A right triangle on the axis turned 120°: a cone sector closed by two caps.
    let p = Profile::polygon(
        &[
            Vec2::new(0.0, 0.0),
            Vec2::new(6.0, 0.0),
            Vec2::new(0.0, 8.0),
        ],
        &["base", "slant", "axis"],
    );
    let b = revolve(&p, &xz_frame(), Vec3::ZERO, Vec3::Z, 2.0 * PI / 3.0, "c").unwrap();
    let v = PI * 36.0 * 8.0 / 3.0 / 3.0;
    let a = (PI * 36.0 + PI * 6.0 * 10.0) / 3.0 + 2.0 * 24.0;
    assert_solid(&b, v, a, [-3.0, 0.0, 0.0], [6.0, 6.0, 8.0], 1e-12);
}

#[test]
fn full_revolve_of_a_half_disc_is_a_sphere() {
    let seg = |segment: Segment, name: &str| NamedSegment::new(segment, name);
    let p = Profile {
        loops: vec![ProfileLoop {
            segments: vec![
                seg(
                    Segment::Arc {
                        center: Vec2::ZERO,
                        radius: 5.0,
                        start: -PI / 2.0,
                        sweep: PI,
                    },
                    "ball",
                ),
                seg(
                    Segment::Line {
                        a: Vec2::new(0.0, 5.0),
                        b: Vec2::new(0.0, -5.0),
                    },
                    "axis",
                ),
            ],
        }],
    };
    let b = revolve(&p, &xz_frame(), Vec3::ZERO, Vec3::Z, 2.0 * PI, "s").unwrap();
    assert_solid(
        &b,
        4.0 / 3.0 * PI * 125.0,
        4.0 * PI * 25.0,
        [-5.0; 3],
        [5.0; 3],
        1e-11,
    );
}

#[test]
fn full_revolve_of_an_off_axis_circle_is_a_torus() {
    let p = Profile::circle(Vec2::new(10.0, 0.0), 4.0);
    let b = revolve(&p, &xz_frame(), Vec3::ZERO, Vec3::Z, 2.0 * PI, "tor").unwrap();
    let v = 2.0 * PI * PI * 10.0 * 4.0;
    let a = 4.0 * PI * PI * 10.0 * 2.0;
    assert_solid(&b, v, a, [-12.0, -12.0, -2.0], [12.0, 12.0, 2.0], 1e-11);
}

/// The lemon: the segment of the disk of radius `r` about (−d, 0) cut off by the axis x = 0, its
/// arc's circle across the axis from the arc, turned through `angle`.
fn lemon(r: f64, d: f64, angle: f64) -> Brep {
    let reach = (d / r).acos();
    let top = (r * r - d * d).sqrt();
    let p = Profile::outline(vec![
        NamedSegment::arc(Vec2::new(-d, 0.0), r, -reach, 2.0 * reach, "skin"),
        NamedSegment::line(Vec2::new(0.0, top), Vec2::new(0.0, -top), "axis"),
    ]);
    revolve(&p, &xz_frame(), Vec3::ZERO, Vec3::Z, angle, "lemon").unwrap()
}

#[test]
fn an_arc_whose_circle_lies_across_the_axis_turns_into_a_lemon() {
    let (r, d): (f64, f64) = (50.0, 30.0);
    let theta = (d / r).acos();
    let top = (r * r - d * d).sqrt();
    // The segment's area, and its first moment about its chord: 2π times that is the volume.
    let segment = r * r * theta - d * top;
    let moment = 2.0 / 3.0 * top.powi(3) - d * segment;
    let skin = 4.0 * PI * r * (r * theta.sin() - d * theta);
    let b = lemon(r, d, 2.0 * PI);
    assert_eq!(b.face_count(), 1);
    let w = r - d;
    assert_solid(
        &b,
        2.0 * PI * moment,
        skin,
        [-w, -w, -top],
        [w, w, top],
        1e-11,
    );
    // half a turn has the segment as its two flat ends
    let b = lemon(r, d, PI);
    assert_eq!(b.face_count(), 3);
    let (lo, hi) = ([-w, 0.0, -top], [w, w, top]);
    assert_solid(&b, PI * moment, skin / 2.0 + 2.0 * segment, lo, hi, 1e-11);
}

/// The closed uniform quadratic on the square of half-side `h` about `(cx, cy)`: four parabolic
/// arcs, each from the middle of one side to the middle of the next.
fn rounded_square(cx: f64, cy: f64, h: f64) -> Profile {
    let corners = [(h, h), (-h, h), (-h, -h), (h, -h)];
    let polygon: Vec<Vec3> = corners
        .iter()
        .map(|&(x, y)| Vec3::new(cx + x, cy + y, 0.0))
        .collect();
    let curve = springrep::geom::BSpline::periodic_uniform(2, &polygon).unwrap();
    let side = Segment::Spline {
        curve,
        reversed: false,
    };
    Profile::outline(vec![NamedSegment::new(side, "side")])
}

/// The area of [`rounded_square`] (the square less a third of each corner's triangle the arc cuts
/// off) and the length of its outline, four arcs h(1 + ln(1 + √2)/√2) long.
fn rounded_square_measures(h: f64) -> (f64, f64) {
    let area = 4.0 * h * h - 4.0 * (h * h / 2.0) / 3.0;
    let arc = h * (1.0 + (1.0 + 2f64.sqrt()).ln() / 2f64.sqrt());
    (area, 4.0 * arc)
}

#[test]
fn a_periodic_quadratic_profile_extrudes_and_turns_into_closed_sides() {
    let h = 10.0;
    let (section, outline) = rounded_square_measures(h);
    let b = extrude(&rounded_square(0.0, 0.0, h), &Frame::WORLD, 10.0, "prism").unwrap();
    let (lo, hi) = ([-h, -h, 0.0], [h, h, 10.0]);
    assert_solid(
        &b,
        10.0 * section,
        2.0 * section + 10.0 * outline,
        lo,
        hi,
        1e-9,
    );
    assert_eq!(b.face_count(), 3);
    // The section of half-side 3 about (10, 0), turned whole: Pappus on both.
    let h = 3.0;
    let (section, outline) = rounded_square_measures(h);
    let ring = rounded_square(10.0, 0.0, h);
    let b = revolve(&ring, &xz_frame(), Vec3::ZERO, Vec3::Z, 2.0 * PI, "ring").unwrap();
    let (lo, hi) = ([-13.0, -13.0, -h], [13.0, 13.0, h]);
    let path = 2.0 * PI * 10.0;
    assert_solid(&b, path * section, path * outline, lo, hi, 1e-9);
    assert_eq!(b.face_count(), 1);
}

#[test]
fn turned_stack_with_a_cone() {
    let pts = [
        (0.0, 0.0),
        (20.0, 0.0),
        (20.0, 10.0),
        (10.0, 10.0),
        (10.0, 28.0),
        (8.0, 30.0),
        (0.0, 30.0),
    ];
    let pts: Vec<Vec2> = pts.iter().map(|&(x, y)| Vec2::new(x, y)).collect();
    let p = Profile::polygon(&pts, &["a", "b", "c", "d", "e", "f", "axis"]);
    let b = revolve(&p, &xz_frame(), Vec3::ZERO, Vec3::Z, 2.0 * PI, "t").unwrap();
    let frustum = PI * 2.0 / 3.0 * (100.0 + 80.0 + 64.0);
    let v = PI * 400.0 * 10.0 + PI * 100.0 * 18.0 + frustum;
    let a = 400.0 * PI
        + 400.0 * PI
        + 300.0 * PI
        + 360.0 * PI
        + 64.0 * PI
        + PI * 18.0 * 2.0 * 2f64.sqrt();
    assert_solid(&b, v, a, [-20.0, -20.0, 0.0], [20.0, 20.0, 30.0], 1e-12);
    assert_eq!(b.face_count(), 6);
}

#[test]
fn revolving_a_spline_makes_a_surface_of_revolution() {
    // A spline bulge on the outside of a tube section: the volume by Pappus would need the
    // spline's centroid, so check against the tessellation instead, and validity exactly.
    let seg = |segment: Segment, name: &str| NamedSegment::new(segment, name);
    let spline = springrep::geom::BSpline::interpolate(&[
        Vec3::new(10.0, 0.0, 0.0),
        Vec3::new(12.0, 3.0, 0.0),
        Vec3::new(11.0, 7.0, 0.0),
        Vec3::new(10.0, 10.0, 0.0),
    ])
    .unwrap();
    let p = Profile {
        loops: vec![ProfileLoop {
            segments: vec![
                seg(
                    Segment::Line {
                        a: Vec2::new(5.0, 0.0),
                        b: Vec2::new(10.0, 0.0),
                    },
                    "bottom",
                ),
                seg(
                    Segment::Spline {
                        curve: spline,
                        reversed: false,
                    },
                    "bulge",
                ),
                seg(
                    Segment::Line {
                        a: Vec2::new(10.0, 10.0),
                        b: Vec2::new(5.0, 10.0),
                    },
                    "top",
                ),
                seg(
                    Segment::Line {
                        a: Vec2::new(5.0, 10.0),
                        b: Vec2::new(5.0, 0.0),
                    },
                    "bore",
                ),
            ],
        }],
    };
    let b = revolve(&p, &xz_frame(), Vec3::ZERO, Vec3::Z, 2.0 * PI, "r").unwrap();
    assert!(check::check(&b).is_empty());
    let v = measure::volume(&b);
    let m = mesh::tessellate(&b, &COARSE).unwrap();
    let r = mesh::report(&b, &m, b.solid_ids().next().unwrap());
    assert!(r.watertight(), "{r:?}");
    assert!((r.volume - v).abs() < 5e-3 * v, "{} vs {v}", r.volume);
    let bb = measure::bbox(&b);
    assert!(bb.max.x > 12.0 && bb.max.x < 12.5);
}

#[test]
fn bad_dimensions_are_invalid_input() {
    let rect = |w: f64| Profile::rect(Vec2::ZERO, w, 1.0);
    let bad = [
        extrude(&rect(f64::NAN), &Frame::WORLD, 1.0, "e"),
        extrude(&rect(1e-9), &Frame::WORLD, 1.0, "e"),
        extrude(&rect(1.0), &Frame::WORLD, f64::INFINITY, "e"),
        extrude(&rect(1.0), &Frame::WORLD, f64::NAN, "e"),
    ];
    for r in bad {
        assert!(matches!(r, Err(Error::InvalidInput(_))), "{r:?}");
    }
}

#[test]
fn a_circle_sweep_has_walls_that_thicken() {
    let (side, radius, thickness) = (4.0, 20.0, 1.0);
    let path = Curve::Circle(Circle {
        frame: Frame::WORLD,
        radius,
    });
    let sketch = Frame::new(Vec3::X * radius, Vec3::Y, Vec3::X).unwrap();
    let square = Profile::rect(Vec2::ZERO, side, side);
    let range = (0.0, FRAC_PI_2);
    let bent = along_curve(&square, &sketch, &path, range, 0.0, "bend").unwrap();
    // By Pappus the volume is the section area times its centroid's travel.
    let travel = radius * FRAC_PI_2;
    assert!(check::check(&bent).is_empty());
    assert!((measure::volume(&bent) - side * side * travel).abs() < tol::LINEAR);

    let walls: Vec<_> = bent
        .face_ids()
        .filter(|&f| {
            let names = &bent.face(f).names;
            !names
                .iter()
                .any(|n| n.face == FaceName::START || n.face == FaceName::END)
        })
        .collect();
    let sheet = sheet::from_faces(&bent, &walls).unwrap();
    let thick = sheet::thicken(&sheet, thickness, 0.0, Corners::Sharp, "thick").unwrap();
    let outer = side + 2.0 * thickness;
    let wall_area = outer * outer - side * side;
    assert!(check::check(&thick).is_empty());
    assert!((measure::volume(&thick) - wall_area * travel).abs() < tol::LINEAR);

    // A small twist keeps the fitted walls, so their names and ids can be compared.
    let fitted = along_curve(&square, &sketch, &path, range, 0.01, "bend").unwrap();
    assert!(bent.face_ids().eq(fitted.face_ids()));
    for f in bent.face_ids() {
        assert_eq!(bent.face(f).names, fitted.face(f).names);
    }
    let edge_names = |b: &Brep| {
        b.edge_ids()
            .map(|e| {
                let faces = b
                    .edge_uses(e)
                    .iter()
                    .map(|&c| b.coedge_face(c))
                    .collect::<BTreeSet<_>>();
                (e, faces)
            })
            .collect::<Vec<_>>()
    };
    assert_eq!(edge_names(&bent), edge_names(&fitted));
}

fn turned(profile: &Profile, sketch: &Frame, radius: f64, angle: f64) -> springrep::Result<Brep> {
    let path = Curve::Circle(Circle {
        frame: Frame::WORLD,
        radius,
    });
    along_curve(profile, sketch, &path, (0.0, angle), 0.0, "bend")
}

fn assert_turned(b: &Brep, volume: f64) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{issues:?}");
    let v = measure::volume(b);
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "volume {v} vs {volume}"
    );
}

fn caps(b: &Brep) -> usize {
    b.face_ids()
        .filter(|&f| {
            b.face(f)
                .names
                .iter()
                .any(|n| n.face == FaceName::START || n.face == FaceName::END)
        })
        .count()
}

#[test]
fn a_circle_sweep_takes_a_sketch_facing_back() {
    let radius = 20.0;
    let start = Vec3::X * radius;
    let sketch = Frame::new(start, -Vec3::Y, Vec3::X).unwrap();
    let bent = turned(
        &Profile::rect(Vec2::ZERO, 4.0, 4.0),
        &sketch,
        radius,
        FRAC_PI_2,
    )
    .unwrap();
    assert_turned(&bent, 160.0 * PI);
    let start_cap = bent
        .face_ids()
        .find(|&f| bent.face(f).names.iter().any(|n| n.face == FaceName::START))
        .unwrap();
    let Surface::Plane(plane) = &bent.face(start_cap).surface else {
        panic!("the start cap is not a plane");
    };
    assert!(plane.frame.origin.y.abs() < tol::LINEAR);
    assert!(plane.frame.z.cross(Vec3::Y).norm() < tol::ANGULAR);
    // It turns the same way as the path, through the first quadrant.
    let bb = measure::bbox(&bent);
    assert!(bb.min.x > -tol::LINEAR && bb.min.y > -tol::LINEAR, "{bb:?}");
}

#[test]
fn a_circle_sweep_matches_pappus() {
    let (r, big) = (5.0, 20.0);
    let sketch = Frame::new(Vec3::X * big, Vec3::Y, Vec3::X).unwrap();
    let disc = Profile::circle(Vec2::ZERO, 2.0 * r);
    let area = PI * r * r;
    assert_turned(
        &turned(&disc, &sketch, big, FRAC_PI_2).unwrap(),
        area * big * FRAC_PI_2,
    );
    let ring = turned(&disc, &sketch, big, TAU).unwrap();
    assert_turned(&ring, area * big * TAU);
    assert_eq!(caps(&ring), 0);

    let small = 2.0;
    let near = Frame::new(Vec3::X * small, Vec3::Y, Vec3::X).unwrap();
    let on_axis = turned(
        &Profile::rect(Vec2::ZERO, 4.0, 4.0),
        &near,
        small,
        FRAC_PI_2,
    )
    .unwrap();
    assert_turned(&on_axis, 16.0 * small * FRAC_PI_2);
    let touching = turned(&Profile::circle(Vec2::ZERO, 4.0), &near, small, TAU).unwrap();
    assert_turned(&touching, 4.0 * PI * small * TAU);

    let across = Frame::new(Vec3::X, Vec3::Y, Vec3::X).unwrap();
    let result = turned(
        &Profile::rect(Vec2::ZERO, 4.0, 4.0),
        &across,
        1.0,
        FRAC_PI_2,
    );
    assert!(
        matches!(result, Err(Error::InvalidInput(_))),
        "{:?}",
        result.as_ref().map(measure::volume)
    );
}

#[test]
fn a_circle_sweep_refuses_more_than_a_turn() {
    let radius = 20.0;
    let path = Curve::Circle(Circle {
        frame: Frame::WORLD,
        radius,
    });
    let sketch = Frame::new(Vec3::X * radius, Vec3::Y, Vec3::X).unwrap();
    let square = Profile::rect(Vec2::ZERO, 4.0, 4.0);
    let result = along_curve(&square, &sketch, &path, (0.0, TAU + 0.5), 0.0, "bend");
    assert!(
        matches!(result, Err(Error::InvalidInput(_))),
        "{:?}",
        result.as_ref().map(measure::volume)
    );
}

#[derive(Debug, PartialEq, Eq)]
struct SurfaceCounts {
    planes: usize,
    cylinders: usize,
    cones: usize,
    tori: usize,
    revolutions: usize,
    nurbs: usize,
}

fn surface_counts(b: &Brep) -> SurfaceCounts {
    let mut counts = SurfaceCounts {
        planes: 0,
        cylinders: 0,
        cones: 0,
        tori: 0,
        revolutions: 0,
        nurbs: 0,
    };
    for f in b.face_ids() {
        match &b.face(f).surface {
            Surface::Plane(_) => counts.planes += 1,
            Surface::Cylinder(_) => counts.cylinders += 1,
            Surface::Cone(_) => counts.cones += 1,
            Surface::Torus(_) => counts.tori += 1,
            Surface::Revolution(_) => counts.revolutions += 1,
            Surface::Nurbs(_) => counts.nurbs += 1,
            _ => {}
        }
    }
    counts
}

#[test]
fn an_off_plane_arc_sweep_emits_exact_revolved_walls() {
    let (w, h, r) = (6.0, 4.0, 1.0);
    let (hw, hh) = (0.5 * w, 0.5 * h);
    let line = |a, b, n| NamedSegment::new(Segment::Line { a, b }, n);
    let arc = |c, s, n| {
        NamedSegment::new(
            Segment::Arc {
                center: c,
                radius: r,
                start: s,
                sweep: FRAC_PI_2,
            },
            n,
        )
    };
    let profile = Profile {
        loops: vec![ProfileLoop {
            segments: vec![
                line(Vec2::new(-hw + r, -hh), Vec2::new(hw - r, -hh), "b"),
                arc(Vec2::new(hw - r, -hh + r), -FRAC_PI_2, "br"),
                line(Vec2::new(hw, -hh + r), Vec2::new(hw, hh - r), "r"),
                arc(Vec2::new(hw - r, hh - r), 0.0, "tr"),
                line(Vec2::new(hw - r, hh), Vec2::new(-hw + r, hh), "t"),
                arc(Vec2::new(-hw + r, hh - r), FRAC_PI_2, "tl"),
                line(Vec2::new(-hw, hh - r), Vec2::new(-hw, -hh + r), "l"),
                arc(Vec2::new(-hw + r, -hh + r), PI, "bl"),
            ],
        }],
    }
    .normalized()
    .unwrap();
    let radius = 25.0;
    let area = w * h - (4.0 - PI) * r * r;
    let sketch = Frame::new(Vec3::X * radius, Vec3::Y, Vec3::X).unwrap();
    let sweep = |p: &Profile, delta: f64, angle: f64, options: &SweepOptions| {
        let path = Curve::Circle(Circle {
            frame: Frame::new(Vec3::Y * delta, Vec3::Z, Vec3::X).unwrap(),
            radius,
        });
        along_curve_with(p, &sketch, &path, (0.0, angle), options, "s").unwrap()
    };

    let delta = 0.054;
    let r_out = (radius + hw).hypot(delta);
    let r_in = (radius - hw).hypot(delta);

    let on_plane = sweep(&profile, 0.0, PI, &SweepOptions::default());
    assert_turned(&on_plane, PI * radius * area);
    assert_eq!(
        surface_counts(&on_plane),
        SurfaceCounts {
            planes: 4,
            cylinders: 2,
            cones: 0,
            tori: 4,
            revolutions: 0,
            nurbs: 0,
        }
    );

    let off_plane_half = SurfaceCounts {
        planes: 4,
        cylinders: 2,
        cones: 0,
        tori: 0,
        revolutions: 4,
        nurbs: 0,
    };

    let half = sweep(&profile, delta, PI, &SweepOptions::default());
    assert_turned(&half, PI * radius * area);
    assert_eq!(surface_counts(&half), off_plane_half);
    let mut cyl_radii: Vec<f64> = half
        .face_ids()
        .filter_map(|f| match &half.face(f).surface {
            Surface::Cylinder(c) => Some(c.radius),
            _ => None,
        })
        .collect();
    cyl_radii.sort_by(f64::total_cmp);
    assert!((cyl_radii[0] - r_in).abs() < 1e-12);
    assert!((cyl_radii[1] - r_out).abs() < 1e-12);
    let bb = measure::bbox(&half);
    assert!((bb.min - Vec3::new(-(radius + hw), 0.0, -hh)).max_abs() < tol::LINEAR);
    assert!((bb.max - Vec3::new(r_out, delta + r_out, hh)).max_abs() < tol::LINEAR);

    let other_side = sweep(&profile, -delta, PI, &SweepOptions::default());
    assert_turned(&other_side, PI * radius * area);
    assert_eq!(surface_counts(&other_side), off_plane_half);
    let bb = measure::bbox(&other_side);
    assert!((bb.min - Vec3::new(-r_out, -2.0 * delta, -hh)).max_abs() < tol::LINEAR);
    assert!((bb.max - Vec3::new(radius + hw, -delta + r_out, hh)).max_abs() < tol::LINEAR);

    let full = sweep(&profile, delta, TAU, &SweepOptions::default());
    assert_turned(&full, TAU * radius * area);
    assert_eq!(caps(&full), 0);
    assert_eq!(
        surface_counts(&full),
        SurfaceCounts {
            planes: 2,
            cylinders: 2,
            cones: 0,
            tori: 0,
            revolutions: 4,
            nurbs: 0,
        }
    );
    let bb = measure::bbox(&full);
    assert!((bb.min - Vec3::new(-r_out, delta - r_out, -hh)).max_abs() < tol::LINEAR);
    assert!((bb.max - Vec3::new(r_out, delta + r_out, hh)).max_abs() < tol::LINEAR);

    let frenet = sweep(
        &profile,
        delta,
        PI,
        &SweepOptions::default().frame(FrameMode::Frenet),
    );
    assert_turned(&frenet, PI * radius * area);
    assert_eq!(surface_counts(&frenet), off_plane_half);

    let ellipse = Profile {
        loops: vec![ProfileLoop {
            segments: vec![NamedSegment::new(
                Segment::Ellipse {
                    center: Vec2::ZERO,
                    rotation: 0.0,
                    major: 3.0,
                    minor: 2.0,
                    start: 0.0,
                    sweep: TAU,
                },
                "ell",
            )],
        }],
    }
    .normalized()
    .unwrap();
    let half_ell = sweep(&ellipse, delta, PI, &SweepOptions::default());
    assert_turned(&half_ell, PI * radius * (6.0 * PI));
    assert_eq!(
        surface_counts(&half_ell),
        SurfaceCounts {
            planes: 2,
            cylinders: 0,
            cones: 0,
            tori: 0,
            revolutions: 1,
            nurbs: 0,
        }
    );
    let bb = measure::bbox(&half_ell);
    assert!((bb.max.y - (delta + r_out)).abs() < tol::LINEAR);
    let full_ell = sweep(&ellipse, delta, TAU, &SweepOptions::default());
    assert_turned(&full_ell, TAU * radius * (6.0 * PI));
    assert_eq!(
        surface_counts(&full_ell),
        SurfaceCounts {
            planes: 0,
            cylinders: 0,
            cones: 0,
            tori: 0,
            revolutions: 1,
            nurbs: 0,
        }
    );
}

#[test]
fn an_off_plane_arc_sweep_keeps_slanted_walls_revolved_and_refuses_axis_crossings() {
    let radius = 25.0;
    let delta = 0.5;
    let sketch = Frame::new(Vec3::X * radius, Vec3::Y, Vec3::X).unwrap();
    let path = Curve::Circle(Circle {
        frame: Frame::new(Vec3::Y * delta, Vec3::Z, Vec3::X).unwrap(),
        radius,
    });
    let opts = SweepOptions::default();

    // Right trapezoid: [22, 26] × [-2, 2] plus right triangle from x = 26 to 28 at y = -2.
    let line = |a, b, n| NamedSegment::new(Segment::Line { a, b }, n);
    let trapezoid = Profile {
        loops: vec![ProfileLoop {
            segments: vec![
                line(Vec2::new(-3.0, -2.0), Vec2::new(3.0, -2.0), "b"),
                line(Vec2::new(3.0, -2.0), Vec2::new(1.0, 2.0), "s"),
                line(Vec2::new(1.0, 2.0), Vec2::new(-3.0, 2.0), "t"),
                line(Vec2::new(-3.0, 2.0), Vec2::new(-3.0, -2.0), "l"),
            ],
        }],
    }
    .normalized()
    .unwrap();
    let quarter =
        along_curve_with(&trapezoid, &sketch, &path, (0.0, FRAC_PI_2), &opts, "s").unwrap();
    assert_turned(
        &quarter,
        FRAC_PI_2 * (16.0 * 24.0 + 4.0 * (26.0 + 2.0 / 3.0)),
    );
    // Slanted line off the axis sweeps a hyperboloid of revolution, not a cone or NURBS.
    assert_eq!(
        surface_counts(&quarter),
        SurfaceCounts {
            planes: 4,
            cylinders: 1,
            cones: 0,
            tori: 0,
            revolutions: 1,
            nurbs: 0,
        }
    );

    let disc = Profile::circle(Vec2::ZERO, 4.0);
    let half_disc = along_curve_with(&disc, &sketch, &path, (0.0, PI), &opts, "s").unwrap();
    assert_turned(&half_disc, PI * radius * (4.0 * PI));
    assert_eq!(
        surface_counts(&half_disc),
        SurfaceCounts {
            planes: 2,
            cylinders: 0,
            cones: 0,
            tori: 0,
            revolutions: 1,
            nurbs: 0,
        }
    );
    let full_disc = along_curve_with(&disc, &sketch, &path, (0.0, TAU), &opts, "s").unwrap();
    assert_turned(&full_disc, TAU * radius * (4.0 * PI));
    assert_eq!(
        surface_counts(&full_disc),
        SurfaceCounts {
            planes: 0,
            cylinders: 0,
            cones: 0,
            tori: 0,
            revolutions: 1,
            nurbs: 0,
        }
    );

    let square = Profile::rect(Vec2::ZERO, 4.0, 4.0);
    for (sk, angle) in [
        (sketch, TAU + 0.5),
        (Frame::new(Vec3::X, Vec3::Y, Vec3::X).unwrap(), FRAC_PI_2),
        (
            Frame::new(Vec3::X * 2.0, Vec3::Y, Vec3::X).unwrap(),
            FRAC_PI_2,
        ),
    ] {
        let r = along_curve_with(&square, &sk, &path, (0.0, angle), &opts, "s");
        assert!(matches!(r, Err(Error::InvalidInput(_))), "{r:?}");
    }
    let direct = revolve(&square, &sketch, Vec3::Y * delta, Vec3::Z, PI, "r");
    assert!(matches!(direct, Err(Error::InvalidInput(_))), "{direct:?}");
}

#[test]
fn a_revolved_cubic_with_close_extremes_keeps_its_tight_box() {
    use springrep::geom::BSpline;

    // Cubic radial profile on [0, 1] whose derivative is 300(t − 0.93)(t − 0.994), placing both
    // stationary points inside the last twelfth; the maximum radius at t = 0.93 is 98.73874.
    let rs = [10.0, 102.442, 98.684, 98.726];
    let zs = [-45.0, -15.0, 15.0, 45.0];
    let t = 0.93_f64;
    let s = 1.0 - t;
    let r_max = [s * s * s, 3.0 * t * s * s, 3.0 * t * t * s, t * t * t]
        .iter()
        .zip(rs)
        .map(|(b, r)| b * r)
        .sum::<f64>();
    let curve = BSpline::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        (0..4).map(|i| Vec3::new(rs[i], zs[i], 0.0)).collect(),
    )
    .unwrap();
    let profile_closed_at = |x_close: f64| {
        let mut segments = vec![NamedSegment::new(
            Segment::Spline {
                curve: curve.clone(),
                reversed: false,
            },
            "side",
        )];
        let corners = [
            Vec2::new(rs[3], zs[3]),
            Vec2::new(x_close, zs[3]),
            Vec2::new(x_close, zs[0]),
            Vec2::new(rs[0], zs[0]),
        ];
        for w in corners.windows(2) {
            segments.push(NamedSegment::new(Segment::Line { a: w[0], b: w[1] }, "cap"));
        }
        Profile {
            loops: vec![ProfileLoop { segments }],
        }
    };

    let xz = Frame::new(Vec3::ZERO, -Vec3::Y, Vec3::X).unwrap();
    let barrel = revolve(&profile_closed_at(0.0), &xz, Vec3::ZERO, Vec3::Z, TAU, "b").unwrap();
    let side = barrel
        .face_ids()
        .find(|&f| matches!(barrel.face(f).surface, Surface::Revolution(_)))
        .unwrap();
    for bb in [
        measure::bbox(&barrel),
        measure::loose_bbox(&barrel),
        measure::face_bbox(&barrel, side),
    ] {
        assert!((bb.min.x + r_max).abs() < tol::LINEAR, "{bb:?}");
        assert!((bb.max.x - r_max).abs() < tol::LINEAR, "{bb:?}");
        assert!((bb.min.y + r_max).abs() < tol::LINEAR, "{bb:?}");
        assert!((bb.max.y - r_max).abs() < tol::LINEAR, "{bb:?}");
    }

    let delta = 0.054;
    let path = Curve::Circle(Circle {
        frame: Frame::new(Vec3::Y * delta, Vec3::Z, Vec3::X).unwrap(),
        radius: 25.0,
    });
    let offset = along_curve_with(
        &profile_closed_at(5.0),
        &xz,
        &path,
        (0.0, PI),
        &SweepOptions::default(),
        "s",
    )
    .unwrap();
    assert!(check::check(&offset).is_empty());
    let want_max_y = delta + r_max.hypot(delta);
    let bb = measure::bbox(&offset);
    assert!(
        (bb.max.y - want_max_y).abs() < tol::LINEAR,
        "max.y {} vs {want_max_y}",
        bb.max.y
    );
    assert!(measure::loose_bbox(&offset).max.y >= want_max_y - tol::LINEAR);
}

#[test]
fn revolved_box_handles_repeated_knots_narrow_spans_and_near_axial_queries() {
    use springrep::geom::{BSpline, NurbsCurve};
    use springrep::math::Transform;

    let delta = 0.054;
    let radius = 25.0;
    let xz = Frame::new(Vec3::ZERO, -Vec3::Y, Vec3::X).unwrap();
    let path = Curve::Circle(Circle {
        frame: Frame::new(Vec3::Y * delta, Vec3::Z, Vec3::X).unwrap(),
        radius,
    });
    let opts = SweepOptions::default();

    // 1. Degree-2 B-spline with a repeated internal knot: first span has r(t) = 10 + 20t − 15t²,
    // peaking at r = 50/3 at t = 2/3.
    let join_pts = [
        (10.0, -4.0),
        (20.0, -2.0),
        (15.0, 0.0),
        (12.5, 1.0),
        (10.0, 4.0),
    ];
    let join_curve = BSpline::new(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0],
        join_pts
            .iter()
            .map(|&(x, y)| Vec3::new(x, y, 0.0))
            .collect(),
    )
    .unwrap();
    let join_profile = |x_close: f64| {
        let mut segments = vec![NamedSegment::new(
            Segment::Spline {
                curve: join_curve.clone(),
                reversed: false,
            },
            "side",
        )];
        let corners = [
            Vec2::new(10.0, 4.0),
            Vec2::new(x_close, 4.0),
            Vec2::new(x_close, -4.0),
            Vec2::new(10.0, -4.0),
        ];
        for w in corners.windows(2) {
            segments.push(NamedSegment::new(Segment::Line { a: w[0], b: w[1] }, "cap"));
        }
        Profile {
            loops: vec![ProfileLoop { segments }],
        }
    };
    let r_peak = 50.0 / 3.0;
    let join_rev = revolve(&join_profile(0.0), &xz, Vec3::ZERO, Vec3::Z, TAU, "j").unwrap();
    let side = join_rev
        .face_ids()
        .find(|&f| matches!(join_rev.face(f).surface, Surface::Revolution(_)))
        .unwrap();
    for bb in [
        measure::bbox(&join_rev),
        measure::loose_bbox(&join_rev),
        measure::face_bbox(&join_rev, side),
    ] {
        assert!((bb.min.x + r_peak).abs() < tol::LINEAR, "{bb:?}");
        assert!((bb.max.x - r_peak).abs() < tol::LINEAR, "{bb:?}");
        assert!((bb.min.y + r_peak).abs() < tol::LINEAR, "{bb:?}");
        assert!((bb.max.y - r_peak).abs() < tol::LINEAR, "{bb:?}");
    }
    let join_off = along_curve_with(&join_profile(5.0), &xz, &path, (0.0, PI), &opts, "j").unwrap();
    assert!(check::check(&join_off).is_empty());
    let want_join_y = delta + r_peak.hypot(delta);
    let bb = measure::bbox(&join_off);
    assert!(
        (bb.max.y - want_join_y).abs() < tol::LINEAR,
        "join_off max.y {} vs {want_join_y}",
        bb.max.y
    );
    assert!(measure::loose_bbox(&join_off).max.y >= want_join_y - tol::LINEAR);

    // 2. Narrow-span cubic NURBS (unit and rational weights) and tilted multi-span B-spline.
    let knots = vec![
        0.0, 0.0, 0.0, 0.0, 0.43, 0.445, 0.46, 0.475, 0.49, 1.0, 1.0, 1.0, 1.0,
    ];
    let peak_ctrl: Vec<Vec3> = (0..9)
        .map(|i| {
            let z = 8.0 * (knots[i + 1] + knots[i + 2] + knots[i + 3]) / 3.0 - 4.0;
            let x = if i == 4 { 10.3 } else { 10.0 };
            Vec3::new(x, z, 0.0)
        })
        .collect();
    let close_at_5 = |seg: Segment| {
        let mut segments = vec![NamedSegment::new(seg, "side")];
        let corners = [
            Vec2::new(10.0, 4.0),
            Vec2::new(5.0, 4.0),
            Vec2::new(5.0, -4.0),
            Vec2::new(10.0, -4.0),
        ];
        for w in corners.windows(2) {
            segments.push(NamedSegment::new(Segment::Line { a: w[0], b: w[1] }, "cap"));
        }
        Profile {
            loops: vec![ProfileLoop { segments }],
        }
    };
    for (w4, r_true) in [(1.0_f64, 10.2_f64), (2.0, 10.24)] {
        let mut weights = vec![1.0; 9];
        weights[4] = w4;
        let nc = NurbsCurve::new(3, knots.clone(), peak_ctrl.clone(), Some(weights)).unwrap();
        let prof = close_at_5(Segment::Nurbs {
            curve: nc,
            reversed: false,
        });
        let solid = along_curve_with(&prof, &xz, &path, (0.0, PI), &opts, "p").unwrap();
        assert!(check::check(&solid).is_empty());
        let want_y = delta + r_true.hypot(delta);
        let bb = measure::bbox(&solid);
        assert!(
            (bb.max.y - want_y).abs() < tol::LINEAR,
            "w4={w4} max.y {} vs {want_y}",
            bb.max.y
        );
        assert!(measure::loose_bbox(&solid).max.y >= want_y - tol::LINEAR);
    }

    let bs = BSpline::new(3, knots, peak_ctrl).unwrap();
    let peak_bs_prof = close_at_5(Segment::Spline {
        curve: bs.clone(),
        reversed: false,
    });
    let tilt = Transform::rotation(Vec3::ZERO, Vec3::X, -0.01);
    let tilted_xz = xz.transformed(&tilt);
    let tilted_path = Curve::Circle(Circle {
        frame: Frame::new(Vec3::Y * delta, Vec3::Z, Vec3::X)
            .unwrap()
            .transformed(&tilt),
        radius,
    });
    let tilted = along_curve_with(
        &peak_bs_prof,
        &tilted_xz,
        &tilted_path,
        (0.0, PI),
        &opts,
        "t",
    )
    .unwrap();
    assert!(check::check(&tilted).is_empty());
    let p_mid = bs.eval(0.46);
    let world_mid = tilted_xz.at(p_mid.x, p_mid.y);
    let axis_origin = tilt.point(Vec3::Y * delta);
    let axis_dir = tilt.vector(Vec3::Z);
    let mut best_y = f64::NEG_INFINITY;
    for k in 0..=180 {
        let ang = PI * k as f64 / 180.0;
        let q = Transform::rotation(axis_origin, axis_dir, ang).point(world_mid);
        best_y = best_y.max(q.y);
    }
    let bb = measure::bbox(&tilted);
    assert!(
        bb.max.y >= best_y - tol::LINEAR,
        "tilted max.y {} below sample {best_y}",
        bb.max.y
    );

    // 3. Near-axial revolution query at R = 5000 mm must not lose the true azimuth.
    let a = Vec3::new(9e-11, 0.0, 1.0).unit().unwrap();
    let sk = Frame::new(Vec3::ZERO, Vec3::Y.cross(a), Vec3::Y).unwrap();
    let r_big = 5000.0;
    let ell = Profile {
        loops: vec![ProfileLoop {
            segments: vec![NamedSegment::new(
                Segment::Ellipse {
                    center: Vec2::new(r_big, 0.0),
                    rotation: 0.0,
                    major: 2.0,
                    minor: 1.0,
                    start: 0.0,
                    sweep: TAU,
                },
                "ell",
            )],
        }],
    }
    .normalized()
    .unwrap();
    let ring = revolve(&ell, &sk, Vec3::ZERO, a, TAU, "a").unwrap();
    let face = ring
        .face_ids()
        .find(|&f| matches!(ring.face(f).surface, Surface::Revolution(_)))
        .unwrap();
    let actual_z = ring.face(face).surface.eval(FRAC_PI_2, FRAC_PI_2).z;
    for bb in [
        measure::bbox(&ring),
        measure::loose_bbox(&ring),
        measure::face_bbox(&ring, face),
    ] {
        assert!(
            bb.max.z >= actual_z - 1e-12,
            "near-axial max.z {} below {actual_z}",
            bb.max.z
        );
    }
}

#[test]
fn an_off_plane_arc_sweep_preserves_marginal_starts_and_prior_validation() {
    let delta = 0.054;
    let radius = 25.0;
    let path = Curve::Circle(Circle {
        frame: Frame::new(Vec3::Y * delta, Vec3::Z, Vec3::X).unwrap(),
        radius,
    });
    let opts = SweepOptions::default();

    // Nonzero start (−π/4, π/4) with profile touching or just inside X = 0 stays valid.
    let square = Profile::rect(Vec2::ZERO, 4.0, 4.0);
    let disc = Profile::circle(Vec2::ZERO, 4.0);
    let range = (-0.25 * PI, 0.25 * PI);
    for shift in [0.0, 9e-8] {
        let sk = Frame::new(Vec3::X * (2.0 + shift), Vec3::Y, Vec3::X).unwrap();
        let b_sq = along_curve_with(&square, &sk, &path, range, &opts, "s").unwrap();
        assert_turned(&b_sq, FRAC_PI_2 * (2.0 + shift) * 16.0);
        let b_dc = along_curve_with(&disc, &sk, &path, range, &opts, "s").unwrap();
        assert_turned(&b_dc, FRAC_PI_2 * (2.0 + shift) * (4.0 * PI));
    }

    // Touching hole stays Unsupported; section on the opposite side at u0 = 0 stays InvalidInput.
    let sketch = Frame::new(Vec3::X * radius, Vec3::Y, Vec3::X).unwrap();
    let mut holed = Profile::rect(Vec2::ZERO, 4.0, 4.0);
    holed.loops.push(ProfileLoop {
        segments: vec![NamedSegment::new(
            Segment::Circle {
                center: Vec2::new(1.0, 0.0),
                radius: 1.0,
                ccw: false,
            },
            "hole",
        )],
    });
    let r_touch = along_curve_with(&holed, &sketch, &path, (0.0, FRAC_PI_2), &opts, "s");
    assert!(matches!(r_touch, Err(Error::Unsupported(_))), "{r_touch:?}");

    let opposite = Frame::new(Vec3::X * -radius, Vec3::Y, Vec3::X).unwrap();
    let r_opp = along_curve_with(&square, &opposite, &path, (0.0, 0.7), &opts, "s");
    assert!(matches!(r_opp, Err(Error::InvalidInput(_))), "{r_opp:?}");
}

#[test]
fn a_twisted_disc_that_misses_its_fit_is_a_numerical_error() {
    let radius = 10.0;
    let path = Curve::Circle(Circle {
        frame: Frame::WORLD,
        radius,
    });
    let sketch = Frame::new(Vec3::X * radius, Vec3::Y, Vec3::X).unwrap();
    let disc = Profile::circle(Vec2::ZERO, 1.0);
    let r = along_curve(&disc, &sketch, &path, (0.0, FRAC_PI_2), 128.0 * TAU, "bend");
    let volume = r.as_ref().map(measure::volume);
    assert!(matches!(r, Err(Error::Numerical(_))), "{volume:?}");
}

#[test]
fn a_disc_off_a_spline_path_that_fits_within_the_tolerance_at_the_limit_is_swept() {
    use springrep::geom::BSpline;

    // A disc beside a cubic path of four spans, whose wall fits its track at the stations' limit
    // to about 2e-8 mm: short of the tenth of the tolerance the stations aim for, within the
    // tolerance itself.
    let ctrl = [
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 1.773459305043224],
        [1.4666477166125422, 1.2495120950982006, 3.4914364557564808],
        [0.11258295452236, 0.30916169346364897, 5.1769020665962895],
        [0.39901818312602044, 0.3390264078128524, 7.228370675556924],
        [1.1903925080651216, -0.536217726952221, 9.308519097645132],
        [1.462007347536251, -1.5714904570894526, 11.309527098538428],
    ]
    .map(Vec3::from_array)
    .to_vec();
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0, 1.0];
    let path = Curve::BSpline(BSpline::new(3, knots, ctrl).unwrap());
    let radius = 0.13827793463108332;
    let disc = Profile::circle(Vec2::new(0.2343463265049385, 0.0), 2.0 * radius);
    let tube = along_curve(&disc, &Frame::WORLD, &path, (0.0, 1.0), 0.0, "tube").unwrap();
    let issues = check::check(&tube);
    assert!(issues.is_empty(), "{issues:?}");

    // The same disc centred on the path sweeps the path's length times its area (Pappus): the
    // length by five-point Gauss-Legendre quadrature, 64 panels to each of the four spans.
    let Curve::BSpline(spline) = &path else {
        unreachable!()
    };
    let (x, w) = (
        [0.0, 0.5384693101056831, 0.906179845938664],
        [0.5688888888888889, 0.47862867049936647, 0.23692688505618908],
    );
    let panels = 256;
    let mut length = 0.0;
    for k in 0..panels {
        let (a, b) = (k as f64 / panels as f64, (k + 1) as f64 / panels as f64);
        let (mid, half) = ((a + b) / 2.0, (b - a) / 2.0);
        for (i, &xi) in x.iter().enumerate() {
            for t in if xi == 0.0 {
                vec![mid]
            } else {
                vec![mid - half * xi, mid + half * xi]
            } {
                length += half * w[i] * spline.eval_ders(t, 1)[1].norm();
            }
        }
    }
    let centred = Profile::circle(Vec2::ZERO, 2.0 * radius);
    let rod = along_curve(&centred, &Frame::WORLD, &path, (0.0, 1.0), 0.0, "rod").unwrap();
    let issues = check::check(&rod);
    assert!(issues.is_empty(), "{issues:?}");
    let volume = PI * radius * radius * length;
    let v = measure::volume(&rod);
    assert!(
        (v - volume).abs() <= 1e-7 * volume,
        "volume {v} vs {volume}"
    );
}

#[test]
fn a_disc_along_a_gentle_spline_whose_wall_fits_only_past_512_intervals_is_swept() {
    use springrep::geom::BSpline;

    // A planar cubic path of four spans, about 313 mm long, that bends no tighter than 17.2 mm.
    // At 512 intervals the 3.5 mm disc's wall misses its track by 1.8e-6 mm and the 0.5 mm one's
    // by 2.5e-7 mm, both past the tolerance.
    let ctrl = [
        (0.0, 0.0),
        (-2.0, 15.0),
        (-9.0, 77.0),
        (110.0, 26.0),
        (204.0, 17.0),
        (205.0, -37.0),
        (205.0, -60.0),
    ]
    .map(|(x, z)| Vec3::new(x, 0.0, z))
    .to_vec();
    let breaks = [0.0, 40.0, 160.0, 240.0, 300.0];
    let knots = vec![
        0.0, 0.0, 0.0, 0.0, 40.0, 160.0, 240.0, 300.0, 300.0, 300.0, 300.0,
    ];
    let path = Curve::BSpline(BSpline::new(3, knots, ctrl).unwrap());
    let sketch = Frame::from_axis(Vec3::ZERO, path.d2(0.0).1).unwrap();

    // The path's length by five-point Gauss-Legendre quadrature, 64 panels to each span.
    let (x, w) = (
        [0.0, 0.5384693101056831, 0.906179845938664],
        [0.5688888888888889, 0.47862867049936647, 0.23692688505618908],
    );
    let panels = 64;
    let mut length = 0.0;
    for span in breaks.windows(2) {
        let h = (span[1] - span[0]) / panels as f64;
        for k in 0..panels {
            let (mid, half) = (span[0] + (k as f64 + 0.5) * h, h / 2.0);
            for (&xi, &wi) in x.iter().zip(&w) {
                let ts = if xi == 0.0 {
                    vec![mid]
                } else {
                    vec![mid - half * xi, mid + half * xi]
                };
                for t in ts {
                    length += half * wi * path.d2(t).1.norm();
                }
            }
        }
    }

    // The disc stays square to the path with its centre on it, clear of the centre of curvature,
    // so it sweeps its area times the path's length, and its rim the rim's length times the
    // path's length (Pappus), with the two end discs.
    for r in [0.5, 3.5] {
        let disc = Profile::circle(Vec2::ZERO, 2.0 * r);
        let tube = along_curve(&disc, &sketch, &path, (0.0, 300.0), 0.0, "tube").unwrap();
        let issues = check::check(&tube);
        assert!(issues.is_empty(), "{r}: {issues:?}");
        let volume = PI * r * r * length;
        let v = measure::volume(&tube);
        assert!(
            (v - volume).abs() <= 1e-9 * volume,
            "{r}: volume {v} vs {volume}"
        );
        let area = TAU * r * length + TAU * r * r;
        let a = measure::area(&tube);
        assert!((a - area).abs() <= 1e-9 * area, "{r}: area {a} vs {area}");
    }
}

/// Asserts `r` is refused as invalid input saying `words` at a point within 1e-6 of `at`, for one
/// of `meetings`.
fn refused_where_segments_meet(r: springrep::Result<Brep>, meetings: &[(&str, Vec2)]) {
    let Err(Error::InvalidInput(m)) = &r else {
        panic!("{:?}", r.map(|b| b.face_count()));
    };
    let (words, point) = m.split_once(" at (").expect("a point");
    let xy: Vec<f64> = point
        .trim_end_matches(')')
        .split(", ")
        .map(|x| x.parse().unwrap())
        .collect();
    let at = Vec2::new(xy[0], xy[1]);
    assert!(
        meetings
            .iter()
            .any(|&(w, q)| words == w && at.dist(q) < 1e-6),
        "{m}"
    );
}

fn extruded(profile: &Profile) -> springrep::Result<Brep> {
    extrude(profile, &Frame::WORLD, 5.0, "p")
}

fn spline(knots: Vec<f64>, xy: &[f64]) -> Segment {
    let ctrl = xy.chunks(2).map(|q| Vec3::new(q[0], q[1], 0.0)).collect();
    let curve = springrep::geom::BSpline::new(3, knots, ctrl).unwrap();
    Segment::Spline {
        curve,
        reversed: false,
    }
}

fn cubic(xy: &[f64]) -> Segment {
    spline(vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], xy)
}

fn bezier(xy: &[f64], weights: Vec<f64>) -> Segment {
    let ctrl = xy.chunks(2).map(|q| Vec2::new(q[0], q[1])).collect();
    Segment::Bezier { ctrl, weights }
}

/// `first` closed by straight sides through `corners` back to its start.
fn closed_by_lines(first: Segment, corners: &[f64]) -> Profile {
    let mut points = vec![first.end()];
    points.extend(corners.chunks(2).map(|q| Vec2::new(q[0], q[1])));
    points.push(first.start());
    let mut segments = vec![NamedSegment::new(first, "s")];
    segments.extend(
        points
            .windows(2)
            .map(|w| NamedSegment::line(w[0], w[1], "side")),
    );
    Profile::outline(segments)
}

#[test]
fn a_profile_whose_sides_cross_its_arc_is_refused() {
    // The half circle (x - 0.2)² + y² = 0.04, y ≥ 0, meets y = 4x/3 again at x = 36/250, 0.24
    // from the vertex they share, and y = 1.6 - 4x again at x = 64/170.
    let p = Vec2::new;
    let profile = Profile::outline(vec![
        NamedSegment::line(p(0.0, 0.0), p(0.3, 0.4), "a"),
        NamedSegment::line(p(0.3, 0.4), p(0.4, 0.0), "b"),
        NamedSegment::arc(p(0.2, 0.0), 0.2, 0.0, PI, "arch"),
    ]);
    refused_where_segments_meet(
        extruded(&profile),
        &[
            ("profile segments a and arch meet", p(0.144, 0.192)),
            (
                "profile segments b and arch meet",
                p(64.0 / 170.0, 16.0 / 170.0),
            ),
        ],
    );
}

#[test]
fn a_profile_whose_cubic_loops_across_itself_is_refused() {
    // y = 6t(1 - t), so the loop meets itself where s = 1 - t; there x(t) = x(1 - t) gives
    // t(1 - t) = 1/7, so y = 6/7, and x = 9t - 21t² + 14t³ = 1.
    let looped = bezier(&[0.0, 0.0, 3.0, 2.0, -1.0, 2.0, 2.0, 0.0], vec![1.0; 4]);
    refused_where_segments_meet(
        extruded(&closed_by_lines(looped, &[])),
        &[("profile segment s meets itself", Vec2::new(1.0, 6.0 / 7.0))],
    );
}

#[test]
fn a_profile_whose_cubic_dips_under_its_closing_line_is_refused() {
    // x = 10t, y = 1000t(t - 0.07)(t - 0.11) = 7.7t - 180t² + 1000t³, whose Bernstein
    // coefficients are 0, 7.7/3, 2·7.7/3 - 180/3 and 7.7 - 180 + 1000. It is below y = 0 between
    // t = 0.07 and 0.11, x = 0.7 and 1.1.
    let dip = cubic(&[
        0.0,
        0.0,
        10.0 / 3.0,
        7.7 / 3.0,
        20.0 / 3.0,
        15.4 / 3.0 - 60.0,
        10.0,
        827.7,
    ]);
    refused_where_segments_meet(
        extruded(&closed_by_lines(dip, &[10.0, 0.0])),
        &[
            ("profile segments s and side meet", Vec2::new(0.7, 0.0)),
            ("profile segments s and side meet", Vec2::new(1.1, 0.0)),
        ],
    );
}

#[test]
fn a_profile_whose_arcs_of_one_circle_overlap_is_refused() {
    // Round the unit circle from angle 0 to 1.2π, back to 0.8π and on to 2π: the first two arcs and
    // the last two overlap from 0.8π to 1.2π, where each one's far end lies on the other.
    let arc = |start: f64, sweep: f64, name| NamedSegment::arc(Vec2::ZERO, 1.0, start, sweep, name);
    let profile = Profile::outline(vec![
        arc(0.0, 1.2 * PI, "first"),
        arc(1.2 * PI, -0.4 * PI, "back"),
        arc(0.8 * PI, 1.2 * PI, "on"),
    ]);
    let polar = |a: f64| Vec2::new(a.cos(), a.sin());
    refused_where_segments_meet(
        extruded(&profile),
        &[
            ("profile segments first and back meet", polar(0.8 * PI)),
            ("profile segments back and on meet", polar(1.2 * PI)),
            ("profile segments first and on meet", polar(0.8 * PI)),
            ("profile segments first and on meet", polar(1.2 * PI)),
        ],
    );
}

#[test]
fn splines_crossing_themselves_at_their_knots_are_refused() {
    // Through x = r sin t, y = r sin t cos t at t = 2πk/40, a figure of eight with lobes of r = 3
    // and r = 1.5: its points at t = 0 and t = π, both knots, are the origin.
    let points: Vec<Vec3> = (0..40)
        .map(|k| {
            let t = 2.0 * PI * k as f64 / 40.0;
            let r = if t.sin() > 0.0 { 3.0 } else { 1.5 };
            Vec3::new(r * t.sin(), r * t.sin() * t.cos(), 0.0)
        })
        .collect();
    let curve = springrep::geom::BSpline::interpolate_periodic(&points).unwrap();
    let eight = Segment::Spline {
        curve,
        reversed: false,
    };
    refused_where_segments_meet(
        extruded(&Profile::outline(vec![NamedSegment::new(eight, "s")])),
        &[("profile segment s meets itself", Vec2::ZERO)],
    );
    // A uniform cubic is (P₍ⱼ₋₃₎ + 4P₍ⱼ₋₂₎ + P₍ⱼ₋₁₎)/6 at knot j: the origin at knot 4, going along x,
    // and its span from knot 8 to 9 runs down x = 0 from y = 5/6 to -8/3, across it.
    let points = [
        -6.0, 0.0, -3.0, 0.0, 0.0, 0.0, 3.0, 0.0, 3.0, 4.0, 0.0, 4.0, 0.0, 1.0, 0.0, -3.0, 0.0,
        -5.0,
    ];
    let uniform = spline((0..13).map(f64::from).collect(), &points);
    refused_where_segments_meet(
        extruded(&closed_by_lines(uniform, &[-3.0, -8.0 / 3.0])),
        &[("profile segment s meets itself", Vec2::ZERO)],
    );
    // Three Bézier spans; the middle of the first, (2, 3.75), is the middle of the straight third.
    let points = [
        0.0,
        0.0,
        0.0,
        5.0,
        4.0,
        5.0,
        4.0,
        0.0,
        4.0,
        -1.0,
        3.0,
        -1.0,
        2.0,
        -1.0,
        2.0,
        13.0 / 6.0,
        2.0,
        16.0 / 3.0,
        2.0,
        8.5,
    ];
    let knots = [
        0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 3.0, 3.0, 3.0, 3.0,
    ];
    let spans = spline(knots.to_vec(), &points);
    refused_where_segments_meet(
        extruded(&closed_by_lines(spans, &[-1.0, 8.5, -1.0, 0.0])),
        &[("profile segment s meets itself", Vec2::new(2.0, 3.75))],
    );
}

#[test]
fn segments_closing_on_themselves_are_refused() {
    let past_a_turn = NamedSegment::arc(Vec2::ZERO, 1.0, 0.0, 2.5 * PI, "s");
    let back = NamedSegment::line(Vec2::new(0.0, 1.0), Vec2::new(1.0, 0.0), "side");
    refused_where_segments_meet(
        extruded(&Profile::outline(vec![past_a_turn, back])),
        &[("profile segment s meets itself", Vec2::new(1.0, 0.0))],
    );
    let drop = |x: f64, y: f64| bezier(&[0.0, 0.0, x, y, x, -y, 0.0, 0.0], vec![1.0; 4]);
    let eight = Profile::outline(vec![
        NamedSegment::new(drop(3.0, 3.0), "s"),
        NamedSegment::new(drop(-2.0, -2.0), "t"),
    ]);
    refused_where_segments_meet(
        extruded(&eight),
        &[("profile segment s meets itself", Vec2::ZERO)],
    );
}

#[test]
fn a_bezier_with_too_few_or_many_points_or_bad_weights_is_invalid_input() {
    let ring: Vec<f64> = (0..17)
        .flat_map(|k| [f64::from(k).cos(), f64::from(k).sin()])
        .collect();
    let bad = [
        (
            Profile::outline(vec![NamedSegment::new(bezier(&[], vec![]), "s")]),
            "points",
        ),
        (closed_by_lines(bezier(&ring, vec![1.0; 17]), &[]), "points"),
        (
            closed_by_lines(
                bezier(&[0.0, 0.0, 1.0, 1.0, 2.0, 0.0], vec![1.0, -0.4, 1.0]),
                &[],
            ),
            "weights",
        ),
        (
            closed_by_lines(bezier(&[0.0, 0.0, 1.0, 1.0, 2.0, 0.0], vec![1.0; 2]), &[]),
            "weights",
        ),
    ];
    for (profile, why) in bad {
        let r = profile.normalized();
        assert!(
            matches!(&r, Err(Error::InvalidInput(m)) if m.contains(why)),
            "{r:?}"
        );
    }
}

#[test]
fn profiles_whose_segments_meet_tangent_at_their_vertices_are_kept() {
    let p = Vec2::new;
    let turn = 0.37f64;
    let (along, across) = (p(turn.cos(), turn.sin()), p(-turn.sin(), turn.cos()));
    let slot = Profile::outline(vec![
        NamedSegment::line(along * -5.0 - across, along * 5.0 - across, "bottom"),
        NamedSegment::arc(along * 5.0, 1.0, turn - PI / 2.0, PI, "right"),
        NamedSegment::line(along * 5.0 + across, along * -5.0 + across, "top"),
        NamedSegment::arc(along * -5.0, 1.0, turn + PI / 2.0, PI, "left"),
    ]);
    // The spline leaves the bottom line along it: its first two control points lie on the line.
    let bend = cubic(&[4.0, 0.0, 6.0, 0.0, 8.0, 2.0, 8.0, 4.0]);
    let spline_off_a_line = Profile::outline(vec![
        NamedSegment::line(p(0.0, 0.0), p(4.0, 0.0), "bottom"),
        NamedSegment::new(bend, "bend"),
        NamedSegment::line(p(8.0, 4.0), p(0.0, 4.0), "top"),
        NamedSegment::line(p(0.0, 4.0), p(0.0, 0.0), "left"),
    ]);
    // A slot 10 long and 2 wide, turned 0.37 rad. Of the spline's outline only the cubic,
    // x = 4 + 6t - 2t³ and y = 6t² - 2t³, adds to ∮x dy: 28.2.
    for (profile, area) in [(slot, 20.0 + PI), (spline_off_a_line, 28.2)] {
        let b = extruded(&profile).unwrap();
        assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
        let v = measure::volume(&b);
        assert!(
            (v - 5.0 * area).abs() < 1e-9 * v,
            "volume {v} vs {}",
            5.0 * area
        );
    }
}

#[test]
fn smooth_splines_whose_pieces_differ_greatly_in_size_are_kept() {
    // A cubic span 1.5e-7 long, then one turning through 200 degrees; cubics whose first weight is
    // 1e9, or all of whose weights are 1e308; a bump 2e-7 high on a knot span 8e-8 long; and a
    // uniform cubic along y = 0 through the origin that comes down x = 0 and stops at y = 13/12.
    let points = [
        0.0, 0.0, 5e-8, 0.0, 1e-7, 0.0, 1.5e-7, 0.0, 10.0, 0.0, 10.0, 20.0, -5.0, 10.0,
    ];
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0];
    let turn = [0.0, 0.0, 10.0, 0.0, 10.0, 20.0, -5.0, 10.0];
    let small = [0.0, 0.0, 1.0, 0.0, 1.0, 1.0, -0.5, 0.5];
    let bump = [
        -5.0, 0.0, -3.0, 0.0, -1.0, 0.0, 0.0, 0.0, 2e-8, 2e-7, 6e-8, 2e-7, 8e-8, 0.0, 1.0, 0.0,
        3.0, 0.0, 5.0, 0.0,
    ];
    let bump_knots = [
        0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 3.0, 3.0, 3.0, 3.0,
    ];
    let corners = [-5.0, 0.0];
    let short = [
        -6.0, 0.0, -3.0, 0.0, 0.0, 0.0, 3.0, 0.0, 3.0, 4.0, 0.0, 4.0, 0.0, 2.0, 0.0, 1.0, 0.0, 0.5,
    ];
    let uniform = spline((0..13).map(f64::from).collect(), &short);
    let kept = [
        closed_by_lines(spline(knots, &points), &corners),
        closed_by_lines(bezier(&turn, vec![1e9, 1.0, 1.0, 1.0]), &corners),
        closed_by_lines(bezier(&small, vec![1e308; 4]), &[-0.5, 0.0]),
        closed_by_lines(spline(bump_knots.to_vec(), &bump), &[5.0, -5.0, -5.0, -5.0]),
        closed_by_lines(uniform, &[-3.0, 13.0 / 12.0]),
    ];
    for profile in kept {
        assert!(profile.normalized().is_ok());
    }
}

#[test]
fn holes_meeting_the_outline_are_refused() {
    let p = Vec2::new;
    let outline = Profile::polygon(
        &[p(-5.0, 0.0), p(5.0, 0.0), p(5.0, 10.0), p(-5.0, 10.0)],
        &["b", "r", "t", "l"],
    );
    let square = Profile::polygon(
        &[p(4.0, -1.0), p(6.0, -1.0), p(6.0, 1.0), p(4.0, 1.0)],
        &["hb", "hr", "ht", "hl"],
    );
    refused_where_segments_meet(
        extruded(&outline.clone().with_holes(square.loops)),
        &[
            ("profile segments b and hl meet", p(4.0, 0.0)),
            ("profile segments r and ht meet", p(5.0, 1.0)),
        ],
    );
    // A straight cubic along y = 0 from x = 0 to 10 lies over the outline's side from 2 to 8.
    let flat = cubic(&[10.0, 0.0, 7.0, 0.0, 3.0, 0.0, 0.0, 0.0]);
    let over = Profile::outline(vec![
        NamedSegment::line(p(2.0, 0.0), p(8.0, 0.0), "b"),
        NamedSegment::arc(p(5.0, 0.0), 3.0, 0.0, PI, "arch"),
    ]);
    let hole = closed_by_lines(flat, &[0.0, -1.0, 10.0, -1.0]);
    refused_where_segments_meet(
        extruded(&over.with_holes(hole.loops)),
        &[
            ("profile segments b and s meet", p(2.0, 0.0)),
            ("profile segments b and s meet", p(8.0, 0.0)),
        ],
    );
}

/// The root in `(lo, hi)` of `f`, which changes sign there, by bisection.
fn root(f: impl Fn(f64) -> f64, (mut lo, mut hi): (f64, f64)) -> f64 {
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if (f(mid) > 0.0) == (f(lo) > 0.0) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo
}

#[test]
fn curved_segments_crossing_each_other_are_refused() {
    let v = Vec2::new;
    let bez = |c: Vec<Vec2>, name: &str| {
        NamedSegment::new(
            Segment::Bezier {
                weights: vec![1.0; c.len()],
                ctrl: c,
            },
            name,
        )
    };
    // A Bézier crossing the half circle it shares a vertex with: x = 2t + 2t², y = 6t - 2t² meets
    // x² - 4x + y² = 0 where t³ - 2t² + 4t - 1 = 0.
    let arched = Profile::outline(vec![
        bez(vec![v(0.0, 0.0), v(1.0, 3.0), v(4.0, 4.0)], "a"),
        NamedSegment::line(v(4.0, 4.0), v(4.0, 0.0), "b"),
        NamedSegment::arc(v(2.0, 0.0), 2.0, 0.0, PI, "arch"),
    ]);
    let t = root(|t| t * t * t - 2.0 * t * t + 4.0 * t - 1.0, (0.0, 1.0));
    refused_where_segments_meet(
        extruded(&arched),
        &[(
            "profile segments a and arch meet",
            v(2.0 * t + 2.0 * t * t, 6.0 * t - 2.0 * t * t),
        )],
    );
    // Two Béziers crossing after the vertex they share: p, a distance u back from its end, is
    // (16u - 16u², 4 - 4u²), and q is (16s - 12s², 4 - 8s + 2s²), so u = 3s - 5s²/4 and
    // 25s³ - 120s² + 152s - 32 = 0.
    let after = Profile::outline(vec![
        bez(vec![v(0.0, 0.0), v(8.0, 4.0), v(0.0, 4.0)], "p"),
        bez(vec![v(0.0, 4.0), v(8.0, 0.0), v(4.0, -2.0)], "q"),
        NamedSegment::line(v(4.0, -2.0), v(0.0, 0.0), "r"),
    ]);
    let s = root(|s| ((25.0 * s - 120.0) * s + 152.0) * s - 32.0, (0.0, 1.0));
    refused_where_segments_meet(
        extruded(&after),
        &[(
            "profile segments p and q meet",
            v(16.0 * s - 12.0 * s * s, 4.0 - 8.0 * s + 2.0 * s * s),
        )],
    );
    // An ellipse about (4, 0) with semi-axes 3 and 1 across the circle x² + y² = 25: there
    // 8x² + 8x - 232 = 0, so x = (√117 - 1)/2.
    let ellipse = |start: f64, name| {
        let segment = Segment::Ellipse {
            center: v(4.0, 0.0),
            rotation: 0.0,
            major: 3.0,
            minor: 1.0,
            start,
            sweep: PI,
        };
        NamedSegment::new(segment, name)
    };
    let hole = ProfileLoop {
        segments: vec![ellipse(0.0, "upper"), ellipse(PI, "lower")],
    };
    let rim = Profile::named_circle(Vec2::ZERO, 10.0, "rim").with_holes([hole]);
    let x = (117f64.sqrt() - 1.0) / 2.0;
    let y = (25.0 - x * x).sqrt();
    refused_where_segments_meet(
        extruded(&rim),
        &[
            ("profile segments rim and upper meet", v(x, y)),
            ("profile segments rim and lower meet", v(x, -y)),
        ],
    );
    // A straight cubic along y = 3 across the ellipse about (0, 3) with semi-axes 2 and 1, at x = ±2,
    // within the halves of the ellipse either side of x = 0.
    let top = cubic(&[4.0, 3.0, 1.0, 3.0, -2.0, 3.0, -4.0, 3.0]);
    let ellipse = |start: f64, name| {
        let segment = Segment::Ellipse {
            center: v(0.0, 3.0),
            rotation: 0.0,
            major: 2.0,
            minor: 1.0,
            start,
            sweep: PI,
        };
        NamedSegment::new(segment, name)
    };
    let hole = ProfileLoop {
        segments: vec![ellipse(PI / 2.0, "left"), ellipse(1.5 * PI, "right")],
    };
    let crossed = closed_by_lines(top, &[-4.0, 0.0, 4.0, 0.0]).with_holes([hole]);
    refused_where_segments_meet(
        extruded(&crossed),
        &[
            ("profile segments s and left meet", v(-2.0, 3.0)),
            ("profile segments s and right meet", v(2.0, 3.0)),
        ],
    );
    // An arc of the circle x² + y² = 25 across the ellipse about (0, 5) turned a quarter turn, with
    // semi-axes 2 along y and 1 along x: there 3y² + 10y - 121 = 0, so y = (√1552 - 10)/6.
    let arch = Profile::outline(vec![
        NamedSegment::arc(Vec2::ZERO, 5.0, 0.0, PI, "arch"),
        NamedSegment::line(v(-5.0, 0.0), v(5.0, 0.0), "base"),
    ]);
    let upright = |start: f64, name| {
        let segment = Segment::Ellipse {
            center: v(0.0, 5.0),
            rotation: PI / 2.0,
            major: 2.0,
            minor: 1.0,
            start,
            sweep: PI,
        };
        NamedSegment::new(segment, name)
    };
    let hole = ProfileLoop {
        segments: vec![upright(0.0, "left"), upright(PI, "right")],
    };
    let y = (1552f64.sqrt() - 10.0) / 6.0;
    let x = (25.0 - y * y).sqrt();
    refused_where_segments_meet(
        extruded(&arch.with_holes([hole])),
        &[
            ("profile segments arch and left meet", v(-x, y)),
            ("profile segments arch and right meet", v(x, y)),
        ],
    );
    // p bends out towards (8, 4) and back to (5e-8, 4), then over a bump 1e-6 high to its end at
    // (0, 4). q crosses the bump within the tolerance of the vertex they share, and p again 0.95
    // from it, which is the crossing that counts.
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0];
    let p = spline(
        knots,
        &[
            0.0, 0.0, 4.0, 2.0, 8.0, 4.0, 5e-8, 4.0, 4e-8, 4.000001, 2e-8, 4.000001, 0.0, 4.0,
        ],
    );
    let q = bezier(&[0.0, 4.0, 2.0, 5.0, 4.0, -1.0, 2.0, -2.0], vec![1.0; 4]);
    let near = Profile::outline(vec![
        NamedSegment::new(p, "p"),
        NamedSegment::new(q, "q"),
        NamedSegment::line(v(2.0, -2.0), v(0.0, 0.0), "r"),
    ]);
    let r = near.normalized();
    let far =
        |m: &str| m.starts_with("profile segments p and q meet") && !m.contains("(0.000000, 4.0");
    assert!(matches!(&r, Err(Error::InvalidInput(m)) if far(m)), "{r:?}");
}

#[test]
fn a_full_ellipse_is_a_closed_loop_either_way_round() {
    let (a, b, h, r) = (3.0, 2.0, 4.0, 6.0);
    for sweep in [TAU, -TAU] {
        let ellipse = Segment::Ellipse {
            center: Vec2::new(r, 0.0),
            rotation: 0.0,
            major: a,
            minor: b,
            start: 0.0,
            sweep,
        };
        let profile = Profile::outline(vec![NamedSegment::new(ellipse, "rim")]);
        let prism = extrude(&profile, &Frame::WORLD, h, "prism").unwrap();
        let turned = revolve(&profile, &Frame::WORLD, Vec3::ZERO, Vec3::Y, TAU, "ring").unwrap();
        // Pappus: the area πab carried round the circle of its centroid, radius r.
        for (solid, want) in [(prism, PI * a * b * h), (turned, TAU * r * PI * a * b)] {
            let issues = check::check(&solid);
            assert!(issues.is_empty(), "sweep {sweep}: {issues:?}");
            let got = measure::volume(&solid);
            assert!(
                (got - want).abs() <= 1e-9 * want,
                "sweep {sweep}: {got} vs {want}"
            );
        }
    }
}

#[test]
fn a_twisted_wall_cut_along_its_axis_is_held_once() {
    use springrep::{boolean, geom::BSpline, primitive};
    use std::f64::consts::FRAC_PI_3;

    let (turns, length) = (4, 10.0);
    let ctrl = (0..4)
        .map(|i| Vec3::new(0.0, 0.0, length * i as f64 / 3.0))
        .collect();
    let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let path = Curve::BSpline(BSpline::new(3, knots, ctrl).unwrap());
    let disc = Profile::circle(Vec2::new(1.5, 0.0), 1.0);
    let twist = turns as f64 * TAU;
    let coil = along_curve(&disc, &Frame::WORLD, &path, (0.0, 1.0), twist, "coil").unwrap();

    // The half of it on one side of a plane along the path, which its wall crosses twice a turn.
    let z = Vec3::new(0.0, 0.0, 1.0);
    let corner = Vec3::new(0.0, 0.0, -1.0);
    let x = Vec3::new(FRAC_PI_3.cos(), FRAC_PI_3.sin(), 0.0);
    let frame = Frame::new(corner - z.cross(x) * 3.0, z, x).unwrap();
    let block = primitive::block(&frame, Vec3::new(6.0, 6.0, 12.0), "block").unwrap();
    let half = boolean::intersection(&coil, &block).unwrap();
    let volume = 0.5 * length * PI * 0.25;
    let v = measure::volume(&half);
    assert!((v - volume).abs() <= 1e-6 * volume, "{v} vs {volume}");

    // Every curve of the cut holds the wall it lies on, and all of them, and every piece of the
    // wall, hold the same control points: with copies of their own, a wall of 128 turns took
    // gigabytes to cut.
    let net = |s: &Surface| match s {
        Surface::Nurbs(s) => Some(s.control_points().as_ptr()),
        _ => None,
    };
    let crossings: Vec<_> = half
        .edge_ids()
        .filter_map(|e| match &half.edge(e).curve {
            Some(Curve::Intersection(c)) => c.surfaces.iter().find_map(net),
            _ => None,
        })
        .collect();
    assert!(crossings.len() >= 2 * turns, "{}", crossings.len());
    let walls = half.face_ids().filter_map(|f| net(&half.face(f).surface));
    let nets: BTreeSet<_> = crossings.iter().copied().chain(walls).collect();
    assert_eq!(nets.len(), 1);
}

#[test]
fn a_closely_twisted_disc_taken_in_common_with_a_block_round_it_is_itself() {
    use springrep::{boolean, geom::BSpline, primitive};

    // A disc of radius 0.5 whose center is 1.5 off a straight path of length 10, turned 64 times
    // about it: its wall is a helical sheet whose ridge passes 0.156 from its next turn. Every
    // section square to the path is the disc turned, so the solid's volume is the path's length
    // times the disc's area (Cavalieri), however it is twisted.
    // Set obliquely in space, as a part is.
    let sketch = Frame::new(
        Vec3::new(
            0.12035460903154416,
            -0.17203969027208466,
            -4.494906648194489,
        ),
        Vec3::new(
            -0.8356833119502171,
            0.546371475320488,
            -0.055781834713729106,
        ),
        Vec3::new(
            -0.14354815732362636,
            -0.31533056545527194,
            -0.938062130681465,
        ),
    )
    .unwrap();
    let ctrl = (0..4)
        .map(|i| sketch.to_world(Vec3::new(0.0, 0.0, 10.0 * i as f64 / 3.0)))
        .collect();
    let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let path = Curve::BSpline(BSpline::new(3, knots, ctrl).unwrap());
    let disc = Profile::circle(Vec2::new(1.5, 0.0), 1.0);
    let coil = along_curve(&disc, &sketch, &path, (0.0, 1.0), 64.0 * TAU, "coil").unwrap();
    let volume = 10.0 * PI * 0.25;

    // A block round it, touching it nowhere, leaves it whole: no point of the wall is taken for
    // one on the far flank of a ridge, which would put pieces of the solid inside one another.
    let frame = Frame::new(
        sketch.to_world(Vec3::new(-3.0, -3.0, -1.0)),
        sketch.z,
        sketch.x,
    )
    .unwrap();
    let block = primitive::block(&frame, Vec3::new(6.0, 6.0, 12.0), "block").unwrap();
    let both = boolean::intersection(&coil, &block).unwrap();
    let issues = check::check(&both);
    assert!(issues.is_empty(), "{issues:?}");
    let v = measure::volume(&both);
    assert!(
        (v - volume).abs() <= 1e-6 * volume,
        "volume {v} vs {volume}"
    );

    // Its section by an oblique plane. Each plane square to the path meets the cutting plane in a
    // line, and the section in the chord that line cuts from the disc there: the area is the
    // chords' lengths integrated along the path, over the sine of the plane's angle to it.
    let origin = Vec3::new(-4.058061950719541, 2.559817686330356, -4.773815821763134);
    let normal = Vec3::new(0.6223256095795682, 0.0905684040587652, 0.7775012539203182);
    let n = normal.unit().unwrap();
    let (nx, ny, nz) = (n.dot(sketch.x), n.dot(sketch.y), n.dot(sketch.z));
    let d = n.dot(origin - sketch.origin);
    let flat = (nx * nx + ny * ny).sqrt();
    let chord = |z: f64| {
        let (sin, cos) = (64.0 * TAU * z / 10.0).sin_cos();
        let h = (nx * 1.5 * cos + ny * 1.5 * sin + nz * z - d) / flat;
        2.0 * (0.25 - h * h).max(0.0).sqrt()
    };
    // The midpoint rule: the chord's square-root ends cost it a step to the power 1.5 each.
    let steps = 10_000_000;
    let step = 10.0 / steps as f64;
    let area = (0..steps)
        .map(|i| chord((i as f64 + 0.5) * step))
        .sum::<f64>()
        * step
        / flat;
    let a = measure::section_area(&both, origin, normal).unwrap();
    assert!((a - area).abs() <= 1e-6 * area, "area {a} vs {area}");
}

// A disc of radius r, its centre d off z, is carried up z by `pitch` a turn as it turns about it, and
// cut by the plane x = 0, which holds z. The cut's area is compared to `within` of its own, and the
// volumes of the two sides with half the tube's each: over a whole turn the disc is as long on either
// side.
fn cut_twisted_tube_along_its_axis(turns: u32, pitch: f64, within: f64) {
    let (r, d) = (0.5, 1.5);
    let height = f64::from(turns) * pitch;
    let path = Curve::Line(Line {
        origin: Vec3::ZERO,
        dir: Vec3::Z,
    });
    let disc = Profile::circle(Vec2::new(d, 0.0), 2.0 * r);
    let twist = TAU * f64::from(turns);
    let tube = along_curve(&disc, &Frame::WORLD, &path, (0.0, height), twist, "tube").unwrap();
    let o = Vec3::Z * (0.5 * height);

    // At the distance s from z each cut is as high as the disc's arc there is long, over s, times
    // pitch/2π. Over all of them that is height/π times the integral of 1/s over the disc. Round a
    // circle of radius t about the disc's centre the mean of 1/s is the sum of cₙ²·(t/d)²ⁿ/d, with
    // cₙ = (2n − 1)!!/(2n)!!, from the binomial series of |1 − (t/d)·e^(iφ)|⁻¹.
    let (mut sum, mut c) = (0.0, 1.0);
    for n in 0..40 {
        sum += c * c * (r / d).powi(2 * n) / f64::from(n + 1);
        c *= f64::from(2 * n + 1) / f64::from(2 * n + 2);
    }
    let area = height * r * r / d * sum;
    let got = measure::section_area(&tube, o, Vec3::X).unwrap();
    assert!((got - area).abs() <= within * area, "area {got} vs {area}");

    let half = 0.5 * PI * r * r * height;
    let (above, below) = boolean::split(&tube, o, Vec3::X).unwrap();
    for part in [&above, &below] {
        let issues = check::check(part);
        assert!(issues.is_empty(), "{issues:?}");
        let v = measure::volume(part);
        assert!((v - half).abs() <= 1e-6 * half, "volume {v} vs {half}");
    }
}

// The plane cuts the tube once a half turn, in loops that run nearer those of the next turn than a
// quarter of a step of the walk along them. Every second turn's were dropped as others traced again.
#[test]
fn a_plane_along_the_axis_of_a_closely_twisted_tube_cuts_every_turn() {
    cut_twisted_tube_along_its_axis(3, 0.02, 1e-5);
}

// Each loop comes round its ends, at r from the disc's centre, on a radius of pitch²/(4π²·3) or half
// that: here 8e-8, less than the tolerance, though the loop is 3e-4 wide and 1.2e-3 from the next.
// The walk along it stopped there and left its other side out, and the cut was refused. An outline
// 3e-4 wide and placed to half the tolerance holds its area to about 2e-4 of it.
#[test]
fn a_plane_cuts_a_twisted_tube_in_loops_with_ends_sharper_than_the_tolerance() {
    cut_twisted_tube_along_its_axis(3, 0.003, 5e-5);
}
