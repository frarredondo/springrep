//! Profiles whose loops touch at isolated points without crossing: an outline that passes through
//! one corner twice, and holes that touch the outline from inside. The solid extruded or turned from
//! such a profile touches itself where the loops do, along an edge four faces use, and is one solid
//! of a sheet for each piece. Each is checked valid and measured against closed forms; crossings and
//! loops that run along each other are still refused.

use std::f64::consts::PI;

use springrep::{
    Error,
    blend::{chamfer, fillet},
    boolean::{difference, intersection, union},
    check,
    math::{Frame, Vec2, Vec3},
    measure,
    mesh::{self, MeshOptions},
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    sweep::{extrude, revolve},
    topo::{Brep, EdgeId},
};

const COARSE: MeshOptions = MeshOptions::new(0.2, 0.5);

/// One valid solid of the volume, area and Betti numbers given, `contacts` of whose edges four
/// faces use.
fn assert_touching(b: &Brep, volume: f64, area: f64, betti: [u64; 3], contacts: usize) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{issues:?}");
    assert_eq!(b.solid_ids().count(), 1, "touching pieces are one solid");
    let (v, a) = (measure::volume(b), measure::area(b));
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "volume {v} vs {volume}"
    );
    assert!((a - area).abs() <= 1e-9 * area, "area {a} vs {area}");
    assert_eq!(measure::betti(b), betti);
    assert_eq!(four_face_edges(b).len(), contacts);
    let m = mesh::tessellate(b, &COARSE).unwrap();
    for s in b.solid_ids() {
        let r = mesh::report(b, &m, s);
        assert!(r.watertight(), "{r:?}");
    }
}

/// The edges four faces use.
fn four_face_edges(b: &Brep) -> Vec<EdgeId> {
    b.edge_ids()
        .filter(|&e| b.edge_uses(e).len() == 4)
        .collect()
}

/// The outline of two `s` squares meeting at the corner (s, s), through it twice: the first
/// square's sides `s1`, `s2`, `s7` and `s8`, the second's `s3` to `s6`.
fn two_squares(s: f64) -> Profile {
    let p = |x: f64, y: f64| Vec2::new(x * s, y * s);
    Profile::polygon(
        &[
            p(0.0, 0.0),
            p(1.0, 0.0),
            p(1.0, 1.0),
            p(2.0, 1.0),
            p(2.0, 2.0),
            p(1.0, 2.0),
            p(1.0, 1.0),
            p(0.0, 1.0),
        ],
        &["s1", "s2", "s3", "s4", "s5", "s6", "s7", "s8"],
    )
}

/// Two cubes of side `s` sharing only the upright edge x = y = s.
fn two_cubes(s: f64) -> Brep {
    extrude(&two_squares(s), &Frame::WORLD, s, "a").unwrap()
}

#[test]
fn an_outline_through_one_corner_twice_extrudes_to_cubes_sharing_an_edge() {
    for s in [6.0, 7.0, 8.0, 9.0, 10.0] {
        let b = two_cubes(s);
        assert_touching(&b, 2.0 * s * s * s, 12.0 * s * s, [1, 0, 0], 1);
        // A sheet for each cube.
        let solid = b.solid_ids().next().unwrap();
        assert_eq!(b.solid(solid).shells.len(), 2);
        // Extruded down, the cubes lie under the sketch.
        let below = extrude(&two_squares(s), &Frame::WORLD, -s, "a").unwrap();
        assert_touching(&below, 2.0 * s * s * s, 12.0 * s * s, [1, 0, 0], 1);
    }
}

#[test]
fn an_outline_through_one_corner_twice_is_kept_by_normalizing() {
    let p = two_squares(8.0).normalized().unwrap();
    assert_eq!(p.loops.len(), 1);
    assert_eq!(p.loops[0].segments.len(), 8);
}

#[test]
fn holes_touching_the_outline_from_inside_extrude_to_a_solid_touching_itself() {
    let (w, h) = (10.0, 4.0);
    let circle = |c: Vec2, r: f64| ProfileLoop {
        segments: vec![NamedSegment::new(
            Segment::Circle {
                center: c,
                radius: r,
                ccw: true,
            },
            "hole",
        )],
    };
    // Circles of radius 2 touching the side x = 5 at the circle's start, the top y = 5 a quarter
    // turn round, and the corner's two sides at once.
    let r = 2.0f64;
    let touching = [
        (vec![circle(Vec2::new(3.0, 0.0), r)], 1),
        (vec![circle(Vec2::new(1.0, 3.0), r)], 1),
        (vec![circle(Vec2::new(3.0, 3.0), r)], 2),
        (
            vec![
                circle(Vec2::new(3.0, 0.0), r),
                circle(Vec2::new(-3.0, 0.0), r),
            ],
            2,
        ),
    ];
    for (holes, contacts) in touching {
        let n = holes.len() as f64;
        let profile = Profile::rect(Vec2::ZERO, w, w).with_holes(holes);
        let b = extrude(&profile, &Frame::WORLD, h, "b").unwrap();
        let plan = w * w - n * PI * r * r;
        let area = 2.0 * plan + 4.0 * w * h + n * 2.0 * PI * r * h;
        // Each hole is a tunnel the material closes round where the hole touches the outline.
        assert_touching(&b, plan * h, area, [1, n as u64, 0], contacts);
    }
}

#[test]
fn an_ellipse_touching_the_outline_from_inside_extrudes_either_way_round() {
    // The ellipse about (0, 2) with semi-axes 3 and 2 touches y = 0 at the origin, inside its
    // lower half; the outline runs either way round.
    let p = Vec2::new;
    let ellipse = |start: f64, name| {
        let segment = Segment::Ellipse {
            center: p(0.0, 2.0),
            rotation: 0.0,
            major: 3.0,
            minor: 2.0,
            start,
            sweep: PI,
        };
        NamedSegment::new(segment, name)
    };
    let hole = ProfileLoop {
        segments: vec![ellipse(0.0, "upper"), ellipse(PI, "lower")],
    };
    let outline = Profile::polygon(
        &[p(-5.0, 0.0), p(5.0, 0.0), p(5.0, 10.0), p(-5.0, 10.0)],
        &["b", "r", "t", "l"],
    );
    let mut clockwise = outline.clone();
    clockwise.loops[0].reverse();
    for around in [outline, clockwise] {
        let b = extrude(&around.with_holes([hole.clone()]), &Frame::WORLD, 5.0, "p").unwrap();
        assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
        let v = measure::volume(&b);
        let want = 5.0 * (100.0 - 6.0 * PI);
        assert!((v - want).abs() <= 1e-9 * want, "volume {v} vs {want}");
        assert_eq!(four_face_edges(&b).len(), 1);
    }
}

#[test]
fn a_crescent_touching_the_outline_at_its_horns_extrudes_to_two_pieces() {
    // A crescent between half ellipses about (0, 5e-8) of semi-axes 3 by 2 and 3 by 1, its horns
    // 5e-8 above y = 0, within the tolerance of the outline's bottom: the piece under the inner
    // half touches the rest at both horns.
    let p = Vec2::new;
    let ellipse = |minor: f64, start: f64, sweep: f64, name| {
        let segment = Segment::Ellipse {
            center: p(0.0, 5e-8),
            rotation: 0.0,
            major: 3.0,
            minor,
            start,
            sweep,
        };
        NamedSegment::new(segment, name)
    };
    let crescent = ProfileLoop {
        segments: vec![
            ellipse(2.0, 0.0, PI, "outer"),
            ellipse(1.0, PI, -PI, "inner"),
        ],
    };
    let outline = Profile::polygon(
        &[p(-5.0, 0.0), p(5.0, 0.0), p(5.0, 10.0), p(-5.0, 10.0)],
        &["b", "r", "t", "l"],
    );
    let b = extrude(&outline.with_holes([crescent]), &Frame::WORLD, 5.0, "p").unwrap();
    assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
    assert_eq!(b.solid_ids().count(), 1);
    let v = measure::volume(&b);
    let want = 5.0 * (100.0 - 1.5 * PI);
    assert!((v - want).abs() <= 1e-9 * want, "volume {v} vs {want}");
    assert_eq!(four_face_edges(&b).len(), 2);
    assert_eq!(measure::betti(&b), [1, 1, 0]);
}

#[test]
fn holes_touching_each_other_inside_the_outline_extrude() {
    // Two unit squares meeting at their corner (5, 5), inside a 10 square.
    let p = Vec2::new;
    let square = |x: f64, y: f64| {
        let pts = [p(x, y), p(x + 1.0, y), p(x + 1.0, y + 1.0), p(x, y + 1.0)];
        Profile::polygon(&pts, &["h", "h", "h", "h"]).loops
    };
    let profile = Profile::rect(p(5.0, 5.0), 10.0, 10.0)
        .with_holes(square(4.0, 4.0))
        .with_holes(square(5.0, 5.0));
    let b = extrude(&profile, &Frame::WORLD, 2.0, "p").unwrap();
    assert_touching(
        &b,
        2.0 * 98.0,
        2.0 * 98.0 + 2.0 * 40.0 + 2.0 * 8.0,
        [1, 2, 0],
        1,
    );
}

#[test]
fn a_chamfer_or_fillet_away_from_the_contact_blends_one_cube() {
    for s in [6.0, 8.0, 10.0] {
        let b = two_cubes(s);
        // The upright edge at the origin, between s1 (y = 0) and s8 (x = 0).
        let d = 1.5;
        let c = chamfer(&b, &[("a.s1", "a.s8")], d, "c").unwrap();
        assert!(check::check(&c).is_empty(), "{:?}", check::check(&c));
        let want = 2.0 * s * s * s - s * d * d / 2.0;
        let v = measure::volume(&c);
        assert!((v - want).abs() <= 1e-9 * want, "chamfer {v} vs {want}");
        assert_eq!(four_face_edges(&c).len(), 1);
        let r = 1.5;
        let f = fillet(&b, &[("a.s1", "a.s8")], r, "f").unwrap();
        assert!(check::check(&f).is_empty(), "{:?}", check::check(&f));
        let want = 2.0 * s * s * s - (1.0 - PI / 4.0) * s * r * r;
        let v = measure::volume(&f);
        assert!((v - want).abs() <= 1e-9 * want, "fillet {v} vs {want}");
        // The far upright edge of the second cube, at (2s, 2s), between s4 and s5.
        let f = fillet(&b, &[("a.s4", "a.s5")], r, "f").unwrap();
        assert!(check::check(&f).is_empty(), "{:?}", check::check(&f));
        let v = measure::volume(&f);
        assert!((v - want).abs() <= 1e-9 * want, "fillet {v} vs {want}");
    }
}

#[test]
fn a_blend_on_the_edge_the_cubes_share_is_refused() {
    // Four faces meet along it, the first cube's s2 and s7 and the second's s3 and s6.
    let b = two_cubes(8.0);
    for pair in [("a.s2", "a.s7"), ("a.s3", "a.s6")] {
        for r in [
            fillet(&b, &[pair], 1.0, "f"),
            chamfer(&b, &[pair], 1.0, "f"),
        ] {
            match r {
                Err(Error::Unsupported(why) | Error::InvalidInput(why)) => {
                    assert!(why.contains("touch"), "{why}")
                }
                r => panic!(
                    "expected a refusal, got {:?}",
                    r.map(|b| measure::volume(&b))
                ),
            }
        }
    }
}

fn block(id: &str, lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let c = Vec2::new(0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]));
    let frame = Frame::new(Vec3::new(0.0, 0.0, lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = (hi[0] - lo[0], hi[1] - lo[1]);
    extrude(&Profile::rect(c, size.0, size.1), &frame, hi[2] - lo[2], id).unwrap()
}

#[test]
fn booleans_take_the_cubes_sharing_an_edge() {
    let s = 8.0;
    let b = two_cubes(s);
    // A third cube in the corner between them joins all three along faces: an L of three
    // squares, its outline 8s long.
    let c = block("c", [s, 0.0, 0.0], [2.0 * s, s, s]);
    let u = union(&b, &c).unwrap();
    assert_touching(&u, 3.0 * s * s * s, 6.0 * s * s + 8.0 * s * s, [1, 0, 0], 0);
    // A block centred on the contact keeps a quarter of each cube, the quarters still touching
    // along the edge.
    let m = block("m", [0.5 * s, 0.5 * s, -1.0], [1.5 * s, 1.5 * s, s + 1.0]);
    let i = intersection(&b, &m).unwrap();
    assert_touching(&i, 0.5 * s * s * s, 5.0 * s * s, [1, 0, 0], 1);
    // Less that block, each cube loses its quarter at the contact: two solids apart, each a cube
    // less a quarter, of area 6s² - s²/2: the cut moves two quarter sides inward and takes a
    // quarter of the top and of the bottom.
    let d = difference(&b, &m).unwrap();
    assert!(check::check(&d).is_empty(), "{:?}", check::check(&d));
    assert_eq!(d.solid_ids().count(), 2);
    let v = measure::volume(&d);
    assert!((v - 1.5 * s * s * s).abs() <= 1e-9 * s * s * s, "{v}");
    let a = measure::area(&d);
    assert!((a - 11.0 * s * s).abs() <= 1e-9 * s * s, "{a}");
    assert!(four_face_edges(&d).is_empty());
    // A cube on top of the first, and the pair united with a copy of itself.
    let top = block("t", [0.0, 0.0, s], [s, s, 2.0 * s]);
    let u = union(&b, &top).unwrap();
    assert_touching(
        &u,
        3.0 * s * s * s,
        12.0 * s * s + 4.0 * s * s - 0.0,
        [1, 0, 0],
        1,
    );
    let same = union(&b, &b).unwrap();
    assert_touching(&same, 2.0 * s * s * s, 12.0 * s * s, [1, 0, 0], 1);
}

fn refused_where_segments_meet(r: springrep::Result<Brep>, at: Vec2) {
    let Err(Error::InvalidInput(m)) = &r else {
        panic!("{:?}", r.map(|b| b.face_count()));
    };
    let (words, point) = m.split_once(" at (").expect(m);
    assert!(words.starts_with("profile segments"), "{m}");
    let xy: Vec<f64> = point
        .trim_end_matches(')')
        .split(", ")
        .map(|x| x.parse().unwrap())
        .collect();
    assert!(Vec2::new(xy[0], xy[1]).dist(at) < 1e-6, "{m}");
}

#[test]
fn an_outline_crossing_itself_at_a_corner_it_passes_twice_is_refused() {
    // Through (1, 1) first left to right, then upward: the two passes cross there, between a
    // lobe of area 4 and one of area 1 wound the other way.
    let p = Vec2::new;
    let crossed = Profile::polygon(
        &[
            p(0.0, 1.0),
            p(1.0, 1.0),
            p(3.0, 1.0),
            p(3.0, -1.0),
            p(1.0, -1.0),
            p(1.0, 1.0),
            p(1.0, 2.0),
            p(0.0, 2.0),
        ],
        &["a", "b", "c", "d", "e", "f", "g", "h"],
    );
    refused_where_segments_meet(extrude(&crossed, &Frame::WORLD, 1.0, "p"), p(1.0, 1.0));
}

#[test]
fn a_hole_along_the_outline_or_crossing_it_at_a_touch_is_refused() {
    let p = Vec2::new;
    let outline = Profile::rect(p(2.0, 2.0), 4.0, 4.0);
    // A unit square on the bottom side, along it from x = 1 to 2.
    let along = Profile::polygon(
        &[p(1.0, 0.0), p(2.0, 0.0), p(2.0, 1.0), p(1.0, 1.0)],
        &["h"; 4],
    );
    refused_where_segments_meet(
        extrude(
            &outline.clone().with_holes(along.loops),
            &Frame::WORLD,
            1.0,
            "p",
        ),
        p(1.0, 0.0),
    );
    // A circle through the corner (4, 4) of the outline, half outside it.
    let across = ProfileLoop {
        segments: vec![NamedSegment::new(
            Segment::Circle {
                center: p(4.0, 3.0),
                radius: 1.0,
                ccw: true,
            },
            "h",
        )],
    };
    let r = extrude(&outline.with_holes([across]), &Frame::WORLD, 1.0, "p");
    assert!(matches!(r, Err(Error::InvalidInput(_))), "{r:?}");
}

/// `profile` drawn on the xz plane, x the distance from the z axis, turned `angle` about z.
fn turned(profile: &Profile, angle: f64) -> springrep::Result<Brep> {
    let frame = Frame::new(Vec3::ZERO, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    revolve(profile, &frame, Vec3::ZERO, Vec3::Z, angle, "r")
}

#[test]
fn squares_meeting_at_a_corner_turn_to_rings_touching_round_a_circle() {
    // Squares of side s from radius R and R + s, the second a side higher: each turns into a
    // ring of square section, the two touching round the circle of radius R + s at height s.
    let (r0, s) = (5.0f64, 3.0f64);
    let p = |x: f64, y: f64| Vec2::new(r0 + x * s, y * s);
    let profile = Profile::polygon(
        &[
            p(0.0, 0.0),
            p(1.0, 0.0),
            p(1.0, 1.0),
            p(2.0, 1.0),
            p(2.0, 2.0),
            p(1.0, 2.0),
            p(1.0, 1.0),
            p(0.0, 1.0),
        ],
        &["s1", "s2", "s3", "s4", "s5", "s6", "s7", "s8"],
    );
    // A ring of square section from radius a: its volume by Pappus, and its area.
    let ring = |a: f64, turn: f64| {
        let volume = turn * s * s * (a + s / 2.0);
        let sides = turn * (a + (a + s)) * s + turn * ((a + s).powi(2) - a * a);
        (volume, sides)
    };
    for (angle, caps) in [(2.0 * PI, 0.0), (PI / 2.0, 4.0 * s * s), (PI, 4.0 * s * s)] {
        let (v1, a1) = ring(r0, angle);
        let (v2, a2) = ring(r0 + s, angle);
        // Turned against the axis too, which runs the loops the other way round it.
        for turn in [angle, -angle] {
            let b = turned(&profile, turn).unwrap();
            let betti = if caps == 0.0 { [1, 1, 0] } else { [1, 0, 0] };
            assert_touching(&b, v1 + v2, a1 + a2 + caps, betti, 1);
            assert_eq!(b.solid(b.solid_ids().next().unwrap()).shells.len(), 2);
        }
    }
}

#[test]
fn a_square_with_a_hole_touching_its_side_turns_to_a_ring_touching_itself() {
    // The square from radius 4 to 10 and height 0 to 6, less a circle of radius 2 about (8, 3),
    // touching its outer side x = 10.
    let (r, c) = (2.0f64, Vec2::new(8.0, 3.0));
    let hole = ProfileLoop {
        segments: vec![NamedSegment::new(
            Segment::Circle {
                center: c,
                radius: r,
                ccw: true,
            },
            "hole",
        )],
    };
    let profile = Profile::rect(Vec2::new(7.0, 3.0), 6.0, 6.0).with_holes([hole]);
    for angle in [2.0 * PI, PI / 2.0, -PI / 2.0] {
        let b = turned(&profile, angle).unwrap();
        assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
        assert_eq!(b.solid_ids().count(), 1);
        // Pappus: the square's moment about the axis less the circle's.
        let want = angle.abs() * (36.0 * 7.0 - PI * r * r * c.x);
        let v = measure::volume(&b);
        assert!((v - want).abs() <= 1e-9 * want, "volume {v} vs {want}");
        assert_eq!(four_face_edges(&b).len(), 1);
    }
}

#[test]
fn a_circle_touching_the_axis_still_turns_to_a_horn_torus() {
    let circle = Profile::circle(Vec2::new(2.0, 0.0), 4.0);
    let b = turned(&circle, 2.0 * PI).unwrap();
    assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
    // Pappus: the disc of radius 2 about radius 2.
    let want = 2.0 * PI * 2.0 * PI * 4.0;
    let v = measure::volume(&b);
    assert!((v - want).abs() <= 1e-9 * want, "volume {v} vs {want}");
}

#[test]
fn a_hole_touching_a_curved_side_inside_it_cuts_the_curve_there() {
    // The bottom is the parabola y = x²/8 - 2 from x = -4 to 4, as a quadratic Bézier and as a
    // quadratic spline on the same points; a triangle's apex touches it from inside at (0, -2).
    // The outline holds 32 over the chord and 2/3 of 8 by 2 under it; the triangle 3.
    let p = Vec2::new;
    let ctrl = [p(-4.0, 0.0), p(0.0, -4.0), p(4.0, 0.0)];
    let bezier = Segment::Bezier {
        ctrl: ctrl.to_vec(),
        weights: vec![1.0; 3],
    };
    let spline = |knots: &[f64], ctrl: &[Vec2]| {
        let ctrl = ctrl.iter().map(|q| Vec3::new(q.x, q.y, 0.0)).collect();
        Segment::Spline {
            curve: springrep::geom::BSpline::new(2, knots.to_vec(), ctrl).unwrap(),
            reversed: false,
        }
    };
    let even = spline(&[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], &ctrl);
    // The same parabola in two spans that meet at x = 2, the second's parameters far longer.
    let uneven = spline(
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1e10, 1e10, 1e10],
        &[ctrl[0], p(-1.0, -3.0), p(2.0, -1.5), p(3.0, -1.0), ctrl[2]],
    );
    let triangle = Profile::polygon(&[p(0.0, -2.0), p(1.0, 1.0), p(-1.0, 1.0)], &["h"; 3]);
    for bottom in [bezier, even, uneven] {
        let outline = Profile::outline(vec![
            NamedSegment::new(bottom, "bottom"),
            NamedSegment::line(p(4.0, 0.0), p(4.0, 4.0), "r"),
            NamedSegment::line(p(4.0, 4.0), p(-4.0, 4.0), "t"),
            NamedSegment::line(p(-4.0, 4.0), p(-4.0, 0.0), "l"),
        ]);
        let profile = outline.with_holes(triangle.loops.clone());
        let b = extrude(&profile, &Frame::WORLD, 2.0, "p").unwrap();
        assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
        let want = 2.0 * (32.0 + 32.0 / 3.0 - 3.0);
        let v = measure::volume(&b);
        assert!((v - want).abs() <= 1e-9 * want, "volume {v} vs {want}");
        assert_eq!(four_face_edges(&b).len(), 1);
        assert_eq!(measure::betti(&b), [1, 1, 0]);
    }
}
