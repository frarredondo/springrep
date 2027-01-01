//! Profiles with a cusp: a corner where an arc and a line, or two arcs, are tangent and run back
//! along each other, so that the material there, or a notch or a hole, ends in a point. They are
//! given as a drawing gives them, each arc by three points and every coordinate rounded to a few
//! decimals. Rounding turns the two edges by a hair, and those turned toward each other cross once
//! more beside the corner, over a depth far within the tolerance. The solids are checked valid and
//! measured against closed forms; edges that cross by more than the tolerance are still refused.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use springrep::{
    Error,
    blend::{chamfer_edges, fillet_edges},
    boolean::{difference, intersection},
    check,
    edit::offset,
    math::{Frame, Vec2, Vec3},
    measure,
    mesh::{self, MeshOptions},
    pick::convex_edges,
    primitive::block,
    profile::{
        NamedSegment, Names, Profile, ProfileLoop, Segment,
        region::{Geom, Loop, Region, Seg},
    },
    sweep::{extrude, revolve},
    topo::{Brep, CoedgeId},
};

/// The pairs of curvatures, for a radius of 1, of the two edges that leave a cusp, the first on the
/// right: a line and an arc either way round, an arc inside another's circle, and two whose circles
/// touch from outside.
const CUSPS: [[f64; 2]; 4] = [[0.0, 1.0], [-1.0, 0.0], [0.4, 1.0], [-0.7, 1.0]];

/// A valid solid of the volume given, its mesh watertight.
fn assert_solid(b: &Brep, volume: f64, what: &str) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{what}: {issues:?}");
    assert_eq!(b.solid_ids().count(), 1, "{what}");
    let v = measure::volume(b);
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "{what}: volume {v} vs {volume}"
    );
    let m = mesh::tessellate(b, &MeshOptions::new(0.2, 0.3)).unwrap();
    for s in b.solid_ids() {
        assert!(mesh::report(b, &m, s).watertight(), "{what}");
    }
}

fn turned(p: Vec2, angle: f64) -> Vec2 {
    let (s, c) = angle.sin_cos();
    Vec2::new(c * p.x - s * p.y, s * p.x + c * p.y)
}

/// The point `s` along the curve of curvature `bend` that leaves the origin along x.
fn along(bend: f64, s: f64) -> Vec2 {
    if bend == 0.0 {
        return Vec2::new(s, 0.0);
    }
    Vec2::new((bend * s).sin(), 1.0 - (bend * s).cos()) / bend
}

/// The line through the first and last of three points on one, or the arc through all three.
fn through([a, m, b]: [Vec2; 3], straight: bool) -> Segment {
    if straight {
        return Segment::Line { a, b };
    }
    let (p, q) = (m - a, b - a);
    let (x, y) = (p.dot(p), q.dot(q));
    let center = a + Vec2::new(q.y * x - p.y * y, p.x * y - q.x * x) / (2.0 * p.cross(q));
    let angle = |p: Vec2| (p.y - center.y).atan2(p.x - center.x);
    let turn = angle(b) - angle(a);
    Segment::Arc {
        center,
        radius: a.dist(center),
        start: angle(a),
        sweep: if p.cross(q) > 0.0 {
            turn.rem_euclid(TAU)
        } else {
            -(-turn).rem_euclid(TAU)
        },
    }
}

/// What lies between two edges of curvatures `bends` and of length `length` that leave the cusp
/// `at` in the direction `way`, and the line that joins their ends; every coordinate rounded to
/// `decimals`.
fn cusped(bends: [f64; 2], length: f64, at: Vec2, way: f64, decimals: i32) -> Vec<Segment> {
    let k = 10f64.powi(decimals);
    let place = |p: Vec2| {
        let p = at + turned(p, way);
        Vec2::new((p.x * k).round() / k, (p.y * k).round() / k)
    };
    let edge = |bend: f64, s: [f64; 3]| through(s.map(|s| place(along(bend, s))), bend == 0.0);
    let out = edge(bends[0], [0.0, length / 2.0, length]);
    let back = edge(bends[1], [length, length / 2.0, 0.0]);
    let across = Segment::Line {
        a: out.end(),
        b: back.start(),
    };
    vec![out, across, back]
}

fn closed(segments: &[Segment]) -> ProfileLoop {
    let segments = segments
        .iter()
        .zip(["out", "across", "back", "on", "up", "to"]);
    ProfileLoop {
        segments: segments
            .map(|(s, name)| NamedSegment::new(s.clone(), name))
            .collect(),
    }
}

/// The area a loop of lines and arcs encloses, by Green's theorem about its first point.
fn area(segments: &[Segment]) -> f64 {
    let o = segments[0].start();
    let twice = segments.iter().map(|s| match *s {
        Segment::Line { a, b } => (a - o).cross(b - o),
        Segment::Arc {
            center: c,
            radius: r,
            start,
            sweep,
        } => {
            let (c, end) = (c - o, start + sweep);
            r * (r * sweep + c.x * (end.sin() - start.sin()) - c.y * (end.cos() - start.cos()))
        }
        _ => unreachable!("only lines and arcs"),
    });
    twice.sum::<f64>() / 2.0
}

fn length(s: &Segment) -> f64 {
    match *s {
        Segment::Line { a, b } => a.dist(b),
        Segment::Arc { radius, sweep, .. } => radius * sweep.abs(),
        _ => unreachable!("only lines and arcs"),
    }
}

/// A valid solid of the volume given but for what rounding its profile moved, its mesh watertight.
fn near(b: &Brep, volume: f64, what: &str) {
    let own = measure::volume(b);
    assert!((own - volume).abs() < 1e-4, "{what}: {own} vs {volume}");
    assert_solid(b, own, what);
}

/// How deep the circles or the line on which a cusp's two edges lie overlap: nothing where they
/// are tangent, as they lie clear of each other or inside one another but for rounding.
fn overlap(cusp: &[Segment], bends: [f64; 2]) -> f64 {
    let (first, last) = (&cusp[0], &cusp[cusp.len() - 1]);
    match (first, last) {
        (Segment::Line { a, b }, Segment::Arc { center, radius, .. })
        | (Segment::Arc { center, radius, .. }, Segment::Line { a, b }) => {
            radius - ((*b - *a).cross(*center - *a) / a.dist(*b)).abs()
        }
        (
            Segment::Arc {
                center: c, radius, ..
            },
            Segment::Arc {
                center: d,
                radius: s,
                ..
            },
        ) => {
            if bends[0] * bends[1] < 0.0 {
                radius + s - c.dist(*d)
            } else {
                c.dist(*d) - (radius - s).abs()
            }
        }
        _ => unreachable!("one of the two is an arc"),
    }
}

/// Whether the edges turn toward each other where they leave the cusp, so that they cross again.
fn inverted(cusp: &[Segment]) -> bool {
    let leaving = |s: &Segment, end: bool| match *s {
        Segment::Line { a, b } => {
            if end {
                a - b
            } else {
                b - a
            }
        }
        Segment::Arc { start, sweep, .. } => {
            let a = if end { start + sweep } else { start };
            Vec2::new(-a.sin(), a.cos()) * if end { -sweep.signum() } else { sweep.signum() }
        }
        _ => unreachable!("only lines and arcs"),
    };
    leaving(&cusp[0], false).cross(leaving(&cusp[cusp.len() - 1], true)) < 0.0
}

#[test]
fn a_cusp_of_rounded_coordinates_is_a_corner_up_to_the_tolerance() {
    let h = 2.0;
    let (mut crossed, mut refused) = (0, 0);
    for radius in [0.1, 0.7, 4.0, 60.0, 1000.0] {
        for bends in CUSPS {
            let bends = bends.map(|b| b / radius);
            for decimals in 4..=9 {
                for (at, way) in [
                    (Vec2::ZERO, 0.0),
                    (Vec2::new(-14.0, 2.0), 0.4),
                    (Vec2::new(-14.0, 2.0), FRAC_PI_2),
                    (Vec2::new(310.7, -205.1), 4.1),
                ] {
                    let what = format!("{bends:?} rounded to {decimals} at {at:?} turned {way}");
                    let mut segments = cusped(bends, 0.9 * radius, at, way, decimals);
                    let (deep, again) = (overlap(&segments, bends), inverted(&segments));
                    let volume = h * area(&segments);
                    for _ in 0..2 {
                        let profile = Profile {
                            loops: vec![closed(&segments)],
                        };
                        let made = extrude(&profile, &Frame::WORLD, h, "e");
                        if again && deep > 1e-7 {
                            assert!(matches!(made, Err(Error::InvalidInput(_))), "{what}");
                            refused += 1;
                        } else {
                            assert_solid(&made.expect(&what), volume, &what);
                            crossed += usize::from(again && deep > 1e-15);
                        }
                        // The other way round.
                        segments.reverse();
                        for s in &mut segments {
                            s.reverse();
                        }
                    }
                }
            }
        }
    }
    // Rounding makes both kinds.
    assert!(crossed > 100 && refused > 4, "{crossed} {refused}");
}

#[test]
fn edges_that_cross_beside_their_corner_are_refused_past_the_tolerance() {
    // A circle of radius r through (0, 0), turned about it so that it reaches `deep` across the
    // y axis, r (1 - cos a), and crosses it again at y = -2 r sin a.
    for r in [0.1, 5.0, 1000.0f64] {
        for (deep, fits) in [
            (1e-12, true),
            (0.98e-7, true),
            (1.02e-7, false),
            (1e-5, false),
        ] {
            let a = 2.0 * (deep / (2.0 * r)).sqrt().asin();
            let foot = Vec2::new(0.0, -0.8 * r);
            let arc = Segment::Arc {
                center: Vec2::new(r * a.cos(), -r * a.sin()),
                radius: r,
                start: PI - a,
                sweep: 0.8,
            };
            let line = |a: Vec2, b: Vec2| Segment::Line { a, b };
            let segments = [arc.clone(), line(arc.end(), foot), line(foot, Vec2::ZERO)];
            let profile = Profile {
                loops: vec![closed(&segments)],
            };
            let made = extrude(&profile, &Frame::WORLD, r, "e");
            if fits {
                let volume = r * area(&segments).abs();
                assert_solid(&made.unwrap(), volume, &format!("{r} {deep}"));
            } else {
                let Err(Error::InvalidInput(m)) = made else {
                    panic!("{r} {deep}: {made:?}");
                };
                assert!(m.starts_with("profile segments"), "{m}");
            }
        }
    }
}

#[test]
fn an_ellipse_and_a_line_meet_in_a_cusp_turned_by_a_hair() {
    // From the end of its minor axis, 3.6 to a major one of 6, an ellipse bends as a circle of
    // radius 10 does. Turned about that point by a it reaches 5 a² across the line tangent to it.
    let (major, minor, sweep) = (6.0, 3.6, 1.1f64);
    for (a, fits) in [
        (0.0, true),
        (1e-6, true),
        (-1e-6, true),
        (-5e-5, true),
        (-1.3e-4, true),
        (-1.5e-4, false),
        (-1e-3, false),
    ] {
        let center = turned(Vec2::new(0.0, minor), a);
        let round = Segment::Ellipse {
            center,
            rotation: a,
            major,
            minor,
            start: -FRAC_PI_2,
            sweep,
        };
        let line = |a: Vec2, b: Vec2| Segment::Line { a, b };
        let (cusp, foot, end) = (Vec2::ZERO, Vec2::new(6.0, 0.0), round.end());
        // The two triangles on the ellipse's center and its end, less its sector.
        let area = 0.5 * (foot.cross(end) + end.cross(center)) - 0.5 * major * minor * sweep;
        let mut segments = vec![line(cusp, foot), line(foot, end), round];
        segments[2].reverse();
        for _ in 0..2 {
            let profile = Profile {
                loops: vec![closed(&segments)],
            };
            let made = extrude(&profile, &Frame::WORLD, 2.0, "e");
            if fits {
                assert_solid(&made.unwrap(), 2.0 * area, &format!("{a}"));
            } else {
                assert!(matches!(made, Err(Error::InvalidInput(_))), "{a}");
            }
            segments.reverse();
            for s in &mut segments {
                s.reverse();
            }
        }
    }
}

#[test]
fn a_hole_ends_in_a_cusp_of_rounded_coordinates() {
    let (side, h) = (30.0, 3.0);
    for bends in CUSPS {
        for decimals in 5..=8 {
            for way in [0.0, 0.4, 2.1] {
                let hole = cusped(
                    bends.map(|b| b / 6.0),
                    5.0,
                    Vec2::new(1.3, -0.7),
                    way,
                    decimals,
                );
                let volume = h * (side * side - area(&hole));
                let plate = Profile::rect(Vec2::ZERO, side, side).with_holes([closed(&hole)]);
                let b = extrude(&plate, &Frame::WORLD, h, "e").unwrap();
                let what = format!("{bends:?} rounded to {decimals} turned {way}");
                assert_solid(&b, volume, &what);
                assert_eq!(measure::betti(&b), [1, 1, 0], "{what}");
            }
        }
    }
}

/// Between the line x = -2 and the circle of radius 5 about (3, 4), from y = 0 up to their cusp at
/// (-2, 4), the arc through a third point on the circle, at `turn` past the cusp, rounded to
/// `decimals`.
fn spandrel(turn: f64, decimals: i32) -> Vec<Segment> {
    let k = 10f64.powi(decimals);
    let round = |x: f64| (x * k).round() / k;
    let middle = Vec2::new(round(3.0 - 5.0 * turn.cos()), round(4.0 - 5.0 * turn.sin()));
    let (foot, near, cusp) = (Vec2::new(-2.0, 0.0), Vec2::ZERO, Vec2::new(-2.0, 4.0));
    let line = |a, b| Segment::Line { a, b };
    vec![
        line(cusp, foot),
        line(foot, near),
        through([near, middle, cusp], false),
    ]
}

/// The turns and decimals of [`spandrel`] whose line and arc cross beside the cusp by more than
/// rounding of doubles, and yet within the tolerance.
fn crossed_spandrels() -> Vec<Vec<Segment>> {
    let turns = (1..18).map(|i| 0.05 * i as f64);
    let all = turns.flat_map(|turn| (5..=8).map(move |decimals| spandrel(turn, decimals)));
    let crossed: Vec<_> = all
        .filter(|s| inverted(s) && overlap(s, [0.0, 0.2]) > 1e-14)
        .collect();
    assert!(crossed.len() > 10, "{}", crossed.len());
    crossed
}

#[test]
fn booleans_cut_a_solid_across_its_cusp_and_round_it() {
    // Down to `s` below the cusp the spandrel is 5 s less what the circle takes, the strip of the
    // circle's half between the cusp's level and s below it.
    let tip = |s: f64| 5.0 * s - 0.5 * (s * (25.0 - s * s).sqrt() + 25.0 * (s / 5.0).asin());
    let whole = tip(4.0);
    for segments in crossed_spandrels() {
        let profile = Profile {
            loops: vec![closed(&segments)],
        };
        let b = extrude(&profile, &Frame::WORLD, 2.0, "e").unwrap();
        // The rounded arc is off the circle by less than the last decimal kept.
        near(&b, 2.0 * whole, "whole");
        for s in [0.05, 1.0, 3.0] {
            let corner = Frame::new(Vec3::new(-9.0, 4.0 - s, 1.0), Vec3::Z, Vec3::X).unwrap();
            let over = block(&corner, Vec3::new(20.0, 20.0, 5.0), "t").unwrap();
            near(&intersection(&b, &over).unwrap(), tip(s), "tip");
            near(
                &difference(&b, &over).unwrap(),
                2.0 * whole - tip(s),
                "rest",
            );
        }
    }
}

#[test]
fn the_edge_at_a_cusp_or_at_the_end_of_a_gap_is_rounded_and_bevelled() {
    // As at an exact 0° edge: a ball of radius r that touches the line x = -2 and, from outside,
    // the circle of radius R = 5 takes (R + r) sqrt(R r) - R² a / 2 - r² (π - a) / 2 off the
    // spandrel, a the turn about the circle's center, acos((R - r) / (R + r)); and a chamfer of d
    // the triangle d³ / 4 R less the circle's segment on the chord d. A plate with a hole of that
    // outline gets as much at the hole's edge there.
    let big = 5.0f64;
    let ball = |r: f64| {
        let a = ((big - r) / (big + r)).acos();
        (big + r) * (big * r).sqrt() - (big * big * a + r * r * (PI - a)) / 2.0
    };
    let bevel = |d: f64| {
        let turn = 2.0 * (d / (2.0 * big)).asin();
        d.powi(3) / (4.0 * big) - big * big * (turn - turn.sin()) / 2.0
    };
    for segments in crossed_spandrels().into_iter().chain([spandrel(0.5, 15)]) {
        let solid = Profile {
            loops: vec![closed(&segments)],
        };
        let plate = Profile::rect(Vec2::new(-1.0, 2.0), 12.0, 12.0).with_holes([closed(&segments)]);
        for (profile, sign) in [(solid, -1.0), (plate, 1.0)] {
            let b = extrude(&profile, &Frame::WORLD, 2.0, "e").unwrap();
            let (edge, _) = measure::edge_at(&b, Vec3::new(-2.0, 4.0, 1.0)).unwrap();
            let before = measure::volume(&b);
            for size in [0.01, 0.1, 0.5] {
                let round = fillet_edges(&b, &[edge], size, "f").unwrap();
                near(&round, before + 2.0 * sign * ball(size), "rounded");
                let flat = chamfer_edges(&b, &[edge], size, "f").unwrap();
                near(&flat, before + 2.0 * sign * bevel(size), "bevelled");
            }
        }
    }
}

#[test]
fn the_rims_that_meet_at_a_cusp_are_rounded_and_bevelled_together() {
    // Where the blend leaves the spandrel a depth z below its top it is t within both the line
    // and the circle: t = d - z for a chamfer, and r - sqrt(2 r z - z²) for a round. What is left
    // there lies between x = t - 2 and the circle of radius 5 + t, from y = 0 up to where the two
    // meet, sqrt(20 t) below the cusp's level.
    let left = |t: f64| {
        let r = 5.0 + t;
        let strip = |u: f64| 0.5 * (u * (r * r - u * u).sqrt() + r * r * (u / r).asin());
        let from = (20.0 * t).sqrt();
        (5.0 - t) * (4.0 - from) - (strip(4.0) - strip(from))
    };
    // Simpson's rule, over a parameter in which both t and its root are smooth.
    let sum = |f: &dyn Fn(f64) -> f64| {
        let n = 400;
        let weight = |i: usize| [2.0, 4.0][i % 2] - f64::from(i == 0 || i == n);
        let at = |i: usize| weight(i) * f(i as f64 / n as f64);
        (0..=n).map(at).sum::<f64>() / (3 * n) as f64
    };
    let (whole, mut rounded) = (left(0.0), 0);
    for segments in crossed_spandrels().into_iter().chain([spandrel(0.5, 15)]) {
        let profile = Profile {
            loops: vec![closed(&segments)],
        };
        let b = extrude(&profile, &Frame::WORLD, 2.0, "e").unwrap();
        let top = |x: f64, y: f64| measure::edge_at(&b, Vec3::new(x, y, 2.0)).unwrap().0;
        let rims = [
            top(-2.0, 2.0),
            top(3.0 - 5.0 * 0.4f64.cos(), 4.0 - 5.0 * 0.4f64.sin()),
        ];
        let before = measure::volume(&b);
        for size in [0.02, 0.1] {
            let what = format!("{segments:?} {size}");
            let bevel = |s: f64| 2.0 * size * s * (whole - left(size * s * s));
            let flat = chamfer_edges(&b, &rims, size, "f").expect(&what);
            near(&flat, before - sum(&bevel), &what);
            let round = |s: f64| {
                let sin = (FRAC_PI_2 * s).sin();
                FRAC_PI_2 * size * sin * (whole - left(size * (1.0 - sin)))
            };
            // Two rounds that a hair turns to one another are not sewn everywhere.
            match fillet_edges(&b, &rims, size, "f") {
                Ok(ball) => {
                    near(&ball, before - sum(&round), &what);
                    rounded += 1;
                }
                Err(e) => assert!(matches!(e, Error::Unsupported(_)), "{what}: {e}"),
            }
        }
    }
    assert!(rounded > 12, "{rounded}");
}

#[test]
fn the_rims_that_meet_at_the_end_of_a_gap_are_not_ended_square_there() {
    // The two rims of a hole beside its cusp run back along each other, the plate all round the
    // point they meet at, so they have no miter there. Rounding must not make it a corner toward
    // the material, where each blend would end on the plane square to its rim.
    for bends in CUSPS {
        for decimals in [5, 6, 7, 15] {
            for way in [0.0, 0.4, 2.1, 4.0] {
                let what = format!("{bends:?} rounded to {decimals} turned {way}");
                let at = Vec2::new(-14.3, 2.2);
                let hole = cusped(bends.map(|b| b / 4.0), 3.0, at, way, decimals);
                let plate = Profile::rect(at, 12.0, 12.0).with_holes([closed(&hole)]);
                let b = extrude(&plate, &Frame::WORLD, 2.0, "e").unwrap();
                let rims = [0, 1].map(|i| {
                    let p = hole[i].at(0.5);
                    measure::edge_at(&b, Vec3::new(p.x, p.y, 2.0)).unwrap().0
                });
                for size in [0.05, 0.3] {
                    assert!(fillet_edges(&b, &rims, size, "f").is_err(), "{what}");
                    assert!(chamfer_edges(&b, &rims, size, "f").is_err(), "{what}");
                }
            }
        }
    }
}

#[test]
fn a_ball_wider_than_the_mouth_of_a_gap_fills_it_right_or_not_at_all() {
    // The gap between y = 0 and a wall above it, from their edge at the origin to its mouth at P
    // and Q. A ball too wide to touch both walls leans on the mouth's rims, and what it fills is
    // what the two walls and it hold between them.
    let v = Vec2::new;
    let line = |a, b| Segment::Line { a, b };
    let block = |wall: Segment, p: Vec2| {
        let (q, out) = (wall.end(), [v(3.0, 3.0), v(-3.0, 0.0), v(3.0, -3.0)]);
        let rest = [(q, out[0]), (out[0], out[1]), (out[1], out[2]), (out[2], p)];
        let mut outline = vec![wall];
        outline.extend(rest.map(|(a, b)| line(a, b)));
        outline.push(line(p, v(0.0, 0.0)));
        let loops = vec![closed(&outline)];
        let b = extrude(&Profile { loops }, &Frame::WORLD, 1.0, "e").unwrap();
        let (edge, _) = measure::edge_at(&b, Vec3::new(0.0, 0.0, 0.5)).unwrap();
        (b, edge)
    };
    let mut made = 0;
    let mut fills =
        |(b, edge): &(Brep, _), r: f64, want: f64| match fillet_edges(b, &[*edge], r, "f") {
            Ok(f) => {
                near(&f, measure::volume(b) + want, &format!("{r}"));
                made += 1;
            }
            Err(e) => assert!(matches!(e, Error::Unsupported(_)), "{r}: {e}"),
        };
    // Flat walls at an angle: the gap less the ball's segment past its mouth.
    for (p, q, r) in [
        (v(0.2, 0.0), v(0.2, 0.1), 0.27),
        (v(0.2, 0.0), v(0.2, 0.1), 0.5),
        (v(0.9, 0.0), v(0.9, 0.45), 0.5),
    ] {
        let turn = 2.0 * (p.dist(q) / (2.0 * r)).asin();
        let want = p.cross(q) / 2.0 - r * r * (turn - turn.sin()) / 2.0;
        fills(&block(line(v(0.0, 0.0), q), p), r, want);
    }
    // A circle of radius 1 tangent to y = 0 but for a hair: the ball leans on P and touches the
    // circle. P, the two centers and the origin bound what it fills and a sector of each.
    let p = v(0.9, 0.0);
    for a in [0.0, 1e-9, -1e-9, 1e-6, -1e-6, 1e-5, -1e-5, 1e-4, -1e-4] {
        let center = v(-f64::sin(a), f64::cos(a));
        let wall = Segment::Arc {
            center,
            radius: 1.0,
            start: a - FRAC_PI_2,
            sweep: 0.9f64.asin(),
        };
        let b = block(wall, p);
        for r in [0.24, 0.27, 0.3] {
            // The ball's center, from the triangle of sides r, 1 + r and what lies between P and
            // the circle's center.
            let (apart, far) = (center.dist(p), 1.0 + r);
            let along = (far * far - r * r + apart * apart) / (2.0 * apart);
            let u = (p - center) * (1.0 / apart);
            let ball = center + u * along + u.perp() * (far * far - along * along).sqrt();
            let all = (p.cross(ball) + ball.cross(center)) / 2.0;
            let angle = |o: Vec2, a: Vec2, b: Vec2| (a - o).cross(b - o).atan2((a - o).dot(b - o));
            let round = angle(center, v(0.0, 0.0), ball);
            let own = angle(ball, center, p);
            fills(&b, r, all - (round + r * r * own) / 2.0);
        }
    }
    assert!(made > 5, "{made}");
}

#[test]
fn the_edge_a_hair_of_rounding_leaves_in_a_smooth_join_is_rounded() {
    // Turned about the y axis: a side that runs on into a quarter circle of radius 1, but for a
    // hair a. A ball of radius r rolled along the edge there takes a sliver off the section, r a
    // long and r a² / 8 deep. Its sides bend back over one another within the tolerance, and yet
    // the angle is what tells them apart, as they end where they meet again.
    let p = Vec2::new;
    for a in [3.6e-4f64, 5e-4] {
        let arc = Segment::Arc {
            center: p(4.0 - a.sin(), a.cos()),
            radius: 1.0,
            start: a - FRAC_PI_2,
            sweep: FRAC_PI_2,
        };
        let line = |a, b| Segment::Line { a, b };
        let (end, top) = (arc.end(), p(arc.end().x, 3.0));
        let profile = Profile {
            loops: vec![closed(&[
                line(p(0.0, 0.0), p(4.0, 0.0)),
                arc,
                line(end, top),
                line(top, p(0.0, 3.0)),
                line(p(0.0, 3.0), p(0.0, 0.0)),
            ])],
        };
        let b = revolve(&profile, &Frame::WORLD, Vec3::ZERO, Vec3::Y, TAU, "r").unwrap();
        let (edge, _) = measure::edge_at(&b, Vec3::new(4.0, 0.0, 0.0)).unwrap();
        for r in [0.05, 0.2, 0.5] {
            let what = format!("{a} {r}");
            let round = fillet_edges(&b, &[edge], r, "f").expect(&what);
            assert_solid(&round, measure::volume(&b), &what);
        }
    }
}

#[test]
fn a_cusp_of_rounded_coordinates_turns() {
    // Turned about the y axis moved out to x = -7: at u below the cusp the spandrel runs from 5 to
    // 10 - sqrt(25 - u²) from it, so the volume in a turn is π ∫ (100 - 20 sqrt(25 - u²) - u²) du
    // over 0 ≤ u ≤ 4.
    let root = 0.5 * (4.0 * 3.0 + 25.0 * 0.8f64.asin());
    let whole = PI * (400.0 - 20.0 * root - 64.0 / 3.0);
    for segments in crossed_spandrels() {
        let profile = Profile {
            loops: vec![closed(&segments)],
        };
        for angle in [1.0, TAU] {
            let axis = Vec3::new(-7.0, 0.0, 0.0);
            let b = revolve(&profile, &Frame::WORLD, axis, Vec3::Y, angle, "r").unwrap();
            let own = measure::volume(&b);
            let volume = whole * angle / TAU;
            assert!((own - volume).abs() < 1e-4 * volume, "{own} vs {volume}");
            assert_solid(&b, own, "turned");
        }
    }
}

#[test]
fn cusps_of_rounded_coordinates_touch_at_their_points() {
    // Two cusps at one point, the second turned from the first: as holes, as an outline that
    // passes through the point twice, and as the upper of the two alone, a hole on the side of a
    // plate it is tangent to.
    let h = 1.0;
    let at = Vec2::new(-14.3, 2.2);
    let contacts = |b: &Brep| b.edge_ids().filter(|&e| b.edge_uses(e).len() == 4).count();
    for (first, second) in CUSPS.into_iter().zip([1, 2, 3, 0].map(|k| CUSPS[k])) {
        for (way, turn) in [(0.0, PI), (0.4, PI), (1.1, FRAC_PI_2), (2.0, 2.0)] {
            for decimals in 5..=8 {
                let what = format!("{first:?} {second:?} {way} {turn} rounded to {decimals}");
                let one = cusped(first.map(|b| b / 4.0), 3.0, at, way, decimals);
                let two = cusped(second.map(|b| b / 4.0), 3.0, at, way + turn, decimals);
                let both = area(&one) + area(&two);
                let plate = Profile::rect(at, 12.0, 12.0).with_holes([closed(&one), closed(&two)]);
                let b = extrude(&plate, &Frame::WORLD, h, "e").expect(&what);
                assert_solid(&b, h * (144.0 - both), &what);
                assert_eq!((contacts(&b), measure::betti(&b)), (1, [1, 2, 0]), "{what}");
                let eight = Profile {
                    loops: vec![closed(&[one, two].concat())],
                };
                let b = extrude(&eight, &Frame::WORLD, h, "e").expect(&what);
                assert_solid(&b, h * both, &what);
                assert_eq!((contacts(&b), measure::betti(&b)), (1, [1, 0, 0]), "{what}");
            }
        }
    }
    for decimals in 5..=8 {
        for length in [1.0, 2.0, 2.7, 3.1] {
            let hole = cusped([0.1, 0.25], length, at, 0.0, decimals);
            let plate = Profile::rect(at + Vec2::new(0.0, 6.0), 12.0, 12.0);
            let plate = plate.with_holes([closed(&hole)]);
            let b = extrude(&plate, &Frame::WORLD, h, "e").unwrap();
            assert_solid(&b, h * (144.0 - area(&hole)), "on the side");
            assert_eq!((contacts(&b), measure::betti(&b)), (1, [1, 1, 0]));
        }
    }
}

#[test]
fn a_cusp_s_edge_is_rounded_as_a_solid_grows_and_a_gap_s_as_it_shrinks() {
    // Within d of an area A bounded by a loop of length P that turns once lies A + P d + π d². The
    // points within d of the solid of height h on it are that all the way up, and off either end
    // by z what lies within sqrt(d² - z²) of the area, which adds up to A d + π P d² / 4 + 2 π d³ / 3.
    // A plate that far gone from has lost it round the hole, all but d at either end.
    let (h, d, side) = (2.0, 0.3, 12.0);
    let mut grown = 0;
    for bends in CUSPS {
        for decimals in [5, 6, 15] {
            for way in [0.0, 0.4, 2.1] {
                let what = format!("{bends:?} rounded to {decimals} turned {way}");
                let at = Vec2::new(-14.3, 2.2);
                let cusp = cusped(bends.map(|b| b / 4.0), 3.0, at, way, decimals);
                let length: f64 = cusp.iter().map(length).sum();
                let inside = area(&cusp);
                let within = |d: f64| inside + length * d + PI * d * d;
                let profile = Profile {
                    loops: vec![closed(&cusp)],
                };
                let b = extrude(&profile, &Frame::WORLD, h, "e").unwrap();
                assert_eq!(convex_edges(&b).unwrap().len(), 9, "{what}");
                let ends = inside * d + PI * length * d * d / 4.0 + 2.0 * PI * d.powi(3) / 3.0;
                // The union of the slabs, tubes and balls about it is not built for every one.
                match offset(&b, d, "o") {
                    Ok(b) => {
                        near(&b, h * within(d) + 2.0 * ends, &what);
                        grown += 1;
                    }
                    Err(e) => assert!(matches!(e, Error::Unsupported(_)), "{what}: {e}"),
                }

                let plate = Profile::rect(at, side, side).with_holes([closed(&cusp)]);
                let b = extrude(&plate, &Frame::WORLD, h, "e").unwrap();
                // All but the hole's upright edges.
                assert_eq!(convex_edges(&b).unwrap().len(), 18, "{what}");
                let left = (h - 2.0 * d) * ((side - 2.0 * d).powi(2) - within(d));
                near(&offset(&b, -d, "o").expect(&what), left, &what);
            }
        }
    }
    assert!(grown > 12, "{grown}");
}

/// The area of `outline` moved in by `w` on every side.
fn inset(outline: &[Segment], w: f64) -> f64 {
    let seg = |s: &Segment| {
        let geom = match *s {
            Segment::Line { a, b } => Geom::Line { a, b },
            Segment::Arc {
                center: c,
                radius: r,
                start: a0,
                sweep,
            } => Geom::Arc { c, r, a0, sweep },
            _ => unreachable!("only lines and arcs"),
        };
        Seg {
            geom,
            names: Names::new(),
        }
    };
    let whole = Region {
        loops: vec![Loop {
            segs: outline.iter().map(seg).collect(),
        }],
    };
    let left = whole.offset(-w).unwrap();
    let back = left.segs().map(|s| match s.geom {
        Geom::Line { a, b } => Segment::Line { a, b },
        Geom::Arc { c, r, a0, sweep } => Segment::Arc {
            center: c,
            radius: r,
            start: a0,
            sweep,
        },
    });
    area(&back.collect::<Vec<_>>())
}

#[test]
fn a_plate_grows_over_a_gap_that_ends_in_a_cusp() {
    // Within w of a square of side s lies s² + 4 s w + π w², less what is left of the hole. Grown by
    // d the plate is that all the way up for w = d, and off either end by z for w = sqrt(d² - z²).
    let (h, side, mut made) = (2.0, 12.0, 0);
    for bends in CUSPS {
        for decimals in [5, 6, 15] {
            for (way, d) in [(0.0, 0.03), (0.4, 0.1), (2.1, 0.02)] {
                let what = format!("{bends:?} rounded to {decimals} turned {way} grown by {d}");
                let at = Vec2::new(-14.3, 2.2);
                let hole = cusped(bends.map(|b| b / 4.0), 3.0, at, way, decimals);
                let plate = Profile::rect(at, side, side).with_holes([closed(&hole)]);
                let b = extrude(&plate, &Frame::WORLD, h, "e").unwrap();
                let within = |w: f64| side * side + 4.0 * side * w + PI * w * w - inset(&hole, w);
                // Simpson's rule over the turn from the end's level up.
                let n = 200;
                let caps: f64 = (0..n)
                    .map(|i| {
                        let w = d * (FRAC_PI_2 * f64::from(i) / f64::from(n)).cos();
                        let weight = [2.0, 4.0][i as usize % 2] - f64::from(i == 0);
                        weight * within(w) * w * FRAC_PI_2 / f64::from(3 * n)
                    })
                    .sum();
                // The union of the slabs and tubes about it is not built for every one.
                match offset(&b, d, "o") {
                    Ok(b) => {
                        near(&b, h * within(d) + 2.0 * caps, &what);
                        made += 1;
                    }
                    Err(e) => assert!(
                        matches!(e, Error::Unsupported(_) | Error::InvalidResult(_)),
                        "{what}: {e}"
                    ),
                }
            }
        }
    }
    assert!(made > 24, "{made}");
}

#[test]
fn a_solid_grown_at_a_cusp_is_meshed_though_its_ends_narrow_to_nothing() {
    // The two rounds beside an end of the solid meet where its sides come within the tolerance of
    // one another, some microns short of the cusp. The end's own face runs on between them to the
    // cusp, no wider than that, its boundary out along an edge and straight back.
    let mut narrowed = 0;
    for bends in CUSPS {
        for decimals in [6, 8] {
            for way in [0.3, 2.3, 4.3] {
                let what = format!("{bends:?} rounded to {decimals} turned {way}");
                let at = Vec2::new(258.5, 248.6);
                let cusp = cusped(bends.map(|b| b / 4.0), 2.0, at, way, decimals);
                let profile = Profile {
                    loops: vec![closed(&cusp)],
                };
                let b = extrude(&profile, &Frame::WORLD, 1.5, "e").unwrap();
                let Ok(b) = offset(&b, 0.01, "o") else {
                    continue;
                };
                let edge = |c: &CoedgeId| b.coedge(*c).edge;
                let mut loops = b.face_ids().flat_map(|f| b.face(f).loops.clone());
                if loops.any(|l| {
                    let run = &b.lp(l).coedges;
                    let next = run.iter().cycle().skip(1);
                    run.len() > 2 && run.iter().zip(next).any(|(c, d)| edge(c) == edge(d))
                }) {
                    narrowed += 1;
                }
                assert_solid(&b, measure::volume(&b), &what);
            }
        }
    }
    assert!(narrowed > 6, "{narrowed}");
}
