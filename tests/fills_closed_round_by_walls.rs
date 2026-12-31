//! Fills at the foot of a boss or along a pocket's floor whose sides meet at an inward corner, of
//! 5e-8 to 0.9 rad, between walls that are not both planes. The two fills at a corner meet on one
//! edge, with no face between them and neither standing out past the other.
//!
//! A fillet of radius `r` moves the outline of the walls out, or in along a pocket's floor, by
//! `r·(1 − cos φ)` at the height `r·(1 − sin φ)`: a line to a parallel line, an arc to one about
//! the same center, each run on or cut back to where it crosses the next. The area between is
//! Green's theorem's, and the volume its integral over the height, by Simpson's rule. A chamfer
//! moves it by a length that falls evenly to none, and walls that lean by `α` move it by `h·tan α`.

use std::f64::consts::FRAC_PI_2;

use springrep::{
    blend::{EdgeName, chamfer_two_named, fillet, fillet_edges},
    boolean::{difference, union},
    check, edit,
    math::{Frame, Vec2, Vec3},
    measure,
    mesh::{self, MeshOptions},
    profile::{NamedSegment, Profile, Segment},
    sweep::extrude,
    topo::Brep,
};

const HEIGHT: f64 = 8.0;

/// A side of an outline: a line of a length, or an arc of a radius that turns by an angle, to the
/// left where it is positive.
#[derive(Clone, Copy)]
enum Side {
    Line(f64),
    Arc(f64, f64),
}
use Side::{Arc, Line};

fn unit(angle: f64) -> Vec2 {
    Vec2::new(angle.cos(), angle.sin())
}

/// The outline that runs from the origin along `x`, its material on the left, through `sides`, each
/// after a turn inward, to the right, by the kink given with it; closed by three lines round the
/// back, the first of `end`, square to the last side, and the last down onto the first side's start.
fn outline(sides: &[(f64, Side)], end: f64) -> Vec<Segment> {
    let (mut p, mut heading) = (Vec2::ZERO, 0.0);
    let mut out = Vec::new();
    for &(kink, side) in sides {
        heading -= kink;
        let segment = match side {
            Line(length) => Segment::Line {
                a: p,
                b: p + unit(heading) * length,
            },
            Arc(radius, sweep) => {
                let start = heading - FRAC_PI_2 * sweep.signum();
                heading += sweep;
                Segment::Arc {
                    center: p - unit(start) * radius,
                    radius,
                    start,
                    sweep,
                }
            }
        };
        p = segment.end();
        out.push(segment);
    }
    let corners = [
        p,
        p + unit(heading + FRAC_PI_2) * end,
        Vec2::new(0.0, 26.0),
        Vec2::ZERO,
    ];
    out.extend(
        corners
            .windows(2)
            .map(|w| Segment::Line { a: w[0], b: w[1] }),
    );
    out
}

/// How far `p` lies in from `side`, and the direction that grows in.
fn inside(side: &Segment, p: Vec2) -> (f64, Vec2) {
    match *side {
        Segment::Line { a, b } => {
            let n = (b - a).perp() * (1.0 / a.dist(b));
            ((p - a).dot(n), n)
        }
        Segment::Arc {
            center,
            radius,
            sweep,
            ..
        } => {
            let out = (p - center) * (1.0 / p.dist(center));
            let left = sweep.signum();
            ((radius - p.dist(center)) * left, out * -left)
        }
        _ => unreachable!("lines and arcs"),
    }
}

/// The area of `outline` moved in by `x`.
fn moved_in(outline: &[Segment], x: f64) -> f64 {
    each_moved_in(outline, |_| x)
}

/// The area of `outline` with side `i` moved in by `x(i)`: each two sides cross where both lie that
/// far away, by Newton's method from as far in from their vertex, which lies nearer that crossing
/// than a line and an arc's other one.
fn each_moved_in(outline: &[Segment], x: impl Fn(usize) -> f64) -> f64 {
    let n = outline.len();
    let corners: Vec<Vec2> = (0..n)
        .map(|i| {
            let before = (i + n - 1) % n;
            let (a, b, xa, xb) = (&outline[before], &outline[i], x(before), x(i));
            let v = b.start();
            let mut p = v + (inside(a, v).1 * xa + inside(b, v).1 * xb) * 0.5;
            for _ in 0..50 {
                let ((da, na), (db, nb)) = (inside(a, p), inside(b, p));
                let (ra, rb) = (xa - da, xb - db);
                if ra.abs().max(rb.abs()) < 1e-12 {
                    break; // Across the slightest kinks, `turn` is next to nothing here.
                }
                let turn = na.cross(nb);
                p = p + Vec2::new(ra * nb.y - rb * na.y, rb * na.x - ra * nb.x) * (1.0 / turn);
            }
            p
        })
        .collect();
    (0..n)
        .map(|i| {
            let (p, q) = (corners[i], corners[(i + 1) % n]);
            match outline[i] {
                Segment::Arc { center, .. } => {
                    let (u, w) = (p - center, q - center);
                    let sector = u.dot(u) * u.cross(w).atan2(u.dot(w));
                    0.5 * (sector + center.cross(q - p))
                }
                _ => 0.5 * p.cross(q),
            }
        })
        .sum()
}

/// ∫ₐᵇ f by Simpson's rule on 400 panels.
fn integral(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    const N: usize = 400;
    let sum: f64 = (0..=N)
        .map(|k| {
            let weight = match k {
                0 | N => 1.0,
                k if k % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * f(a + (b - a) * k as f64 / N as f64)
        })
        .sum();
    sum * (b - a) / (3 * N) as f64
}

/// What lies between a chamfer set back `a` on the face at the end of a prism on `outline` and `b`
/// on its sides and that prism, all round the rim; at a boss's foot, where `a` is negative, what
/// the chamfer fills, taken away from nothing.
fn between(outline: &[Segment], (a, b): (f64, f64)) -> f64 {
    let whole = moved_in(outline, 0.0);
    integral(|h| whole - moved_in(outline, a * (1.0 - h / b)), 0.0, b)
}

fn plate(outline: &[Segment], at: &Frame) -> Brep {
    let sides = outline
        .iter()
        .enumerate()
        .map(|(i, s)| NamedSegment::new(s.clone(), format!("s{i}")))
        .collect();
    extrude(&Profile::outline(sides), at, HEIGHT, "p").unwrap()
}

/// The middle of `side`.
fn middle(side: &Segment) -> Vec2 {
    match *side {
        Segment::Arc {
            center,
            radius,
            start,
            sweep,
        } => center + unit(start + 0.5 * sweep) * radius,
        _ => (side.start() + side.end()) * 0.5,
    }
}

/// The rims of `faces` on every side of `outline`.
fn rims(outline: &[Segment], faces: &[&'static str]) -> Vec<(&'static str, String)> {
    faces
        .iter()
        .flat_map(|&face| (0..outline.len()).map(move |i| (face, format!("p.s{i}"))))
        .collect()
}

/// Asserts that `out` is sound, meshes, has `faces` faces and holds `volume`.
fn assert_holds(what: &str, out: springrep::Result<Brep>, faces: usize, volume: f64) {
    let out = out.unwrap_or_else(|e| panic!("{what}: {e}"));
    assert!(check::check(&out).is_empty(), "{what}");
    assert_eq!(out.face_count(), faces, "{what}");
    let solid = out.solid_ids().next().unwrap();
    for within in [0.1, 0.01] {
        let mesh = mesh::tessellate(&out, &MeshOptions::within(within))
            .unwrap_or_else(|e| panic!("{what}, meshed within {within}: {e}"));
        let report = mesh::report(&out, &mesh, solid);
        assert!(report.watertight(), "{what}, meshed within {within}");
    }
    let got = measure::volume(&out);
    assert!(
        (got - volume).abs() <= 1e-9 * volume,
        "{what}: volume {got}, not {volume}"
    );
}

/// The chamfer of `rims`, each by `a` on its first face and `b` on its second.
fn chamfer(body: &Brep, rims: &[(&str, String)], (a, b): (f64, f64)) -> springrep::Result<Brep> {
    let pairs: Vec<EdgeName> = rims
        .iter()
        .map(|(a, b)| EdgeName { a, b, exact: false })
        .collect();
    chamfer_two_named(body, &pairs, a, b, "c")
}

/// Outlines whose neighboring sides are kinked by `k`: a line and a round, a line and a hollow, two
/// arcs that bend one way and two that bend either way, two lines, and all of these on one rim, bent
/// in and out, outward by no less than 0.002.
fn kinked(k: f64) -> Vec<(&'static str, Vec<Segment>)> {
    vec![
        (
            "round",
            outline(
                &[(0.0, Line(12.0)), (k, Arc(5.0, 1.2)), (k, Line(9.0))],
                6.0,
            ),
        ),
        (
            "hollow",
            outline(
                &[(0.0, Line(12.0)), (k, Arc(5.0, -0.5)), (k, Line(9.0))],
                6.0,
            ),
        ),
        (
            "arcs",
            outline(
                &[(0.0, Arc(30.0, 0.4)), (k, Arc(6.0, 0.8)), (k, Line(6.0))],
                6.0,
            ),
        ),
        (
            "waves",
            outline(
                &[(0.0, Arc(8.0, 0.9)), (k, Arc(6.0, -0.8)), (k, Line(6.0))],
                6.0,
            ),
        ),
        ("lines", outline(&[(0.0, Line(12.0)), (k, Line(9.0))], 6.0)),
    ]
}

/// A plate 60 square from `z` up by `height`, round every outline here.
fn slab(z: f64, height: f64) -> Brep {
    let at = Frame::WORLD.translated(Vec3::new(0.0, 0.0, z));
    let square = Profile::rect(Vec2::new(8.0, 13.0), 60.0, 60.0);
    extrude(&square, &at, height, "b").unwrap()
}

/// What a fillet of `radius` fills between a flat face and the walls that stand on it round
/// `outline`, inside the walls or, at a boss's foot, outside them.
fn filled(outline: &[Segment], radius: f64, inside: bool) -> f64 {
    let whole = moved_in(outline, 0.0);
    let side = if inside { 1.0 } else { -1.0 };
    let strip = |t: f64| (whole - moved_in(outline, side * radius * (1.0 - t.cos()))) * side;
    integral(|t| strip(t) * radius * t.cos(), 0.0, FRAC_PI_2)
}

/// The kinks of the fills' tests: of the size of the tolerance, where the walls turn by less than
/// their tangency's and are kinked only at the fillet's size, and up to a sharp corner.
const KINKS: [f64; 14] = [
    5e-8, 1e-7, 1.3e-7, 9e-7, 1.1e-6, 1e-4, 0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.6, 0.9,
];

#[test]
fn fills_at_the_foot_of_a_boss_end_where_its_walls_close_round_them() {
    // Each fill was rolled as a solid of its own, run on past the corner behind the other wall. An
    // arc bends back from the straight side's fill there, which came out again beyond it: a bar of
    // up to 3 mm³ that `check` passes, or at most slighter kinks a refusal.
    let turned = Frame::new(
        Vec3::ZERO,
        Vec3::new(0.3, -0.5, 0.8),
        Vec3::new(0.6, 0.7, 0.2),
    );
    let turned = turned.unwrap();
    let [x, y, z] = [turned.x * 3.0, turned.y * 3.0, turned.z * -3.0];
    let mirrored = [[x.x, y.x, z.x], [x.y, y.y, z.y], [x.z, y.z, z.z]];
    for kink in KINKS {
        for (name, outline) in kinked(kink) {
            if name == "hollow" && kink > 0.6 {
                continue; // Its sides run into each other.
            }
            let body = union(&slab(-5.0, 5.0), &plate(&outline, &Frame::WORLD)).unwrap();
            let mut moved = body.clone();
            let to = Vec3::new(3.0, -2.0, 7.0);
            moved.transform_similar(mirrored, to).unwrap();
            let rims = rims(&outline, &["b.end"]);
            let pairs: Vec<_> = rims.iter().map(|(a, b)| (*a, b.as_str())).collect();
            for radius in [0.2, 1.0] {
                let volume = measure::volume(&body) + filled(&outline, radius, false);
                let faces = body.face_count() + rims.len();
                let what = format!("{name} kinked by {kink:e}, {radius}");
                assert_holds(&what, fillet(&body, &pairs, radius, "f"), faces, volume);
                let out = fillet(&moved, &pairs, 3.0 * radius, "f");
                let what = format!("{what}, mirrored and scaled");
                assert_holds(&what, out, faces, 27.0 * volume);
            }
        }
    }
}

#[test]
fn fills_along_a_pocket_s_floor_end_where_its_walls_close_round_them() {
    for kink in KINKS {
        for (name, outline) in kinked(-kink) {
            if kink > 0.6 {
                continue; // Narrower than its fills.
            }
            let pocket = difference(&slab(-5.0, 5.0 + HEIGHT), &plate(&outline, &Frame::WORLD));
            let body = pocket.unwrap();
            let rims = rims(&outline, &["p.start"]);
            let pairs: Vec<_> = rims.iter().map(|(a, b)| (*a, b.as_str())).collect();
            for radius in [0.2, 1.0] {
                assert_holds(
                    &format!("{name} kinked by {kink:e}, {radius}"),
                    fillet(&body, &pairs, radius, "f"),
                    body.face_count() + rims.len(),
                    measure::volume(&body) + filled(&outline, radius, true),
                );
            }
        }
    }
}

#[test]
fn chamfers_that_fill_end_where_the_walls_close_round_them() {
    // A line's bevel and an arc's, as those of two lines did. Both were refused.
    for kink in [0.01, 0.05, 0.2, 0.6] {
        for (name, outline) in kinked(kink) {
            if !["round", "hollow", "lines"].contains(&name) {
                continue; // Their first corner turns outward beside an arc: not yet built.
            }
            let body = union(&slab(-5.0, 5.0), &plate(&outline, &Frame::WORLD)).unwrap();
            let rims = rims(&outline, &["b.end"]);
            for (a, b) in [(1.0, 1.0), (0.3, 1.1)] {
                assert_holds(
                    &format!("{name} kinked by {kink:e}, {a} by {b}"),
                    chamfer(&body, &rims, (a, b)),
                    body.face_count() + rims.len(),
                    measure::volume(&body) - between(&outline, (-a, b)),
                );
            }
        }
    }
}

#[test]
fn chamfers_along_a_pocket_s_floor_mesh_across_the_slightest_kinks() {
    // The bevels' two edges on the floor cross twice beside the corner, closer together than the
    // tolerance tells apart, and their crease ends where they cross first.
    for kink in [1e-7, 3e-7, 1e-6, 3e-6, 1e-5, 3e-5, 1e-4] {
        for (radius, sweep) in [(10.0, 0.5), (10.0, -0.5), (3.0, 1.2), (400.0, 0.02)] {
            let arc = Arc(radius, sweep);
            let sides = [(0.0, Line(10.0)), (-kink, arc), (-kink, Line(8.0))];
            let outline = outline(&sides, 6.0);
            let pocket = difference(&slab(-5.0, 5.0 + HEIGHT), &plate(&outline, &Frame::WORLD));
            let body = pocket.unwrap();
            let rims = rims(&outline, &["p.start"]);
            for (a, b) in [(0.5, 0.5), (1.5, 0.4)] {
                assert_holds(
                    &format!("an arc of {radius} by {sweep} kinked by {kink:e}, {a} by {b}"),
                    chamfer(&body, &rims, (a, b)),
                    body.face_count() + rims.len(),
                    measure::volume(&body) + between(&outline, (a, b)),
                );
            }
        }
    }
}

#[test]
fn fills_between_leaning_walls_end_where_the_walls_close_round_them() {
    // A boss whose walls lean in, or out, by `lean`: `h` up they stand h·tan α in from the outline.
    // The ball's centre lies r(1 − sin α)/cos α out from it and r up, and touches the wall at
    // r(1 − sin α). The edge between two walls runs on past the end of a side's foot where they
    // lean out, and so do the fills.
    let radius = 1.0f64;
    for lean in [0.2f64, -0.2] {
        let (sin, cos) = lean.sin_cos();
        for kink in [0.01, 0.05, 0.2, 0.4] {
            for (name, outline) in kinked(kink) {
                if ["arcs", "waves"].contains(&name) {
                    continue; // Their first corner, a cone's against a plane, is not yet built.
                }
                if name == "hollow" && kink > 0.1 && lean > 0.0 {
                    continue; // The hollow's wall narrows to nothing below the top.
                }
                let boss = plate(&outline, &Frame::WORLD);
                let walls: Vec<_> = boss
                    .face_ids()
                    .filter(|&f| {
                        let name = &boss.face(f).names.iter().next().unwrap().face;
                        name.starts_with('s') && name != "start"
                    })
                    .collect();
                assert_eq!(walls.len(), outline.len());
                let boss = edit::draft(&boss, &walls, &Frame::WORLD, lean).unwrap();
                let wall = |h: f64| moved_in(&outline, h * lean.tan());
                let bare = integral(wall, 0.0, HEIGHT);
                assert!(
                    (measure::volume(&boss) - bare).abs() < 1e-9 * bare,
                    "{name}"
                );
                let body = union(&slab(-5.0, 5.0), &boss).unwrap();
                let rims = rims(&outline, &["b.end"]);
                let pairs: Vec<_> = rims.iter().map(|(a, b)| (*a, b.as_str())).collect();
                // At the angle `t` up from the ball's foot.
                let out = |t: f64| radius * ((1.0 - sin) / cos - t.sin());
                let fill = integral(
                    |t| {
                        let h = radius * (1.0 - t.cos());
                        (moved_in(&outline, -out(t)) - wall(h)) * radius * t.sin()
                    },
                    0.0,
                    FRAC_PI_2 - lean,
                );
                assert_holds(
                    &format!("{name} kinked by {kink:e}, leaning {lean}"),
                    fillet(&body, &pairs, radius, "f"),
                    body.face_count() + rims.len(),
                    measure::volume(&body) + fill,
                );
            }
        }
    }
}

#[test]
fn a_straight_side_s_fill_stops_at_an_arc_that_bends_back_across_it() {
    // Only the side along y = 0, 11 long, and the arc of radius 4 it meets are filled, each to its
    // own section at its far end. The arc's wall is upright, the side's leans in by α. Where the
    // ball's surface turns by φ from upright, z = r(1 − sin φ) up, the arc's fill stands
    // r(1 − cos φ) out from it, and the side's comes out to y = −r((1 − sin α)/cos α − cos φ), up
    // to φ = α, where it meets its wall, at y = z·tan α. The level section of the two lies between
    // the line y = that and a circle about the arc's center, from where they cross to the arc's
    // end, and between the walls, likewise. Where the walls lean differently the two fills come to
    // the edge between them at different heights, and each is rolled as a solid of its own; leaning
    // out, the side's plane passes under an arc kinked by less than 0.8.
    let (length, arc, sweep, radius) = (11.0, 4.0, 1.4, 0.9f64);
    let slight = [1e-6, 1e-3, 0.05, 0.15, 0.2, 0.25, 0.3, 0.5, 0.8];
    let runs = [
        (0.0f64, &slight[..]),
        (0.1, &slight[4..]),
        (-0.1, &slight[8..]),
    ];
    for (lean, kinks) in runs {
        for &kink in kinks {
            let outline = outline(&[(0.0, Line(length)), (kink, Arc(arc, sweep))], 6.0);
            let mut boss = plate(&outline, &Frame::WORLD);
            if lean != 0.0 {
                let wall = |f: &_| boss.face(*f).names.iter().any(|n| n.face == "s0");
                let wall = boss.face_ids().find(wall).unwrap();
                boss = edit::draft(&boss, &[wall], &Frame::WORLD, lean).unwrap();
            }
            let body = union(&slab(-5.0, 5.0), &boss).unwrap();
            let foot: Vec<_> = [Vec2::new(length / 2.0, 0.0), middle(&outline[1])]
                .map(|p| measure::edge_at(&body, Vec3::new(p.x, p.y, 0.0)).unwrap().0)
                .to_vec();
            let corner = Vec2::new(length, 0.0);
            let center = corner + unit(FRAC_PI_2 - kink) * arc;
            let end = (corner - center).y.atan2((corner - center).x) + sweep;
            // Twice the area, about the center, below the line at `y` and right of x = 0, to the
            // circle of radius `r` and round it to the arc's end; and that line's end at x = 0.
            let bounded = |y: f64, r: f64| {
                let y = y - center.y;
                let (from, cross) = (
                    Vec2::new(-center.x, y),
                    Vec2::new(-(r * r - y * y).sqrt(), y),
                );
                (
                    from.cross(cross) + r * r * (end - cross.y.atan2(cross.x)),
                    from,
                )
            };
            let level = |t: f64| {
                let wall = radius * (1.0 - t.sin()) * lean.tan();
                let out = radius * ((1.0 - lean.sin()) / lean.cos() - t.cos());
                let (inner, from) = bounded(wall, arc);
                let (outer, to) = bounded(
                    if t < lean { wall } else { -out },
                    arc + radius * (1.0 - t.max(0.0).cos()),
                );
                0.5 * (outer - inner + from.cross(to)) * radius * t.cos()
            };
            let bend = lean.max(0.0);
            let fill = integral(level, lean.min(0.0), bend) + integral(level, bend, FRAC_PI_2);
            for edges in [[foot[0], foot[1]], [foot[1], foot[0]]] {
                assert_holds(
                    &format!("kinked by {kink:e}, leaning {lean}"),
                    fillet_edges(&body, &edges, radius, "f"),
                    body.face_count() + 2,
                    measure::volume(&body) + fill,
                );
            }
        }
    }
}

/// Asserts that the floor of a pocket on `outline`, the wall of its side `leaning` leaning in by
/// `lean` and the others upright, is filled by `radius` all round as its level sections say.
///
/// At the angle `t` up from the ball's foot the fill stands `r·((1 + sin α)/cos α − sin t)` in from
/// a wall that leans over it by `α`, up to where it meets that wall, at `t = π/2 + α`.
fn assert_floor_filled(
    what: &str,
    outline: &[Segment],
    (leaning, lean): (usize, f64),
    radius: f64,
) {
    let mut core = plate(outline, &Frame::WORLD);
    let name = format!("s{leaning}");
    let wall = |f: &_| core.face(*f).names.iter().any(|n| n.face == name);
    let wall = core.face_ids().find(wall).unwrap();
    core = edit::draft(&core, &[wall], &Frame::WORLD, lean).unwrap();
    let body = difference(&slab(-5.0, 5.0 + HEIGHT), &core).unwrap();
    let leans = |i: usize| if i == leaning { lean } else { 0.0 };
    let strip = |t: f64| {
        let h = radius * (1.0 - t.cos());
        let wall = |i: usize| h * leans(i).tan();
        let fill = |i: usize| {
            let (sin, cos) = leans(i).sin_cos();
            if t < FRAC_PI_2 + leans(i) {
                radius * ((1.0 + sin) / cos - t.sin())
            } else {
                wall(i)
            }
        };
        (each_moved_in(outline, wall) - each_moved_in(outline, fill)) * radius * t.sin()
    };
    let (first, last) = (FRAC_PI_2 + lean.min(0.0), FRAC_PI_2 + lean.max(0.0));
    let fill = integral(strip, 0.0, first) + integral(strip, first, last);
    let rims = rims(outline, &["p.start"]);
    let pairs: Vec<_> = rims.iter().map(|(a, b)| (*a, b.as_str())).collect();
    assert_holds(
        what,
        fillet(&body, &pairs, radius, "f"),
        body.face_count() + rims.len(),
        measure::volume(&body) + fill,
    );
}

#[test]
fn a_fill_that_comes_back_across_the_next_one_s_wall_keeps_its_tip() {
    // Where a pocket's walls turn away from it and lean differently, each fill is rolled as a solid
    // of its own and trimmed at the other's wall. An arc's that bends back in front of a flat wall,
    // or a line's that comes out of a round one, was trimmed there again and lost its tip in the
    // far corner: up to 0.6 % of the whole fill, which `check` passes.
    let bent = [
        (Line(10.7), Arc(4.7, 0.78), 0.28, 0.29, 0.83),
        (Line(6.9), Arc(6.4, 0.54), 0.16, 0.05, 0.58),
        (Line(5.6), Arc(9.5, -0.91), 0.18, -0.1, 1.2),
    ];
    for (first, second, kink, lean, radius) in bent {
        let outline = outline(&[(0.0, first), (kink, second)], 6.0);
        let what = format!("kinked by {kink}, leaning {lean}");
        assert_floor_filled(&what, &outline, (0, lean), radius);
    }
}

#[test]
fn fills_along_a_floor_end_in_corners_of_walls_that_lean_differently() {
    // Every corner closes round the fills, so each runs on into the wall past its end.
    for kink in [0.15, 0.3, 0.6] {
        for (name, outline) in kinked(-kink) {
            if ["hollow", "waves"].contains(&name) {
                continue; // The wall can't be leaned: it comes away from the next one.
            }
            for lean in [0.05, 0.2] {
                let what = format!("{name} kinked by {kink}, leaning {lean}");
                assert_floor_filled(&what, &outline, (0, lean), 0.6);
            }
        }
    }
}
