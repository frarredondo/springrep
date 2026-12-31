//! Chamfers and fillets along a rim whose sides meet at a slight kink, as a line and an arc do
//! whose ends were rounded to a few decimals: an inward or an outward corner of 1e-7 to 0.3 rad.
//! The two blends at a kink meet on one edge, with no face between them.
//!
//! A level section of the blended plate is its outline moved in: a line to a parallel line, an arc
//! to one about the same center, each run on or cut back to where it crosses the next. A chamfer
//! set back `a` on the top and `b` on the walls moves it by `a·(1 − h/b)` at the depth `h`, a
//! fillet of radius `r` by `r·(1 − cos φ)` at `r·(1 − sin φ)`, and walls that lean out by `α` move
//! it out by `h·tan α`. The section's area is Green's theorem's, and the volume its integral over
//! the depth, by Simpson's rule.

use std::f64::consts::{FRAC_PI_2, TAU};

use springrep::{
    blend::{EdgeName, chamfer_two_named, fillet},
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
/// back, the first 6 long and square to the last side, and the last down onto the first side's
/// start.
fn outline(sides: &[(f64, Side)]) -> Vec<Segment> {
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
        p + unit(heading + FRAC_PI_2) * 6.0,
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

/// Outlines whose neighboring sides are kinked inward by `k`: a line and a round, a line and a
/// hollow, two arcs that bend one way and two that bend either way, and two lines.
fn kinked(k: f64) -> [(&'static str, Vec<Segment>); 5] {
    let sides = |a, b, c| outline(&[(0.0, a), (k, b), (k, c)]);
    [
        ("round", sides(Line(12.0), Arc(5.0, 1.2), Line(9.0))),
        ("hollow", sides(Line(12.0), Arc(5.0, -0.5), Line(9.0))),
        ("arcs", sides(Arc(30.0, 0.4), Arc(6.0, 0.8), Line(6.0))),
        ("waves", sides(Arc(8.0, 0.9), Arc(6.0, -0.8), Line(6.0))),
        ("lines", outline(&[(0.0, Line(12.0)), (k, Line(9.0))])),
    ]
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

/// The area of `outline` moved in by `x`: each two sides cross where both lie `x` away, by Newton's
/// method from `x` in from their vertex, which lies nearer that crossing than a line and an arc's
/// other one.
fn moved_in(outline: &[Segment], x: f64) -> f64 {
    let n = outline.len();
    let corners: Vec<Vec2> = (0..n)
        .map(|i| {
            let (a, b) = (&outline[(i + n - 1) % n], &outline[i]);
            let v = b.start();
            let mut p = v + (inside(a, v).1 + inside(b, v).1) * (0.5 * x);
            for _ in 0..50 {
                let ((da, na), (db, nb)) = (inside(a, p), inside(b, p));
                let (ra, rb) = (x - da, x - db);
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
                Segment::Arc { center, sweep, .. } => {
                    let (u, w) = (p - center, q - center);
                    let turn = u.cross(w).atan2(u.dot(w));
                    let turn = turn + TAU * ((sweep - turn) / TAU).round();
                    0.5 * (u.dot(u) * turn + center.cross(q - p))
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

#[derive(Clone, Copy, Debug)]
enum Blend {
    /// Set back on the end of the plate and on its walls.
    Chamfer(f64, f64),
    Fillet(f64),
}
use Blend::{Chamfer, Fillet};

/// The prism on `outline`, its walls leaning out by `lean` below the top.
fn plate(outline: &[Segment], lean: f64, at: &Frame) -> Brep {
    let sides = outline
        .iter()
        .enumerate()
        .map(|(i, s)| NamedSegment::new(s.clone(), format!("s{i}")))
        .collect();
    let plate = extrude(&Profile::outline(sides), at, HEIGHT, "p").unwrap();
    if lean == 0.0 {
        return plate;
    }
    let wall = |i: usize| {
        plate.face_ids().find(|&f| {
            plate
                .face(f)
                .names
                .iter()
                .any(|n| n.face == format!("s{i}"))
        })
    };
    let walls: Vec<_> = (0..outline.len()).map(|i| wall(i).unwrap()).collect();
    edit::draft(&plate, &walls, &at.translated(at.z * HEIGHT), lean).unwrap()
}

/// What `blend` all round the top of [`plate`] leaves of it. A fillet's ball lies `r` below the top
/// and `r` in from the wall, so `r/tan(π/4 + α/2)` in from the rim.
fn left(outline: &[Segment], lean: f64, blend: Blend) -> f64 {
    let (deep, blended) = match blend {
        Chamfer(a, b) => {
            let (deep, out) = (b * lean.cos(), a + b * lean.sin());
            let level = |h: f64| moved_in(outline, a - out * h / deep);
            (deep, integral(level, 0.0, deep))
        }
        Fillet(r) => {
            let (center, end) = (r / (0.5 * (FRAC_PI_2 + lean)).tan(), FRAC_PI_2 - lean);
            let level = |t: f64| moved_in(outline, center - r * t.sin()) * r * t.sin();
            (r * (1.0 - end.cos()), integral(level, 0.0, end))
        }
    };
    blended + integral(|h| moved_in(outline, -h * lean.tan()), deep, HEIGHT)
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
        (got - volume).abs() <= 2e-9 * volume,
        "{what}: volume {got}, not {volume}"
    );
}

/// `blend` along the rim of `face` with each of `outline`'s walls, or of each of several faces.
fn blended(
    body: &Brep,
    outline: &[Segment],
    faces: &[&str],
    blend: Blend,
) -> springrep::Result<Brep> {
    let walls: Vec<String> = (0..outline.len()).map(|i| format!("p.s{i}")).collect();
    let rims: Vec<(&str, &str)> = faces
        .iter()
        .flat_map(|&face| walls.iter().map(move |wall| (face, wall.as_str())))
        .collect();
    match blend {
        Chamfer(a, b) => {
            let name = |&(a, b)| EdgeName { a, b, exact: false };
            let rims: Vec<_> = rims.iter().map(name).collect();
            chamfer_two_named(body, &rims, a, b, "c")
        }
        Fillet(r) => fillet(body, &rims, r, "f"),
    }
}

/// Asserts that `blend` all round the top of [`plate`] builds one face to each wall, and leaves
/// what its sections do.
fn assert_blends(what: &str, outline: &[Segment], lean: f64, blend: Blend) {
    let body = plate(outline, lean, &Frame::WORLD);
    assert_holds(
        &format!("{what}, leaning {lean}, {blend:?}"),
        blended(&body, outline, &["p.end"], blend),
        body.face_count() + outline.len(),
        left(outline, lean, blend),
    );
}

/// Asserts that `blend` all round both ends of the upright [`plate`] at `at` builds one face to
/// each wall at either end, and takes what its sections do.
fn assert_blends_both_ends(what: &str, outline: &[Segment], blend: Blend, at: &Frame) {
    let body = plate(outline, 0.0, at);
    assert_holds(
        &format!("{what}, both ends, {blend:?}"),
        blended(&body, outline, &["p.end", "p.start"], blend),
        body.face_count() + 2 * outline.len(),
        2.0 * left(outline, 0.0, blend) - HEIGHT * moved_in(outline, 0.0),
    );
}

#[test]
fn nothing_is_left_standing_past_a_slight_outward_kink_between_walls_that_lean_out() {
    // The edge between the walls runs on past the end of either rim, by up to 0.02 mm here. A
    // blend ended on the plane square to its rim there left the wedge past it standing, in a
    // solid the checker passes.
    for kink in [0.01, 0.04] {
        for (name, outline) in kinked(-kink) {
            for blend in [Chamfer(0.4, 1.5), Chamfer(1.0, 0.5), Fillet(0.3)] {
                assert_blends(
                    &format!("{name} kinked out by {kink}"),
                    &outline,
                    0.3,
                    blend,
                );
            }
        }
    }
}

/// The outline of what two discs of radius `a` and `b`, no larger, have in common, where they
/// overlap so that its two corners are kinked out by `k`.
fn lens(a: f64, b: f64, k: f64) -> Vec<Segment> {
    let d = (a * a + b * b - 2.0 * a * b * k.cos()).sqrt();
    let x = (d * d + a * a - b * b) / (2.0 * d);
    let y = (a * a - x * x).sqrt();
    [(0.0, a, -y.atan2(x)), (d, b, y.atan2(x - d))]
        .map(|(x, radius, start)| Segment::Arc {
            center: Vec2::new(x, 0.0),
            radius,
            start,
            sweep: if start < 0.0 {
                -2.0 * start
            } else {
                TAU - 2.0 * start
            },
        })
        .to_vec()
}

#[test]
fn blends_beside_an_arc_stop_at_an_outward_kink_past_the_glancing_angle() {
    // A blend round an arc turns away from the wall of the side it meets, and run on past the
    // vertex it never comes clear of it, or a hollow one bends back across a straight blend: each
    // ends at its own rim's end.
    for kink in [0.06, 0.1, 0.3] {
        for (name, outline) in kinked(-kink) {
            let what = format!("{name} kinked out by {kink}");
            assert_blends(&what, &outline, 0.0, Chamfer(1.0, 1.0));
            assert_blends(&what, &outline, 0.0, Fillet(1.0));
            assert_blends(&what, &outline, 0.3, Chamfer(0.4, 1.5));
        }
    }
}

#[test]
fn a_blend_round_one_disc_does_not_come_back_through_the_wall_of_another() {
    // Run on past the corner until the plane of the other's wall there is clear of it, the blend
    // of the smaller disc came round into the plate again: refused, or a gouge the checker passes
    // where the last two are kinked by 0.1 and by 0.3.
    for (a, b, size) in [
        (6.0, 6.0, 0.5),
        (3.0, 2.5, 0.5),
        (10.0, 4.0, 0.1),
        (30.0, 7.0, 1.0),
    ] {
        for kink in [0.03, 0.08, 0.1, 0.3, 0.8] {
            for blend in [Chamfer(size, 0.6 * size), Fillet(size)] {
                let what = format!("discs of {a} and {b} kinked by {kink}");
                assert_blends_both_ends(&what, &lens(a, b, kink), blend, &Frame::WORLD);
            }
        }
    }
}

#[test]
fn blends_between_leaning_walls_meet_past_an_inward_kink_below_the_glancing_angle() {
    // Their contacts meet next to the corner, though either edge runs on nearly along the other's
    // wall.
    for kink in [0.02, 0.04] {
        for (name, outline) in kinked(kink) {
            for lean in [0.3, -0.2] {
                for blend in [Chamfer(0.6, 0.9), Fillet(0.7)] {
                    let what = format!("{name} kinked by {kink}");
                    assert_blends(&what, &outline, lean, blend);
                }
            }
        }
    }
}

#[test]
fn blends_cross_past_a_kink_beside_a_sharp_corner_of_an_arc() {
    // Two blends cross past an inward kink's corner, and that is sewn or not at all. So has to be
    // the corner where the arc meets the wall round the back, which tools would cut. Across a
    // slight outward kink two rounds all but coincide, and tools that cut them in turn cannot tell
    // which takes what.
    for kink in [-0.02, -1e-3, 0.002, 0.01, 0.1] {
        for sweep in [0.8, -0.8] {
            let outline = outline(&[(0.0, Line(12.0)), (kink, Arc(5.0, sweep))]);
            for blend in [Chamfer(0.4, 0.7), Fillet(0.6)] {
                let what = format!("kinked by {kink}, an arc of {sweep}");
                assert_blends_both_ends(&what, &outline, blend, &Frame::WORLD);
            }
        }
    }
}

#[test]
fn a_crease_between_leaning_walls_starts_at_the_corner_and_not_beside_it() {
    // The edge between two such walls lies up to 1e-8 mm off one of them, which puts the point the
    // two blends cross at 1e-5 mm away. The crease jumped there from its corner, across the
    // contact it starts on, and the solid was refused.
    for kink in [-3e-3, 2e-3, 3e-3, 5e-3] {
        for (name, outline) in kinked(kink) {
            for (lean, blend) in [
                (0.05, Chamfer(1.0, 0.5)),
                (0.05, Fillet(1.0)),
                (-0.1, Chamfer(1.0, 0.5)),
                (-0.1, Fillet(1.0)),
            ] {
                assert_blends(&format!("{name} kinked by {kink}"), &outline, lean, blend);
            }
        }
    }
}

#[test]
fn blends_across_the_slightest_kinks_end_halfway_round_them() {
    // Below 1e-7 rad the two are one blend; from there their sections halfway round the kink are
    // one within the tolerance, up to about 1e-3 rad here, and where they cross cannot be told.
    let turned = Frame::new(
        Vec3::new(3.0, -2.0, 7.0),
        Vec3::new(0.3, -0.5, 0.8),
        Vec3::new(0.6, 0.7, 0.2),
    )
    .unwrap();
    for kink in [3e-8, 1e-7, 1.1e-6, 1e-5, 3e-4] {
        for (name, outline) in kinked(kink) {
            let what = format!("{name} kinked by {kink:e}");
            for blend in [Chamfer(1.0, 1.0), Chamfer(1.4, 0.5), Fillet(1.0)] {
                assert_blends_both_ends(&what, &outline, blend, &turned);
            }
        }
    }
}

#[test]
fn blends_between_leaning_walls_end_halfway_round_the_slightest_kinks() {
    // The edge between a plane and a cone bends off the plane halfway round the kink between their
    // rims, by as much as the sections part there.
    for kink in [-1e-5, -3e-7, 2e-7, 1e-5, 1e-3] {
        for (name, outline) in kinked(kink) {
            if name == "lines" && kink.abs() < 1e-6 {
                continue; // Flat walls so nearly in line have no edge that can be told.
            }
            for lean in [0.3, -0.1] {
                for blend in [Chamfer(0.4, 1.5), Fillet(0.7)] {
                    let what = format!("{name} kinked by {kink:e}");
                    assert_blends(&what, &outline, lean, blend);
                }
            }
        }
    }
}

#[test]
fn chamfers_of_a_line_and_an_arc_mesh_across_the_slightest_kinks() {
    // The bevels' two edges on the top cross twice, about 2·r·k apart beside an arc of radius r, and
    // are one within the tolerance between. A crease that ended halfway between the crossings left
    // each bevel's edge running on through the other's, which `check` passes and meshing refuses.
    for kink in [1e-7, 3e-7, 1e-6, 3e-6, 1e-5, 3e-5, 1e-4] {
        for k in [kink, -kink] {
            for (radius, sweep) in [(10.0, 0.5), (10.0, -0.5), (3.0, 1.2), (60.0, 0.12)] {
                let arc = Arc(radius, sweep);
                let outline = outline(&[(0.0, Line(10.0)), (k, arc), (k, Line(8.0))]);
                let what = format!("an arc of {radius} by {sweep} kinked by {k:e}");
                for (a, b) in [(0.5, 0.5), (1.5, 0.4)] {
                    assert_blends(&what, &outline, 0.0, Chamfer(a, b));
                    // Kinked inward, the two end on the plane halfway round and not on a crease; and
                    // beside the largest arc the crossing below is lost in rounding.
                    if k > 0.0 || radius > 10.0 {
                        continue;
                    }
                    // The first of the two crossings, of the line `a` in from the first side and
                    // the circle `a` in from the arc.
                    let corner = outline[1].start();
                    let center = corner + unit(FRAC_PI_2 * sweep.signum() - k) * radius;
                    let (ring, off) = (radius - a * sweep.signum(), (a - center.y).abs());
                    let past = ((ring - off) * (ring + off)).sqrt();
                    let x = center.x + past.copysign(corner.x - center.x);
                    let body = plate(&outline, 0.0, &Frame::WORLD);
                    let out = blended(&body, &outline, &["p.end"], Chamfer(a, b)).unwrap();
                    let end = Vec3::new(x, a, HEIGHT);
                    let near = |v| out.vertex(v).point.dist(end);
                    let miss = out.vertex_ids().map(near).fold(f64::MAX, f64::min);
                    assert!(
                        miss <= 1e-7,
                        "{what}, {a} by {b}: the crease ends {miss} off"
                    );
                }
            }
        }
    }
}

#[test]
fn wide_chamfers_beside_a_small_hollow_arc_meet_where_their_edges_first_cross() {
    // So wide a bevel's section parts from its neighbor's halfway round the kink, and the two meet
    // on a crease. Their edges on the top still cross twice, 1.5e-3 apart here, and are one within
    // the tolerance between.
    for k in [5.5e-4, 6.3e-4, -6.3e-4] {
        for sides in [
            [(0.0, Line(14.0)), (k, Arc(0.4, -0.8)), (-0.4, Line(14.0))],
            [(0.0, Line(14.0)), (-0.4, Arc(0.4, -0.8)), (k, Line(14.0))],
        ] {
            let what = format!("an arc of 0.4 kinked by {k:e}");
            assert_blends(&what, &outline(&sides), 0.0, Chamfer(3.0, 0.4));
        }
    }
}
