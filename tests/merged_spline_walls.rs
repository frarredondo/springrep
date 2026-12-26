//! Walls extruded from the pieces of one spline and merged into one face. The curve the merged
//! face is swept from reaches as far as the face, so the next operation reads the whole of it.
//! Volumes are measured against closed forms.

use std::f64::consts::{FRAC_1_SQRT_2, PI};

use springrep::{
    boolean::{difference, unify},
    check::check,
    edit::offset_faces,
    geom::{BSpline, Surface},
    math::{Frame, Vec2, Vec3},
    measure::{face_at, volume},
    primitive::{block, cylinder},
    profile::{NamedSegment, Profile, Segment},
    sweep::extrude,
    topo::Brep,
};

/// Where a scene stands: `frame` with every length times `size`.
struct Place {
    frame: Frame,
    size: f64,
}

impl Place {
    fn at(&self, x: f64, y: f64, z: f64) -> Vec3 {
        let f = &self.frame;
        f.origin + (f.x * x + f.y * y + f.z * z) * self.size
    }

    fn from(&self, x: f64, y: f64, z: f64) -> Frame {
        Frame {
            origin: self.at(x, y, z),
            ..self.frame
        }
    }

    /// The block from `(x, y, z)`, `side` along each edge.
    fn block(&self, (x, y, z): (f64, f64, f64), side: f64) -> Brep {
        let side = side * self.size;
        block(&self.from(x, y, z), Vec3::new(side, side, side), "cut").unwrap()
    }

    /// The slab 2 thick between the axes and `curved`, a curve from (4, 0) to (0, 3) in pieces, the
    /// outline starting at piece `first`.
    fn slab(&self, curved: &[Segment], first: usize) -> Brep {
        let line = |a: (f64, f64), b: (f64, f64)| {
            let at = |p: (f64, f64)| Vec2::new(p.0, p.1) * self.size;
            NamedSegment::line(at(a), at(b), "flat")
        };
        let mut outline: Vec<NamedSegment> = (curved.iter().enumerate())
            .map(|(i, s)| NamedSegment::new(s.clone(), format!("piece {i}")))
            .collect();
        outline.push(line((0.0, 3.0), (0.0, 0.0)));
        outline.push(line((0.0, 0.0), (4.0, 0.0)));
        outline.rotate_left(first);
        let height = 2.0 * self.size;
        extrude(&Profile::outline(outline), &self.frame, height, "slab").unwrap()
    }
}

fn places() -> Vec<Place> {
    let turned = Frame::new(
        Vec3::new(3.0, -7.0, 5.0),
        Vec3::new(0.3, -0.5, 0.8),
        Vec3::new(1.0, 0.4, 0.2),
    )
    .unwrap();
    [Frame::WORLD, turned]
        .into_iter()
        .flat_map(|frame| [0.1, 1.0, 30.0].map(|size| Place { frame, size }))
        .collect()
}

/// The stretch of the parabola x = 4 − 4t², y = 6t − 3t² between the ends of `breaks`, as a spline
/// of `degree` 2 or 3 with its knots at `breaks`, its own parameter from 0 to 1. The control points
/// are the parabola's polar form at the knots.
fn stretch(degree: usize, breaks: &[f64], size: f64) -> Segment {
    let (first, last) = (breaks[0], breaks[breaks.len() - 1]);
    let mut knots = vec![first; degree];
    knots.extend(breaks);
    knots.extend(vec![last; degree]);
    let polar = |s: f64, t: f64| Vec3::new(4.0 - 4.0 * s * t, 3.0 * (s + t) - 3.0 * s * t, 0.0);
    let ctrl = (0..knots.len() - degree - 1)
        .map(|i| match knots[i + 1..=i + degree] {
            [s, t] => polar(s, t) * size,
            [r, s, t] => (polar(r, s) + polar(s, t) + polar(r, t)) * (size / 3.0),
            _ => unreachable!("degree 2 or 3"),
        })
        .collect();
    let knots = (knots.iter())
        .map(|k| (k - first) / (last - first))
        .collect();
    Segment::Spline {
        curve: BSpline::new(degree, knots, ctrl).unwrap(),
        reversed: false,
    }
}

/// The curved wall is one face, and the curve it is swept from reaches as far as it does.
fn assert_merged(body: &Brep) {
    let mut curved = 0;
    for f in body.face_ids() {
        let Surface::Extrusion(e) = &body.face(f).surface else {
            continue;
        };
        curved += 1;
        let (a, b) = e.curve.domain();
        for &l in &body.face(f).loops {
            for &c in &body.lp(l).coedges {
                let (t0, t1) = body.edge(body.coedge(c).edge).range;
                for uv in body.coedge_uvs(c, &[t0, 0.5 * (t0 + t1), t1]) {
                    assert!(
                        uv.x >= a - 1e-9 && uv.x <= b + 1e-9,
                        "the face reaches {} on a curve from {a} to {b}",
                        uv.x
                    );
                }
            }
        }
    }
    assert_eq!(curved, 1, "curved faces");
}

fn assert_volume(body: &Brep, want: f64, what: &str) {
    let issues = check(body);
    assert!(issues.is_empty(), "{what}: {issues:?}");
    let v = volume(body);
    assert!(
        (v - want).abs() <= 1e-9 * want,
        "{what}: volume {v}, not {want}"
    );
}

/// `slab` over `area`, its curved wall merged by `unify` and by drilling a hole through it, and each
/// cut across the wall and along it. `left` is the area at x < 1.7.
fn assert_cuts(place: &Place, slab: &Brep, area: f64, left: f64) {
    let cube = place.size.powi(3);
    let bore = cylinder(
        &place.from(1.0, 1.0, -1.0),
        0.5 * place.size,
        9.0 * place.size,
        "bore",
    )
    .unwrap();
    let hole = PI / 4.0;
    for (body, hole, what) in [
        (unify(slab).unwrap(), 0.0, "unified"),
        (difference(slab, &bore).unwrap(), hole, "drilled"),
    ] {
        let what = format!("{what} at {}", place.size);
        assert_merged(&body);
        assert_volume(&body, 2.0 * (area - hole) * cube, &what);
        let upper = place.block((-1.0, -1.0, 1.0), 9.0);
        let half = difference(&body, &upper).unwrap_or_else(|e| panic!("{what}, across: {e}"));
        assert_volume(&half, (area - hole) * cube, &format!("{what}, across"));
        let right = place.block((1.7, -1.0, -1.0), 9.0);
        let rest = difference(&body, &right).unwrap_or_else(|e| panic!("{what}, along: {e}"));
        assert_volume(&rest, 2.0 * (left - hole) * cube, &format!("{what}, along"));
    }
}

/// The area under the parabola, and the part of it at x < 1.7. The rest is ∫ y dx from t = 0 to
/// √(2.3/4).
fn parabola_areas() -> (f64, f64) {
    let t = (2.3f64 / 4.0).sqrt();
    (10.0, 10.0 - (16.0 * t.powi(3) - 6.0 * t.powi(4)))
}

#[test]
fn a_wall_merged_from_two_halves_of_a_parabola_is_cut_again() {
    let (area, left) = parabola_areas();
    for place in places() {
        let halves = [[0.0, 0.5], [0.5, 1.0]].map(|b| stretch(2, &b, place.size));
        assert_cuts(&place, &place.slab(&halves, 0), area, left);
    }
}

#[test]
fn a_wall_merged_from_uneven_pieces_is_cut_again() {
    let (area, left) = parabola_areas();
    for place in places() {
        // Cubics of one span and of two.
        let pieces: [(usize, &[f64]); 2] = [(3, &[0.0, 0.3, 0.6]), (3, &[0.6, 1.0])];
        let pieces = pieces.map(|(p, b)| stretch(p, b, place.size));
        assert_cuts(&place, &place.slab(&pieces, 0), area, left);
        // The first face is the middle one, whose curve is run on at both ends.
        let pieces = [[0.0, 0.35], [0.35, 0.65], [0.65, 1.0]].map(|b| stretch(2, &b, place.size));
        assert_cuts(&place, &place.slab(&pieces, 1), area, left);
    }
}

#[test]
fn a_wall_merged_from_two_halves_of_an_ellipse_s_quarter_is_cut_again() {
    // The rational quadratic (4, 0), (4, 3), (0, 3) with the middle weight √½, halved by de
    // Casteljau's steps.
    let w = 0.5 * (1.0 + FRAC_1_SQRT_2);
    let near = |a: f64, b: f64| (a + FRAC_1_SQRT_2 * b) / (1.0 + FRAC_1_SQRT_2);
    let left = 6.0 * ((1.7f64 / 4.0).asin() + 1.7 / 4.0 * (1.0 - (1.7f64 / 4.0).powi(2)).sqrt());
    for place in places() {
        let half = |ctrl: [(f64, f64); 3], weights: [f64; 3]| Segment::Bezier {
            ctrl: ctrl.map(|(x, y)| Vec2::new(x, y) * place.size).to_vec(),
            weights: weights.to_vec(),
        };
        let mid = (4.0 * FRAC_1_SQRT_2, 3.0 * FRAC_1_SQRT_2);
        let halves = [
            half([(4.0, 0.0), (4.0, near(0.0, 3.0)), mid], [1.0, w, w]),
            half([mid, (near(0.0, 4.0), 3.0), (0.0, 3.0)], [w, w, 1.0]),
        ];
        assert_cuts(&place, &place.slab(&halves, 0), 3.0 * PI, left);
    }
}

#[test]
fn a_merged_wall_cuts_as_a_tool() {
    for place in places() {
        let halves = [[0.0, 0.5], [0.5, 1.0]].map(|b| stretch(2, &b, place.size));
        let tool = unify(&place.slab(&halves, 0)).unwrap();
        let plate = place.block((-1.0, -1.0, -8.0), 9.0);
        let pocket = difference(&plate, &tool).unwrap();
        let cube = place.size.powi(3);
        assert_volume(&pocket, (729.0 - 10.0) * cube, "the pocket");
        let lower = difference(&pocket, &place.block((-2.0, -2.0, 0.5), 12.0)).unwrap();
        assert_volume(&lower, (81.0 * 8.5 - 5.0) * cube, "the pocket cut lower");
    }
}

#[test]
fn the_top_beside_a_merged_wall_is_raised() {
    for place in places() {
        let halves = [[0.0, 0.5], [0.5, 1.0]].map(|b| stretch(2, &b, place.size));
        let body = unify(&place.slab(&halves, 0)).unwrap();
        let (top, off) = face_at(&body, place.at(1.0, 1.0, 2.0)).unwrap();
        assert!(off <= 1e-9 * place.size, "no face at the top");
        let raised = offset_faces(&body, &[(top, 0.5 * place.size)].into()).unwrap();
        assert_volume(&raised, 25.0 * place.size.powi(3), "raised");
    }
}

#[test]
fn an_oval_of_merged_walls_cuts_through_a_plate_s_edge() {
    // An oval through (±1, 0) and (0, ±1), each quarter the parabola (2t − t², 1 − t²) turned, in
    // two pieces, and a plate that starts at y = −0.8. The oval's area is 10/3, and past the
    // plate's edge 2∫ x dy from t = 0 to √0.2.
    let axes = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0), (1.0, 0.0)];
    let t = 0.2f64.sqrt();
    let past = 8.0 * t.powi(3) / 3.0 - t.powi(4);
    for place in places() {
        let mut outline = Vec::new();
        for ends in axes.windows(2) {
            let ((ax, ay), (bx, by)) = (ends[0], ends[1]);
            let polar = |s: f64, t: f64| {
                let (a, b) = (1.0 - s * t, s + t - s * t);
                Vec2::new(ax * a + bx * b, ay * a + by * b) * place.size
            };
            for (s, t) in [(0.0, 0.2), (0.2, 1.0)] {
                let piece = Segment::Bezier {
                    ctrl: vec![polar(s, s), polar(s, t), polar(t, t)],
                    weights: vec![1.0; 3],
                };
                outline.push(NamedSegment::new(piece, format!("piece {}", outline.len())));
            }
        }
        let below = place.from(0.0, 0.0, -1.0);
        let oval = extrude(&Profile::outline(outline), &below, 4.0 * place.size, "oval").unwrap();
        let sides = Vec3::new(8.0, 6.0, 2.0) * place.size;
        let plate = block(&place.from(-4.0, -0.8, 0.0), sides, "plate").unwrap();
        let cut = difference(&plate, &unify(&oval).unwrap()).unwrap();
        let want = 2.0 * (48.0 - (10.0 / 3.0 - past)) * place.size.powi(3);
        assert_volume(&cut, want, "the plate");
    }
}
