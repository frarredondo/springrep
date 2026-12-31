//! Rounds along the rim of a pocket whose walls are curved and meet at a sharp corner. No ball
//! rolls round such a corner: each wall's round is rolled alone, run on past the corner, and cut
//! at the other's wall by that wall's own surface; what the two share past both walls is taken
//! with them. The rounds cross behind the corner and meet in a crease that runs up to the point
//! of the rim's outline set back from both walls.

use std::f64::consts::PI;

use springrep::{
    Error, Result,
    blend::{fillet, fillet_edges},
    boolean::difference,
    check,
    math::{Frame, Vec2, Vec3},
    measure,
    primitive::block,
    profile::{NamedSegment, Profile, Segment},
    sweep::extrude,
    topo::{Brep, EdgeId},
};

const R: f64 = 0.2;
const TOP: f64 = 5.0;

/// The pocket's wall toward x at `y`, and its wall toward y at `x`: each a cubic bulging `bulge`
/// out of its plane, x = 15 or y = 15, between 5 and 15 along it.
fn wall(along: f64, bulge: f64) -> f64 {
    let s = (along - 5.0) / 10.0;
    15.0 + 3.0 * bulge * s * (1.0 - s)
}

/// A block 20 × 20 × 5 with a pocket 3 deep cut down from its top: in plan the square from
/// (5, 5) to (15, 15), its two walls that meet at (15, 15) each bulging `bulge` outward.
fn pocketed(bulge: f64, north_bulge: f64) -> Brep {
    let q = Vec2::new;
    let third = 10.0 / 3.0;
    let east = Segment::Bezier {
        ctrl: vec![
            q(15.0, 5.0),
            q(15.0 + bulge, 5.0 + third),
            q(15.0 + bulge, 15.0 - third),
            q(15.0, 15.0),
        ],
        weights: vec![1.0; 4],
    };
    let north = Segment::Bezier {
        ctrl: vec![
            q(15.0, 15.0),
            q(15.0 - third, 15.0 + north_bulge),
            q(5.0 + third, 15.0 + north_bulge),
            q(5.0, 15.0),
        ],
        weights: vec![1.0; 4],
    };
    let plan = Profile::outline(vec![
        NamedSegment::line(q(5.0, 5.0), q(15.0, 5.0), "south"),
        NamedSegment::new(east, "east"),
        NamedSegment::new(north, "north"),
        NamedSegment::line(q(5.0, 15.0), q(5.0, 5.0), "west"),
    ]);
    let pocket = extrude(
        &plan,
        &Frame::new(Vec3::new(0.0, 0.0, 2.0), Vec3::Z, Vec3::X).unwrap(),
        4.0,
        "pocket",
    )
    .unwrap();
    let body = block(
        &Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap(),
        Vec3::new(20.0, 20.0, TOP),
        "block",
    )
    .unwrap();
    difference(&body, &pocket).unwrap()
}

/// The rim's edges along the two curved walls: on the top, every point of each on a wall's
/// curve.
fn rim(b: &Brep, bulge: f64, north_bulge: f64) -> Vec<EdgeId> {
    b.edge_ids()
        .filter(|&k| {
            let x = b.edge(k);
            let Some(c) = &x.curve else { return false };
            let on = |east: bool| {
                (0..=8).all(|i| {
                    let p = c.eval(x.range.0 + (x.range.1 - x.range.0) * i as f64 / 8.0);
                    let (along, off) = if east { (p.y, p.x) } else { (p.x, p.y) };
                    (p.z - TOP).abs() < 1e-9
                        && (off - wall(along, if east { bulge } else { north_bulge })).abs() < 1e-9
                })
            };
            on(true) || on(false)
        })
        .collect()
}

/// How far the point (x, y) lies from a wall's curve in plan, the curve carried on a tenth of
/// its length past each end: the least over its points.
fn from_wall(x: f64, y: f64, east: bool, bulge: f64) -> f64 {
    let at = |t: f64| {
        if east {
            (wall(t, bulge), t)
        } else {
            (t, wall(t, bulge))
        }
    };
    let d = |t: f64| {
        let (a, b) = at(t);
        (a - x).hypot(b - y)
    };
    let n = 2000;
    let t0 = (0..=n)
        .map(|i| 4.0 + 12.0 * i as f64 / n as f64)
        .min_by(|&a, &b| d(a).total_cmp(&d(b)))
        .unwrap();
    let (mut a, mut b) = (t0 - 12.0 / n as f64, t0 + 12.0 / n as f64);
    let g = 0.5 * (5f64.sqrt() - 1.0);
    for _ in 0..80 {
        let (p, q) = (b - g * (b - a), a + g * (b - a));
        if d(p) < d(q) {
            b = q;
        } else {
            a = p;
        }
    }
    d(0.5 * (a + b))
}

/// The pocket's two curved walls' rim rounded: it checks, and every point of the rounds is a
/// point of a ball of the radius under the top that touches one wall or the other.
fn crossed(bulge: f64, north_bulge: f64) -> Brep {
    let body = pocketed(bulge, north_bulge);
    let edges = rim(&body, bulge, north_bulge);
    assert_eq!(edges.len(), 2);
    let out = fillet_edges(&body, &edges, R, "r").unwrap();
    assert!(
        check::check(&out).is_empty(),
        "{:?}",
        check::check(&out).first()
    );
    let mut seen = 0;
    for f in out.face_ids() {
        if !out.face(f).names.iter().any(|n| n.feature == "r") {
            continue;
        }
        for (p, n) in measure::face_samples(&out, f, 8) {
            let c = p - n * R;
            assert!(
                (c.z - (TOP - R)).abs() <= 1e-6,
                "centre {} under the top",
                TOP - c.z
            );
            let (de, dn) = (
                from_wall(c.x, c.y, true, bulge),
                from_wall(c.x, c.y, false, north_bulge),
            );
            assert!(
                (de - R).abs() <= 1e-6 || (dn - R).abs() <= 1e-6,
                "centre {de} and {dn} from the walls at {p:?} normal {n:?} on {}",
                out.face(f).surface.kind()
            );
            seen += 1;
        }
    }
    assert!(seen > 0);
    out
}

#[test]
fn rim_rounds_cross_past_a_sharp_corner_between_curved_walls() {
    let out = crossed(0.4, 0.4);
    // The rounds' crease runs up to the top at the corner of the rim's outline set back the
    // radius from both walls: by the walls' bulge, hard by (15.2, 15.2).
    let corner = out
        .vertex_ids()
        .map(|v| out.vertex(v).point)
        .filter(|p| (p.z - TOP).abs() < 1e-9)
        .min_by(|a, b| {
            let d = |p: &Vec3| (p.x - 15.2).hypot(p.y - 15.2);
            d(a).total_cmp(&d(b))
        })
        .unwrap();
    assert!(
        (from_wall(corner.x, corner.y, true, 0.4) - R).abs() < 1e-6,
        "{corner:?}"
    );
    assert!(
        (from_wall(corner.x, corner.y, false, 0.4) - R).abs() < 1e-6,
        "{corner:?}"
    );
    assert!(corner.x > 15.0 && corner.y > 15.0);
}

const KINK: f64 = 3.0 * PI / 180.0;

/// What a round of 0.3 removes along two top rims square to the sides at their ends: a line 20
/// long and past a kink outward by `kink` the cubic on `ctrl`. The round's section has area
/// r²(1 − π/4) and first moment r³(5/6 − π/4) about the wall, and runs outward round the kink and
/// the cubic's turn. The cubic's length is Simpson's rule's.
fn along_both(kink: f64, ctrl: [Vec2; 4]) -> f64 {
    let [a, b, c, d] = [(0, 1), (1, 2), (2, 3), (0, 3)].map(|(i, j)| ctrl[j] - ctrl[i]);
    let speed = |t: f64| {
        let u = 1.0 - t;
        3.0 * (a * (u * u) + b * (2.0 * u * t) + c * (t * t)).norm()
    };
    let panel = |k: usize| {
        let [t0, t1] = [k, k + 1].map(|k| k as f64 / 100.0);
        (speed(t0) + 4.0 * speed(0.5 * (t0 + t1)) + speed(t1)) / 600.0
    };
    let length: f64 = (0..100).map(panel).sum();
    assert!(length >= d.norm());
    // The two rounds meet in a miter at the kink.
    let turn = 2.0 * (0.5 * kink).tan() + a.y.atan2(a.x) - c.y.atan2(c.x);
    0.09 * (1.0 - PI / 4.0) * (20.0 + length) + 0.027 * (5.0 / 6.0 - PI / 4.0) * turn
}

/// What a round of 0.3 removes along two top rims of a plate: a line 20 long, and past a kink away
/// from the plate the cubic from the origin along x on the control points `ctrl`.
fn line_and_spline(ctrl: [Vec2; 3]) -> Result<f64> {
    let q = Vec2::new;
    let (s, c) = KINK.sin_cos();
    let start = q(-c, -s) * 20.0;
    let [_, before, end] = ctrl;
    let along = (end - before) * (17.0 / (end - before).norm());
    let (right, back) = (end + q(-along.y, along.x), start + q(-s, c) * 20.0);
    let spline = Segment::Bezier {
        ctrl: [&[Vec2::ZERO], &ctrl[..]].concat(),
        weights: vec![1.0; 4],
    };
    let plan = Profile::outline(vec![
        NamedSegment::line(start, Vec2::ZERO, "line"),
        NamedSegment::new(spline, "spline"),
        NamedSegment::line(end, right, "right"),
        NamedSegment::line(right, back, "back"),
        NamedSegment::line(back, start, "left"),
    ]);
    let plate = extrude(&plan, &Frame::WORLD, 10.0, "b")?;
    let out = fillet(
        &plate,
        &[("b.end", "b.line"), ("b.end", "b.spline")],
        0.3,
        "f",
    )?;
    Ok(measure::volume(&plate) - measure::volume(&out))
}

#[test]
fn a_straight_rim_beside_a_spline_s_is_rounded_whole() {
    // The spline turns on away from the line past the kink, so its wall, run on behind the kink,
    // crosses the line's round there.
    let q = Vec2::new;
    let removed = line_and_spline([q(8.0, 0.0), q(16.0, -0.8), q(23.92, -2.4)]).unwrap();
    let turn = KINK + 2.0 * 0.1_f64.atan();
    // The round's section has area r²(1 − π/4) and first moment r³(5/6 − π/4) about the wall. It
    // runs along 20 of line and 24.08 of spline, and outward round the kink and the spline's turn.
    let expected = 0.09 * (1.0 - PI / 4.0) * 44.08 + 0.027 * (5.0 / 6.0 - PI / 4.0) * turn;
    assert!((removed - expected).abs() < 1e-7, "{removed} {expected}");
}

#[test]
fn a_spline_s_rim_is_rounded_whole_where_the_line_carried_on_runs_back_across_it() {
    // The line carried on runs within the round's width of the spline: all along the first, and
    // at the far end of the second, whose round its plane cut there short of the rim.
    let q = Vec2::new;
    for ctrl in [
        [q(8.0, 0.0), q(16.0, 0.6), q(24.0, 1.2)],
        [q(8.0, 0.0), q(16.0, 0.0), q(24.0, 1.1)],
    ] {
        let removed = line_and_spline(ctrl).unwrap();
        let expected = along_both(KINK, [Vec2::ZERO, ctrl[0], ctrl[1], ctrl[2]]);
        assert!((removed - expected).abs() < 1e-7, "{removed} {expected}");
    }
}

#[test]
fn rim_rounds_cross_past_a_sharp_corner_between_walls_that_bulge_unlike() {
    crossed(0.4, -0.3);
}

#[test]
fn a_spline_rim_that_crosses_back_through_the_cut_plane_is_rounded_to_its_end() {
    // The spline starts below the line continued past the kink and ends above it.
    // Cutting at the whole plane left the far part of the spline rim sharp.
    let (s, c) = 5.5_f64.to_radians().sin_cos();
    let start = Vec2::new(-c, -s) * 20.0;
    let back = start + Vec2::new(-s, c) * 20.0;
    let q = Vec2::new;
    let end = q(23.5, 6.0);
    let right = end + q(-8.0, 15.0);
    let ctrl = [Vec2::ZERO, q(8.0, 0.0), q(16.0, 2.0), end];
    let spline = Segment::Bezier {
        ctrl: ctrl.to_vec(),
        weights: vec![1.0; 4],
    };
    let plan = Profile::outline(vec![
        NamedSegment::line(start, Vec2::ZERO, "line"),
        NamedSegment::new(spline, "spline"),
        NamedSegment::line(end, right, "right"),
        NamedSegment::line(right, back, "back"),
        NamedSegment::line(back, start, "left"),
    ]);
    let plate = extrude(&plan, &Frame::WORLD, 10.0, "b").unwrap();
    let rims = [("b.end", "b.line"), ("b.end", "b.spline")];
    let out = fillet(&plate, &rims, 0.3, "f").unwrap();
    assert!(check::check(&out).is_empty());
    let removed = measure::volume(&plate) - measure::volume(&out);
    let expected = along_both(5.5_f64.to_radians(), ctrl);
    assert!((removed - expected).abs() < 1e-7, "{removed} {expected}");
    // The spline's alone, which that plane ends, is not yet built.
    let alone = fillet(&plate, &rims[1..], 0.3, "f");
    assert!(matches!(alone, Err(Error::Unsupported(_))));
}
