use super::*;
use crate::{
    geom::{Circle, NurbsSurface, Plane},
    sew::{Piece, Span},
};

const H: f64 = FRAC_1_SQRT_2;

fn v3(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

/// The flat bilinear patch over the square from the origin to (10, 10, 0), its normal +Z.
fn square() -> NurbsSurface {
    let corners = vec![
        v3(0.0, 0.0, 0.0),
        v3(0.0, 10.0, 0.0),
        v3(10.0, 0.0, 0.0),
        v3(10.0, 10.0, 0.0),
    ];
    let knots = vec![0.0, 0.0, 1.0, 1.0];
    NurbsSurface::new((1, 1), (knots.clone(), knots), (2, 2), corners, None).unwrap()
}

/// A quarter turn about the z axis of the segment from (`foot`, 0) to (`top`, `height`), rational
/// quadratic round and linear along.
fn quarter(foot: f64, top: f64, height: f64) -> NurbsSurface {
    let (mut ctrl, mut weights) = (Vec::new(), Vec::new());
    for (x, y, w) in [(1.0, 0.0, 1.0), (1.0, 1.0, H), (0.0, 1.0, 1.0)] {
        for (r, z) in [(foot, 0.0), (top, height)] {
            ctrl.push(v3(x * r, y * r, z));
            weights.push(w);
        }
    }
    let round = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let along = vec![0.0, 0.0, 1.0, 1.0];
    NurbsSurface::new((2, 1), (round, along), (3, 2), ctrl, Some(weights)).unwrap()
}

fn ring(centre: Vec3, radius: f64, ccw: bool) -> Vec<Span> {
    let frame = Frame::new(centre, Vec3::Z, Vec3::X).unwrap();
    let (t0, t1) = if ccw { (0.0, TAU) } else { (TAU, 0.0) };
    vec![Span::new(Curve::Circle(Circle { frame, radius }), t0, t1)]
}

/// The edges with a curve: a pole's has none.
fn curved(s: &Brep) -> usize {
    s.edge_ids().filter(|&e| s.edge(e).curve.is_some()).count()
}

/// `piece` as a sheet of one face named `f.p`, checked, of `area`.
fn sheet(piece: &Piece, area: f64) -> Brep {
    let s = from_piece(piece, "f").unwrap();
    assert!(check::check_sheet(&s).is_empty());
    assert_eq!((s.face_count(), s.solid_ids().count()), (1, 0));
    assert_eq!(named(&s, &["f.p"]).len(), 1);
    close(measure::area(&s), area);
    s
}

#[test]
fn whole_surfaces_front_along_their_normals() {
    let flat = sheet(&Piece::whole(square(), "p").unwrap(), 100.0);
    assert_eq!(curved(&flat), 4);
    front(&flat, v3(5.0, 5.0, 0.0), Vec3::Z);

    let round = sheet(
        &Piece::whole(quarter(5.0, 5.0, 10.0), "p").unwrap(),
        25.0 * PI,
    );
    assert_eq!(curved(&round), 4);
    front(&round, v3(5.0 * H, 5.0 * H, 5.0), v3(H, H, 0.0));

    // The cone's apex is a pole: three edges, and a degenerate one across the gap there.
    let cone = sheet(
        &Piece::whole(quarter(5.0, 0.0, 5.0), "p").unwrap(),
        25.0 * 2f64.sqrt() * PI / 4.0,
    );
    assert_eq!((curved(&cone), cone.edge_ids().count()), (3, 4));
}

/// The nine points and weights of the unit circle as four rational quadratic quarters, and their
/// knots.
const CIRCLE: [(f64, f64, f64); 9] = [
    (1.0, 0.0, 1.0),
    (1.0, 1.0, H),
    (0.0, 1.0, 1.0),
    (-1.0, 1.0, H),
    (-1.0, 0.0, 1.0),
    (-1.0, -1.0, H),
    (0.0, -1.0, 1.0),
    (1.0, -1.0, H),
    (1.0, 0.0, 1.0),
];
const QUARTERS: [f64; 12] = [
    0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
];

/// The whole turn about the z axis of the meridian with control points (r, z) and weights.
fn turned(meridian: &[(f64, f64, f64)], degree: usize, knots: &[f64]) -> Piece {
    let (mut ctrl, mut weights) = (Vec::new(), Vec::new());
    for (x, y, w) in CIRCLE {
        for &(r, z, m) in meridian {
            ctrl.push(v3(r * x, r * y, z));
            weights.push(w * m);
        }
    }
    let surface = NurbsSurface::new(
        (2, degree),
        (QUARTERS.to_vec(), knots.to_vec()),
        (9, meridian.len()),
        ctrl,
        Some(weights),
    );
    Piece::whole(surface.unwrap(), "p").unwrap()
}

#[test]
fn a_surface_closed_round_a_parameter_has_a_seam_there() {
    // Two rims and the seam.
    let tube = turned(
        &[(5.0, 0.0, 1.0), (5.0, 10.0, 1.0)],
        1,
        &[0.0, 0.0, 1.0, 1.0],
    );
    let tube = sheet(&tube, 100.0 * PI);
    assert_eq!((curved(&tube), boundary(&tube)), (3, 2));

    // A ball's seam runs between its two poles.
    let half = [
        (0.0, -5.0, 1.0),
        (5.0, -5.0, H),
        (5.0, 0.0, 1.0),
        (5.0, 5.0, H),
        (0.0, 5.0, 1.0),
    ];
    let ball = turned(&half, 2, &[0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]);
    let ball = sheet(&ball, 100.0 * PI);
    assert_eq!((curved(&ball), boundary(&ball)), (1, 0));

    // A torus of radii 10 and 3 is closed both ways.
    let tube = CIRCLE.map(|(x, y, w)| (10.0 + 3.0 * x, 3.0 * y, w));
    let torus = sheet(&turned(&tube, 2, &QUARTERS), 120.0 * PI * PI);
    assert_eq!((curved(&torus), boundary(&torus)), (2, 0));
}

#[test]
fn bounded_pieces_front_the_way_their_outer_loop_runs() {
    let surface = Surface::Nurbs(Box::new(square()));
    let centre = v3(5.0, 5.0, 0.0);
    for (ccw, normal) in [(true, Vec3::Z), (false, -Vec3::Z)] {
        let outer = ring(centre, 3.0, ccw);
        let disc = Piece::bounded(surface.clone(), vec![outer.clone()], "p");
        front(&sheet(&disc, 9.0 * PI), centre, normal);
        // A hole counts the same whichever way it is given.
        for way in [true, false] {
            let loops = vec![outer.clone(), ring(centre, 1.0, way)];
            let washer = Piece::bounded(surface.clone(), loops, "p");
            front(&sheet(&washer, 8.0 * PI), v3(7.0, 5.0, 0.0), normal);
        }
    }
    let flat = Piece::planar(vec![ring(centre, 3.0, true)], "p").unwrap();
    front(&sheet(&flat, 9.0 * PI), centre, Vec3::Z);
}

#[test]
fn loops_that_are_open_or_off_the_surface_are_refused() {
    let plane = Surface::Plane(Plane {
        frame: Frame::WORLD,
    });
    let on = ring(Vec3::ZERO, 3.0, true);
    let half = vec![Span::new(on[0].curve.clone(), 0.0, PI)];
    let mut bad = vec![vec![], vec![vec![]], vec![half]];
    // Far off, and by little enough that healing could have closed it.
    for off in [1.0, 1e-4] {
        bad.push(vec![ring(Vec3::Z * off, 3.0, true)]);
        bad.push(vec![on.clone(), ring(Vec3::Z * off, 1.0, false)]);
    }
    bad.push(vec![ring(Vec3::ZERO, f64::NAN, true)]);
    for surface in [plane, Surface::Nurbs(Box::new(square()))] {
        for loops in &bad {
            let got = from_piece(&Piece::bounded(surface.clone(), loops.clone(), "p"), "f");
            assert!(matches!(got, Err(Error::InvalidInput(_))), "{got:?}");
        }
    }
}
