//! Fillets whose section the caller gives as a Bézier curve in the coordinates of the corner's two
//! legs, against closed forms: the polynomial quartic with no curvature at its contacts, on a
//! block's edge, an L's inside edge and a cylinder's rim; the three-point section against
//! `fillet_conic`; and the sections refused.

use std::f64::consts::{PI, SQRT_2};

use springrep::{
    Error,
    blend::{fillet_conic, fillet_section},
    check,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::{block, cylinder},
    profile::Profile,
    sweep::extrude,
    topo::{Brep, EdgeId},
};

fn edge(b: &Brep, at: Point3) -> EdgeId {
    let (e, d) = measure::edge_at(b, at).unwrap();
    assert!(d < 1e-9, "no edge at {at:?}");
    e
}

fn valid(b: &Brep) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{issues:?}");
}

fn near(what: &str, got: f64, want: f64, rel: f64) {
    let err = (got - want).abs() / want.abs();
    assert!(
        err < rel,
        "{what}: {got} against {want}, relative error {err:.1e}"
    );
}

/// The polynomial quartic from one contact over the corner to the other: `(1, 0), (½, 0), (0, 0),
/// (0, ½), (0, 1)`, every weight 1. On a square corner with the contacts `d` from it, it is
/// `x = d(1 − t)³(1 + t)`, `y = d·t³(2 − t)` from the corner along each leg, so by Green's theorem it
/// cuts off `½∫(x y′ − y x′) dt = d²/10`, whose first moment about the leg y = 0 is
/// `½∫x² y′ dt = d³/63`.
fn quartic() -> (Vec<Vec2>, Vec<f64>) {
    let ctrl = [(1.0, 0.0), (0.5, 0.0), (0.0, 0.0), (0.0, 0.5), (0.0, 1.0)]
        .iter()
        .map(|&(u, v)| Vec2::new(u, v))
        .collect();
    (ctrl, vec![1.0; 5])
}

#[test]
fn a_quartic_section_takes_a_tenth_of_its_setback_squared_from_a_block_s_edge() {
    // A block 20 × 10 × 10, its edge at x = 20, y = 10 rounded by the quartic set back 3: it takes
    // 3²/10 = 0.9 of each section, 9 along the edge's 10, and as much from each end face. Its
    // middle, at t = ½, lies d(½)³(3/2) = 3d/16 from the corner along each leg.
    let (d, len) = (3.0, 10.0);
    let b = block(&Frame::WORLD, Vec3::new(20.0, 10.0, len), "b").unwrap();
    let e = edge(&b, Point3::new(20.0, 10.0, 5.0));
    let (ctrl, weights) = quartic();
    let out = fillet_section(&b, &[e], d, &ctrl, &weights, "k").unwrap();
    valid(&out);
    near(
        "volume",
        measure::volume(&out),
        2000.0 - len * d * d / 10.0,
        1e-12,
    );
    for z in [0.0, len] {
        let (f, gap) = measure::face_at(&out, Point3::new(10.0, 5.0, z)).unwrap();
        assert!(gap < 1e-12);
        near(
            "end",
            measure::face_area(&out, f),
            200.0 - d * d / 10.0,
            1e-12,
        );
    }
    // The contacts are 3 from the edge along each face, and the middle 3d/16 in from each.
    let m = 3.0 / 16.0 * d;
    for p in [
        Point3::new(20.0 - d, 10.0, 5.0),
        Point3::new(20.0, 10.0 - d, 5.0),
        Point3::new(20.0 - m, 10.0 - m, 5.0),
    ] {
        assert!(measure::face_at(&out, p).unwrap().1 < 1e-9, "{p:?}");
    }
    assert_eq!(out.name_counts().get("k.round"), Some(&1));
}

#[test]
fn a_quartic_section_fills_an_l_s_inside_edge_by_a_tenth_of_its_setback_squared() {
    // An L, 6 × 6 less the square 3 × 3 at its corner, 4 tall (108): its inside edge at (3, 3)
    // filled by the quartic set back 1 gains 1/10 along each of its 4.
    let pts: Vec<Vec2> = [
        [0.0, 0.0],
        [6.0, 0.0],
        [6.0, 3.0],
        [3.0, 3.0],
        [3.0, 6.0],
        [0.0, 6.0],
    ]
    .iter()
    .map(|p| Vec2::new(p[0], p[1]))
    .collect();
    let names = ["a", "b", "c", "d", "e", "f"];
    let l = extrude(&Profile::polygon(&pts, &names), &Frame::WORLD, 4.0, "l").unwrap();
    let e = edge(&l, Point3::new(3.0, 3.0, 2.0));
    let (ctrl, weights) = quartic();
    let out = fillet_section(&l, &[e], 1.0, &ctrl, &weights, "k").unwrap();
    valid(&out);
    near("volume", measure::volume(&out), 108.0 + 4.0 / 10.0, 1e-12);
}

#[test]
fn a_quartic_section_turned_about_a_rim_takes_its_section_round_the_axis() {
    // A cylinder of radius 5 and height 10, its top rim rounded by the quartic set back 1: the
    // section, of area 1/10 and first moment 1/63 about the side, turns about the axis at the
    // distance from it 5 less its centroid's from the side (Pappus), taking 2π(5/10 − 1/63).
    let c = cylinder(&Frame::WORLD, 5.0, 10.0, "c").unwrap();
    let rim = edge(&c, Point3::new(5.0, 0.0, 10.0));
    let (ctrl, weights) = quartic();
    let out = fillet_section(&c, &[rim], 1.0, &ctrl, &weights, "k").unwrap();
    valid(&out);
    let taken = 2.0 * PI * (5.0 / 10.0 - 1.0 / 63.0);
    near("volume", measure::volume(&out), 250.0 * PI - taken, 1e-9);
}

#[test]
fn a_three_point_section_is_the_conic_fillet_conic_makes() {
    // The rational quadratic (1, 0), (0, 0), (0, 1) with middle weight w is fillet_conic's conic of
    // rho = w/(1 + w); with w = √2/2, on a square corner, the quarter circle of radius 2, which
    // takes (1 − π/4)·2² of each section.
    let b = block(&Frame::WORLD, Vec3::new(10.0, 10.0, 10.0), "b").unwrap();
    let e = edge(&b, Point3::new(10.0, 10.0, 5.0));
    let w = SQRT_2 / 2.0;
    let ctrl = [
        Vec2::new(1.0, 0.0),
        Vec2::new(0.0, 0.0),
        Vec2::new(0.0, 1.0),
    ];
    let given = fillet_section(&b, &[e], 2.0, &ctrl, &[1.0, w, 1.0], "k").unwrap();
    let conic = fillet_conic(&b, &[e], 2.0, w / (1.0 + w), "k").unwrap();
    let want = 1000.0 - 10.0 * (1.0 - PI / 4.0) * 4.0;
    near("given", measure::volume(&given), want, 1e-12);
    near("conic", measure::volume(&conic), want, 1e-12);
}

#[test]
fn a_section_that_is_no_fillet_s_is_refused() {
    let b = block(&Frame::WORLD, Vec3::new(10.0, 10.0, 10.0), "b").unwrap();
    let e = edge(&b, Point3::new(10.0, 10.0, 5.0));
    let p = |u: f64, v: f64| Vec2::new(u, v);
    let (q, ones) = quartic();
    let cases: Vec<(&str, Vec<Vec2>, Vec<f64>)> = vec![
        ("two points", vec![p(1.0, 0.0), p(0.0, 1.0)], vec![1.0; 2]),
        ("a weight short", q.clone(), vec![1.0; 4]),
        ("a weight of zero", q.clone(), vec![1.0, 1.0, 0.0, 1.0, 1.0]),
        (
            "not from a contact",
            vec![p(0.9, 0.0), p(0.0, 0.0), p(0.0, 0.9)],
            vec![1.0; 3],
        ),
        (
            "leaving a face at an angle",
            vec![p(1.0, 0.0), p(0.5, 0.1), p(0.1, 0.5), p(0.0, 1.0)],
            vec![1.0; 4],
        ),
        (
            "lopsided",
            vec![p(1.0, 0.0), p(0.5, 0.0), p(0.0, 0.3), p(0.0, 1.0)],
            vec![1.0; 4],
        ),
        ("lopsided weights", q.clone(), vec![1.0, 2.0, 1.0, 1.0, 1.0]),
        (
            "out of the triangle",
            vec![p(1.0, 0.0), p(-0.2, 0.0), p(0.0, -0.2), p(0.0, 1.0)],
            vec![1.0; 4],
        ),
    ];
    for (why, ctrl, weights) in cases {
        match fillet_section(&b, &[e], 2.0, &ctrl, &weights, "k") {
            Err(Error::InvalidInput(m)) => assert!(m.contains("given section"), "{why}: {m}"),
            other => panic!("{why}: {:?}", other.map(|_| ())),
        }
    }
    assert!(matches!(
        fillet_section(&b, &[e], 0.0, &q, &ones, "k"),
        Err(Error::InvalidInput(_))
    ));
}
