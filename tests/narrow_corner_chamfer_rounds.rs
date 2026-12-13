//! Rounds along a pocket's floor that end against a corner chamfer narrower than the round. A
//! block less a pocket whose four upright corners are chamfered by a leg `c`; the floor edges
//! along the pocket's two long sides are rounded by `r`. Each round runs straight on past its
//! edge's end, at the chamfer's foot, and is cut there by the chamfer's plane: it does not turn
//! round the chamfer. Where `c < r` the round reaches past the chamfer to the end wall, which takes
//! in the rest, the round being a fill joined to the body.
//!
//! Square to the edge, at depth `y` from the side wall the fill stands `w(y) = r − √(2ry − y²)`
//! high, the spandrel between the wall, the floor and the round's arc. Along the run it is the
//! whole spandrel, of area `r²(1 − π/4)`; past each end it reaches `min(y, c)` beyond the foot,
//! cut first by the chamfer's plane and then by the end wall, so each end adds
//! `∫₀ʳ w(y)·min(y, c) dy`. The faces change alike: the floor loses `∫₀ʳ min(y, c) dy` past each
//! end, the chamfer `√2·∫₀^min(r, c) w dy`, its plane at 45° to the run, and the end wall
//! `∫_c^r w dy`; the round's arc, at depth `r(1 − cos β)` an angle `β` round from the wall,
//! reaches `∫ min(r(1 − cos β), c)·r dβ` past each end. Each integral is in closed form below.

use std::f64::consts::{FRAC_PI_2, PI, SQRT_2};

use springrep::{
    blend::fillet_edges,
    boolean::difference,
    check,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::block,
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    sweep::extrude,
    topo::Brep,
};

/// The pocket's floor corners, and its floor's height in a block 30 × 20 × 10.
const X: [f64; 2] = [5.0, 25.0];
const Y: [f64; 2] = [5.0, 15.0];
const Z: f64 = 4.0;

fn pocketed(c: f64) -> Brep {
    let ([x0, x1], [y0, y1]) = (X, Y);
    let corners = [
        [x0 + c, y0],
        [x1 - c, y0],
        [x1, y0 + c],
        [x1, y1 - c],
        [x1 - c, y1],
        [x0 + c, y1],
        [x0, y1 - c],
        [x0, y0 + c],
    ];
    let segments = (0..8)
        .map(|i| {
            let (a, b) = (corners[i], corners[(i + 1) % 8]);
            NamedSegment::new(
                Segment::Line {
                    a: Vec2::new(a[0], a[1]),
                    b: Vec2::new(b[0], b[1]),
                },
                format!("side{i}"),
            )
        })
        .collect();
    let pocket = extrude(
        &Profile {
            loops: vec![ProfileLoop { segments }],
        },
        &Frame::new(Vec3::new(0.0, 0.0, Z), Vec3::Z, Vec3::X).unwrap(),
        7.0,
        "pocket",
    )
    .unwrap();
    let solid = block(&Frame::WORLD, Vec3::new(30.0, 20.0, 10.0), "block").unwrap();
    difference(&solid, &pocket).unwrap()
}

/// What rounding the two long floor edges by `r` adds to the volume and to the area, with a corner
/// chamfer of leg `c`.
fn change(r: f64, c: f64) -> (f64, f64) {
    // ∫√(r² − u²) du and ∫u·√(r² − u²) du, so that, with u = r − y, √(2ry − y²) = √(r² − u²).
    let f1 = |u: f64| 0.5 * (u * (r * r - u * u).sqrt() + r * r * (u / r).asin());
    let f2 = |u: f64| -(r * r - u * u).powf(1.5) / 3.0;
    // ∫₀ᵃ √(2ry − y²) dy and ∫₀ᵃ y·√(2ry − y²) dy.
    let i0 = |a: f64| f1(r) - f1(r - a);
    let i1 = |a: f64| r * (f1(r) - f1(r - a)) - (f2(r) - f2(r - a));
    // ∫₀ᵃ w dy and ∫₀ᵃ y·w dy.
    let w0 = |a: f64| r * a - i0(a);
    let w1 = |a: f64| 0.5 * r * a * a - i1(a);
    let k = c.min(r);
    let end = w1(k) + c * (w0(r) - w0(k));
    let run = X[1] - X[0] - 2.0 * c;
    let spandrel = r * r * (1.0 - PI / 4.0);
    let volume = 2.0 * (spandrel * run + 2.0 * end);
    let floor = r * run + 2.0 * (0.5 * k * k + c * (r - k));
    let wall = r * run;
    // The angle round from the wall at which the arc's depth reaches the chamfer's leg.
    let knee = (1.0 - k / r).acos();
    let arc =
        FRAC_PI_2 * r * run + 2.0 * (r * r * (knee - knee.sin()) + k * r * (FRAC_PI_2 - knee));
    let chamfer = 2.0 * SQRT_2 * w0(k);
    let end_wall = 2.0 * (w0(r) - w0(k));
    (volume, 2.0 * (arc - floor - wall - chamfer - end_wall))
}

fn check_rounds(r: f64, c: f64) {
    let body = pocketed(c);
    let edges: Vec<_> = Y
        .iter()
        .map(|&y| {
            let (e, d) = measure::edge_at(&body, Point3::new(15.0, y, Z)).unwrap();
            assert!(d <= 1e-9, "{d}");
            e
        })
        .collect();
    let out = fillet_edges(&body, &edges, r, "round").unwrap();
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
    let round: f64 = out
        .face_ids()
        .filter(|&f| out.face(f).names.iter().any(|n| n.feature == "round"))
        .map(|f| measure::face_area(&out, f))
        .sum();
    let (volume, area) = change(r, c);
    let got = (
        measure::volume(&out) - measure::volume(&body),
        measure::area(&out) - measure::area(&body),
    );
    for (what, got, want) in [("volume", got.0, volume), ("area", got.1, area)] {
        let off = (got - want).abs();
        assert!(
            off <= 1e-7 * round,
            "{c}: {what} {got} against {want}: {off:.2e}"
        );
    }
}

#[test]
fn floor_rounds_run_past_a_narrow_corner_chamfer_to_the_end_wall() {
    check_rounds(1.5, 0.6);
}

#[test]
fn floor_rounds_end_on_a_wide_corner_chamfer() {
    check_rounds(1.5, 2.1);
}
