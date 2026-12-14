//! Rounds meeting at a corner where one run is shorter than its neighbour's strip: each runs to
//! its edge's end and the two are trimmed against each other, so concave rounds fill their union
//! (api.md, the corner table). Trimming both on the corner's diagonal plane gives the same solid
//! only while each run outlasts the other's strip.
//!
//! A block less a pocket, a slot cut through the pocket's end wall `a` from one corner: the end
//! wall's floor edge is split in a stub `a` long and a long run, and the slot's floor is the
//! pocket's. The pocket's floor edges are rounded `r > a`, the slot's left sharp, so each stub's
//! round is cut flush at the slot by the slot's side (`end`, default `cap`).
//!
//! The volume is the solid's less the pocket and the slot, plus the rounds' union: a spandrel
//! `r²(1 − π/4)` along each run, less each corner's overlap of two fills. At height `t` below a
//! round's axis, its fill reaches `w = r − √(r² − t²)` from its wall; two fills meeting square
//! overlap in `w · w` there, or `w · min(w, a)` at the stub, which ends `a` from the corner.

use springrep::{
    blend, boolean, check,
    math::{Frame, Point3, Vec3},
    measure, primitive,
    topo::Brep,
};
use std::f64::consts::PI;

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    let frame = Frame::new(Vec3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
    primitive::block(&frame, Vec3::new(s[0], s[1], s[2]), "b").unwrap()
}

/// `∫ √(r² − t²) dt` from 0.
fn root(r: f64, t: f64) -> f64 {
    0.5 * (t * (r * r - t * t).sqrt() + r * r * (t / r).asin())
}

/// The overlap of two square fills of radius `r`, one cut off `a` from the corner: `∫ w · min(w,
/// a) dt` over the round's height, `w ≥ a` from `t* = √(r² − (r − a)²)` up.
fn overlap(r: f64, a: f64) -> f64 {
    let full = |t: f64| 2.0 * r * r * t - t * t * t / 3.0 - 2.0 * r * root(r, t);
    let cut = |t: f64| a * (r * t - root(r, t));
    let ts = if a >= r {
        r
    } else {
        (r * r - (r - a) * (r - a)).sqrt()
    };
    full(ts) - full(0.0) + cut(r) - cut(ts)
}

/// The pocket with its slot `a` from the corner at (5, 4), rounded `r`: the solid and the volume
/// the rounds' union gives.
fn pocket(a: f64, r: f64) -> (Brep, f64) {
    let base = block([0.0; 3], [20.0, 20.0, 10.0]);
    let pocketed = boolean::difference(&base, &block([5.0, 4.0, 5.0], [10.0, 12.0, 6.0])).unwrap();
    let body =
        boolean::difference(&pocketed, &block([-1.0, 4.0 + a, 5.0], [6.5, 3.0, 6.0])).unwrap();
    let spandrel = r * r * (1.0 - PI / 4.0);
    let runs = 10.0 + 10.0 + 12.0 + a + (9.0 - a);
    let full = overlap(r, r);
    let fills = spandrel * runs - 3.0 * full - overlap(r, a);
    (body, 4000.0 - 600.0 - 3.0 * 5.0 * 5.0 + fills)
}

fn rounded(body: &Brep, a: f64, r: f64) -> Brep {
    let at = |p: [f64; 3]| {
        measure::edge_at(body, Point3::new(p[0], p[1], p[2]))
            .unwrap()
            .0
    };
    let floor = [
        at([10.0, 4.0, 5.0]),
        at([15.0, 10.0, 5.0]),
        at([10.0, 16.0, 5.0]),
        at([5.0, 4.0 + 0.5 * a, 5.0]),
        at([5.0, 12.0, 5.0]),
    ];
    let out = blend::fillet_edges(body, &floor, r, "f").unwrap();
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
    out
}

/// The overlap's closed form agrees with the square's: `∫ w²` is `r³(5/3 − π/2)`.
#[test]
fn the_overlap_of_two_full_fills_is_the_closed_form() {
    let r: f64 = 1.7;
    let want = r.powi(3) * (5.0 / 3.0 - PI / 2.0);
    assert!(
        (overlap(r, r) - want).abs() < 1e-14,
        "{} {want}",
        overlap(r, r)
    );
    assert!((overlap(r, 2.0 * r) - want).abs() < 1e-14);
}

/// A stub shorter than the radius: the long run's round fills out past the stub's end, in front
/// of the slot, where a cut on the diagonal would leave a notch.
#[test]
fn a_round_beside_a_short_stub_fills_past_it() {
    let (a, r) = (0.8, 1.5);
    let (body, want) = pocket(a, r);
    let v = measure::volume(&rounded(&body, a, r));
    assert!(
        (v - want).abs() < 1e-9 * want,
        "{v} {want} off {}",
        v - want
    );
}

/// A stub longer than both strips: the diagonal cut and the union are one solid.
#[test]
fn a_round_beside_a_long_stub_is_unchanged() {
    let (a, r) = (3.5, 1.5);
    let (body, want) = pocket(a, r);
    let v = measure::volume(&rounded(&body, a, r));
    assert!(
        (v - want).abs() < 1e-9 * want,
        "{v} {want} off {}",
        v - want
    );
}

/// Convex rounds take the union of what each would take. A block's top edge along x meets, at a
/// convex corner, a stub of its end's top edge `a` long, which runs into the wall of a tab that
/// steps out past the end. Each round takes a spandrel along its run, cut flush at the stub's tab
/// and running out through the block's far end, less their overlap at the corner.
#[test]
fn convex_rounds_beside_a_short_stub_take_their_union() {
    let (a, r) = (0.8, 1.5);
    let base = block([0.0; 3], [20.0, 20.0, 10.0]);
    let body = boolean::union(&base, &block([-5.0, a, 0.0], [5.0, 20.0 - a, 10.0])).unwrap();
    let at = |p: [f64; 3]| {
        measure::edge_at(&body, Point3::new(p[0], p[1], p[2]))
            .unwrap()
            .0
    };
    let edges = [at([10.0, 0.0, 10.0]), at([0.0, 0.5 * a, 10.0])];
    let out = blend::fillet_edges(&body, &edges, r, "f").unwrap();
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
    let taken = r * r * (1.0 - PI / 4.0) * (20.0 + a) - overlap(r, a);
    let want = 4000.0 + 5.0 * (20.0 - a) * 10.0 - taken;
    let v = measure::volume(&out);
    assert!(
        (v - want).abs() < 1e-9 * want,
        "{v} {want} off {}",
        v - want
    );
}
