//! Blends of the arcs of a shaft's top rim, which a keyway and a radial hole split in two (issue
//! #587). The hole's wall is a cylinder about a line parallel to the x axis, and each arc ends on
//! it where the hole breaks through the top face; past that vertex the blend's section passes into
//! the hole, so the piece ends on the hole's near wall and leaves no face of its own there.
//!
//! The shaft is symmetric in the plane y = 0, and every point of an arc's section, at distance
//! `ρ` from the shaft's axis and height `z`, sweeps the angles on its side of that plane that hold
//! material: from the keyway's wall |y| = 1.5 round to the hole's wall at |y| = h, where
//! `h² + (z − a)² = r²` for a hole of radius `r` about the height `a`, and to the plane itself
//! below the hole. So the volume a blend takes is the integral of `ρ·(π − asin(1.5/ρ) −
//! asin(h/ρ))` over its section (Pappus's centroid theorem, point by point), for each arc. It is
//! taken by Simpson's rule across each height and up the heights, in a parameter that eases the
//! square roots at the section's top and at the hole's floor.

use std::f64::consts::PI;

use springrep::{
    Error,
    blend::{chamfer_edges, chamfer_two_edges, fillet_edges},
    boolean::difference,
    check,
    geom::Surface,
    math::{Frame, Vec3},
    measure::{edge_at, face_at, volume},
    primitive::{block, cylinder},
    topo::{Brep, EdgeId, FaceId},
};

const RADIUS: f64 = 12.0;
const TOP: f64 = 30.0;

/// The issue's hole.
const HOLE: Hole = Hole {
    radius: 1.5,
    axis: 29.25,
};

/// A radial hole's radius and the height of its axis.
#[derive(Clone, Copy)]
struct Hole {
    radius: f64,
    axis: f64,
}

fn shaft(hole: Hole) -> Brep {
    let shaft = cylinder(&Frame::WORLD, RADIUS, TOP, "shaft").unwrap();
    let at = Frame::WORLD.translated(Vec3::new(9.0, -1.5, 8.0));
    let key = block(&at, Vec3::new(25.0, 3.0, 24.0), "key").unwrap();
    let frame = Frame::new(Vec3::Z * hole.axis, -Vec3::X, -Vec3::Y).unwrap();
    let hole = cylinder(&frame, hole.radius, 42.0, "hole").unwrap();
    difference(&difference(&shaft, &key).unwrap(), &hole).unwrap()
}

fn arc(body: &Brep, y: f64) -> EdgeId {
    edge_at(body, Vec3::new(0.0, y, TOP)).unwrap().0
}

fn top(body: &Brep) -> FaceId {
    face_at(body, Vec3::new(0.0, -10.0, TOP)).unwrap().0
}

/// `f` integrated over `[a, b]` by Simpson's rule in `n` steps.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let h = (b - a) / n as f64;
    let inner: f64 = (1..n)
        .map(|i| f(a + h * i as f64) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (f(a) + inner + f(b)) * h / 3.0
}

/// `f` integrated over `[a, b]` where it may rise as a square root from either end: in `t`,
/// `z = a + (b − a)(1 − cos t)/2`.
fn eased(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let half = 0.5 * (b - a);
    simpson(
        |t| f(a + half * (1.0 - t.cos())) * half * t.sin(),
        0.0,
        PI,
        128,
    )
}

/// What a blend whose section is `lo(z) ≤ ρ ≤ R` for heights from `bottom` to the top takes from
/// one side of the shaft.
fn takes(hole: Hole, lo: impl Fn(f64) -> f64, bottom: f64) -> f64 {
    let swept = |rho: f64, z: f64| {
        let h = (hole.radius.powi(2) - (z - hole.axis).powi(2))
            .max(0.0)
            .sqrt();
        rho * (PI - (1.5 / rho).asin() - (h / rho).asin())
    };
    let slice = |z: f64| simpson(|rho| swept(rho, z), lo(z), RADIUS, 32);
    let floor = hole.axis - hole.radius;
    if bottom < floor {
        eased(slice, bottom, floor) + eased(slice, floor, TOP)
    } else {
        eased(slice, bottom, TOP)
    }
}

/// What a chamfer setting back `a` on the top face and `b` down the side takes from one side.
fn chamfer_takes(hole: Hole, a: f64, b: f64) -> f64 {
    takes(hole, |z| RADIUS - a * (1.0 - (TOP - z) / b), TOP - b)
}

/// What a fillet of radius `r` takes from one side.
fn fillet_takes(hole: Hole, r: f64) -> f64 {
    let lo = |z: f64| RADIUS - r + (r * r - (z - TOP + r).powi(2)).max(0.0).sqrt();
    takes(hole, lo, TOP - r)
}

/// Whether every plane of `out` is square to an axis, as every plane of the shaft is.
fn planes_square(out: &Brep) -> bool {
    out.face_ids().all(|f| match &out.face(f).surface {
        Surface::Plane(p) => {
            let n = p.frame.z;
            n.x.abs().max(n.y.abs()).max(n.z.abs()) >= 1.0 - 1e-9
        }
        _ => true,
    })
}

fn took(body: &Brep, out: &Brep, want: f64) {
    let issues = check::check(out);
    assert!(issues.is_empty(), "{issues:?}");
    assert!(planes_square(out), "a blend leaves a plane of its own");
    let got = volume(body) - volume(out);
    assert!((got - want).abs() <= 1e-6 * want, "{got} vs {want}");
}

// The chamfer's lowest point, 2.1 down the side, lies 1.35 from the hole's axis: its section runs
// wholly into the hole and ends on its near wall. It ran on through the hole and left its end
// face on the far arc.
#[test]
fn a_chamfer_of_one_arc_ends_on_the_cross_hole() {
    let body = shaft(HOLE);
    let out = chamfer_two_edges(&body, arc(&body, -RADIUS), top(&body), 1.5, 2.1, "c").unwrap();
    took(&body, &out, chamfer_takes(HOLE, 1.5, 2.1));
}

// Either arc rounded alone, the hole at its start or at its end, ends on the hole's near wall;
// both together take twice as much.
#[test]
fn a_fillet_of_one_arc_ends_on_the_cross_hole() {
    let body = shaft(HOLE);
    let one = fillet_takes(HOLE, 1.5);
    for (arcs, want) in [
        (vec![arc(&body, -RADIUS)], one),
        (vec![arc(&body, RADIUS)], one),
        (vec![arc(&body, -RADIUS), arc(&body, RADIUS)], 2.0 * one),
    ] {
        let out = fillet_edges(&body, &arcs, 1.5, "f").unwrap();
        took(&body, &out, want);
    }
}

// A chamfer 3 down the side or a fillet of 2.5 reaches below the hole, 1.5 under its axis, so no
// section past the vertex lies wholly in it: the strip cannot end on the hole's wall, and is
// refused. Each ran on through the hole and left its end face on the far arc.
#[test]
fn a_blend_deeper_than_the_cross_hole_is_refused() {
    let body = shaft(HOLE);
    let rim = arc(&body, -RADIUS);
    for made in [
        chamfer_two_edges(&body, rim, top(&body), 0.5, 3.0, "c"),
        fillet_edges(&body, &[rim], 2.5, "f"),
    ] {
        let refused = matches!(made, Err(Error::Unsupported(_)));
        assert!(refused, "{:?}", made.map(|out| volume(&out)));
    }
}

// Both arcs blended deeper than the hole run on into it and meet below it, each taking the other's
// end face away: together they take what their sections give, down to the plane y = 0 below the
// hole.
#[test]
fn both_arcs_blended_deeper_than_the_cross_hole_meet_below_it() {
    let body = shaft(HOLE);
    let arcs = [arc(&body, -RADIUS), arc(&body, RADIUS)];
    let out = fillet_edges(&body, &arcs, 2.5, "f").unwrap();
    took(&body, &out, 2.0 * fillet_takes(HOLE, 2.5));
    let out = chamfer_edges(&body, &arcs, 2.5, "c").unwrap();
    took(&body, &out, 2.0 * chamfer_takes(HOLE, 2.5, 2.5));
}

// A hole whose axis lies above the top face, its floor 0.2 under it, and a hole that comes within
// 0.005 of the top, 0.18 wide there: each blend's section lies wholly in the hole only well past
// the run its tangent plane gives at the vertex, or over a turn far shorter than it.
#[test]
fn a_blend_ends_on_a_shallow_or_narrow_cross_hole() {
    let shallow = Hole {
        radius: 4.0,
        axis: 33.8,
    };
    let body = shaft(shallow);
    let rim = arc(&body, -RADIUS);
    let out = chamfer_two_edges(&body, rim, top(&body), 0.1, 0.15, "c").unwrap();
    took(&body, &out, chamfer_takes(shallow, 0.1, 0.15));
    let out = fillet_edges(&body, &[rim], 0.19, "f").unwrap();
    took(&body, &out, fillet_takes(shallow, 0.19));
    let narrow = Hole {
        radius: 0.8,
        axis: 29.205,
    };
    let body = shaft(narrow);
    let out = chamfer_two_edges(&body, arc(&body, -RADIUS), top(&body), 0.4, 1.3, "c").unwrap();
    took(&body, &out, chamfer_takes(narrow, 0.4, 1.3));
}
