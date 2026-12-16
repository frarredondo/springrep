//! Blends of one arc of a shaft's top rim, which a keyway and a radial hole split in two (issue
//! #587). The hole's wall is a cylinder about the x axis, and the arc ends on it where the hole
//! breaks through the top face; past that vertex the blend's section passes into the hole, so the
//! piece ends on the hole's near wall and leaves no face of its own there.
//!
//! The shaft is symmetric in the plane y = 0, and every point of the arc's section, at distance
//! `ρ` from the shaft's axis and height `z`, sweeps the angles on the side y < 0 that hold
//! material: from the keyway's wall y = −1.5 round to the hole's wall at y = −h, where
//! `h² + (z − 29.25)² = 1.5²`. So the volume a blend takes is the integral of
//! `ρ·(π − asin(1.5/ρ) − asin(h/ρ))` over its section (Pappus's centroid theorem, point by
//! point), taken here by Simpson's rule on parameters the section's boundary is smooth in.

use std::f64::consts::{FRAC_PI_2, PI};

use springrep::{
    Error,
    blend::{chamfer_two_edges, fillet_edges},
    boolean::difference,
    check,
    geom::Surface,
    math::{Frame, Vec3},
    measure::{edge_at, face_at, volume},
    primitive::{block, cylinder},
    topo::{Brep, EdgeId},
};

const RADIUS: f64 = 12.0;
const TOP: f64 = 30.0;
const HOLE: f64 = 1.5;
const HOLE_AXIS: f64 = 29.25;

fn shaft() -> Brep {
    let shaft = cylinder(&Frame::WORLD, RADIUS, TOP, "shaft").unwrap();
    let at = Frame::WORLD.translated(Vec3::new(9.0, -1.5, 8.0));
    let key = block(&at, Vec3::new(25.0, 3.0, 24.0), "key").unwrap();
    let frame = Frame::new(Vec3::Z * HOLE_AXIS, -Vec3::X, -Vec3::Y).unwrap();
    let hole = cylinder(&frame, HOLE, 42.0, "hole").unwrap();
    difference(&difference(&shaft, &key).unwrap(), &hole).unwrap()
}

fn arc(body: &Brep, y: f64) -> EdgeId {
    edge_at(body, Vec3::new(0.0, y, TOP)).unwrap().0
}

/// What the point `(ρ, z)` of a section sweeps through on the side y < 0, times `ρ`.
fn swept(rho: f64, z: f64) -> f64 {
    let h = (HOLE * HOLE - (z - HOLE_AXIS).powi(2)).sqrt();
    rho * (PI - (1.5 / rho).asin() - (h / rho).asin())
}

/// `f` integrated over `[a0, a1] × [b0, b1]` by Simpson's rule.
fn simpson(f: impl Fn(f64, f64) -> f64, [a0, a1]: [f64; 2], [b0, b1]: [f64; 2]) -> f64 {
    const N: usize = 64;
    let weight = |i: usize| match i {
        0 | N => 1.0,
        _ if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    let (ha, hb) = ((a1 - a0) / N as f64, (b1 - b0) / N as f64);
    let mut sum = 0.0;
    for i in 0..=N {
        for j in 0..=N {
            sum += weight(i) * weight(j) * f(a0 + ha * i as f64, b0 + hb * j as f64);
        }
    }
    sum * ha * hb / 9.0
}

/// What a chamfer setting back `a` on the top face and `b` down the side takes: its section is
/// the triangle `ρ = R − a·u·(1 − v)`, `z = TOP − b·v`.
fn chamfer_takes(a: f64, b: f64) -> f64 {
    simpson(
        |u, v| swept(RADIUS - a * u * (1.0 - v), TOP - b * v) * a * b * (1.0 - v),
        [0.0, 1.0],
        [0.0, 1.0],
    )
}

/// What a fillet of radius `r` takes: the square of side `r` in the corner less the quarter disc
/// about the ball's centre.
fn fillet_takes(r: f64) -> f64 {
    let (rho, z) = (RADIUS - r, TOP - r);
    let square = simpson(swept, [rho, RADIUS], [z, TOP]);
    let disc = simpson(
        |s, t| swept(rho + s * t.cos(), z + s * t.sin()) * s,
        [0.0, r],
        [0.0, FRAC_PI_2],
    );
    square - disc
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

fn takes(body: &Brep, out: &Brep, want: f64) {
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
    let body = shaft();
    let top = face_at(&body, Vec3::new(0.0, -10.0, TOP)).unwrap().0;
    let out = chamfer_two_edges(&body, arc(&body, -RADIUS), top, 1.5, 2.1, "c").unwrap();
    takes(&body, &out, chamfer_takes(1.5, 2.1));
}

// Either arc rounded alone, the hole at its start or at its end, ends on the hole's near wall;
// both together take twice as much.
#[test]
fn a_fillet_of_one_arc_ends_on_the_cross_hole() {
    let body = shaft();
    let one = fillet_takes(1.5);
    for (arcs, want) in [
        (vec![arc(&body, -RADIUS)], one),
        (vec![arc(&body, RADIUS)], one),
        (vec![arc(&body, -RADIUS), arc(&body, RADIUS)], 2.0 * one),
    ] {
        let out = fillet_edges(&body, &arcs, 1.5, "f").unwrap();
        takes(&body, &out, want);
    }
}

// A chamfer 3 down the side or a fillet of 2.5 reaches below the hole, 1.5 under its axis, so no
// section past the vertex lies wholly in it: the strip cannot end on the hole's wall, and is
// refused. Each ran on through the hole and left its end face on the far arc.
#[test]
fn a_blend_deeper_than_the_cross_hole_is_refused() {
    let body = shaft();
    let top = face_at(&body, Vec3::new(0.0, -10.0, TOP)).unwrap().0;
    let rim = arc(&body, -RADIUS);
    for made in [
        chamfer_two_edges(&body, rim, top, 0.5, 3.0, "c"),
        fillet_edges(&body, &[rim], 2.5, "f"),
    ] {
        let refused = matches!(made, Err(Error::Unsupported(_)));
        assert!(refused, "{:?}", made.map(|out| volume(&out)));
    }
}
