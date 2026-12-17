//! Chamfers of the top rim of a shaft with one keyway (issue #633). The keyway opens on the
//! negative x side, and the cylinder's seam splits the rest of the rim into two tangent arcs. Each
//! arc ends on a keyway wall, a plane parallel to the shaft's axis that crosses the rim's circles a
//! second time on the far side.
//!
//! A chamfer `d` wide on a shaft of radius `R` cuts `q − a` deep at radius `q`, where `a = R − d`.
//! The keyway's walls y = ±h end on the circle of radius `a`, so at every radius the chamfer
//! reaches, each wall takes the angle `asin(h/q)` from the turn the chamfer runs round. A chamfer
//! that runs round `φ` up to `n` walls takes the integral of `q·(φ − n·asin(h/q))·(q − a)` from `a`
//! to `R`.

use std::f64::consts::PI;

use springrep::{
    blend::chamfer_edges,
    boolean::{difference, union},
    check,
    math::{Frame, Vec3},
    measure::{edge_at, volume},
    primitive::{block, cylinder},
    rays::Rays,
    topo::Brep,
};

const TOP: f64 = 30.0;
const HALF: f64 = 2.0;

/// A shaft of radius 6.5 with its seam turned `seam` about its axis, and a keyway whose corners
/// lie on the circle of radius `inner`.
fn shaft(inner: f64, seam: f64) -> Brep {
    let frame = Frame::new(Vec3::ZERO, Vec3::Z, Vec3::new(seam.cos(), seam.sin(), 0.0)).unwrap();
    let shaft = cylinder(&frame, 6.5, TOP, "shaft").unwrap();
    let floor = -(inner * inner - HALF * HALF).sqrt();
    let at = Frame::WORLD.translated(Vec3::new(-20.0, -HALF, 14.0));
    let key = block(&at, Vec3::new(20.0 + floor, 2.0 * HALF, 20.0), "key").unwrap();
    difference(&shaft, &key).unwrap()
}

/// What a chamfer takes, with `s = √(q² − h²)`, `∫ q·asin(h/q) = q²/2·asin(h/q) + h·s/2` and
/// `∫ q²·asin(h/q) = q³/3·asin(h/q) + h/6·(q·s + h²·ln(q + s))`.
fn chamfer_takes(radius: f64, a: f64, h: f64, turn: f64, walls: f64) -> f64 {
    let f = |q: f64| {
        let s = (q * q - h * h).sqrt();
        let poly = q.powi(3) / 3.0 - a * q * q / 2.0;
        let asin =
            poly * (h / q).asin() + h / 6.0 * (q * s + h * h * (q + s).ln()) - a * h * s / 2.0;
        turn * poly - walls * asin
    };
    f(radius) - f(a)
}

fn took(body: &Brep, out: &Brep, want: f64) {
    let issues = check::check(out);
    assert!(issues.is_empty(), "{issues:?}");
    let flats = out
        .face_ids()
        .filter(|&f| out.face(f).names.is_empty() && out.face(f).surface.kind() == "plane")
        .count();
    assert_eq!(flats, 0);
    let got = volume(body) - volume(out);
    assert!((got - want).abs() <= 1e-6 * want, "{got} vs {want}");
}

// Either arc picked, or both, the chamfer runs round to both keyway walls as one cone, wherever
// the seam lies. Each arc's trim at its wall took the far side of the rim, where the wall's plane
// crosses it again: with the seam opposite the keyway it left three flats there, and with the seam
// turned 0.7 rad or more it left part of the rim sharp and was refused. So was a chamfer 4.4 wide.
#[test]
fn a_chamfer_across_the_seam_takes_the_whole_rim() {
    for d in [4.0, 4.4] {
        let inner = 6.5 - d;
        let want = chamfer_takes(6.5, inner, HALF, 2.0 * PI, 2.0);
        for seam in [0.0, 0.5, -0.7, 1.0] {
            let body = shaft(inner, seam);
            let arcs = [6.5, -6.5].map(|y| edge_at(&body, Vec3::new(0.0, y, TOP)).unwrap().0);
            for picked in [&arcs[..1], &arcs[1..], &arcs[..]] {
                let out = chamfer_edges(&body, picked, d, "c").unwrap();
                took(&body, &out, want);
                // 1 below the top at radius 5 lies above the cone.
                let rays = Rays::new(&out).unwrap();
                for a in [0.0_f64, 0.2, -0.2, 0.5, -0.5] {
                    let p = Vec3::new(5.0 * a.cos(), 5.0 * a.sin(), TOP - 1.0);
                    assert_eq!(rays.holds(p), Some(false), "{p:?}");
                }
            }
        }
    }
}

// The arc from a raised wall through the axis round to the keyway wall y = 2.5. Past the keyway's
// corner the chamfer's run turns no further than its section needs to clear the wall, so keeping
// what lies across the axis from the wall's corner never keeps a run that has gone on round to
// the untouched side of the shaft.
#[test]
fn a_chamfer_up_to_a_keyway_wall_runs_no_further_than_it() {
    let h = 2.5;
    let shaft = cylinder(&Frame::WORLD, 10.0, 20.0, "shaft").unwrap();
    let at = Frame::WORLD.translated(Vec3::new(-20.0, -h, -1.0));
    let key = block(&at, Vec3::new(19.0, 2.0 * h, 22.0), "key").unwrap();
    let at = Frame::WORLD.translated(Vec3::new(0.0, 0.5, 20.0));
    let wall = block(&at, Vec3::new(20.0, 20.0, 5.0), "wall").unwrap();
    let body = union(&difference(&shaft, &key).unwrap(), &wall).unwrap();
    let arc = edge_at(&body, Vec3::new(-5.0, 75.0_f64.sqrt(), 20.0))
        .unwrap()
        .0;
    let out = chamfer_edges(&body, &[arc], 7.3, "c").unwrap();
    took(&body, &out, chamfer_takes(10.0, 2.7, h, PI / 2.0, 1.0));
    let rays = Rays::new(&out).unwrap();
    assert_eq!(rays.holds(Vec3::new(9.0, 0.0, 19.5)), Some(true));
}
