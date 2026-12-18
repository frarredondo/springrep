//! A disc 50 mm in radius and 4 mm thick, with a shallow conical notch in its side, its rims
//! chamfered by 0.3 mm. The notch's axis is upright, 85.3171 mm from the disc's, and its radius at
//! height z is 35.726 − 0.1z, so it reaches 0.4089 mm into the top rim and further into the bottom
//! one: deeper than the bevel at every height. Each section of the result is a disc with one bite
//! out of its side, so the result is one shell. So it is with the notch moved out until it reaches
//! only 0.301 mm into the top rim, a hundredth of a millimetre past the bevel.
//!
//! At radius r and height z the notch takes the arc of the circle that lies within ρ(z) of its
//! axis, 2 acos((r² + d² − ρ²) / 2rd) of it, d the distance between the axes. A bevel takes the
//! rest of each circle in its section, so its volume is the integral over the section of r times
//! the angle kept, taken by Simpson's rule across the section and down it.

use std::f64::consts::TAU;

use springrep::{
    blend::chamfer_edges,
    boolean::difference,
    check::check,
    math::{Frame, Vec3},
    measure,
    primitive::{cone, cylinder},
    topo::Brep,
};

const R: f64 = 50.0;
const DEPTH: f64 = 4.0;
const SETBACK: f64 = 0.3;
/// The notch's radius on the disc's top face.
const NOTCH: f64 = 35.726;
/// The direction of the notch's axis from the disc's, about z.
const TOWARD: f64 = 1.9515;

/// The distance between the axes where the notch reaches `reach` into the disc's top face.
fn axis_distance(reach: f64) -> f64 {
    R + NOTCH - reach
}

/// The disc from z = −4 to 0, its seam turned `seam` about z, with the notch cut `reach` into it.
fn notched(reach: f64, seam: f64) -> Brep {
    let d = axis_distance(reach);
    let at = Frame::WORLD.translated(Vec3::new(d * TOWARD.cos(), d * TOWARD.sin(), -4.5));
    let notch = cone(&at, NOTCH + 0.45, NOTCH - 0.05, 5.0, "notch").unwrap();
    let x = Vec3::new(seam.cos(), seam.sin(), 0.0);
    let base = Frame::new(Vec3::new(0.0, 0.0, -DEPTH), Vec3::Z, x).unwrap();
    difference(&cylinder(&base, R, DEPTH, "disc").unwrap(), &notch).unwrap()
}

/// The angle of the circle of radius `r` at height `z` that the notch cut `reach` in leaves.
fn kept(reach: f64, r: f64, z: f64) -> f64 {
    let (d, rho) = (axis_distance(reach), NOTCH - 0.1 * z);
    let cos = (r * r + d * d - rho * rho) / (2.0 * r * d);
    TAU - 2.0 * cos.clamp(-1.0, 1.0).acos()
}

fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    const N: usize = 200;
    let h = (b - a) / N as f64;
    let sum: f64 = (1..N)
        .map(|i| f(a + h * i as f64) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (f(a) + sum + f(b)) * h / 3.0
}

/// What the bevel of the rim at height `rim` takes: at depth `t` into the disc its section runs
/// from radius `R − SETBACK + t` out to the side.
fn bevel(reach: f64, rim: f64) -> f64 {
    let inward = if rim < 0.0 { 1.0 } else { -1.0 };
    let across = |t: f64| simpson(|r| kept(reach, r, rim + inward * t) * r, R - SETBACK + t, R);
    simpson(across, 0.0, SETBACK)
}

fn chamfered(reach: f64, seam: f64, rims: &[f64]) {
    let body = notched(reach, seam);
    let edges: Vec<_> = rims
        .iter()
        .map(|&z| measure::edge_at(&body, Vec3::new(R, 0.0, z)).unwrap().0)
        .collect();
    let out = chamfer_edges(&body, &edges, SETBACK, "bevel").unwrap();
    assert!(check(&out).is_empty(), "{:?}", check(&out));
    let solids: Vec<_> = out.solid_ids().collect();
    assert_eq!(solids.len(), 1);
    let shells: Vec<usize> = out
        .solid(solids[0])
        .shells
        .iter()
        .map(|&s| out.shell(s).faces.len())
        .collect();
    assert_eq!(shells.len(), 1, "faces of each shell: {shells:?}");
    let got = measure::volume(&body) - measure::volume(&out);
    let want: f64 = rims.iter().map(|&z| bevel(reach, z)).sum();
    assert!(
        (got - want).abs() <= 1e-8 * want,
        "{got:.12} against {want:.12}: off by {:e}",
        got - want
    );
}

#[test]
fn a_top_rim_bevel_beside_a_shallow_conical_notch_is_one_shell() {
    chamfered(0.4089, 4.0, &[0.0]);
}

#[test]
fn both_rim_bevels_beside_a_shallow_conical_notch_are_one_shell() {
    chamfered(0.4089, 0.2992, &[0.0, -DEPTH]);
}

#[test]
fn bevels_beside_a_conical_notch_just_deeper_than_them_are_one_shell() {
    chamfered(0.301, 4.0, &[0.0]);
    chamfered(0.301, 0.2992, &[0.0, -DEPTH]);
}
