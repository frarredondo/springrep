//! Blends of the top rim of a shaft with one keyway, sized so that their contact on the top face
//! passes the keyway's inner corners exactly one linear tolerance away (issue #696).
//!
//! The shaft has radius 3, and the keyway's walls y = ±0.5 meet its floor x = −1 at corners
//! `√(1 + 0.25)` from the axis. At `u` in from the rim the radius is `q = 3 − u`, and the keyway
//! takes the angle `2·asin(0.5/q)` from the turn. A round of radius `r` cuts `r − √(2ru − u²)` deep
//! there, and a chamfer `d` wide cuts `d − u`. So the volume a blend takes is the integral of
//! `q·(2π − 2·asin(0.5/q))` times its depth from `u = 0` to its width, taken by Simpson's rule; for
//! the round in the angle `φ` with `u = r(1 − cos φ)`, where the depth's square root eases.
//!
//! A wider keyway, 8 across in a shaft of radius 8, has its corners `√32` from the axis (issue
//! #785). Its walls take `2·asin(4/q)` from the turn, and the blends' integrals are the same.

use std::f64::consts::{FRAC_PI_2, PI};

use springrep::{
    blend::{chamfer_edges, fillet_edges},
    boolean::difference,
    check,
    math::{Frame, Vec3},
    measure::{edge_at, volume},
    primitive::{block, cylinder},
    tol,
    topo::{Brep, EdgeId},
};

/// Simpson's rule for `f` from `a` to `b`.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    const N: usize = 2000;
    let step = (b - a) / N as f64;
    (0..=N)
        .map(|k| {
            let weight = match k {
                0 | N => 1.0,
                k if k % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * f(a + k as f64 * step)
        })
        .sum::<f64>()
        * step
        / 3.0
}

/// The turn that holds material at `u` in from the rim, times its radius.
fn ring(u: f64) -> f64 {
    let q = 3.0 - u;
    q * (2.0 * PI - 2.0 * (0.5 / q).asin())
}

/// The shaft and its rim's arc through the seam.
fn shaft() -> (Brep, springrep::topo::EdgeId) {
    let shaft = cylinder(&Frame::WORLD, 3.0, 30.0, "c").unwrap();
    let at = Frame::WORLD.translated(Vec3::new(-10.0, -0.5, 14.0));
    let key = block(&at, Vec3::new(9.0, 1.0, 17.0), "g").unwrap();
    let body = difference(&shaft, &key).unwrap();
    let rim = edge_at(&body, Vec3::new(3.0, 0.0, 30.0)).unwrap().0;
    (body, rim)
}

// The corners lie on the contact's circle to the tolerance, read with a few ulps to spare, however
// the shaft is turned about x. Turned 0.4, 0.7 or 2 rad, the cut along the round's contact did not
// take the corner as on it and left the contact's crossing of the wall just short of it as a vertex
// of its own, and the round was refused: the check found it meeting the keyway's floor at the
// corner. Turned 2.8 rad, the walk past the end did not take the contact as ending on the corner
// either, and the round and the chamfer were returned with that same fault.
#[test]
fn blends_one_tolerance_short_of_the_keyway_corners_build_turned() {
    let (body, rim) = shaft();
    let r = 3.0 - 1.0_f64.hypot(0.5) - tol::LINEAR;
    let round = simpson(
        |phi| ring(r * (1.0 - phi.cos())) * r * (1.0 - phi.sin()) * r * phi.sin(),
        0.0,
        FRAC_PI_2,
    );
    let bevel = simpson(|u| ring(u) * (r - u), 0.0, r);
    for angle in [0.0_f64, 0.4, 0.7, 2.0, 2.8] {
        let mut part = body.clone();
        let (s, c) = angle.sin_cos();
        part.transform_similar([[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]], Vec3::ZERO)
            .unwrap();
        let made = [
            (fillet_edges(&part, &[rim], r, "f").unwrap(), round),
            (chamfer_edges(&part, &[rim], r, "f").unwrap(), bevel),
        ];
        for (out, want) in made {
            let issues = check::check(&out);
            assert!(issues.is_empty(), "{angle}: {issues:?}");
            let got = volume(&part) - volume(&out);
            assert!((got - want).abs() <= 1e-6, "{angle}: {got} vs {want}");
        }
    }
}

/// The width that brings the blends' contact on the top face one tolerance short of the wider
/// keyway's corners.
fn wide() -> f64 {
    8.0 - 4.0_f64.hypot(4.0) - tol::LINEAR
}

/// The shaft of radius 8 with the wider keyway cut `depth` down from its top, upright, moved,
/// and turned and moved, with its rim's arc through the seam.
fn wide_keyway(depth: f64) -> (Vec<Brep>, EdgeId) {
    let shaft = cylinder(&Frame::WORLD, 8.0, 30.0, "c").unwrap();
    let x = Vec3::new(-1.0, PI.sin(), 0.0);
    let corner = x * 4.0 - Vec3::Z.cross(x) * 4.0 + Vec3::Z * (30.0 - depth);
    let at = Frame::new(corner, Vec3::Z, x).unwrap();
    let key = block(&at, Vec3::new(19.0, 8.0, depth + 1.0), "g").unwrap();
    let body = difference(&shaft, &key).unwrap();
    let rim = edge_at(&body, Vec3::new(0.0, 8.0, 30.0)).unwrap().0;
    let (s, c) = 2.175975981585384_f64.sin_cos();
    let (u, v) = 0.9169167685722165_f64.sin_cos();
    let shift = Vec3::new(13.7, -41.3, 27.1);
    let poses = [
        [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        [[c, -s * v, s * u], [s, c * v, -c * u], [0.0, u, v]],
    ];
    let mut parts = vec![body.clone()];
    for m in poses {
        let mut part = body.clone();
        part.transform_similar(m, shift).unwrap();
        parts.push(part);
    }
    (parts, rim)
}

/// Each blend of `rim`, [`wide`], on each of `parts` is valid and takes its integral.
fn wide_blends_take_their_integrals(parts: &[Brep], rim: EdgeId) {
    let r = wide();
    let ring = |u: f64| {
        let q = 8.0 - u;
        q * (2.0 * PI - 2.0 * (4.0 / q).asin())
    };
    let round = simpson(
        |phi| ring(r * (1.0 - phi.cos())) * r * (1.0 - phi.sin()) * r * phi.sin(),
        0.0,
        FRAC_PI_2,
    );
    let bevel = simpson(|u| ring(u) * (r - u), 0.0, r);
    for (pose, part) in parts.iter().enumerate() {
        let made = [
            (fillet_edges(part, &[rim], r, "f"), round),
            (chamfer_edges(part, &[rim], r, "f"), bevel),
        ];
        for (out, want) in made {
            let out = out.unwrap_or_else(|e| panic!("{pose}: {e}"));
            let issues = check::check(&out);
            assert!(issues.is_empty(), "{pose}: {issues:?}");
            let got = volume(part) - volume(&out);
            assert!((got - want).abs() <= 1e-6, "{pose}: {got} vs {want}");
        }
    }
}

// The blends' contact on the top face passes both corners of the wider keyway one tolerance away,
// so the walk past each end takes it as ending on the corner, and sewing refused such an end. The
// cut along the tool left the contact's crossing of the wall, 1.4e-7 mm short of the corner, as a
// vertex of its own. Upright the round and the chamfer were refused because an edge ended a few
// ulps more than the tolerance from the corner. Moved, the chamfer was returned with that fault,
// and turned, it was refused because the result met the top face there.
#[test]
fn rim_blends_one_tolerance_short_of_wide_keyway_corners_build_in_any_pose() {
    let (parts, rim) = wide_keyway(16.0);
    wide_blends_take_their_integrals(&parts, rim);
}

// The keyway's floor lies on the blends' contact on the shaft's side, so the walk past each end
// takes the contacts on both faces as ending on corners: the top face's on the keyway's inner
// corner, and the side's on its outer corner at the floor. Only the side's corner was kept for
// sewing, which left the top face's contact crossing the wall short of its corner.
#[test]
fn rim_blends_on_a_wide_keyway_floored_at_their_side_contact_build_in_any_pose() {
    let (parts, rim) = wide_keyway(wide());
    wide_blends_take_their_integrals(&parts, rim);
}

// One tolerance above the side's contact, the floor's corner is where that contact ends, to the
// tolerance. Upright, the blend's end there came within the tolerance of the corner as rounded, so
// sewing landed it without growing the corner's tolerance, and an edge of the blend ended a few
// ulps more than the tolerance from the corner; the tools failed the same way. Moved or turned, the
// end came a few ulps more than the tolerance below the corner, so the wall's edge down to it was
// taken as lying under the blend and the corner went with it. Sewing had no corner to land the end
// on, and the tools left it short of the corner: turned, the blends were refused, and moved, they
// were valid only as some platforms round.
#[test]
fn rim_blends_on_a_wide_keyway_floored_one_tolerance_above_their_side_contact_build_in_any_pose() {
    let (parts, rim) = wide_keyway(wide() - tol::LINEAR);
    wide_blends_take_their_integrals(&parts, rim);
}
