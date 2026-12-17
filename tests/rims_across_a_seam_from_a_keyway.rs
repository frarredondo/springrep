//! A chamfer of the top rim of a shaft with one keyway (issue #633). The keyway opens on the
//! negative x side, and the cylinder's seam splits the rest of the rim into two tangent arcs that
//! meet on the positive x side. Each arc ends on a keyway wall, a plane parallel to the shaft's
//! axis that crosses the rim's circles a second time on the far side, across the seam.
//!
//! The walls y = ±2 end at x = −1.5, so the circle of radius 2.5 runs through both corners of the
//! keyway. At every radius `q` from 2.5 to 6.5 the keyway takes the angle `2·asin(2/q)`, and a 4 mm
//! chamfer cuts `q − 2.5` deep, so the chamfer takes the integral of `q·(2π − 2·asin(2/q))·(q −
//! 2.5)` over that range.

use std::f64::consts::PI;

use springrep::{
    blend::chamfer_edges,
    boolean::difference,
    check,
    math::{Frame, Vec3},
    measure::{edge_at, volume},
    primitive::{block, cylinder},
    rays::Rays,
    topo::Brep,
};

const RADIUS: f64 = 6.5;
const TOP: f64 = 30.0;
const HALF: f64 = 2.0;
const INNER: f64 = 2.5;

fn shaft() -> Brep {
    let shaft = cylinder(&Frame::WORLD, RADIUS, TOP, "shaft").unwrap();
    let at = Frame::WORLD.translated(Vec3::new(-20.0, -HALF, 14.0));
    let key = block(&at, Vec3::new(18.5, 2.0 * HALF, 20.0), "key").unwrap();
    difference(&shaft, &key).unwrap()
}

/// The chamfer's volume: with `s = √(q² − h²)`, `∫ q·asin(h/q) = q²/2·asin(h/q) + h·s/2` and
/// `∫ q²·asin(h/q) = q³/3·asin(h/q) + h/6·(q·s + h²·ln(q + s))`.
fn chamfer_takes() -> f64 {
    let (a, h) = (INNER, HALF);
    let f = |q: f64| {
        let s = (q * q - h * h).sqrt();
        let poly = q.powi(3) / 3.0 - a * q * q / 2.0;
        let asin =
            poly * (h / q).asin() + h / 6.0 * (q * s + h * h * (q + s).ln()) - a * h * s / 2.0;
        2.0 * PI * poly - 2.0 * asin
    };
    f(RADIUS) - f(INNER)
}

// Either arc picked, or both, the chamfer runs round to both keyway walls as one cone. Each arc's
// trim at its wall took its own start on the far side of the seam, where the wall's plane crosses
// the rim again, and left three flats across the seam.
#[test]
fn a_chamfer_across_the_seam_takes_the_whole_rim() {
    let body = shaft();
    let arcs = [RADIUS, -RADIUS].map(|y| edge_at(&body, Vec3::new(0.0, y, TOP)).unwrap().0);
    let want = chamfer_takes();
    for picked in [&arcs[..1], &arcs[1..], &arcs[..]] {
        let out = chamfer_edges(&body, picked, 4.0, "c").unwrap();
        let issues = check::check(&out);
        assert!(issues.is_empty(), "{issues:?}");
        let flats = out
            .face_ids()
            .filter(|&f| out.face(f).names.is_empty() && out.face(f).surface.kind() == "plane")
            .count();
        assert_eq!(flats, 0);
        // At radius 5 the chamfer cuts 2.5 down, so a point 1 below the top is gone.
        let rays = Rays::new(&out).unwrap();
        for a in [0.0_f64, 0.2, -0.2, 0.5, -0.5] {
            let p = Vec3::new(5.0 * a.cos(), 5.0 * a.sin(), TOP - 1.0);
            assert_eq!(rays.holds(p), Some(false), "{p:?}");
        }
        let got = volume(&body) - volume(&out);
        assert!((got - want).abs() <= 1e-6 * want, "{got} vs {want}");
    }
}
