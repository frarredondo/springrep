//! Rounds of the loop where a rod runs through a ball off its axis, the round's contact on the
//! ball passing over the ball's pole. The ball is a sphere of radius 10 about the origin, its
//! poles on the z axis and its seam the half meridian through +x; the rod a cylinder of radius 3
//! about the line x = 4, y = 0. Their top loop is rounded by 1: the hole's rim where the rod is
//! taken from the ball, the rod's foot where it is joined to it.
//!
//! The ball's center lies 1 from both faces: `R ∓ 1` from the origin and `3 ± 1 = 4` from the rod's
//! axis, so on `C(θ) = (4 + 4·cos θ, 4·sin θ, √((R ∓ 1)² − 32 − 32·cos θ))`. At θ = π it stands
//! on the z axis, and its contact on the ball is the pole. There the stretch of the ball's seam
//! from the pole to the loop lies wholly under the round, which crosses the seam at the pole.
//!
//! What the round takes or adds is worked here without the kernel. Each point of it lies on a
//! ray from `C(θ)` in the plane square to that path, in the wedge between the directions to the
//! ball's two contacts, from 1 out to where the ray first leaves the hole's solid or meets the
//! joined one, at the sphere or the cylinder. So the region is `C(θ) + ρ·d(θ, t)`, `d` running
//! round the wedge with `t`, and its volume the integral of the Jacobian `det(∂p/∂θ, d, ∂d/∂t)`
//! over it: in `ρ` in closed form, in `t` by Gauss–Legendre either side of the ray through the
//! loop, where the far face changes, and in `θ` by the midpoint rule, exact for a smooth
//! periodic integrand to far below the tolerance.

use std::f64::consts::{PI, TAU};

use springrep::{
    blend::fillet_edges,
    boolean::{difference, union},
    check,
    math::{Frame, Point3, Vec3},
    measure,
    primitive::{cylinder, sphere},
    topo::Brep,
};

const R: f64 = 10.0;

/// The ball and the rod, its axis turned by `phi` about z from x = 4, y = 0: the round is the
/// same, turned, and takes or adds the same, but crosses the ball's seam at the pole obliquely.
fn parts(phi: f64) -> (Brep, Brep) {
    let ball = sphere(&Frame::WORLD, R, "ball").unwrap();
    let rod = cylinder(
        &Frame::new(
            Vec3::new(4.0 * phi.cos(), 4.0 * phi.sin(), -14.0),
            Vec3::Z,
            Vec3::X,
        )
        .unwrap(),
        3.0,
        28.0,
        "rod",
    )
    .unwrap();
    (ball, rod)
}

/// Gauss–Legendre nodes and weights on (−1, 1), by Newton's method on Pₙ.
fn gauss(n: usize) -> Vec<(f64, f64)> {
    let legendre = |x: f64| {
        let (mut p0, mut p1) = (1.0, x);
        for k in 2..=n {
            let p2 = ((2 * k - 1) as f64 * x * p1 - (k - 1) as f64 * p0) / k as f64;
            (p0, p1) = (p1, p2);
        }
        (p1, n as f64 * (x * p1 - p0) / (x * x - 1.0))
    };
    (0..n)
        .map(|i| {
            let mut x = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
            for _ in 0..100 {
                let (p, dp) = legendre(x);
                x -= p / dp;
            }
            let (_, dp) = legendre(x);
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

fn det(a: Vec3, b: Vec3, c: Vec3) -> f64 {
    a.dot(b.cross(c))
}

/// The volume the round takes from the hole (`joined` false) or adds to the joined solid.
fn round_volume(joined: bool) -> f64 {
    let s: f64 = if joined { R + 1.0 } else { R - 1.0 };
    let center = |th: f64| {
        Vec3::new(
            4.0 + 4.0 * th.cos(),
            4.0 * th.sin(),
            (s * s - 32.0 - 32.0 * th.cos()).sqrt(),
        )
    };
    let d_center = |th: f64| {
        let z = (s * s - 32.0 - 32.0 * th.cos()).sqrt();
        Vec3::new(-4.0 * th.sin(), 4.0 * th.cos(), 16.0 * th.sin() / z)
    };
    // From the center toward its contact on the ball and on the rod, and between them on the
    // great circle through both.
    let dir = |th: f64, t: f64| {
        let c = center(th);
        let to_ball = if joined { -c / s } else { c / s };
        let to_rod = Vec3::new(-th.cos(), -th.sin(), 0.0);
        let w = to_ball.dot(to_rod).acos();
        to_ball * (((1.0 - t) * w).sin() / w.sin()) + to_rod * ((t * w).sin() / w.sin())
    };
    // How far along the ray the sphere and the cylinder are first met.
    let reach = |th: f64, t: f64| -> (f64, f64) {
        let (c, d) = (center(th), dir(th, t));
        let b = c.dot(d);
        let disc = b * b - (c.dot(c) - R * R);
        // From outside the ball's sphere, a ray toward the joined solid may pass it by.
        let at_sphere = if !joined {
            -b + disc.max(0.0).sqrt()
        } else if disc >= 0.0 && -b - disc.sqrt() > 0.0 {
            -b - disc.sqrt()
        } else {
            f64::INFINITY
        };
        let (qx, qy) = (c.x - 4.0, c.y);
        let a = d.x * d.x + d.y * d.y;
        let b2 = qx * d.x + qy * d.y;
        let disc2 = b2 * b2 - a * (qx * qx + qy * qy - 9.0);
        let at_rod = if a > 1e-300 && disc2 >= 0.0 && b2 < 0.0 {
            (-b2 - disc2.sqrt()) / a
        } else {
            f64::INFINITY
        };
        (at_sphere, at_rod)
    };
    let slice = |th: f64, t: f64| {
        let h = 1e-5;
        let d = dir(th, t);
        let dt = (dir(th, t + h) - dir(th, t - h)) / (2.0 * h);
        let dth = (dir(th + h, t) - dir(th - h, t)) / (2.0 * h);
        let (a, b) = reach(th, t);
        let far = a.min(b);
        det(d_center(th), d, dt) * (far * far - 1.0) / 2.0
            + det(dth, d, dt) * (far.powi(3) - 1.0) / 3.0
    };
    let rule = gauss(16);
    let steps = 128;
    let mut total = 0.0;
    for k in 0..steps {
        let th = TAU * (k as f64 + 0.5) / steps as f64;
        // The ray through the loop, where the far face turns from the sphere to the cylinder.
        let gap = |t: f64| {
            let (a, b) = reach(th, t);
            a - b
        };
        let (mut lo, mut hi) = (1e-9, 1.0 - 1e-9);
        let below = gap(lo) > 0.0;
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if (gap(mid) > 0.0) == below {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let split = 0.5 * (lo + hi);
        for (a, b) in [(0.0, split), (split, 1.0)] {
            for &(x, w) in &rule {
                total += w * 0.5 * (b - a) * slice(th, 0.5 * (a + b) + 0.5 * (b - a) * x);
            }
        }
    }
    (total * TAU / steps as f64).abs()
}

/// The round of the top loop of `body`, through `p`, and its faces' area.
fn rounded(body: &Brep, p: Point3) -> (Brep, f64) {
    let (e, d) = measure::edge_at(body, p).unwrap();
    assert!(d <= 1e-8, "{d}");
    let out = fillet_edges(body, &[e], 1.0, "round").unwrap();
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
    let face = out
        .face_ids()
        .filter(|&f| out.face(f).names.iter().any(|n| n.feature == "round"))
        .map(|f| measure::face_area(&out, f))
        .sum();
    (out, face)
}

/// `got` within the linear tolerance of 1e-7 mm, to which the round is fitted, times the round's
/// area of `want`.
fn close(got: f64, want: f64, face: f64) {
    let off = (got - want).abs();
    assert!(off <= 1e-7 * face, "{got} against {want}: {off:.2e}");
}

/// The round of the hole's rim, or of the rod's foot where `joined`, with the rod turned by `phi`.
fn check_round(phi: f64, joined: bool) {
    let (ball, rod) = parts(phi);
    let body = if joined {
        union(&ball, &rod).unwrap()
    } else {
        difference(&ball, &rod).unwrap()
    };
    // The loop on the far side from the axis, 7 out, where z = √51.
    let at = Point3::new(7.0 * phi.cos(), 7.0 * phi.sin(), 51f64.sqrt());
    let (out, face) = rounded(&body, at);
    let changed = (measure::volume(&out) - measure::volume(&body)).abs();
    close(changed, round_volume(joined), face);
}

#[test]
fn a_hole_rims_round_over_a_balls_pole_takes_the_seam_under_it() {
    check_round(0.0, false);
}

#[test]
fn a_rods_foot_round_over_a_balls_pole_takes_the_seam_under_it() {
    check_round(0.0, true);
}

#[test]
fn rounds_over_a_balls_pole_cross_its_seam_there_obliquely() {
    check_round(0.7, false);
    check_round(0.7, true);
}
