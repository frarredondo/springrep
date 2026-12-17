//! A block's front rim rounded together with the foot of a boss that overhangs the front (issue
//! #635). The foot is rounded first, as the concave edge. The rim's round then follows the
//! tangent chain up the foot's round and ends on the boss's cylinder, which is tangent to the
//! foot's round where the chain ends.
//!
//! Write ρ for the distance from the boss's axis (17, 3). The foot's round is the ring outside the
//! tube `(ρ − F)² + (z − Z)² = R²`, with F = 3.75 + R and Z = 17 + R, on the side of the plane
//! y = 0 that holds the block. The ball's centre runs along y = R. Along the plain rim it stays at
//! z = 17 − R. Past `x0 = 17 + √(F² − (3 − R)²)` it rolls up the foot's round on
//! `ρ = F − 2R·sin t`, `z = Z − 2R·cos t`, for `0 ≤ t ≤ π/2`. Its contact on the round lies at
//! `ρ = F − R·sin t` in the centre's direction from the axis. At t = π/2 that contact reaches the
//! boss.
//!
//! The volume the rim's round takes is found in slices y = const. A slice holds a disc of each
//! ball, of radius `a = √(R² − (R − y)²)`. The tops of those discs are the centres' path in the xz
//! plane offset upward by `a`. Between that offset and the body's top lies what is taken, across
//! the slice from the boss, or from the contact on the foot's round, out along the rim.
//!
//! A rim that ends on a bore it does not run up to, as main refused it, is refused still.

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use springrep::{
    Error,
    blend::fillet_edges,
    boolean::{difference, union},
    check,
    math::{Frame, Vec2, Vec3},
    measure::{edge_at, volume},
    primitive::{block, cylinder},
    profile::{NamedSegment, Profile, Segment},
    sweep::extrude,
    topo::{Brep, EdgeId},
};

/// The fillets' radius.
const R: f64 = 1.5;
/// The boss's radius.
const BOSS: f64 = 3.75;
/// How far the boss's axis stands behind the block's front.
const BEHIND: f64 = 3.0;
/// The block's top.
const TOP: f64 = 17.0;
/// The block's length along x: the rim ends there.
const LENGTH: f64 = 37.0;
/// The foot's round: its tube's centre, F from the axis at height Z.
const F: f64 = BOSS + R;
const Z: f64 = TOP + R;

fn body() -> Brep {
    let base = block(&Frame::WORLD, Vec3::new(LENGTH, 17.0, TOP), "base").unwrap();
    let at = Frame::WORLD.translated(Vec3::new(17.0, BEHIND, 16.0));
    union(&base, &cylinder(&at, BOSS, 5.0, "boss").unwrap()).unwrap()
}

fn edges(b: &Brep) -> [EdgeId; 2] {
    [
        Vec3::new(28.0, 0.0, TOP),
        Vec3::new(17.0, BEHIND + BOSS, TOP),
    ]
    .map(|p| edge_at(b, p).unwrap().0)
}

/// `f` integrated over `[a, b]` by Simpson's rule in `n` steps.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let h = (b - a) / n as f64;
    let inner: f64 = (1..n)
        .map(|i| f(a + h * i as f64) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (f(a) + inner + f(b)) * h / 3.0
}

/// Where `f`, rising or falling over `[lo, hi]`, is zero.
fn root(f: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
    let rising = f(hi) > f(lo);
    for _ in 0..100 {
        let m = 0.5 * (lo + hi);
        if (f(m) > 0.0) == rising {
            hi = m;
        } else {
            lo = m;
        }
    }
    0.5 * (lo + hi)
}

/// What the foot's round adds: its section, `z` from the top up to the tube, swept round the
/// angles where y ≥ 0, `π + 2·asin(BEHIND/ρ)` (Pappus's centroid theorem, point by point), in the
/// tube's angle ψ, `ρ = F − R·cos ψ`.
fn foot_adds() -> f64 {
    let ring = |psi: f64| {
        let rho = F - R * psi.cos();
        let height = R - R * psi.sin();
        height * rho * (PI + 2.0 * (BEHIND / rho).asin()) * R * psi.sin()
    };
    simpson(ring, 0.0, FRAC_PI_2, 256)
}

/// What the rim's round takes, its ball rolling up the foot's round to the boss.
fn rim_takes() -> f64 {
    let rho_c = |t: f64| F - 2.0 * R * t.sin();
    // The centre's x and z, with their first two derivatives in t.
    let path = |t: f64| {
        let (st, ct) = t.sin_cos();
        let (r, r1, r2) = (rho_c(t), -2.0 * R * ct, 2.0 * R * st);
        let q = (r * r - (BEHIND - R).powi(2)).sqrt();
        let x2 = (r1 * r1 + r * r2) / q - (r * r1).powi(2) / q.powi(3);
        (
            [17.0 + q, r * r1 / q, x2],
            [Z - 2.0 * R * ct, 2.0 * R * st, 2.0 * R * ct],
        )
    };
    // The path offset upward by `a`, and the rate of its x in t.
    let offset = |t: f64, a: f64| {
        let ([x, x1, x2], [z, z1, z2]) = path(t);
        let n = x1.hypot(z1);
        let dn = (x1 * x2 + z1 * z2) / n;
        let dnx = z2 / n - z1 * dn / (n * n);
        (x + a * z1 / n, z - a * x1 / n, x1 + a * dnx)
    };
    // The contact on the foot's round, in the xy plane.
    let contact = |t: f64| {
        let k = (F - R * t.sin()) / rho_c(t);
        (17.0 + (path(t).0[0] - 17.0) * k, BEHIND - (BEHIND - R) * k)
    };
    let x0 = path(0.0).0[0];
    // Past here the slices are the plain rim's: R·R·(1 − π/4) along x.
    let plain = x0 + R;
    let slice = |y: f64| {
        let a = (R * R - (R - y).powi(2)).max(0.0).sqrt();
        let k = BEHIND - y;
        let x_at = |rho: f64| 17.0 + (rho * rho - k * k).sqrt();
        // Where the slice's strip starts, and the disc whose top passes there.
        let (t, x) = if y >= contact(FRAC_PI_2).1 {
            let t = root(|t| contact(t).1 - y, 0.0, FRAC_PI_2);
            (t, contact(t).0)
        } else {
            let x = x_at(BOSS);
            (root(|t| offset(t, a).0 - x, 0.0, FRAC_PI_2), x)
        };
        // Under the top: the foot's round from there, in its tube's angle, then the block's top.
        let psi = ((F - (x - 17.0).hypot(k)) / R).clamp(-1.0, 1.0).acos();
        let round = |psi: f64| {
            let rho = F - R * psi.cos();
            (Z - R * psi.sin()) * rho / (rho * rho - k * k).sqrt() * R * psi.sin()
        };
        let top = simpson(round, psi, FRAC_PI_2, 256) + TOP * (plain - x_at(F));
        let discs = simpson(
            |t| {
                let (_, z, dx) = offset(t, a);
                -z * dx
            },
            0.0,
            t,
            256,
        ) + (TOP - R + a) * (plain - x0);
        top - discs
    };
    // In y = R(1 − cos φ), cut where the strip's start leaves the boss for the contact.
    let eased = |phi: f64| slice(R * (1.0 - phi.cos())) * R * phi.sin();
    let cut = ((R - contact(FRAC_PI_2).1) / R).acos();
    simpson(eased, 0.0, cut, 256)
        + simpson(eased, cut, FRAC_PI_2, 256)
        + (1.0 - FRAC_PI_4) * R * R * (LENGTH - plain)
}

fn assert_volume(out: &Brep, expected: f64) {
    let issues = check::check(out);
    assert!(issues.is_empty(), "{issues:?}");
    let v = volume(out);
    assert!(
        (v - expected).abs() <= 1e-6,
        "volume {v} against {expected}"
    );
}

#[test]
fn a_boss_foot_round_alone_fills_the_ring_on_the_block() {
    let b = body();
    let out = fillet_edges(&b, &[edges(&b)[1]], R, "f").unwrap();
    assert_volume(&out, volume(&b) + foot_adds());
}

#[test]
fn a_rim_round_picked_with_a_boss_foot_runs_up_its_round_to_the_boss() {
    let b = body();
    let [front, foot] = edges(&b);
    for picks in [[front, foot], [foot, front]] {
        let out = fillet_edges(&b, &picks, R, "f").unwrap();
        assert_volume(&out, volume(&b) + foot_adds() - rim_takes());
    }
}

#[test]
fn a_pocket_rim_that_ends_on_a_bore_it_does_not_run_up_to_is_refused() {
    // A pocket 3 deep in a block's top, its east wall the bore of radius 2.5 below it carried
    // up, its west wall a spline. The north rim ends on the bore, which no face of the rim's
    // runs on from: its round's strip runs out of the bore's cylinder far from that end.
    let q = Vec2::new;
    let at = Frame::WORLD.translated(Vec3::new(-6.0, -6.0, 0.0));
    let b = block(&at, Vec3::new(12.0, 12.0, 10.0), "b").unwrap();
    let bore = Frame::WORLD.translated(Vec3::new(0.0, 0.0, 5.0));
    let bore = cylinder(&bore, 2.5, 2.0, "bore").unwrap();
    let half = 0.6_f64.asin();
    let west = Segment::Bezier {
        ctrl: vec![q(-1.9, -1.5), q(-2.1, -0.5), q(-2.1, 0.5), q(-1.9, 1.5)],
        weights: vec![1.0; 4],
    };
    let plan = Profile::outline(vec![
        NamedSegment::line(q(-1.9, 1.5), q(2.0, 1.5), "north"),
        NamedSegment::arc(q(0.0, 0.0), 2.5, half, -2.0 * half, "east"),
        NamedSegment::line(q(2.0, -1.5), q(-1.9, -1.5), "south"),
        NamedSegment::new(west, "west"),
    ]);
    let sunk = Frame::WORLD.translated(Vec3::new(0.0, 0.0, 7.0));
    let pocket = extrude(&plan, &sunk, 3.5, "p").unwrap();
    let b = difference(&difference(&b, &bore).unwrap(), &pocket).unwrap();
    let rims = [Vec3::new(-2.05, 0.0, 10.0), Vec3::new(0.05, 1.5, 10.0)]
        .map(|p| edge_at(&b, p).unwrap().0);
    let out = fillet_edges(&b, &rims, 0.3, "f");
    assert!(matches!(out, Err(Error::Unsupported(_))), "{out:?}");
}
