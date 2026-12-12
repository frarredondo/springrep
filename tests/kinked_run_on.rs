//! A plate whose top rim runs along an arc R about the origin into a smaller arc R₂ at a real
//! corner, the small arc's tangent turned 15° in toward the plate, and only the big arc's rim
//! rounded. The round runs on past the kink, a torus about the origin, until the small arc's wall
//! cuts it. That wall's circle, continued round, comes back across the big rim a little before
//! the kink, where the rim is a real edge with material all along it: the round is whole there.
//!
//! The volume is the plate's, by Green's theorem round its outline of lines and arcs, less the
//! round's run along the big arc, `S(R − x̄)φ` by Pappus with `S = r²(1 − π/4)` and
//! `x̄ = r(10 − 3π)/(12 − 3π)`, less what it takes past the kink. At depth `u` below the rim, at
//! radius `ρ = R − u`, the run reaches round to where the circle of ρ about the origin leaves the
//! small arc's disc, and the section there is `w(u) = r − √(2ru − u²)` high, so it takes
//! `∫ w(u)·(φ(ρ) − turn)·ρ du` more, integrated here in `u = t²` where `w` turns fast at the wall.

use std::f64::consts::PI;

use springrep::{
    blend::fillet_edges,
    check,
    math::{Frame, Point3, Vec2},
    measure,
    profile::{NamedSegment, Profile},
    sweep::extrude,
};

/// Composite Simpson's rule over `[a, b]`.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    const N: usize = 4000;
    let h = (b - a) / N as f64;
    let inner: f64 = (1..N)
        .map(|i| f(a + h * i as f64) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (f(a) + f(b) + inner) * h / 3.0
}

#[test]
fn a_round_run_on_past_an_inward_kink_is_cut_only_by_the_small_wall_past_it() {
    let (big, small, h) = (30.0_f64, 6.0_f64, 10.0);
    let (start, turn, sweep) = (-PI / 9.0, PI / 9.0, 5.0 * PI / 18.0);
    let kink = 15.0_f64.to_radians();
    for r in [1.0, 1.4] {
        // The kink's vertex, the small arc's centre to the left of its tangent there.
        let v = Vec2::new(big * turn.cos(), big * turn.sin());
        let a2 = turn + kink;
        let c2 = v - Vec2::new(a2.cos(), a2.sin()) * small;
        let s0 = Vec2::new(big * start.cos(), big * start.sin());
        let q = c2 + Vec2::new((a2 + sweep).cos(), (a2 + sweep).sin()) * small;
        let profile = Profile::outline(vec![
            NamedSegment::line(Vec2::ZERO, s0, "s0"),
            NamedSegment::arc(Vec2::ZERO, big, start, turn - start, "big"),
            NamedSegment::arc(c2, small, a2, sweep, "small"),
            NamedSegment::line(q, c2, "s1"),
            NamedSegment::line(c2, Vec2::ZERO, "s2"),
        ]);
        let plate = extrude(&profile, &Frame::WORLD, h, "p").unwrap();

        // Twice the area by Green's theorem: `a × b` along a line; along an arc about `c` of
        // radius ρ from α₀ through Δ, `ρ²Δ + ρ(c.x(sin α₁ − sin α₀) − c.y(cos α₁ − cos α₀))`.
        let cross = |a: Vec2, b: Vec2| a.x * b.y - a.y * b.x;
        let arc = |c: Vec2, rho: f64, a0: f64, d: f64| {
            let a1 = a0 + d;
            rho * rho * d + rho * (c.x * (a1.sin() - a0.sin()) - c.y * (a1.cos() - a0.cos()))
        };
        let twice = cross(Vec2::ZERO, s0)
            + arc(Vec2::ZERO, big, start, turn - start)
            + arc(c2, small, a2, sweep)
            + cross(q, c2)
            + cross(c2, Vec2::ZERO);
        let bare = 0.5 * twice * h;

        let section = r * r * (1.0 - PI / 4.0);
        let xbar = r * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
        let run = section * (big - xbar) * (turn - start);
        let d = c2.x.hypot(c2.y);
        let al = c2.y.atan2(c2.x);
        let leaves = |rho: f64| {
            let c = (rho * rho + d * d - small * small) / (2.0 * d * rho);
            al + c.clamp(-1.0, 1.0).acos() - turn
        };
        let w = |u: f64| r - (2.0 * r * u - u * u).max(0.0).sqrt();
        let more = simpson(
            |t| {
                let u = t * t;
                w(u) * leaves(big - u) * (big - u) * 2.0 * t
            },
            0.0,
            r.sqrt(),
        );
        let want = bare - run - more;

        let at = (start + turn) / 2.0;
        let (e, _) =
            measure::edge_at(&plate, Point3::new(big * at.cos(), big * at.sin(), h)).unwrap();
        let out = fillet_edges(&plate, &[e], r, "f").unwrap();
        assert!(
            check::check(&out).is_empty(),
            "r {r}: {:?}",
            check::check(&out)
        );
        let got = measure::volume(&out);
        assert!(
            (got - want).abs() < 1e-6,
            "r {r}: volume {got}, want {want}"
        );
        let rounds = out
            .face_ids()
            .filter(|&f| out.face(f).names.iter().any(|n| n.feature == "f"))
            .count();
        assert_eq!(rounds, 1, "r {r}: the round in one piece");
    }
}
