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
    Error,
    blend::{chamfer_edges, fillet_edges},
    boolean, check,
    math::{Frame, Point3, Vec2, Vec3},
    measure, primitive,
    profile::{NamedSegment, Profile},
    sweep::extrude,
    topo::Brep,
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
fn a_straight_blend_refuses_to_run_past_a_hollow_its_section_misses() {
    use springrep::{blend::chamfer_edges, boolean::difference, primitive};
    let frame = |x, y| Frame::WORLD.translated(Point3::new(x, y, -10.0));
    let block = primitive::block(&frame(-20.0, 0.0), Point3::new(60.0, 30.0, 10.0), "b").unwrap();
    let a = 6.0_f64.to_radians();
    let at = frame(15.0 * a.sin(), -15.0 * a.cos());

    // At the rim each hole's radius is 15 and it reaches only 15(1 − cos 6°) mm into the block.
    // Neither 1 mm strip ends on its wall.
    for hole in [
        primitive::cylinder(&at, 15.0, 20.0, "h"),
        primitive::cone(&at, 16.0, 14.0, 20.0, "h"),
    ] {
        let body = difference(&block, &hole.unwrap()).unwrap();
        let (rim, _) = measure::edge_at(&body, Point3::new(-10.0, 0.0, 0.0)).unwrap();
        for blend in [chamfer_edges, fillet_edges] {
            assert!(matches!(
                blend(&body, &[rim], 1.0, "f"),
                Err(springrep::Error::Unsupported(_))
            ));
        }
    }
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

/// A straight rim up to the origin, then an arc turning through the rest of a right angle.
fn line_and_arc(kink: f64) -> Brep {
    let c = Vec2::new(-kink.sin(), kink.cos()) * 5.0;
    let left = Vec2::new(-20.0, 0.0);
    let back = Vec2::new(left.x, c.y);
    let start = kink - PI / 2.0;
    let profile = Profile::outline(vec![
        NamedSegment::line(left, Vec2::ZERO, "line"),
        NamedSegment::arc(c, 5.0, start, -start, "arc"),
        NamedSegment::line(c + Vec2::new(5.0, 0.0), back, "back"),
        NamedSegment::line(back, left, "left"),
    ]);
    extrude(&profile, &Frame::WORLD, 10.0, "p").unwrap()
}

#[test]
fn a_bevel_wider_than_the_chord_runs_on_to_the_near_side_of_the_cylinder() {
    let kink = 6.0_f64.to_radians();
    let plate = line_and_arc(kink);
    let p = Point3::new(-0.5, 0.0, 10.0);
    let edge = measure::edge_at(&plate, p).unwrap().0;
    let d = 1.5;
    let out = chamfer_edges(&plate, &[edge], d, "c").unwrap();

    // At u below the circle's centre the bevel is u − b deep and runs from x = −20
    // to the right side of the circle. Integrate (u − b)√(25 − u²) from b to h.
    let h = 5.0 * kink.cos();
    let b = h - d;
    let integral = |u: f64| {
        let x = (25.0 - u * u).sqrt();
        -x.powi(3) / 3.0 - b * (u * x + 25.0 * (u / 5.0).asin()) / 2.0
    };
    let want = (20.0 - 5.0 * kink.sin()) * d * d / 2.0 + integral(h) - integral(b);
    let got = measure::volume(&plate) - measure::volume(&out);
    assert!((got - want).abs() < 1e-6, "removed {got}, want {want}");
}

#[test]
fn a_round_refuses_to_leave_the_arc_sharp_past_the_straight_walls_plane() {
    let kink = -6.0_f64.to_radians();
    let plate = line_and_arc(kink);
    let p = Point3::new(-10.0 * kink.sin(), 0.0, 10.0);
    let edge = measure::edge_at(&plate, p).unwrap().0;
    assert!(matches!(
        fillet_edges(&plate, &[edge], 0.5, "f"),
        Err(Error::Unsupported(_))
    ));
}

#[test]
fn a_bevel_stops_on_a_tapered_hole() {
    // A hole through the block's front rim, its radius 5 at the top and 4 at the bottom.
    let block = primitive::block(&Frame::WORLD, Vec3::new(20.0, 10.0, 10.0), "b").unwrap();
    let axis = Frame::WORLD.translated(Vec3::new(20.0, 0.0, 0.0));
    let hole = primitive::cone(&axis, 4.0, 5.0, 10.0, "h").unwrap();
    let plate = boolean::difference(&block, &hole).unwrap();
    let p = Point3::new(5.0, 0.0, 10.0);
    let edge = measure::edge_at(&plate, p).unwrap().0;
    let out = chamfer_edges(&plate, &[edge], 1.0, "c").unwrap();

    // At w below the top the bevel is b = 1 − w wide and runs up to the circle of radius r.
    let want = simpson(
        |w| {
            let (b, r) = (1.0 - w, 5.0 - 0.1 * w);
            20.0 * b - (b * (r * r - b * b).sqrt() + r * r * (b / r).asin()) / 2.0
        },
        0.0,
        1.0,
    );
    let got = measure::volume(&plate) - measure::volume(&out);
    assert!((got - want).abs() < 1e-6, "removed {got}, want {want}");
}

#[test]
fn a_round_wider_than_the_chord_runs_on_to_the_near_side_of_the_plane() {
    // The rim of a hole shaped as the plate. The arc's round runs on to the straight wall's plane,
    // which crosses the arc again 2·5·sin 6° from the corner.
    let kink = -6.0_f64.to_radians();
    let slab = Frame::WORLD.translated(Vec3::new(-40.0, -20.0, 0.0));
    let slab = primitive::block(&slab, Vec3::new(60.0, 40.0, 10.0), "s").unwrap();
    let body = boolean::difference(&slab, &line_and_arc(kink)).unwrap();
    let p = Point3::new(-10.0 * kink.sin(), 0.0, 10.0);
    let edge = measure::edge_at(&body, p).unwrap().0;
    let r = 3.0_f64;
    let out = fillet_edges(&body, &[edge], r, "f").unwrap();

    // At u outside the arc the round is r − √(2ru − u²) deep, and the circle of radius 5 + u runs
    // from the far end's plane, through the arc's centre, to the straight wall's. Integrated in u = t².
    let want = simpson(
        |t| {
            let u = t * t;
            let (deep, rho) = (r - (2.0 * r * u - u * u).max(0.0).sqrt(), 5.0 + u);
            deep * rho * (PI - (5.0 * kink.cos() / rho).asin()) * 2.0 * t
        },
        0.0,
        r.sqrt(),
    );
    let got = measure::volume(&body) - measure::volume(&out);
    assert!((got - want).abs() < 1e-6, "removed {got}, want {want}");
}

#[test]
fn a_straight_bevel_reaches_the_wall_after_a_short_hollow() {
    let frame = |x, y| Frame::WORLD.translated(Vec3::new(x, y, 0.0));
    let block = primitive::block(&frame(-20.0, 0.0), Vec3::new(27.0, 30.0, 10.0), "b").unwrap();
    let hole = primitive::cylinder(&frame(7.0, -24.0), 25.0, 10.0, "h").unwrap();
    let body = boolean::difference(&block, &hole).unwrap();
    let edge = measure::edge_at(&body, Point3::new(-10.0, 0.0, 10.0))
        .unwrap()
        .0;
    let d = 1.25;
    let out = chamfer_edges(&body, &[edge], d, "c").unwrap();

    // The hollow takes √(25² − y²) from the 27 mm run at height y above its centre,
    // from y = 24 to 25. The bevel there is 24 + d − y deep.
    let area = (625.0 * (7.0_f64 / 25.0).asin() - 24.0 * 7.0) / 2.0;
    let want = 27.0 * d * d / 2.0 - (24.0 + d) * area + 7.0_f64.powi(3) / 3.0;
    let got = measure::volume(&body) - measure::volume(&out);
    assert!((got - want).abs() < 1e-6, "removed {got}, want {want}");
}
