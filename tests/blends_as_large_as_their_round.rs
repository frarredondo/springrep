//! Blends along a rim that turns a corner on an arc as large as the ball, or as the bevel is wide,
//! where the arc meets the straight sides at a slight kink. The blend's contact on the flat face
//! is then one point, the arc's center, about which any length it ran on past the arc's end would
//! be no turn at all.
//!
//! The figures are integrals over the plan. A ball of radius `r` cuts, at the turn `φ` from the
//! flat face, `d = r(1 − sin φ)` into the plan and `r(1 − cos φ)` below the face, so with `A(d)`
//! the area of the plan moved in by `d`, all moved sides run on to where they cross, and `P(d)`
//! their length,
//!
//! - the rounds take `∫ (A(0) − A(d))·r sin φ dφ` over the quarter turn, and
//! - have the area `∫ P(d)·r dφ`.
//!
//! A bevel `r` wide cuts `d` into the plan `r − d` below the face, so it takes `∫ (A(0) − A(d)) dd`
//! over its width and has the area `∫ P(d)·√2 dd`.
//!
//! Every offset arc keeps its center, so `A` and `P` are elementary. With the arc of radius `R`
//! about `C`, moved to radius `ρ`, a side whose line it meets at a kink `k` lies `h = R cos k ∓ d`
//! from `C`, and the arc runs on past the foot of the perpendicular to that side by `θ`, `cos θ =
//! h/ρ`, of `k`'s sign. Measured from `C`, the corner between the two feet holds
//! `½(ρ²(π/2 + θ₁ + θ₂) − ρh₁ sin θ₁ − ρh₂ sin θ₂)`, where square it would hold `h₁h₂`.

use std::f64::consts::{FRAC_PI_2, SQRT_2};

use springrep::{
    blend::{chamfer, fillet},
    boolean::difference,
    check,
    math::{Frame, Vec2, Vec3},
    measure,
    primitive::{block, cylinder},
    profile::{NamedSegment, Profile},
    sweep::extrude,
    topo::Brep,
};

/// The plan's side and the solid's height.
const SIDE: f64 = 20.0;
const HEIGHT: f64 = 5.0;

/// `f` over `[0, 1]` by the five-point Gauss-Legendre rule on 200 panels.
fn gauss(f: impl Fn(f64) -> f64) -> f64 {
    let (a, b) = ((10.0f64 / 7.0).sqrt() * 2.0, 70f64.sqrt() * 13.0);
    let rule = [
        (0.0, 128.0 / 225.0),
        ((5.0 - a).sqrt() / 3.0, (322.0 + b) / 900.0),
        (-(5.0 - a).sqrt() / 3.0, (322.0 + b) / 900.0),
        ((5.0 + a).sqrt() / 3.0, (322.0 - b) / 900.0),
        (-(5.0 + a).sqrt() / 3.0, (322.0 - b) / 900.0),
    ];
    let half = 1.0 / 400.0;
    (0..200)
        .flat_map(|i| rule.map(|(x, w)| w * half * f(half * ((2 * i + 1) as f64 + x))))
        .sum()
}

/// An arc of radius `r` that turns a square corner of the plan, meeting its sides at the kinks
/// `k`, above 0 where it turns through more than the quarter.
#[derive(Clone, Copy, Debug)]
struct Turn {
    r: f64,
    k: [f64; 2],
}

impl Turn {
    /// With the arc at radius `r + grown`, what the corner between the two feet holds less than a
    /// square one, and how much shorter it is than the two sides run on to that square corner.
    fn cut(&self, grown: f64) -> (f64, f64) {
        let rho = self.r + grown;
        let h = self.k.map(|k| self.r * k.cos() + grown);
        // Shrunk to its center the arc is gone. A side kinked from it passes that center
        // r(1 − cos k) sooner, and what the arc still holds then is as good as nothing.
        if rho <= 0.0 || h.iter().any(|&h| h < -rho) {
            return (0.0, 0.0);
        }
        let theta = [0, 1].map(|i| (h[i] / rho).min(1.0).acos().copysign(self.k[i]));
        let past = [0, 1].map(|i| rho * theta[i].sin());
        let angle = FRAC_PI_2 + theta[0] + theta[1];
        let held = 0.5 * (rho * rho * angle - past[0] * h[0] - past[1] * h[1]);
        let along = rho * angle - past[0] - past[1];
        (h[0] * h[1] - held, h[0] + h[1] - along)
    }

    /// A square plate with this arc at one of its corners, the material inside the arc.
    fn plate(&self) -> Brep {
        let v = Vec2::new;
        let (r, [k1, k2]) = (self.r, self.k);
        let c = v(SIDE - r * k1.cos(), SIDE - r * k2.cos());
        let (from, to) = (v(SIDE, c.y - r * k1.sin()), v(c.x - r * k2.sin(), SIDE));
        let outline = Profile::outline(vec![
            NamedSegment::line(v(0.0, 0.0), v(SIDE, 0.0), "a"),
            NamedSegment::line(v(SIDE, 0.0), from, "b"),
            NamedSegment::arc(c, r, -k1, FRAC_PI_2 + k1 + k2, "round"),
            NamedSegment::line(to, v(0.0, SIDE), "c"),
            NamedSegment::line(v(0.0, SIDE), v(0.0, 0.0), "d"),
        ]);
        extrude(&outline, &Frame::WORLD, HEIGHT, "p").unwrap()
    }

    /// The plate's area with its sides moved in by `d`, or out where that is below 0, and their
    /// length.
    fn plate_moved(&self, d: f64) -> (f64, f64) {
        let (area, length) = self.cut(-d);
        let side = SIDE - 2.0 * d;
        (side * side - area, 4.0 * side - length)
    }
}

/// `∫ (A(0) − A(d))·r sin φ dφ` and `∫ P(d)·r dφ` for a ball of radius `r`, `moved` giving `A` and
/// `P`. `φ = t⁴·π/2` crowds the points near the flat face, where the arc's contact is least.
fn rounded(moved: impl Fn(f64) -> (f64, f64), r: f64) -> (f64, f64) {
    let whole = moved(0.0).0;
    let at = |t: f64| {
        let phi = FRAC_PI_2 * t.powi(4);
        (
            moved(r * (1.0 - phi.sin())),
            phi,
            FRAC_PI_2 * 4.0 * t.powi(3) * r,
        )
    };
    (
        gauss(|t| {
            let ((area, _), phi, step) = at(t);
            (whole - area) * phi.sin() * step
        }),
        gauss(|t| {
            let ((_, length), _, step) = at(t);
            length * step
        }),
    )
}

/// `∫ (A(0) − A(d)) dd` and `∫ P(d)·√2 dd` for a bevel `r` wide.
fn beveled(moved: impl Fn(f64) -> (f64, f64), r: f64) -> (f64, f64) {
    let whole = moved(0.0).0;
    (
        r * gauss(|t| whole - moved(r * t).0),
        r * SQRT_2 * gauss(|t| moved(r * t).1),
    )
}

fn verify(what: &str, b: &Brep, rounds: usize, volume: f64, area: f64) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{what}: {issues:?}");
    for (name, got, want) in [
        ("volume", measure::volume(b), volume),
        ("area", measure::area(b), area),
    ] {
        assert!(
            (got - want).abs() < 1e-9 * want,
            "{what}: {name} {got} against {want}"
        );
    }
    let made = b
        .face_ids()
        .filter(|&f| b.face(f).names.iter().any(|n| n.feature == "x"))
        .count();
    assert_eq!(made, rounds, "{what}");
}

/// The plate's whole top rim rounded by a ball of radius `r`.
fn plate_rounded(turn: Turn, r: f64) {
    let (what, top) = (format!("{turn:?}, {r}"), rim("p.end"));
    let out = fillet(&turn.plate(), &top, r, "x").unwrap_or_else(|e| panic!("{what}: {e}"));
    plate_holds(&what, turn, &out, r, rounded(|d| turn.plate_moved(d), r));
}

/// The plate's whole top rim chamfered `r` wide.
fn plate_beveled(turn: Turn, r: f64) {
    let (what, top) = (format!("{turn:?}, {r}, chamfered"), rim("p.end"));
    let out = chamfer(&turn.plate(), &top, r, "x").unwrap_or_else(|e| panic!("{what}: {e}"));
    plate_holds(&what, turn, &out, r, beveled(|d| turn.plate_moved(d), r));
}

/// The edges of the plate's face `end` with all five of its walls.
fn rim(end: &str) -> [(&str, &str); 5] {
    ["p.a", "p.b", "p.round", "p.c", "p.d"].map(|side| (end, side))
}

fn plate_holds(what: &str, turn: Turn, out: &Brep, r: f64, (taken, blend): (f64, f64)) {
    let (area, length) = turn.plate_moved(0.0);
    verify(
        what,
        out,
        5,
        HEIGHT * area - taken,
        area + turn.plate_moved(r).0 + (HEIGHT - r) * length + blend,
    );
}

#[test]
fn a_rim_is_blended_past_slight_kinks_beside_a_round_as_large_as_the_ball() {
    // The arc's contact on the top is its center, and a kinked side's passes that by r(1 − cos k):
    // here at most 6e-8, so that the two are one point within the tolerance. So they are where the
    // ball is that little larger or smaller.
    for (r, kinks) in [
        (0.07, [5e-6, 2.5e-5, 1e-3]),
        (1.0, [1e-6, 2.5e-5, 3e-4]),
        (2.7, [1e-6, 2.5e-5, 2e-4]),
    ] {
        for k in kinks {
            for k in [[k, k], [-k, -k], [k, 0.0], [0.0, k], [-k, 0.0], [k, -k]] {
                for ball in [r, r - 2e-8, r + 2e-8] {
                    plate_rounded(Turn { r, k }, ball);
                    plate_beveled(Turn { r, k }, ball);
                }
            }
        }
    }
}

/// A block round the plate, 5 beyond it on every side and below, and the plate sunk into it as a
/// pocket. The foot's rounds, on the floor, add what those of the plate's rim take.
fn pocket(turn: Turn) -> (Brep, Brep) {
    let corner = Vec3::new(-5.0, -5.0, -5.0);
    let size = Vec3::new(SIDE + 10.0, SIDE + 10.0, HEIGHT + 5.0);
    let block = block(&Frame::WORLD.translated(corner), size, "b").unwrap();
    let body = difference(&block, &turn.plate()).unwrap();
    (block, body)
}

fn pocket_holds(
    what: &str,
    turn: Turn,
    block: &Brep,
    out: &Brep,
    r: f64,
    (added, blend): (f64, f64),
) {
    let (area, length) = turn.plate_moved(0.0);
    verify(
        what,
        out,
        5,
        measure::volume(block) - HEIGHT * area + added,
        measure::area(block) - area + turn.plate_moved(r).0 + (HEIGHT - r) * length + blend,
    );
}

#[test]
fn a_pocket_s_floor_is_filled_past_slight_kinks_beside_a_corner_as_large_as_the_ball() {
    for r in [0.07, 1.0] {
        for k in [
            [0.0; 2],
            [2.5e-5; 2],
            [-2.5e-5; 2],
            [3e-4, 0.0],
            [1e-4, -3e-4],
        ] {
            let turn = Turn { r, k };
            let (block, body) = pocket(turn);
            let (foot, moved) = (rim("p.start"), |d| turn.plate_moved(d));
            for (kind, out, figures) in [
                ("rounded", fillet(&body, &foot, r, "x"), rounded(moved, r)),
                ("beveled", chamfer(&body, &foot, r, "x"), beveled(moved, r)),
            ] {
                let what = format!("{turn:?}, {kind}");
                let out = out.unwrap_or_else(|e| panic!("{what}: {e}"));
                pocket_holds(&what, turn, &block, &out, r, figures);
            }
        }
    }
}

#[test]
fn a_rim_that_ends_on_a_round_wall_is_blended_past_a_kink_beside_a_round_as_large_as_the_ball() {
    // A hole of radius 3 about the plate's far corner, whose wall only a tool cuts the blends of
    // two sides on. Of the plan moved in by d it takes ½ρ²(acos(d/ρ) − asin(d/ρ)) − d(s − d), its
    // quarter less what lies within d of either side, with s = √(ρ² − d²).
    const HOLE: f64 = 3.0;
    let across = Frame::WORLD.translated(Vec3::new(0.0, SIDE, -1.0));
    let hole = cylinder(&across, HOLE, HEIGHT + 2.0, "h").unwrap();
    let holed = |turn: &Turn, d: f64| {
        let s = (HOLE * HOLE - d * d).sqrt();
        let turned = (d / HOLE).acos() - (d / HOLE).asin();
        let quarter = 0.5 * HOLE * HOLE * turned - d * (s - d);
        turn.plate_moved(d).0 - quarter
    };
    for k in [[0.0; 2], [2.5e-5; 2], [-2.5e-5; 2], [3e-4, -3e-4]] {
        let turn = Turn { r: 1.0, k };
        let body = difference(&turn.plate(), &hole).unwrap();
        let whole = HEIGHT * holed(&turn, 0.0);
        let (rounds, _) = rounded(|d| (holed(&turn, d), 0.0), 1.0);
        let (bevels, _) = beveled(|d| (holed(&turn, d), 0.0), 1.0);
        for (what, out, taken) in [
            ("rounds", fillet(&body, &rim("p.end"), 1.0, "x"), rounds),
            ("bevels", chamfer(&body, &rim("p.end"), 1.0, "x"), bevels),
        ] {
            let out = out.unwrap_or_else(|e| panic!("{turn:?}, {what}: {e}"));
            assert!(check::check(&out).is_empty(), "{turn:?}, {what}");
            let (got, want) = (measure::volume(&out), whole - taken);
            assert!(
                (got - want).abs() < 1e-9 * want,
                "{turn:?}, {what}: {got} against {want}"
            );
        }
    }
}
