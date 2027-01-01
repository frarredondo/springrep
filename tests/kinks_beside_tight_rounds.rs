//! Rounds along a rim that turns a corner on an arc, where the arc meets the straight sides at a
//! slight kink and is little larger than the ball, or far smaller with the ball rolling outside it.
//! The blend then comes next to the arc's axis, with its contact on the flat face or at the rim
//! itself, and any length it ran on past the arc's end would be a turn many times round. It needs
//! only the turn to where its contact meets the next side's.
//!
//! The figures are integrals over the plan. A ball of radius `r` cuts, at the turn `φ` from the
//! flat face, `d = r(1 − sin φ)` into the plan and `r(1 − cos φ)` below the face, so with `A(d)`
//! the area of the plan moved in by `d`, all moved sides run on to where they cross, and `P(d)`
//! their length,
//!
//! - the rounds take `∫ (A(0) − A(d))·r sin φ dφ` over the quarter turn, and
//! - have the area `∫ P(d)·r dφ`.
//!
//! Every offset arc keeps its center, so `A` and `P` are elementary. With the arc of radius `R`
//! about `C`, moved to radius `ρ`, a side whose line it meets at a kink `k` lies `h = R cos k ∓ d`
//! from `C`, and the arc runs on past the foot of the perpendicular to that side by `θ`, `cos θ =
//! h/ρ`, of `k`'s sign. Measured from `C`, the corner between the two feet holds
//! `½(ρ²(π/2 + θ₁ + θ₂) − ρh₁ sin θ₁ − ρh₂ sin θ₂)`, where square it would hold `h₁h₂`.

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use springrep::{
    blend::fillet,
    boolean::difference,
    check, edit,
    math::{Frame, Vec2, Vec3},
    measure,
    primitive::block,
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

    /// The plate with a square notch, half its side each way, whose inner corner is this arc, the
    /// material outside it.
    fn ell(&self) -> Brep {
        let v = Vec2::new;
        let (r, [k1, k2], half) = (self.r, self.k, 0.5 * SIDE);
        let c = v(half + r * k2.cos(), half + r * k1.cos());
        let (from, to) = (v(c.x + r * k1.sin(), half), v(half, c.y + r * k2.sin()));
        let outline = Profile::outline(vec![
            NamedSegment::line(v(0.0, 0.0), v(SIDE, 0.0), "a"),
            NamedSegment::line(v(SIDE, 0.0), v(SIDE, half), "b"),
            NamedSegment::line(v(SIDE, half), from, "c"),
            NamedSegment::arc(c, r, k1 - FRAC_PI_2, -(FRAC_PI_2 + k1 + k2), "round"),
            NamedSegment::line(to, v(half, SIDE), "d"),
            NamedSegment::line(v(half, SIDE), v(0.0, SIDE), "e"),
            NamedSegment::line(v(0.0, SIDE), v(0.0, 0.0), "f"),
        ]);
        extrude(&outline, &Frame::WORLD, HEIGHT, "p").unwrap()
    }

    /// The ell's area with the notch's sides moved into the material by `d`, and their length.
    fn ell_moved(&self, d: f64) -> (f64, f64) {
        let (area, length) = self.cut(d);
        let side = 0.5 * SIDE + d;
        (SIDE * SIDE - side * side + area, 2.0 * side - length)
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
    let top = ["p.a", "p.b", "p.round", "p.c", "p.d"].map(|side| ("p.end", side));
    let out = fillet(&turn.plate(), &top, r, "x").unwrap_or_else(|e| panic!("{turn:?}, {r}: {e}"));
    let (taken, blend) = rounded(|d| turn.plate_moved(d), r);
    let (area, length) = turn.plate_moved(0.0);
    verify(
        &format!("{turn:?}, {r}"),
        &out,
        5,
        HEIGHT * area - taken,
        area + turn.plate_moved(r).0 + (HEIGHT - r) * length + blend,
    );
}

#[test]
fn a_rim_is_rounded_past_slight_kinks_beside_a_round_barely_larger_than_the_ball() {
    // From rounds a two-thousandth larger than the ball, whose contact on the top runs about a
    // circle that much smaller, to one half as large again. A kink above 0 leaves an inward
    // corner between the walls, where both rounds run on past the arc's end to cross; one below it
    // an outward corner, where they cross short of it.
    for r in [0.07, 1.0, 2.7] {
        for ratio in [1.0005, 1.002, 1.02, 1.1, 1.2, 1.5] {
            for k in [3e-4, 1e-3, 1e-2] {
                for k in [[k, k], [-k, -k], [k, 0.0], [0.0, k], [-k, 0.0], [k, -k]] {
                    plate_rounded(Turn { r: ratio * r, k }, r);
                }
            }
        }
    }
}

#[test]
fn a_round_runs_on_past_a_kink_by_more_than_a_quarter_turn() {
    // At a kink of 0.0845 beside a round 1.002 times the ball's radius the arc's contact on the top
    // runs on by acos(1 − 1.002(1 − cos k)/0.002) less the kink, 137°, before it meets the side's,
    // past the half turn opposite the arc's middle: at either end alike.
    for k in [[0.0845, 0.0], [0.0, 0.0845]] {
        plate_rounded(Turn { r: 1.002, k }, 1.0);
    }
    // At both ends: past 135° each the top between the two sides parts from the round's own, which
    // is a whole disc then, clear of the square corner the sides are moved in to.
    let both = Turn {
        r: 1.002,
        k: [0.0845; 2],
    };
    let moved = |d: f64| {
        let (rho, h) = (both.r - d, both.r * both.k[0].cos() - d);
        if h * 2f64.sqrt() > -rho {
            return both.plate_moved(d);
        }
        let side = SIDE - 2.0 * d;
        (side * side + PI * rho * rho, 4.0 * side + 2.0 * PI * rho)
    };
    let top = ["p.a", "p.b", "p.round", "p.c", "p.d"].map(|side| ("p.end", side));
    let out = fillet(&both.plate(), &top, 1.0, "x").unwrap();
    let (taken, blend) = rounded(moved, 1.0);
    let ((area, length), under) = (moved(0.0), HEIGHT - 1.0);
    verify(
        "both ends",
        &out,
        5,
        HEIGHT * area - taken,
        area + moved(1.0).0 + under * length + blend,
    );
}

#[test]
fn a_ball_far_larger_than_the_round_it_rolls_outside_of_passes_slight_kinks() {
    // The rim of a notch, ending on the solid's own square sides. The blend turns about the
    // arc's axis from its rim out, so that a length past its end is a turn as many times larger
    // as the arc is smaller. Here a kink above 0 is the outward corner.
    let spandrel = 1.0 - FRAC_PI_4;
    for r in [0.07, 1.0] {
        for ratio in [0.02, 0.1, 0.2] {
            for k in [1e-3, 1e-2] {
                for k in [[k, k], [-k, -k], [k, 0.0], [0.0, -k], [k, -k]] {
                    let turn = Turn { r: ratio * r, k };
                    let run = ["p.c", "p.round", "p.d"].map(|side| ("p.end", side));
                    let out = fillet(&turn.ell(), &run, r, "x")
                        .unwrap_or_else(|e| panic!("{turn:?}, {r}: {e}"));
                    let (taken, blend) = rounded(|d| turn.ell_moved(d), r);
                    let (area, length) = turn.ell_moved(0.0);
                    let ends = SIDE * HEIGHT - 2.0 * spandrel * r * r;
                    verify(
                        &format!("{turn:?}, {r}"),
                        &out,
                        3,
                        HEIGHT * area - taken,
                        area + turn.ell_moved(r).0
                            + (HEIGHT - r) * length
                            + blend
                            + 2.0 * SIDE * HEIGHT
                            + ends,
                    );
                }
            }
        }
    }
}

#[test]
fn a_pocket_s_floor_is_filled_past_slight_kinks_beside_a_corner_barely_larger_than_the_ball() {
    // The plate sunk into a block as a pocket: its foot's rounds, on the floor, add what those of
    // the plate's rim take. Two fills meet so across an edge between the walls that is convex, a
    // kink above 0.
    for r in [0.07, 1.0] {
        for ratio in [1.0005, 1.02, 1.2] {
            for k in [[1e-3; 2], [1e-2; 2], [1e-2, 0.0], [0.0, 1e-3]] {
                let turn = Turn { r: ratio * r, k };
                let corner = Vec3::new(-5.0, -5.0, -5.0);
                let size = Vec3::new(SIDE + 10.0, SIDE + 10.0, HEIGHT + 5.0);
                let block = block(&Frame::WORLD.translated(corner), size, "b").unwrap();
                let body = difference(&block, &turn.plate()).unwrap();
                let foot = ["p.a", "p.b", "p.round", "p.c", "p.d"].map(|side| ("p.start", side));
                let what = format!("{turn:?}, {r}");
                let out = fillet(&body, &foot, r, "x").unwrap_or_else(|e| panic!("{what}: {e}"));
                let (added, blend) = rounded(|d| turn.plate_moved(d), r);
                let (area, length) = turn.plate_moved(0.0);
                verify(
                    &what,
                    &out,
                    5,
                    measure::volume(&block) - HEIGHT * area + added,
                    measure::area(&block) - area
                        + turn.plate_moved(r).0
                        + (HEIGHT - r) * length
                        + blend,
                );
            }
        }
    }
}

#[test]
fn two_arcs_are_rounded_past_a_slight_kink_with_one_barely_larger_than_the_ball() {
    // The rim runs along an arc of radius a about the origin and on along a tight one of radius b
    // about C, each ending on its own center's radial wall. Moved in by d they cross at P, whose
    // place along the line of centers, D long, and off it the cosine rule gives, and the plan is
    // the two sectors to P and the triangle between P and the centers.
    let v = |angle: f64| Vec2::new(angle.cos(), angle.sin());
    let (from, at, sweep) = (-0.6, 0.375, 1.0);
    for (a, b) in [(5.0, 1.02), (5.0, 1.1), (1.6, 1.002), (1.6, 1.1)] {
        for k in [1e-3, 1e-2, -1e-3, -1e-2] {
            let corner = v(at) * a;
            let c = corner - v(at + k) * b;
            let end = at + k + sweep;
            let outline = Profile::outline(vec![
                NamedSegment::line(Vec2::ZERO, v(from) * a, "fore"),
                NamedSegment::arc(Vec2::ZERO, a, from, at - from, "wide"),
                NamedSegment::arc(c, b, at + k, sweep, "tight"),
                NamedSegment::line(c + v(end) * b, c, "aft"),
                NamedSegment::line(c, Vec2::ZERO, "back"),
            ]);
            let body = extrude(&outline, &Frame::WORLD, HEIGHT, "p").unwrap();
            let far = c.norm();
            let moved = |d: f64| {
                let (a, b) = (a - d, b - d);
                let along = (far * far + a * a - b * b) / (2.0 * far);
                let off = (a * a - along * along).sqrt();
                let u = c * (1.0 / far);
                let across = Vec2::new(-u.y, u.x);
                let p = u * along + across * off.copysign(corner.dot(across));
                let q = p - c;
                let turns = [p.y.atan2(p.x) - from, end - q.y.atan2(q.x)];
                (
                    0.5 * (a * a * turns[0] + b * b * turns[1] + p.x * c.y - p.y * c.x),
                    a * turns[0] + b * turns[1],
                )
            };
            let run = ["p.wide", "p.tight"].map(|side| ("p.end", side));
            let what = format!("{a}, {b}, {k}");
            let out = fillet(&body, &run, 1.0, "x").unwrap_or_else(|e| panic!("{what}: {e}"));
            let (taken, blend) = rounded(moved, 1.0);
            let (area, length) = moved(0.0);
            let flat = (a + b + far) * HEIGHT - 2.0 * (1.0 - FRAC_PI_4);
            verify(
                &what,
                &out,
                2,
                HEIGHT * area - taken,
                area + moved(1.0).0 + (HEIGHT - 1.0) * length + blend + flat,
            );
        }
    }
}

/// The plate's walls leaning out by `lean` below its top, whose rim a ball of radius 1 rounds.
fn leaning_plate_rounded(turn: Turn, lean: f64) {
    let plate = turn.plate();
    let named = |f| plate.face(f).names.iter().any(|n| !n.face.ends_with("end"));
    let walls: Vec<_> = plate
        .face_ids()
        .filter(|&f| named(f) && plate.face(f).names.iter().all(|n| n.face != "start"))
        .collect();
    let top = Frame::WORLD.translated(Vec3::new(0.0, 0.0, HEIGHT));
    let body = edit::draft(&plate, &walls, &top, lean).unwrap();
    let rim = ["p.a", "p.b", "p.round", "p.c", "p.d"].map(|side| ("p.end", side));
    let what = format!("{turn:?}, {lean}");
    let out = fillet(&body, &rim, 1.0, "x").unwrap_or_else(|e| panic!("{what}: {e}"));
    assert!(check::check(&out).is_empty(), "{what}");
    let leant = |z: f64| turn.plate_moved(-z * lean.tan()).0;
    let (w, deep) = ((FRAC_PI_4 - 0.5 * lean).tan(), 1.0 - lean.sin());
    let rounded = gauss(|t| {
        let z = deep * t.powi(4);
        let d = w - (1.0 - (1.0 - z).powi(2)).sqrt();
        turn.plate_moved(d).0 * deep * 4.0 * t.powi(3)
    });
    let below = HEIGHT - deep;
    let want = rounded + below * gauss(|t| leant(deep + below * t));
    let got = measure::volume(&out);
    assert!(
        (got - want).abs() < 1e-9 * want,
        "{what}: {got} against {want}"
    );
}

#[test]
fn leaning_walls_are_rounded_past_a_slight_outward_kink_beside_a_tight_round() {
    // The plate's walls lean out by α below its top, each about its own edge there: at z below the
    // top the plan is the top's, moved out by z·tan α. A ball of radius 1 touches the top w =
    // tan(π/4 − α/2) in from the edge and the wall 1 − sin α down, and between the two it cuts
    // w − √(1 − (1 − z)²) in from the edge at z. Both sides move alike, so they cross as before.
    // The edge between the walls leans too, and the two rounds come to it past the arc's end.
    for lean in [3f64, 15.0].map(f64::to_radians) {
        for r in [1.05, 1.1] {
            for k in [[-1e-2, 0.0], [-1e-2; 2], [-3e-2; 2]] {
                leaning_plate_rounded(Turn { r, k }, lean);
            }
        }
    }
}

#[test]
fn leaning_walls_are_rounded_past_a_kink_beside_a_round_whose_contact_comes_next_to_its_axis() {
    // The ball's contact on the top lies w in from the edge, a thousandth short of the round's axis
    // or less. At one end the two rounds cross past the arc's, at the other they meet on a plane.
    for lean in [3f64, 15.0].map(f64::to_radians) {
        let w = (FRAC_PI_4 - 0.5 * lean).tan();
        for over in [1e-4, 1e-3, 1e-2] {
            for k in [[1e-3, 0.0], [1e-3, -1e-6], [5e-3, -1e-6]] {
                leaning_plate_rounded(
                    Turn {
                        r: w * (1.0 + over),
                        k,
                    },
                    lean,
                );
            }
        }
    }
}
