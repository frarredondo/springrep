//! A 1 mm chamfer on the top rim of a plate whose curved side is a rational quadratic Bézier
//! from (10, 0) through the control point (10, 10) to (0, 10), its middle weight `w` (issue #776):
//! an ellipse below 1, a parabola at 1 and a hyperbola above. A cut keeps y ≥ 0.8x − 7, so the rim
//! runs from the cut, near the curve's start, to the side x = 0, which meets the curve square.
//!
//! Write `C(t)` for the curve, `N` for its left unit normal, which points into the plate, and `κ`
//! for its signed curvature. The chamfer takes `u` in from the wall at the height `5 + u`, so the
//! section left there is bounded by `P = C + u·N`, from where it meets the cut at `s(u)` to `t = 1`,
//! then by the side and the cut. Round it, `∮ X dY` is its area `A(u)`: the side gives nothing, the
//! cut `0.4·X(s)²`, and the offset curve the integral of `X·Y′` from `s` to 1, where
//! `P′ = (1 − κu)·C′`. The chamfer takes the integral of `A(0) − A(u)` over `0 ≤ u ≤ 1`.

use std::f64::consts::PI;

use springrep::{
    blend::chamfer_edges,
    boolean::split,
    check,
    math::{Frame, Vec2, Vec3},
    measure::{edge_at, volume},
    profile::{NamedSegment, Profile, Segment},
    sweep::extrude,
    topo::Brep,
};

const START: Vec2 = Vec2::new(10.0, 0.0);
const MIDDLE: Vec2 = Vec2::new(10.0, 10.0);
const END: Vec2 = Vec2::new(0.0, 10.0);

/// The curve of middle weight `w` at `t` and its first two derivatives: `C = A/W` with `A` and `W`
/// quadratics, so `C′ = (A′ − W′C)/W` and `C″ = (A″ − 2W′C′ − W″C)/W`.
fn arc(w: f64, t: f64) -> [Vec2; 3] {
    let s = 1.0 - t;
    let a = START * (s * s) + MIDDLE * (2.0 * w * s * t) + END * (t * t);
    let a1 = (MIDDLE * w - START) * (2.0 * s) + (END - MIDDLE * w) * (2.0 * t);
    let a2 = (START - MIDDLE * (2.0 * w) + END) * 2.0;
    let weight = s * s + 2.0 * w * s * t + t * t;
    let w1 = 2.0 * (w - 1.0) * (s - t);
    let w2 = 4.0 * (1.0 - w);
    let c = a / weight;
    let c1 = (a1 - c * w1) / weight;
    let c2 = (a2 - c1 * (2.0 * w1) - c * w2) / weight;
    [c, c1, c2]
}

/// The offset point `C + u·N` at `t`, and `Y′` there.
fn offset(w: f64, u: f64, t: f64) -> (Vec2, f64) {
    let [c, c1, c2] = arc(w, t);
    let speed = c1.norm();
    let normal = Vec2::new(-c1.y, c1.x) / speed;
    let bend = (c1.x * c2.y - c1.y * c2.x) / speed.powi(3);
    (c + normal * u, (1.0 - bend * u) * c1.y)
}

/// The root of `g` in `[a, b]`, across which it changes sign, by bisection.
fn root(g: impl Fn(f64) -> f64, mut a: f64, mut b: f64) -> f64 {
    for _ in 0..100 {
        let m = 0.5 * (a + b);
        if (g(m) < 0.0) == (g(a) < 0.0) {
            a = m;
        } else {
            b = m;
        }
    }
    0.5 * (a + b)
}

/// The Gauss–Legendre rule of `n` points on [−1, 1]: each node a root of the Legendre polynomial
/// Pₙ, found by Newton's method from the estimate cos(π(i − ¼)/(n + ½)), its weight
/// 2 / ((1 − x²) Pₙ′(x)²) (Davis and Rabinowitz, Methods of Numerical Integration, 2nd ed., §2.7).
fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    (1..=n)
        .map(|i| {
            let mut x = (PI * (i as f64 - 0.25) / (n as f64 + 0.5)).cos();
            let mut dp = 0.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let k = k as f64;
                    (p0, p1) = (p1, ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k);
                }
                dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
                let step = p1 / dp;
                x -= step;
                if step.abs() <= 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// `f` integrated over `[a, b]` by the rule.
fn integrate(rule: &[(f64, f64)], a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let (m, h) = (0.5 * (a + b), 0.5 * (b - a));
    rule.iter().map(|&(x, k)| k * f(m + h * x)).sum::<f64>() * h
}

/// The area `A(u)` of the section left at the height `5 + u`.
fn section(rule: &[(f64, f64)], w: f64, u: f64) -> f64 {
    let s = root(
        |t| {
            let p = offset(w, u, t).0;
            p.y - 0.8 * p.x + 7.0
        },
        0.0,
        1.0,
    );
    let x = offset(w, u, s).0.x;
    0.4 * x * x
        + integrate(rule, s, 1.0, |t| {
            let (p, dy) = offset(w, u, t);
            p.x * dy
        })
}

/// What the chamfer takes from the plate of middle weight `w`.
fn chamfer_takes(w: f64) -> f64 {
    let rule = gauss_legendre(64);
    let whole = section(&rule, w, 0.0);
    integrate(&rule, 0.0, 1.0, |u| whole - section(&rule, w, u))
}

/// The plate of middle weight `w`, cut, and the chamfer on its curved top rim.
fn chamfered(w: f64) -> (Brep, Brep) {
    let curve = Segment::Bezier {
        ctrl: vec![START, MIDDLE, END],
        weights: vec![1.0, w, 1.0],
    };
    let plate = extrude(
        &Profile::outline(vec![
            NamedSegment::line(Vec2::new(0.0, -10.0), Vec2::new(10.0, -10.0), "base"),
            NamedSegment::line(Vec2::new(10.0, -10.0), START, "right"),
            NamedSegment::new(curve, "arc"),
            NamedSegment::line(END, Vec2::new(0.0, -10.0), "left"),
        ]),
        &Frame::WORLD,
        6.0,
        "p",
    )
    .unwrap();
    let (body, _) = split(&plate, Vec3::new(0.0, -7.0, 0.0), Vec3::new(-0.8, 1.0, 0.0)).unwrap();
    let mid = arc(w, 0.5)[0];
    let rim = edge_at(&body, Vec3::new(mid.x, mid.y, 6.0)).unwrap().0;
    let out = chamfer_edges(&body, &[rim], 1.0, "c").unwrap();
    (body, out)
}

// Past the cut the chamfer runs on along the curve. With the hyperbola it gave up there and ran on
// straight along the rim's end tangent instead, leaving about 0.000413 too much.
#[test]
fn a_chamfer_runs_on_along_a_rational_quadratic_rim_to_an_oblique_cut() {
    for w in [0.8, 1.0, 1.5] {
        let (body, out) = chamfered(w);
        let issues = check::check(&out);
        assert!(issues.is_empty(), "{w}: {issues:?}");
        let got = volume(&body) - volume(&out);
        let want = chamfer_takes(w);
        assert!((got - want).abs() <= 1e-7, "{w}: {got} vs {want}");
    }
}
