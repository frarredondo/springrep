//! The roots of a bar laid across a turned hub, its top a crown cut flat a little below its
//! highest line, rounded where the hub stands out of it: the crown's round to the hub, which no
//! constant section sweeps, made after the hub's round to the flat, or with it in one fillet, so
//! it runs over that round and crosses it. The part is the bar and hub of NIST's CTC-05 test
//! part, its numbers in inches, here in millimetres.
//!
//! Each result is held to the ball that touches the hub and the crown at every point of the
//! crown's round, and to a volume the test works out itself: the crossing of the rounds is the
//! material that lies under both the hub and crown with the crown's round and the hub and flat
//! with the flat's, so over each point of the plan the material stands to the lower of those two
//! tops, and what is added is integrated over the plan by adaptive Gauss–Legendre quadrature, the crown's
//! round's height over a point being the lowest of the balls of its radius that touch the hub and
//! the crown there, found by golden-section search.
use std::f64::consts::{PI, TAU};

use springrep::{
    blend::fillet,
    boolean::{difference, half_space, union},
    check,
    geom::Surface,
    math::{Frame, Vec2, Vec3},
    measure,
    mesh::{self, MeshOptions},
    profile::{NamedSegment, Profile},
    sweep::{extrude, revolve},
    topo::{Brep, EdgeId, FaceId},
};

/// An inch.
const IN: f64 = 25.4;
/// Every round's radius.
const R: f64 = 0.25 * IN;
/// The hub's radius, and the height of its top.
const HUB: f64 = 6.0 * IN;
const HUB_TOP: f64 = 5.0 * IN;
/// The flange's radius and thickness.
const FLANGE: f64 = 11.0 * IN;
const T: f64 = 1.0 * IN;
/// The crown's radius and the height of its axis, which runs along x.
const RC: f64 = 8.0 * IN;
const ZC: f64 = -5.75 * IN;
/// The height of the flat cut across the crown.
const FLAT: f64 = 2.15 * IN;
/// The bar's half width.
const W: f64 = 2.75 * IN;
/// How far each way along x the bar runs.
const ENDS: f64 = 10.375 * IN;

const HUB_FLAT: (&str, &str) = ("turn.hub", "bar.flat");
const HUB_WALL: (&str, &str) = ("turn.hub", "bar.wall");
const HUB_CROWN: (&str, &str) = ("turn.hub", "bar.crown");

fn p(x: f64, y: f64) -> Vec2 {
    Vec2::new(x, y)
}

/// The arc about `center` from `from` to `to`, anticlockwise if `ccw`.
fn arc_to(center: Vec2, from: Vec2, to: Vec2, ccw: bool, name: &str) -> NamedSegment {
    let angle = |q: Vec2| (q.y - center.y).atan2(q.x - center.x);
    let start = angle(from);
    let mut sweep = (angle(to) - start).rem_euclid(TAU);
    if !ccw {
        sweep -= TAU;
    }
    NamedSegment::arc(center, (from - center).norm(), start, sweep, name)
}

/// The height of the crown at `y`.
fn crown(y: f64) -> f64 {
    ZC + (RC * RC - y * y).sqrt()
}

/// The flange and the hub turned about z, and the bar across them along x, its top the crown
/// cut flat, its walls at y = ±W, cut off at x = ±ENDS.
fn body() -> Brep {
    let turned = Profile::outline(vec![
        NamedSegment::line(p(0.0, 0.0), p(FLANGE, 0.0), "bottom"),
        NamedSegment::line(p(FLANGE, 0.0), p(FLANGE, T), "rim"),
        NamedSegment::line(p(FLANGE, T), p(HUB, T), "top"),
        NamedSegment::line(p(HUB, T), p(HUB, HUB_TOP), "hub"),
        NamedSegment::line(p(HUB, HUB_TOP), p(0.0, HUB_TOP), "hub_top"),
        NamedSegment::line(p(0.0, HUB_TOP), p(0.0, 0.0), "axis"),
    ]);
    let plane = Frame::new(Vec3::ZERO, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    let turned = revolve(&turned, &plane, Vec3::ZERO, Vec3::Z, TAU, "turn").unwrap();
    let zw = crown(W);
    let yf = (RC * RC - (FLAT - ZC).powi(2)).sqrt();
    let bar = Profile::outline(vec![
        NamedSegment::line(p(-W, 12.0), p(W, 12.0), "base"),
        NamedSegment::line(p(W, 12.0), p(W, zw), "wall"),
        arc_to(p(0.0, ZC), p(W, zw), p(yf, FLAT), true, "crown"),
        NamedSegment::line(p(yf, FLAT), p(-yf, FLAT), "flat"),
        arc_to(p(0.0, ZC), p(-yf, FLAT), p(-W, zw), true, "crown"),
        NamedSegment::line(p(-W, zw), p(-W, 12.0), "wall"),
    ]);
    let along = Frame::new(Vec3::new(-12.0 * IN, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let bar = extrude(&bar, &along, 24.0 * IN, "bar").unwrap();
    let mut out = union(&turned, &bar).unwrap();
    for sx in [1.0, -1.0] {
        let past = half_space(
            &out,
            Vec3::new(sx * ENDS, 0.0, 0.0),
            Vec3::new(sx, 0.0, 0.0),
        );
        out = difference(&out, &past.unwrap()).unwrap();
    }
    out
}

/// Fillets of radius `R` in turn on `b`, each a list of pairs under its own feature `s<first + i>`.
fn rounded_from(mut b: Brep, first: usize, steps: &[&[(&str, &str)]]) -> Brep {
    for (i, pairs) in steps.iter().enumerate() {
        b = fillet(&b, pairs, R, &format!("s{}", first + i))
            .unwrap_or_else(|e| panic!("fillet {} of {pairs:?}: {e}", first + i));
        assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
    }
    b
}

/// Fillets of radius `R` in turn, each a list of pairs under its own feature `s<i>`.
fn rounded(steps: &[&[(&str, &str)]]) -> Brep {
    rounded_from(body(), 0, steps)
}

fn watertight(b: &Brep) -> bool {
    let opt = MeshOptions::new(0.05, 0.2);
    let mesh = mesh::tessellate(b, &opt).expect("the result meshes");
    let solid = b.solid_ids().next().expect("one solid");
    mesh::report(b, &mesh, solid).watertight()
}

/// What a ball of radius `R` touches beside the hub, where it touches a round at `q` along the
/// round's normal `n` there: the crown, a wall of the bar, or the flat, whose round is the torus
/// about the hub's axis. None where no such ball lies either side of the round.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Rides {
    Crown,
    Wall,
    Flat,
}

fn rides(q: Vec3, n: Vec3) -> Option<Rides> {
    let rho = q.x.hypot(q.y);
    if ((rho - (HUB + R)).hypot(q.z - (FLAT + R)) - R).abs() < 1e-6 {
        return Some(Rides::Flat);
    }
    for c in [q + n * R, q - n * R] {
        if (c.x.hypot(c.y) - HUB - R).abs() >= 1e-6 {
            continue;
        }
        if (c.y.hypot(c.z - ZC) - RC - R).abs() < 1e-6 {
            return Some(Rides::Crown);
        }
        if (c.y.abs() - W - R).abs() < 1e-6 {
            return Some(Rides::Wall);
        }
    }
    None
}

/// The points of a grid over the parameters of spline face `f`'s surface that fall in the face,
/// each with the surface's normal there. Only the face's own points count: its surface may run on
/// past where the face is trimmed, and how it runs on there is no part of the solid.
fn grid_on_face(b: &Brep, f: FaceId) -> Vec<(Vec3, Vec3)> {
    let s = &b.face(f).surface;
    let Surface::Nurbs(fitted) = s else {
        return Vec::new();
    };
    let ((u0, u1), (v0, v1)) = fitted.domain();
    let bb = measure::face_bbox(b, f);
    let beside = |q: Vec3| {
        let (q, lo, hi) = (q.to_array(), bb.min.to_array(), bb.max.to_array());
        (0..3).all(|k| q[k] >= lo[k] - 1e-6 && q[k] <= hi[k] + 1e-6)
    };
    let mut out = Vec::new();
    for i in 0..=64 {
        for j in 0..=8 {
            let (u, v) = (
                u0 + (u1 - u0) * i as f64 / 64.0,
                v0 + (v1 - v0) * j as f64 / 8.0,
            );
            let q = s.eval(u, v);
            if beside(q) && measure::face_at(b, q).is_some_and(|(g, d)| g == f && d <= 1e-6) {
                out.push((q, s.normal(u, v)));
            }
        }
    }
    out
}

/// The crown's round: every face of `feature` that is a spline surface, and every point of it on
/// a ball of radius `R` that touches the hub and the crown, `R` along its normal from it and `R`
/// off both their surfaces, or on the flat's round, the torus where a ball touches the hub and
/// the flat: a piece of that round next to the crown's may be fitted where the torus does not
/// hold the sections closely enough, which a platform's maths library can decide. A wall's round
/// asked for with the crown's may be fitted too, where the two are rolled as pieces of their own
/// that cross past the corner between them: every point of such a face is on a ball that touches
/// the hub and the wall. At least one point of a grid over each surface's parameters must fall in
/// its face. The rest of `feature`'s faces are the flat's round asked for with it, a torus about
/// the hub's axis, or a wall's, a cylinder beside it. Returns how many spline faces there are
/// that are no wall's round, and those that are one.
fn assert_ball_touches(b: &Brep, feature: &str) -> (usize, Vec<FaceId>) {
    let mut crowns = 0;
    let mut walls = Vec::new();
    for f in b.face_ids() {
        if !b
            .face(f)
            .names
            .iter()
            .any(|n| n.feature == feature && n.face.starts_with("round"))
        {
            continue;
        }
        let s = &b.face(f).surface;
        if !matches!(s, Surface::Nurbs(_)) {
            assert!(
                matches!(s, Surface::Torus(_) | Surface::Cylinder(_)),
                "{s:?}"
            );
            continue;
        }
        let on = grid_on_face(b, f);
        assert!(!on.is_empty(), "none of the grid's points on face {f:?}");
        let touched: Vec<Option<Rides>> = on.iter().map(|&(q, n)| rides(q, n)).collect();
        if touched.iter().all(|&r| r == Some(Rides::Wall)) {
            walls.push(f);
            continue;
        }
        crowns += 1;
        for (&(q, _), r) in on.iter().zip(&touched) {
            assert!(matches!(r, Some(Rides::Crown | Rides::Flat)), "{q:?} {r:?}");
        }
    }
    (crowns, walls)
}

/// The `n` nodes and weights of Gauss–Legendre quadrature on [−1, 1], each node by Newton steps
/// on the Legendre polynomial from the usual cosine estimate (Abramowitz and Stegun 1964, 25.4.29).
fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let mut x = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
            let mut dp = 1.0;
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

/// ∫ `f` over [`a`, `b`] by an 8-point Gauss–Legendre rule, the interval halved where the two
/// halves' sum differs from the whole's by more than `tol`, each half then held to half of it, so
/// panels gather about the kinks where one top passes below the other.
fn adaptive(f: &dyn Fn(f64) -> f64, a: f64, b: f64, tol: f64, g: &[(f64, f64)]) -> f64 {
    let rule = |a: f64, b: f64| {
        let (m, h) = (0.5 * (a + b), 0.5 * (b - a));
        g.iter().map(|&(x, w)| h * w * f(m + h * x)).sum::<f64>()
    };
    fn halve(
        rule: &dyn Fn(f64, f64) -> f64,
        a: f64,
        b: f64,
        whole: f64,
        tol: f64,
        floor: f64,
        depth: usize,
    ) -> f64 {
        let m = 0.5 * (a + b);
        let (l, r) = (rule(a, m), rule(m, b));
        if (l + r - whole).abs() <= tol || depth == 0 {
            return l + r;
        }
        // Halved no finer than a thousandth of the whole's tolerance: an integrand that is itself
        // a quadrature holds its own figures no closer, and no halving would reach past that.
        let next = (0.5 * tol).max(floor);
        halve(rule, a, m, l, next, floor, depth - 1) + halve(rule, m, b, r, next, floor, depth - 1)
    }
    halve(&rule, a, b, rule(a, b), tol, 1e-3 * tol, 30)
}

/// The least of the unimodal `f` over [`lo`, `hi`], by golden-section search (Kiefer,
/// "Sequential minimax search for a maximum", Proc. AMS 4, 1953), carried on until the bracket
/// stops shrinking.
fn least(f: &dyn Fn(f64) -> f64, lo: f64, hi: f64) -> (f64, f64) {
    let q = 0.5 * (5f64.sqrt() - 1.0);
    let (mut a, mut b) = (lo, hi);
    let (mut c, mut d) = (b - q * (b - a), a + q * (b - a));
    let (mut fc, mut fd) = (f(c), f(d));
    while b - a > 1e-15 * (1.0 + a.abs()) {
        if fc < fd {
            (b, d, fd) = (d, c, fc);
            c = b - q * (b - a);
            fc = f(c);
        } else {
            (a, c, fc) = (c, d, fd);
            d = a + q * (b - a);
            fd = f(d);
        }
        if !(c > a && d < b) {
            break;
        }
    }
    let t = 0.5 * (a + b);
    (t, f(t))
}

/// The height of the crown's round over the plan point (`x`, `y`), x < 0 < y: where the lowest of
/// the balls that touch the hub and the crown and stand over it meets the line up from it, if
/// that point lies on the ball's arc between its two contacts; else none, the round not standing
/// over the point.
fn crown_round(x: f64, y: f64) -> Option<f64> {
    let rho = HUB + R;
    let centre = |t: f64| {
        let (cx, cy) = (-rho * t.cos(), rho * t.sin());
        Vec3::new(cx, cy, ZC + ((RC + R).powi(2) - cy * cy).sqrt())
    };
    let low = |t: f64| {
        let c = centre(t);
        let d2 = (x - c.x).powi(2) + (y - c.y).powi(2);
        if d2 < R * R {
            c.z - (R * R - d2).sqrt()
        } else {
            f64::INFINITY
        }
    };
    // The balls over the point: those whose centres lie within R of it across, an arc of the
    // centres' circle about the point's angle.
    let about = y.atan2(-x);
    let r = x.hypot(y);
    let cos = (r * r + rho * rho - R * R) / (2.0 * r * rho);
    if cos >= 1.0 {
        return None;
    }
    let span = cos.max(-1.0).acos();
    let (t, z) = least(&low, about - span, about + span);
    if !z.is_finite() {
        return None;
    }
    let c = centre(t);
    let u = Vec3::new(x, y, z) - c;
    let to_hub = Vec3::new(t.cos(), -t.sin(), 0.0);
    let to_crown = Vec3::new(0.0, -c.y, ZC - c.z) * (1.0 / c.y.hypot(c.z - ZC));
    let n = to_hub.cross(to_crown);
    (to_hub.cross(u).dot(n) >= 0.0 && u.cross(to_crown).dot(n) >= 0.0).then_some(z)
}

/// The height of the flat and its round to the hub over the plan point at `rho` from the axis.
fn flat_round(rho: f64) -> f64 {
    let d = HUB + R - rho;
    if d > 0.0 && d < R {
        FLAT + R - (R * R - d * d).sqrt()
    } else {
        FLAT
    }
}

/// The plan of the bar's quarter x < 0 < y outside the hub: y from 0 to W, x from the hub out by
/// twice the round's radius, all either round can reach.
fn x_hub(y: f64) -> f64 {
    -(HUB * HUB - y * y).sqrt()
}

fn bar_plan(f: &dyn Fn(f64, f64) -> f64) -> f64 {
    let g = gauss_legendre(8);
    // Across, x = x_hub − u²: the rounds stand up the hub's side, their height growing as the
    // square root of the distance from it, which u takes out.
    let reach = (2.0 * R).sqrt();
    let across = |y: f64| {
        let xh = x_hub(y);
        let inner = |a: f64, b: f64| adaptive(&|u| 2.0 * u * f(xh - u * u, y), a, b, 1e-12, &g);
        // Split where the flat's round passes through the crown, its torus as high as the crown
        // there: the tops kink there, the lower of the two changing.
        let rise = FLAT + R - crown(y);
        if rise > 0.0 && rise < R {
            let rho = HUB + R - (R * R - rise * rise).sqrt();
            let u = (xh + (rho * rho - y * y).sqrt()).max(0.0).sqrt();
            if u > 0.0 && u < reach {
                return inner(0.0, u) + inner(u, reach);
            }
        }
        inner(0.0, reach)
    };
    // Along, split where the crown passes through the flat's plane.
    let yf = (RC * RC - (FLAT - ZC).powi(2)).sqrt();
    adaptive(&across, 0.0, yf, 1e-8, &g) + adaptive(&across, yf, W, 1e-8, &g)
}

/// What the crown's round adds over the plan point (`x`, `y`) where the flat's round was made
/// before it: from the lower of the flat's round and the crown, the top the flat's round left,
/// to the lower of the flat's round and the crown's.
fn crown_after_flat(x: f64, y: f64) -> f64 {
    let flat = flat_round(x.hypot(y));
    let top = crown_round(x, y).map_or(crown(y), |t| t.max(crown(y)));
    flat.min(top) - flat.min(crown(y))
}

/// The volume the crown's round adds after the flat's, over the plan's four quarters.
fn crown_over_flat() -> f64 {
    4.0 * bar_plan(&crown_after_flat)
}

/// The volume the flat's round adds: under the crown, which cut it.
fn flat_alone() -> f64 {
    4.0 * bar_plan(&|x, y| {
        let c = crown(y);
        flat_round(x.hypot(y)).min(c) - FLAT.min(c)
    })
}

fn assert_close(what: &str, got: f64, expected: f64) {
    // The quadrature holds its figures to 2e-9 of their own limit; the fitted rounds' volumes
    // lie within 2e-8 of them.
    assert!(
        (got - expected).abs() <= 1e-7 * expected,
        "{what}: {got} {expected}"
    );
}

#[test]
fn a_straight_root_ends_on_the_round_of_a_cylindrical_wall() {
    use springrep::{
        boolean::intersection,
        primitive::{block, cylinder},
    };
    let base = block(
        &Frame::WORLD.translated(Vec3::new(-20., -20., -3.)),
        Vec3::new(40., 40., 3.),
        "base",
    )
    .unwrap();
    let post = cylinder(&Frame::WORLD.translated(-Vec3::Z), 10., 12., "post").unwrap();
    let strip = block(
        &Frame::WORLD.translated(Vec3::new(-5., -2., -1.)),
        Vec3::new(10., 16., 12.),
        "strip",
    )
    .unwrap();
    let core = intersection(&strip, &post).unwrap();
    let root = |part: &Brep, p: [f64; 3], name: &str| {
        let edge = measure::edge_at(part, Vec3::from_array(p)).unwrap().0;
        springrep::blend::fillet_edges(part, &[edge], 1., name).unwrap()
    };
    let end = |b: &Brep| root(b, [0., 10., 0.], "end");
    let side = |b: &Brep| root(b, [5., 2., 0.], "side");
    let joined = |b: &Brep| union(&base, b).unwrap();
    let first = end(&joined(&core));
    let out = side(&first);
    let expected = intersection(&side(&joined(&strip)), &end(&joined(&post))).unwrap();
    // The side needs the same continuation past the earlier torus even
    // when a swept corner is requested. No two new rounds meet here.
    use springrep::blend::{CornerOther, Edges, FilletOptions, Radius, fillet_with};
    let edge = measure::edge_at(&first, Vec3::new(5., 2., 0.)).unwrap().0;
    let swept = fillet_with(
        &first,
        Edges::Ids(&[edge]),
        Radius::Constant(1.),
        &FilletOptions::default().corner_other(CornerOther::Sweep),
        "side",
    )
    .unwrap();
    assert!(check::check(&swept).is_empty());
    assert!((measure::volume(&swept) - measure::volume(&expected)).abs() < 1e-6);
    assert!((measure::area(&swept) - measure::area(&expected)).abs() < 1e-6);
    assert!(check::check(&out).is_empty());
    assert!((measure::volume(&out) - measure::volume(&expected)).abs() < 1e-6);
    assert!((measure::area(&out) - measure::area(&expected)).abs() < 1e-6);
}

#[test]
fn the_wall_round_runs_under_the_crown_rounded_first() {
    let base = body();
    let expected = rounded_from(base.clone(), 0, &[&[HUB_WALL], &[HUB_CROWN]]);
    let b = rounded_from(base, 0, &[&[HUB_CROWN], &[HUB_WALL]]);
    assert!(watertight(&b));
    assert_close(
        "crown then wall",
        measure::volume(&b),
        measure::volume(&expected),
    );
    assert!(assert_ball_touches(&b, "s0").0 >= 4);
}

#[test]
fn the_flat_round_runs_under_the_crown_and_wall_rounds() {
    let base = body();
    let expected = rounded_from(base.clone(), 0, &[&[HUB_WALL, HUB_CROWN, HUB_FLAT]]);
    let b = rounded_from(base, 0, &[&[HUB_WALL], &[HUB_CROWN], &[HUB_FLAT]]);
    assert!(watertight(&b));
    assert_close("flat last", measure::volume(&b), measure::volume(&expected));
}

#[test]
fn the_crown_s_round_crosses_the_flat_s_round_made_first() {
    // The flat lies a little below the crown's highest line, so the crown cut the flat's round
    // all along when that was made; the crown's round, run on over the flat, puts back what lies
    // inside both, and the two rounds crease where they cross, past the flat's edge.
    let flat = rounded(&[&[HUB_FLAT]]);
    let both = rounded_from(flat.clone(), 1, &[&[HUB_CROWN]]);
    assert!(watertight(&both));
    assert!(assert_ball_touches(&both, "s1").0 >= 4);
    let added = measure::volume(&both) - measure::volume(&flat);
    assert_close("the crown's round", added, crown_over_flat());
}

#[test]
fn the_crown_s_round_runs_over_the_walls_rounds_made_first_or_with_it() {
    // The hub's round to each wall of the bar is a cylinder standing beside the hub, and the
    // crown falls to the wall: the crown's round to the hub ends on that cylinder, where it
    // was refused, as ending on a face that is no plane. It is rolled on over the wall's round
    // and kept where it lies inside the bar or inside that round, made again whole.
    let base = body();
    for steps in [
        &[&[HUB_WALL][..], &[HUB_CROWN][..]][..],
        &[&[HUB_CROWN, HUB_WALL][..]][..],
    ] {
        let b = rounded_from(base.clone(), 0, steps);
        assert!(watertight(&b));
        let crown = format!("s{}", steps.len() - 1);
        let (crowns, fitted_walls) = assert_ball_touches(&b, &crown);
        assert!(crowns >= 4);
        // Asked for in one fillet, the two rounds are rolled as pieces that cross past the
        // corner between them, and the crown's round is one face at each of the four corners:
        // made after the walls', it is cut in two where it runs onto a wall's round.
        if steps.len() == 1 {
            assert_eq!(crowns, 4);
        }
        // A wall's round is its cylinder either way: rolled as a piece of its own, its section
        // is the same all along its edge, and it is built outright, not fitted.
        assert!(fitted_walls.is_empty(), "{fitted_walls:?}");
        // Where the crown's round, a wall's round and the hub meet, all three share one tangent
        // plane, and the crease between the two rounds starts with no angle between them. A
        // trace of it across the crown's fitted round comes to that point only to about a
        // micron. Made after the walls' or with them, the crown's round is cut along the crease
        // found from its own sections, which starts there exactly: nothing is left loose, and
        // no edge shorter than the rounds are wide is left there.
        let (vertices, edges) = b.tolerant();
        assert!(edges.is_empty(), "{edges:?}");
        assert!(vertices.is_empty(), "{vertices:?}");
        // No sliver is left on a wall's round, a cylinder far narrower than the hub or a spline
        // surface fitted to it, where the two rounds meet. At the crown round's other end, where
        // it is cut off on the flat's plane, the round, the hub and the flat meet at one corner:
        // that corner is not this test's.
        let mut on_wall_round: Vec<EdgeId> = Vec::new();
        for f in b.face_ids() {
            let cylinder =
                matches!(&b.face(f).surface, Surface::Cylinder(c) if c.radius < 0.5 * HUB);
            if cylinder || fitted_walls.contains(&f) {
                for &lp in &b.face(f).loops {
                    on_wall_round.extend(b.lp(lp).coedges.iter().map(|&c| b.coedge(c).edge));
                }
            }
        }
        assert!(!on_wall_round.is_empty());
        for e in on_wall_round {
            let x = b.edge(e);
            if let Some(c) = &x.curve {
                let at = |k: usize| c.eval(x.range.0 + (x.range.1 - x.range.0) * k as f64 / 8.0);
                let len: f64 = (0..8).map(|k| at(k).dist(at(k + 1))).sum();
                assert!(len > 1e-2, "an edge {len} long at {:?}", at(4));
            }
        }
    }
}

#[test]
fn the_crown_s_round_and_the_flat_s_in_one_fillet_cross_as_made_one_after_the_other() {
    // In one fillet the flat's round, swept, is made first and the crown's rolled over it.
    let b = body();
    let both = rounded_from(b.clone(), 0, &[&[HUB_CROWN, HUB_FLAT]]);
    assert!(watertight(&both));
    assert!(assert_ball_touches(&both, "s0").0 >= 4);
    assert_close(
        "the two rounds",
        measure::volume(&both) - measure::volume(&b),
        flat_alone() + crown_over_flat(),
    );
}
