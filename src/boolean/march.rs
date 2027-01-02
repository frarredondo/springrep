//! The general surface–surface intersector: from each seed point on both surfaces, march along
//! `n_a × n_b` with Newton refinement onto both, until the branch closes, leaves the region, or
//! reaches a point where the surfaces are tangent; then fit an intersection curve to the points.

use super::ssi::SsiCurve;
use crate::{
    Error, Result,
    ctx::Ctx,
    geom::{Curve, IntersectionCurve, Surface, UvPair, creases, distance_to, refine_across},
    geom::{refine_on_contour, refine_onto_both_near},
    math::{Aabb, Point3, Vec2, Vec3},
    numeric::solve2,
    tol,
};

/// At a cusp the two arms leave in the same spatial direction. In the
/// folded patch they leave in opposite directions along the level set
/// of the signed distance to the other surface. Start each walk there.
fn cusp_starts(
    a: &Surface,
    b: &Surface,
    p: Point3,
    uv: UvPair,
    h_max: f64,
) -> Option<[(Point3, UvPair, f64); 2]> {
    for (s, at, other, ot, rev) in [(a, uv.0, b, uv.1, false), (b, uv.1, a, uv.0, true)] {
        let Surface::Nurbs(n) = s else { continue };
        if n.u_period().is_some() || n.v_period().is_some() {
            continue;
        }
        let (_, du, dv) = s.d1(at.x, at.y);
        if du.cross(dv).norm() > f64::EPSILON.sqrt() * du.norm() * dv.norm() {
            continue;
        }
        let normal = other.normal(ot.x, ot.y);
        let dir = Vec2::new(dv.dot(normal), -du.dot(normal));
        let ((l, h), (i, j)) = n.domain();
        let scale = (dir.x / (h - l)).hypot(dir.y / (j - i));
        if scale == 0. {
            continue;
        }
        let start = |side: f64| {
            let mut step = 0.002;
            for _ in 0..16 {
                let d = dir * (side * step / scale);
                step *= 0.5;
                let q = at + d;
                if !(l..=h).contains(&q.x) || !(i..=j).contains(&q.y) {
                    continue;
                }
                let pt = s.eval(q.x, q.y);
                let hint = if rev { (ot, q) } else { (q, ot) };
                let Some((r, ruv)) = refine_onto_both_near(a, b, pt, Some(hint)) else {
                    continue;
                };
                let x = if rev { ruv.1 } else { ruv.0 };
                let error = x - q;
                if (error.x / (h - l)).hypot(error.y / (j - i)) > step
                    || r.dist(p) > h_max
                    || r.dist(p) <= tol::LINEAR
                {
                    continue;
                }
                let Some(t) = tangent(a, b, ruv) else {
                    continue;
                };
                if t.dot(r - p).abs() > MAX_TURN.cos() * r.dist(p) && joined(a, b, p, r, Some(ruv))
                {
                    return Some((r, ruv, t.dot(r - p).signum()));
                }
            }
            None
        };
        let arms = [start(-1.)?, start(1.)?];
        if (arms[0].0 - p)
            .unit_or_zero()
            .dot((arms[1].0 - p).unit_or_zero())
            > MAX_TURN.cos()
        {
            return Some(arms);
        }
    }
    None
}

/// The largest turn of the curve's tangent across one step, in radians.
const MAX_TURN: f64 = 0.1;

/// The sine of the angle between the surfaces below which a step is refined from scratch rather
/// than from the last point's parameters: where they nearly coincide, refinement from nearby
/// parameters settles anywhere along them.
const HINTED_SIN: f64 = 0.05;

/// The parameters to refine the next step from, where the surfaces cross clearly enough there.
fn hint(a: &Surface, b: &Surface, (ua, ub): UvPair) -> Option<UvPair> {
    let sin = a.normal(ua.x, ua.y).cross(b.normal(ub.x, ub.y)).norm();
    (sin >= HINTED_SIN).then_some((ua, ub))
}

fn params(a: &Surface, b: &Surface, p: Point3) -> UvPair {
    (a.project(p), b.project(p))
}

/// The walk heads out across a patch side at `q`. Where it can turn
/// parallel to that side within one step, the meeting need not be an end:
/// a second arm can run on along the side of a fillet.
fn leaves_patch(s: &Surface, uv: Vec2, q: Point3, heading: Vec3) -> bool {
    let Surface::Nurbs(n) = s else { return false };
    let ((u0, u1), (v0, v1)) = n.domain();
    let u = if uv.x - u0 < u1 - uv.x { u0 } else { u1 };
    let v = if uv.y - v0 < v1 - uv.y { v0 } else { v1 };
    let (_, du, dv) = s.d1(uv.x, uv.y);
    let across = |along: Vec3, out: Vec3| {
        let normal = along.cross(out).cross(along);
        heading.dot(normal) > MAX_TURN.sin() * normal.norm()
    };
    (n.u_period().is_none()
        && n.eval(u, uv.y).dist(q) <= tol::LINEAR
        && across(dv, if u == u0 { -du } else { du }))
        || (n.v_period().is_none()
            && n.eval(uv.x, v).dist(q) <= tol::LINEAR
            && across(du, if v == v0 { -dv } else { dv }))
}

/// Where the intersection through `p`, at parameters `uv`, meets the edge of a bounded surface's
/// parameter domain (a spline's knot range) within `reach` of `p`: on that edge's iso-curve, at the
/// point the other surface passes through, found by Newton's method along it.
fn onto_domain_edge(
    a: &Surface,
    b: &Surface,
    p: Point3,
    uv: UvPair,
    heading: Option<Vec3>,
    reach: f64,
    min_sep: f64,
) -> Option<(Point3, UvPair)> {
    for (s, other, at, other_at) in [(a, b, uv.0, uv.1), (b, a, uv.1, uv.0)] {
        let Surface::Nurbs(n) = s else { continue };
        let ((u0, u1), (v0, v1)) = n.domain();
        let (_, su, sv) = s.d1(at.x, at.y);
        for (along_u, bound) in [(true, u0), (true, u1), (false, v0), (false, v1)] {
            let (cur, speed) = if along_u {
                (at.x, su.norm())
            } else {
                (at.y, sv.norm())
            };
            if (cur - bound).abs() * speed > reach {
                continue;
            }
            let range = if along_u { (v0, v1) } else { (u0, u1) };
            let from = if along_u { at.y } else { at.x };
            let q = onto_line(s, other, other_at, (along_u, bound), from, range);
            let (ua, ub) = (a.project_near(q, uv.0), b.project_near(q, uv.1));
            if min_sep > 0.0 && uv_sep(a, ua, ub) <= min_sep {
                continue;
            }
            let on_a = a.eval(ua.x, ua.y).dist(q) <= 1e-2 * tol::LINEAR;
            let on_b = b.eval(ub.x, ub.y).dist(q) <= 1e-2 * tol::LINEAR;
            if on_a
                && on_b
                && q.dist(p) <= reach
                && heading.is_none_or(|dir| (q - p).dot(dir) >= -tol::LINEAR)
                // Beyond a final rounding step, a point on both surfaces
                // can be across a crossing: even the midpoint can lie on
                // both, but the ordered normals give opposite tangents.
                && (q.dist(p) <= 10.0 * tol::LINEAR
                    || tangent(a, b, uv)
                        .zip(tangent(a, b, (ua, ub)))
                        .is_none_or(|(u, v)| u.dot(v) >= 0.0)
                        && joined(a, b, p, q, Some(uv)))
            {
                return Some((q, (ua, ub)));
            }
        }
    }
    None
}

/// The point of `s`'s line where `u` (or `v`, where `along_u` is false) is `bound` that `other`
/// passes through: found by Newton's method along the line from its parameter `from`, within
/// `(lo, hi)`, with `other_at` the parameters on `other` to project from.
fn onto_line(
    s: &Surface,
    other: &Surface,
    other_at: Vec2,
    (along_u, bound): (bool, f64),
    from: f64,
    (lo, hi): (f64, f64),
) -> Point3 {
    let iso = |t: f64| {
        if along_u {
            s.eval(bound, t)
        } else {
            s.eval(t, bound)
        }
    };
    let gap = |t: f64| {
        let q = iso(t);
        let uo = other.project_near(q, other_at);
        (q - other.eval(uo.x, uo.y)).dot(other.normal(uo.x, uo.y))
    };
    let mut t = from;
    let h = 1e-7 * (hi - lo);
    for _ in 0..50 {
        let f = gap(t);
        if f.abs() <= 1e-3 * tol::LINEAR {
            break;
        }
        let df = (gap((t + h).min(hi)) - gap((t - h).max(lo))) / (2.0 * h);
        if df == 0.0 || !df.is_finite() {
            break;
        }
        t = (t - f / df).clamp(lo, hi);
    }
    iso(t)
}

/// Where the intersection through `p`, at parameters `uv` and heading along `t`, meets a line
/// along which a spline surface is only C⁰, ahead of `p` and within `reach` of it: the point on
/// that line the other surface passes through.
fn onto_crease(
    a: &Surface,
    b: &Surface,
    (p, uv): (Point3, UvPair),
    t: Vec3,
    reach: f64,
) -> Option<Point3> {
    for (s, other, at, other_at) in [(a, b, uv.0, uv.1), (b, a, uv.1, uv.0)] {
        let Surface::Nurbs(n) = s else { continue };
        let ((u0, u1), (v0, v1)) = n.domain();
        let (_, su, sv) = s.d1(at.x, at.y);
        let [u_lines, v_lines] = creases(s);
        let lines =
            (u_lines.into_iter().map(|l| (true, l))).chain(v_lines.into_iter().map(|l| (false, l)));
        for (along_u, (bound, c0)) in lines {
            let (cur, speed, range, from) = if along_u {
                (at.x, su.norm(), (v0, v1), at.y)
            } else {
                (at.y, sv.norm(), (u0, u1), at.x)
            };
            if !c0 || (cur - bound).abs() * speed > reach {
                continue;
            }
            let q = onto_line(s, other, other_at, (along_u, bound), from, range);
            let w = other.project_near(q, other_at);
            if other.eval(w.x, w.y).dist(q) <= 1e-2 * tol::LINEAR
                && q.dist(p) <= reach
                && (q - p).dot(t) >= -tol::LINEAR
                && (q.dist(p) <= 10.0 * tol::LINEAR || joined(a, b, p, q, Some(uv)))
            {
                return Some(q);
            }
        }
    }
    None
}

/// A short step across a slit runs almost the whole parameter interval
/// backwards, against the direction at both ends. Opposite sides can
/// also be a seam, even on a nonperiodic patch. They have the same
/// basis, so their homogeneous controls bound the gap over the whole
/// seam, including when one side's weights are scaled.
fn crosses_slit(s: &Surface, from: Vec2, to: Vec2, t: Vec3, tr: Vec3) -> bool {
    let Surface::Nurbs(n) = s else { return false };
    let (u, v) = n.domain();
    for (along, delta, (lo, hi), period) in [
        (true, to.x - from.x, u, n.u_period()),
        (false, to.y - from.y, v, n.v_period()),
    ] {
        if period.is_some() || delta.abs() <= 0.5 * (hi - lo) {
            continue;
        }
        let backward = |at: Vec2, dir: Vec3| {
            let (_, du, dv) = s.d1(at.x, at.y);
            let normal = du.cross(dv);
            let across = if along {
                dv.cross(normal)
            } else {
                normal.cross(du)
            };
            across.dot(dir) * delta < 0.
        };
        if backward(from, t) && backward(to, tr) {
            let [a, b] = [lo, hi].map(|x| n.iso_curve(along, x));
            if super::imprint::spline_gap(&a.homogeneous(), &b.homogeneous(), 0) > tol::LINEAR {
                return true;
            }
        }
    }
    false
}

/// Whether a step reverses direction in the patch or leaves its domain between two of its
/// points inside it, `(p, uv, t)` with `t` the unit direction there and `(r, ruv, sign)` with the
/// sign the walk heads by. Where the curve grazes a domain edge it can pass out and back within
/// one step, both ends and the step's midpoint inside, and the walk would carry on across where
/// there is no surface. The distance to each edge along the step is the cubic Hermite through its
/// values and its rates at the two ends, and a step is refused where that cubic falls below zero.
fn skips_in_patch(
    a: &Surface,
    b: &Surface,
    (p, uv, t): (Point3, UvPair, Vec3),
    (r, ruv, sign): (Point3, UvPair, f64),
    guard_fold: bool,
) -> bool {
    let Some(tr) = tangent(a, b, ruv) else {
        return false;
    };
    let tr = tr * sign;
    let len = p.dist(r);
    // Two regular ends can straddle a pair of folds on the same
    // patch. The two end tangents then point the same way. Check
    // the oriented section at the middle of the parameter chords:
    // if it runs back against the step, ask for a shorter step.
    // The chord is only a predictor, never a new intersection.
    if len > tol::LINEAR
        && let (Surface::Nurbs(x), Surface::Nurbs(y)) = (a, b)
        && [x, y]
            .iter()
            .all(|n| n.u_period().is_none() && n.v_period().is_none())
        && let Some(mid) = tangent(a, b, ((uv.0 + ruv.0) * 0.5, (uv.1 + ruv.1) * 0.5))
        && (mid * sign).dot(r - p) < 0.
    {
        return true;
    }
    let rates = |s: &Surface, at: Vec2, dir: Vec3| {
        let (_, su, sv) = s.d1(at.x, at.y);
        solve2(
            su.dot(su),
            su.dot(sv),
            sv.dot(su),
            sv.dot(sv),
            su.dot(dir),
            sv.dot(dir),
        )
    };
    for (s, at0, at1) in [(a, uv.0, ruv.0), (b, uv.1, ruv.1)] {
        let Surface::Nurbs(n) = s else { continue };
        let ((u0, u1), (v0, v1)) = n.domain();
        // At a fold the two partials can line up. The intersection
        // tangent may then agree with a distant arm even as the patch
        // normal turns square to it. Shorten the step before fitting
        // across that turn. A reversal of the normal alone is harmless.
        if guard_fold && len > tol::LINEAR {
            let area = |at: Vec2| {
                let (_, u, v) = s.d1(at.x, at.y);
                (u.cross(v), u.norm() * v.norm())
            };
            let (n0, scale0) = area(at0);
            let (n1, scale1) = area(at1);
            if (n0.norm() <= f64::EPSILON.sqrt() * scale0
                || n1.norm() <= f64::EPSILON.sqrt() * scale1)
                && n0.dot(n1).abs() < MAX_TURN.cos() * n0.norm() * n1.norm()
            {
                return true;
            }
        }
        if crosses_slit(s, at0, at1, t, tr) {
            return true;
        }
        if n.u_period().is_none() && n.v_period().is_none() && super::arrange::folded(s, at0) {
            // A step over two folds can have matching tangents at both
            // ends. Halve it if the intervening sheet runs backwards.
            let mid = (at0 + at1) * 0.5;
            let (_, du, dv) = s.d1(mid.x, mid.y);
            let d = at1 - at0;
            if (du * d.x + dv * d.y).dot(r - p) < 0.0 {
                return true;
            }
        }
        let (Some(d0), Some(d1)) = (rates(s, at0, t), rates(s, at1, tr)) else {
            continue;
        };
        // On a nearly folded patch two branches can point the same way in
        // space yet run opposite ways in the patch. Halve the step before
        // accepting such a turn. Compare rates in unit-square coordinates
        // so the choice of knot units on either axis does not matter.
        let rate = |d: (f64, f64)| Vec2::new(d.0 / (u1 - u0), d.1 / (v1 - v0));
        if rate(d0).dot(rate(d1)) < 0.0 {
            return true;
        }
        let along = [
            (
                s.u_period().is_none(),
                (at0.x, at1.x),
                (d0.0, d1.0),
                (u0, u1),
            ),
            (
                s.v_period().is_none(),
                (at0.y, at1.y),
                (d0.1, d1.1),
                (v0, v1),
            ),
        ];
        for (bounded, (x0, x1), (dx0, dx1), (lo, hi)) in along {
            if !bounded {
                continue;
            }
            for (g0, g1, m0, m1) in [
                (x0 - lo, x1 - lo, dx0 * len, dx1 * len),
                (hi - x0, hi - x1, -dx0 * len, -dx1 * len),
            ] {
                if g0 > 0.0 && g1 > 0.0 && hermite_min(g0, g1, m0, m1) < 0.0 {
                    return true;
                }
            }
        }
    }
    false
}

/// The least value over `[0, 1]` of the cubic with values `g0`, `g1` and slopes `m0`, `m1` at its
/// ends, from the roots of its derivative.
fn hermite_min(g0: f64, g1: f64, m0: f64, m1: f64) -> f64 {
    let c2 = 3.0 * (g1 - g0) - 2.0 * m0 - m1;
    let c3 = 2.0 * (g0 - g1) + m0 + m1;
    let at = |x: f64| g0 + x * (m0 + x * (c2 + x * c3));
    let mut least = g0.min(g1);
    // H'(x) = m0 + 2·c2·x + 3·c3·x²
    let (qa, qb, qc) = (3.0 * c3, 2.0 * c2, m0);
    let mut stationary = |x: f64| {
        if x > 0.0 && x < 1.0 {
            least = least.min(at(x));
        }
    };
    if qa.abs() <= f64::EPSILON * (qb.abs() + qc.abs()) {
        if qb != 0.0 {
            stationary(-qc / qb);
        }
    } else {
        let disc = qb * qb - 4.0 * qa * qc;
        if disc >= 0.0 {
            let q = -0.5 * (qb + qb.signum() * disc.sqrt());
            if q != 0.0 {
                stationary(qc / q);
            }
            stationary(q / qa);
        }
    }
    least
}

/// The direction of the intersection at a point of it, from its parameters on both surfaces.
fn tangent(a: &Surface, b: &Surface, (ua, ub): UvPair) -> Option<Vec3> {
    let n = a.normal(ua.x, ua.y).cross(b.normal(ub.x, ub.y));
    // Where rounding leaves the cross product of unit normals no direction: an arithmetic limit,
    // not the tangency test, which `ssi` makes with `tol::TANGENT` on the traced curve.
    (n.norm() > f64::EPSILON.sqrt()).then(|| n.unit_or_zero())
}

/// The curvature of the intersection at a point of it, from its parameters on both surfaces: the
/// curve's curvature vector `k` lies square to its tangent `t`, and its components along the two
/// unit normals are the surfaces' normal curvatures along `t`, so `k = α·n_a + β·n_b` with
/// `α + β·c = κ_a`, `α·c + β = κ_b`, `c = n_a·n_b`. Each normal curvature is `−dn/ds · t`, the
/// normal's turn along `t` by central differences, as [`crate::measure`] takes curvature. None
/// where the curve has no direction.
fn curvature(a: &Surface, b: &Surface, (ua, ub): UvPair) -> Option<f64> {
    let t = tangent(a, b, (ua, ub))?;
    let normal_curvature = |s: &Surface, uv: Vec2| -> Option<f64> {
        let (_, su, sv) = s.d1(uv.x, uv.y);
        let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let det = e * g - f * f;
        if det <= f64::EPSILON * e * g {
            return None;
        }
        let (du, dv) = (
            (g * t.dot(su) - f * t.dot(sv)) / det,
            (e * t.dot(sv) - f * t.dot(su)) / det,
        );
        let h = 1e-5 / (su * du + sv * dv).norm().max(f64::MIN_POSITIVE);
        let at = |k: f64| (uv.x + k * h * du, uv.y + k * h * dv);
        let ((u0, v0), (u1, v1)) = (at(-1.0), at(1.0));
        let ds = s.eval(u1, v1).dist(s.eval(u0, v0));
        (ds > 0.0).then(|| -(s.normal(u1, v1) - s.normal(u0, v0)).dot(t) / ds)
    };
    let (ka, kb) = (normal_curvature(a, ua)?, normal_curvature(b, ub)?);
    let c = a.normal(ua.x, ua.y).dot(b.normal(ub.x, ub.y));
    let sin2 = 1.0 - c * c;
    if sin2 <= f64::EPSILON {
        return None;
    }
    let (alpha, beta) = ((ka - c * kb) / sin2, (kb - c * ka) / sin2);
    Some(
        (alpha * alpha + beta * beta + 2.0 * alpha * beta * c)
            .max(0.0)
            .sqrt(),
    )
}

fn inside(region: &Aabb, p: Point3) -> bool {
    // A branch on the box wall can round to either side of it.
    (0..3).all(|k| p[k] >= region.min[k] - tol::LINEAR && p[k] <= region.max[k] + tol::LINEAR)
}

fn segment_distance(p: Point3, a: Point3, b: Point3) -> f64 {
    let d = b - a;
    let l2 = d.norm2();
    if l2 <= 0.0 {
        return p.dist(a);
    }
    let t = ((p - a).dot(d) / l2).clamp(0.0, 1.0);
    p.dist(a + d * t)
}

/// How much longer each step of a walk is than the last, while the curve allows it.
const STEP_GROWTH: f64 = 1.5;

fn near_polyline(p: Point3, line: &[Point3], within: f64) -> bool {
    line.windows(2)
        .any(|w| segment_distance(p, w[0], w[1]) <= within)
}

/// Whether `p`, on both surfaces, lies on the branch traced through `line`: within `within` of a
/// chord, and on the curve where it passes that chord's nearest point. Two branches can run
/// closer than a step apart, where the surfaces cross along both sides of a sliver.
fn on_branch(
    a: &Surface,
    b: &Surface,
    p: Point3,
    uv: UvPair,
    line: &[Point3],
    within: f64,
) -> bool {
    branch_match(a, b, p, uv, line, within, false)
}

// A chord is enough to avoid walking the same seed twice when
// refinement stalls. Replacing a trace needs positive evidence.
fn branch_match(
    a: &Surface,
    b: &Surface,
    p: Point3,
    uv: UvPair,
    line: &[Point3],
    within: f64,
    require_fit: bool,
) -> bool {
    line.windows(2).any(|w| {
        let d = w[1] - w[0];
        let l2 = d.norm2();
        let t = if l2 > 0.0 {
            (p - w[0]).dot(d) / l2
        } else {
            0.0
        };
        let foot = w[0] + d * t.clamp(0.0, 1.0);
        // Past a chord's end the walk saw only as far as its next step from there could reach.
        let seen = if l2 > 0.0 && (0.0..=1.0).contains(&t) {
            within
        } else {
            within.min(STEP_GROWTH * l2.sqrt() + 10.0 * tol::LINEAR)
        };
        if p.dist(foot) > seen {
            return false;
        }
        if l2 <= 0.0 {
            return !require_fit || p.dist(foot) <= tol::LINEAR;
        }
        let Some(q) = refine_across(a, b, foot, d * (1.0 / l2.sqrt())) else {
            return !require_fit || p.dist(foot) <= tol::LINEAR;
        };
        p.dist(q) <= 10.0 * tol::LINEAR || joined(a, b, p, q, Some(uv))
    })
}

/// [`on_branch`] for a walk along two sheets of the surface `s`: whether `p`, at `uv` on the two,
/// lies within `within` of a chord of `br`, with parameters near the chord's on both sheets, in
/// either order.
fn on_sheets(s: &Surface, p: Point3, uv: UvPair, br: &Branch, within: f64, min_sep: f64) -> bool {
    br.points.windows(2).enumerate().any(|(i, w)| {
        let d = w[1] - w[0];
        let l2 = d.norm2();
        let t = if l2 > 0.0 {
            ((p - w[0]).dot(d) / l2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        if p.dist(w[0] + d * t) > within {
            return false;
        }
        let (ua0, ub0) = br.uvs[i];
        let (ua1, ub1) = br.uvs[i + 1];
        let ua = ua0.lerp(ua1, t);
        let ub = ub0.lerp(ub1, t);
        let tol_a = 2.0 * uv_sep(s, ua0, ua1) + min_sep;
        let tol_b = 2.0 * uv_sep(s, ub0, ub1) + min_sep;
        (uv_sep(s, uv.0, ua) <= tol_a && uv_sep(s, uv.1, ub) <= tol_b)
            || (uv_sep(s, uv.0, ub) <= tol_b && uv_sep(s, uv.1, ua) <= tol_a)
    })
}

/// Whether the curve runs from `p` to `r` near their chord: a step whose ends are both on the
/// curve, with matching tangents, can still have jumped to another stretch of it.
fn joined(a: &Surface, b: &Surface, p: Point3, r: Point3, hints: Option<UvPair>) -> bool {
    let mid = (p + r) * 0.5;
    refine_onto_both_near(a, b, mid, hints).is_some_and(|m| m.0.dist(mid) < 0.1 * p.dist(r))
}

struct Branch {
    points: Vec<Point3>,
    uvs: Vec<UvPair>,
    closed: bool,
    /// The crossings among its two ends.
    ends: Vec<Point3>,
    /// The crossing it was traced from, when it was not found from a seed.
    from: Option<Point3>,
}

impl Branch {
    fn new(all: Vec<(Point3, UvPair)>, closed: bool, ends: Vec<Point3>) -> Branch {
        let (points, uvs) = all.into_iter().unzip();
        Branch {
            points,
            uvs,
            closed,
            ends,
            from: None,
        }
    }
}

/// Where `a` and `b` touch near `p`: the point of `a` where its normal is parallel to `b`'s, found
/// by Newton steps in `a`'s parameters from the point of `a` nearest `p`. It is a crossing of two
/// branches of the intersection only where it lies on `b` too; elsewhere it is `None`.
fn touching_point(a: &Surface, b: &Surface, p: Point3) -> Option<Point3> {
    let mut uv = a.project(p);
    let mut hint_b = b.project(p);
    for _ in 0..40 {
        let (g, j) = tilt(a, b, uv, &mut hint_b)?;
        if g.x.abs().max(g.y.abs()) <= 1e-14 {
            let q = a.eval(uv.x, uv.y);
            // Halfway to `b`: within half the tolerance of each when the gap is within it.
            let qb = b.project_near(q, hint_b);
            let q = q.lerp(b.eval(qb.x, qb.y), 0.5);
            // Measured afresh: near a surface's edge the steps above can follow a projection
            // held to that edge, whose normal is not the surface's at `q`.
            let (ua, ub) = (a.project(q), b.project(q));
            let touch = a.normal(ua.x, ua.y).cross(b.normal(ub.x, ub.y)).norm() <= tol::TANGENT;
            return (touch && distance_to(b, q) <= 0.5 * tol::LINEAR).then_some(q);
        }
        let (su, sv) = solve2(j[0].x, j[1].x, j[0].y, j[1].y, -g.x, -g.y)?;
        uv = Vec2::new(uv.x + su, uv.y + sv);
    }
    None
}

/// How far `b`'s normal tilts out of `a`'s at `a(uv)`: the sines along `a`'s two parameter
/// directions, and their derivatives along `u` and `v`. Zero where the surfaces touch.
fn tilt(a: &Surface, b: &Surface, uv: Vec2, hint_b: &mut Vec2) -> Option<(Vec2, [Vec2; 2])> {
    let at = |uv: Vec2, hint_b: &mut Vec2| {
        let (q, su, sv) = a.d1(uv.x, uv.y);
        let (lu, lv) = (su.norm(), sv.norm());
        if lu <= f64::EPSILON || lv <= f64::EPSILON {
            return None;
        }
        *hint_b = b.project_onward_at(q, *hint_b).0;
        let nb = b.normal(hint_b.x, hint_b.y);
        Some((Vec2::new(su.dot(nb) / lu, sv.dot(nb) / lv), lu, lv))
    };
    let (g, lu, lv) = at(uv, hint_b)?;
    // Steps of about a micrometre: the normals turn measurably, rounding does not.
    let (du, dv) = (1e-6 / lu, 1e-6 / lv);
    let mut hb = *hint_b;
    let (gu, ..) = at(Vec2::new(uv.x + du, uv.y), &mut hb)?;
    let mut hb = *hint_b;
    let (gv, ..) = at(Vec2::new(uv.x, uv.y + dv), &mut hb)?;
    Some((g, [(gu - g) * (1.0 / du), (gv - g) * (1.0 / dv)]))
}

/// The directions the branches through a crossing `c` leave it in, both ways along each: where
/// the surfaces touch, the gap between them is a quadratic form in the step, zero along two lines.
fn crossing_directions(a: &Surface, b: &Surface, c: Point3) -> Vec<Vec3> {
    let uv = a.project(c);
    let mut hint_b = b.project(c);
    let Some((_, j)) = tilt(a, b, uv, &mut hint_b) else {
        return Vec::new();
    };
    let (_, su, sv) = a.d1(uv.x, uv.y);
    let (lu, lv) = (su.norm(), sv.norm());
    // The tilt along each direction is that row of the gap's second derivative over its length.
    let (h11, h22) = (lu * j[0].x, lv * j[1].y);
    let h12 = 0.5 * (lu * j[1].x + lv * j[0].y);
    let disc = h12 * h12 - h11 * h22;
    if disc <= 0.0 {
        return Vec::new();
    }
    let roots = |p: f64| [(-h12 + disc.sqrt()) / p, (-h12 - disc.sqrt()) / p];
    let steps: Vec<Vec2> = if h22.abs() >= h11.abs() {
        roots(h22).map(|m| Vec2::new(1.0, m)).to_vec()
    } else {
        roots(h11).map(|m| Vec2::new(m, 1.0)).to_vec()
    };
    steps
        .into_iter()
        .filter_map(|s| (su * s.x + sv * s.y).unit())
        .flat_map(|d| [d, -d])
        .collect()
}

/// What a walk is for: a boolean's trace from seeds it found, a walk from seeds the caller solved,
/// each with its parameters, or such a walk along two sheets of one surface. Only a walk from
/// solved seeds stops at a known point ahead of it: a trace's seeds are found to the tolerance
/// alone, and its curve need not pass through them.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Walk {
    Traced,
    RetryAtFold,
    Seeded,
    Sheets,
}

impl Walk {
    fn traced(self) -> bool {
        matches!(self, Self::Traced | Self::RetryAtFold)
    }
}

/// Where a walk may stop early: whether a point of both surfaces, with its parameters on each, is
/// past where its caller has any use for the curve.
pub(crate) type Leave<'a> = Option<&'a dyn Fn(Point3, UvPair) -> bool>;

/// A walked branch of `a ∩ b` prior to curve fitting.
pub(crate) struct WalkedBranch {
    pub points: Vec<Point3>,
    pub uvs: Vec<UvPair>,
}

/// Separation between two parameter pairs on `s`, wrapping periodic parameters.
fn uv_sep(s: &Surface, a: Vec2, b: Vec2) -> f64 {
    let diff = |x: f64, y: f64, per: Option<f64>| {
        let d = x - y;
        per.map_or(d, |p| d - (d / p).round() * p)
    };
    Vec2::new(diff(a.x, b.x, s.u_period()), diff(a.y, b.y, s.v_period())).norm()
}

/// Minimum UV separation kept between the two sheets of a same-surface walk so it cannot collapse
/// onto the diagonal `ua == ub`.
fn sheet_min_sep(s: &Surface) -> f64 {
    match s {
        Surface::Nurbs(n) => {
            let ((u0, u1), (v0, v1)) = n.domain();
            1e-5 * (u1 - u0).hypot(v1 - v0).max(1.0)
        }
        _ => 1e-5,
    }
}

/// One direction of a branch from `p0`, whose parameters on the two surfaces are `uv0`, with
/// every point's parameters, and whether it closed back to `p0`. A walk that stops short of the
/// region's edge because the surfaces become tangent ends on the point where they touch, when
/// there is one: two branches cross there.
#[allow(clippy::too_many_arguments)]
fn walk(
    a: &Surface,
    b: &Surface,
    region: &Aabb,
    (p0, uv0): (Point3, UvPair),
    sign: f64,
    h_max: f64,
    known: &[Point3],
    kind: Walk,
    leave: Leave,
) -> (Vec<(Point3, UvPair)>, bool, Option<Point3>) {
    let same_surface = kind == Walk::Sheets;
    let h_min = h_max * 1e-7;
    let min_sep = if same_surface { sheet_min_sep(a) } else { 0.0 };
    let mut pts = vec![(p0, uv0)];
    let (mut p, mut uv) = (p0, uv0);
    let mut h = h_max;
    let mut travelled = 0.0;
    let mut heading = None;
    let mut start = None;
    let mut stalled = false;
    for _ in 0..20_000 {
        let Some(t) = tangent(a, b, uv) else {
            break;
        };
        let t = t * sign;
        heading = Some(t);
        let t0 = *start.get_or_insert(t);
        let from = if same_surface {
            Some(uv)
        } else {
            hint(a, b, uv)
        };
        // Where the surfaces nearly coincide the step follows the gap's zero contour on `a`
        // instead, so it never settles across a thin lens.
        // Along a spline side the prediction can leave the first patch
        // even when the intersection stays on it. The other patch can
        // carry the step in its interior. Use the same refinement for
        // the chord check and keep both parameter pairs in input order.
        let contour = |step| {
            refine_on_contour(a, b, uv, step).or_else(|| {
                if !matches!(
                    (a, b),
                    (Surface::Nurbs(_), Surface::Nurbs(_) | Surface::Cylinder(_))
                ) {
                    return None;
                }
                refine_on_contour(b, a, (uv.1, uv.0), step).map(|(q, (v, u))| (q, (u, v)))
            })
        };
        let next = |h: f64| match from {
            Some(_) => refine_onto_both_near(a, b, p + t * h, from),
            None => contour(t * h),
        };
        let linked = |r: Point3| match from {
            Some(_) => joined(a, b, p, r, from),
            None => {
                contour((r - p) * 0.5).is_some_and(|m| m.0.dist(p.lerp(r, 0.5)) < 0.1 * p.dist(r))
            }
        };
        // The tangents compared at a step's two ends say nothing where the curve turns a whole
        // wiggle and back between them, as a section of a closely twisted sheet does: the step
        // lands a wiggle on, every check met. The curve turns by about `κ·s` over a step of
        // length `s`, so the curvature here holds each step to the turn allowed too. Where the
        // curve turns smoothly the two agree, and the steps are the ones the ends allow.
        let kappa = curvature(a, b, uv).unwrap_or(0.0);
        let mut accepted = None;
        // A known point of both surfaces just ahead is not stepped past: where the surfaces touch
        // the curve there is settled only to a few millionths, and a step over it misses it by
        // more. The step stops at it, and lands on it where it is joined to `p`.
        let on_both = |k: Point3| {
            let kuv = (a.project_near(k, uv.0), b.project_near(k, uv.1));
            let off = a
                .eval(kuv.0.x, kuv.0.y)
                .dist(k)
                .max(b.eval(kuv.1.x, kuv.1.y).dist(k));
            (off <= tol::LINEAR).then_some(kuv)
        };
        let ahead_known = known
            .iter()
            .copied()
            .filter(|&k| {
                let along = (k - p).dot(t);
                along > tol::LINEAR && along < h && ((k - p) - t * along).norm() < 0.25 * along
            })
            .min_by(|x, y| (*x - p).dot(t).total_cmp(&(*y - p).dot(t)));
        // At a tangent end the gap along the domain edge can be
        // quadratic. Solving for it after stalling loses the position
        // of an already known meeting. Keep that meeting when the
        // branch leads to it and it lies on the bounded edge itself.
        if kind.traced()
            && let Some(q) = ahead_known
            && let Some((ua, ub)) = on_both(q)
            && a.normal(ua.x, ua.y).cross(b.normal(ub.x, ub.y)).norm() <= tol::TANGENT
            && kappa * p.dist(q) <= MAX_TURN
            && (leaves_patch(a, ua, q, t) || leaves_patch(b, ub, q, t))
            && linked(q)
        {
            pts.push((q, (ua, ub)));
            return (pts, false, None);
        }
        // At a cylinder–spline saddle the walk can change arms without turning
        // more than one step allows. The first seed may be on an arm,
        // just short of the crossing. Solve from there, then check
        // that the nearest known point is itself a saddle and leads
        // to the same stationary point.
        if kind.traced()
            && matches!(
                (a, b),
                (Surface::Cylinder(_), Surface::Nurbs(_))
                    | (Surface::Nurbs(_), Surface::Cylinder(_))
            )
            && let Some(q) = ahead_known
            && on_both(q).is_some()
            && let Some(r) = touching_point(a, b, q).or_else(|| touching_point(b, a, q))
            && let Some(reach) = super::contact::crossing_reach(a, b, r)
            && r.dist(q) <= reach
            && let Some(k) = known
                .iter()
                .copied()
                .min_by(|x, y| x.dist(r).total_cmp(&y.dist(r)))
            && (tol::LINEAR..h).contains(&(k - p).dot(t))
            && (k - p).dot(t) > MAX_TURN.cos() * p.dist(k)
            && kappa * p.dist(k) <= MAX_TURN
            && let Some(kuv) = on_both(k)
            && super::contact::crossing_on_patch(a, b, k, kuv)
            && let Some(center) = touching_point(a, b, k).or_else(|| touching_point(b, a, k))
            && center.dist(r) <= tol::LINEAR
            && linked(k)
        {
            pts.push((k, kuv));
            return (pts, false, Some(k));
        }
        if let Some(k) = ahead_known.filter(|_| !kind.traced()) {
            h = h.min((k - p).dot(t));
            if let Some(kuv) = on_both(k)
                && tangent(a, b, kuv).is_none_or(|tr| (tr * sign).dot(t) > MAX_TURN.cos())
                && linked(k)
            {
                accepted = Some((k, kuv));
            }
        }
        // The region can be much wider than the turn at the tip of
        // a hyperbola. Scale the step to the radius there so a walk
        // can obey MAX_TURN without stalling at a false crossing.
        let h_min = if kind.traced()
            && matches!((a, b), (Surface::Nurbs(_), Surface::Nurbs(_)))
            && kappa * h_min > 0.25 * MAX_TURN
            && kappa.is_finite()
        {
            h = h.min(0.75 * MAX_TURN / kappa);
            0.25 * MAX_TURN / kappa
        } else {
            h_min
        };
        while accepted.is_none() && h >= h_min {
            if let Some((r, ruv)) = next(h) {
                if same_surface && uv_sep(a, ruv.0, ruv.1) <= min_sep {
                    h *= 0.5;
                    continue;
                }
                let step = r.dist(p);
                let turn_ok = kappa * step <= MAX_TURN
                    && tangent(a, b, ruv).is_some_and(|tr| (tr * sign).dot(t) > MAX_TURN.cos());
                // Refinement can land behind `p` on the same curve, or on another branch; a step
                // must go the way the tangent points, or the walk can shuttle between two points.
                let ahead = (r - p).dot(t) > 0.5 * step;
                if step > 0.3 * h
                    && step < 1.7 * h
                    && turn_ok
                    && ahead
                    && linked(r)
                    && !skips_in_patch(a, b, (p, uv, t), (r, ruv, sign), kind == Walk::RetryAtFold)
                {
                    accepted = Some((r, ruv));
                    break;
                }
            }
            h *= 0.5;
        }
        let Some((r, ruv)) = accepted else {
            stalled = true;
            break;
        };
        travelled += r.dist(p);
        let gap = r.dist(p0);
        let mut reach = h_max;
        // Across a thin lens the other branch passes within a step of `p0` running the other way;
        // the walk closes only arriving the way it left, or it skips the tip between them.
        let arriving = tangent(a, b, ruv).is_some_and(|tr| (tr * sign).dot(t0) > 0.0);
        if travelled > 3.0 * h && gap < 1.5 * h && (p0 - p).dot(t) > 0.0 && arriving {
            // The first step shows how tightly the curve turns at `p0`: closing across a gap much
            // wider than it can skip a fold there, so the walk closes in on `p0` in steps first.
            let first = pts.get(1).map_or(f64::INFINITY, |q| q.0.dist(p0));
            let close_hint = if same_surface {
                Some(ruv)
            } else {
                hint(a, b, ruv)
            };
            if gap <= 2.0 * first
                && joined(a, b, r, p0, close_hint)
                && !crosses_slit(a, uv.0, uv0.0, t, t0)
                && !crosses_slit(b, uv.1, uv0.1, t, t0)
            {
                if gap > tol::LINEAR {
                    pts.push((r, ruv));
                }
                return (pts, true, None);
            }
            reach = 0.5 * gap;
        }
        pts.push((r, ruv));
        (p, uv) = (r, ruv);
        if !inside(region, r) || leave.is_some_and(|f| f(r, ruv)) {
            return (pts, false, None);
        }
        h = (h * STEP_GROWTH).min(reach);
    }
    // A walk the edge of a bounded surface's parameters stops ends on that edge exactly, where the
    // vertex its face's boundary meets the other surface at lies: its last point, as close as the
    // shortest step got, can miss that vertex by more than the tolerance.
    let edge_reach = if stalled {
        (0.05 * h_max).max(10.0 * tol::LINEAR)
    } else {
        (10.0 * h_min).max(10.0 * tol::LINEAR)
    };
    if pts.len() > 1
        && let Some(q) = onto_domain_edge(a, b, p, uv, heading, edge_reach, min_sep)
    {
        without_approach(&mut pts, q.0);
        if pts.len() > 1 && pts[pts.len() - 1].0.dist(q.0) <= tol::LINEAR {
            pts.pop();
        }
        pts.push(q);
        return (pts, false, None);
    }
    if same_surface {
        return (pts, false, None);
    }
    let end = touching_point(a, b, p)
        .filter(|&q| q.dist(p) <= h_max && heading.is_none_or(|t| (q - p).dot(t) >= -tol::LINEAR));
    // A known point of both surfaces in the band where they were found to touch is that
    // touching, exactly: the search finds a touching of high order only to a few millionths.
    let onto = heading.and_then(|t| stalled_onto(a, b, p, uv, t, h_max, known));
    let end = match (end, onto) {
        (Some(q), Some(k)) if same_crossing(a, b, q, k, h_max) => Some(k),
        (end, _) => end,
    };
    // A walk that stalls beside a fold of either sheet, where no edge of a surface's parameters and
    // no touching stops it, has come to where the curve turns back on itself: a cusp, where the
    // other surface crosses the line along which the sheet folds back (a swept sheet's edge of
    // regression), and every step ahead refines back onto the point. The branch leaving the point
    // the other way stalls there too: the point ends both, as a crossing does, and becomes their
    // vertex.
    let at_fold = super::arrange::folded(a, uv.0) || super::arrange::folded(b, uv.1);

    // Where the curve instead comes round a tip there, too sharp to step round, and runs back along
    // the fold's other flank, the two flanks meet at the tip itself. A walk that starts on the tip
    // has nowhere to go.
    if kind.traced()
        && stalled
        && at_fold
        && end.is_none()
        && onto.is_none()
        && let Some((flanks, tip)) = fold_tip(a, b, (p, uv), h_max)
    {
        if pts.len() == 1 && p.dist(tip.at.0) <= tol::LINEAR {
            return (pts, false, None);
        }
        let side = &tip.flanks[flanks.flank(&tip, uv)];
        let short = p.dist(tip.at.0) - tol::LINEAR;
        let rest = side.iter().filter(|x| {
            let d = x.0.dist(tip.at.0);
            d > tol::LINEAR && d < short
        });
        pts.extend(rest.rev());
        if p.dist(tip.at.0) <= tol::LINEAR {
            pts.pop();
        }
        pts.push(tip.at);
        return (pts, false, Some(tip.at.0));
    }
    let end = end.or((stalled && at_fold && onto.is_none() && pts.len() > 1).then_some(p));
    // A trace that stalls at a line along which a spline surface creases, where the surface's
    // normal turns, and the curve's tangent with it, by more than a step may, ends on the line
    // where the other surface meets it. The branch on the line's far side stalls there too, and the
    // point ends both as a crossing does: their vertex, up to which each is fitted smooth. The
    // steps that shrank toward the line say no more of the curve than those toward an edge.
    let crease = heading
        .filter(|_| kind.traced() && stalled && end.is_none() && onto.is_none())
        .and_then(|t| onto_crease(a, b, (p, uv), t, edge_reach));
    if let Some(q) = crease {
        without_approach(&mut pts, q);
        pts.push((q, (a.project_near(q, uv.0), b.project_near(q, uv.1))));
        return (pts, false, Some(q));
    }
    // The branch ends on the crossing itself, which becomes a vertex: a last point a hair from it
    // could miss the vertex by more than the tolerance once fitted.
    if let Some(q) = end {
        if q.dist(p) <= tol::LINEAR && pts.len() > 1 {
            pts.pop();
        }
        pts.push((q, (a.project_near(q, uv.0), b.project_near(q, uv.1))));
    } else if let Some(q) = onto {
        // Where the surfaces still cross at the stall, the steps that shrank toward it are the
        // approach to `q`, not a band the two share.
        let sin = a
            .normal(uv.0.x, uv.0.y)
            .cross(b.normal(uv.1.x, uv.1.y))
            .norm();
        if sin > tol::TANGENT {
            without_approach(&mut pts, q);
        }
        pts.push((q, params(a, b, q)));
    }
    (pts, false, end)
}

/// Drops the last points of a walk that ended on the edge of a spline's parameters at `q`, and lie
/// too near it to say which way the curve runs there. Where a step cannot be taken the walk
/// halves it and tries again, so toward the edge its steps shrink a thousandfold and more before
/// it stops, each one a point, the last a tolerance from the end.
/// A point is on both surfaces to a hundredth of the tolerance, so two of them a length `l`
/// apart give the curve's direction between them to that over `l`: nearer than a hundredth of
/// [`tol::RESOLVED`] that is worse than [`tol::TANGENT`], the fitted curve turns between them by
/// their rounding, and whatever reads it there (a mesh's samples, a rolling ball's path along
/// the edge) reads noise. The points farther off stay, with the shape they carry.
///
/// A walk that stops where its surfaces touch keeps every point: in the band about the touching,
/// where the two lie within the tolerance of each other, a point of the fit is as near both
/// wherever it lies, and only the walk's own points say where the curve runs through it.
///
/// A walk that stalls short of a known point of both surfaces, where they still cross, loses its
/// last points the same way: as the surfaces close on tangency a point found on both to a
/// hundredth of the tolerance lies anywhere across a band that hundredth over the sine of their
/// angle wide, microns where the sine is millionths, and the walk's last steps wander over it.
fn without_approach(pts: &mut Vec<(Point3, UvPair)>, q: Point3) {
    while pts.len() > 2 && pts[pts.len() - 1].0.dist(q) < 1e-2 * tol::RESOLVED {
        pts.pop();
    }
}

/// The known point of both surfaces a walk stalled at `p`, heading along `t`, was on its way to:
/// one where they are tangent, which is why it stalled, ahead of `p` within a step, with the
/// chord to it on both surfaces. Where the surfaces touch to a high order no walk reaches the
/// point and no tangency search finds it to the tolerance, but the faces' edges that cross
/// there do; of several such points the farthest, since the curve runs through the nearer.
fn stalled_onto(
    a: &Surface,
    b: &Surface,
    p: Point3,
    uv: UvPair,
    t: Vec3,
    h_max: f64,
    known: &[Point3],
) -> Option<Point3> {
    let on_both = |x: Point3| {
        let (ua, ub) = (a.project_near(x, uv.0), b.project_near(x, uv.1));
        a.eval(ua.x, ua.y).dist(x).max(b.eval(ub.x, ub.y).dist(x))
    };
    known
        .iter()
        .copied()
        .filter(|&q| {
            let along = (q - p).dot(t);
            along > tol::LINEAR && q.dist(p) <= h_max && on_both(q) <= tol::LINEAR
        })
        .filter(|&q| {
            let (ua, ub) = (a.project_near(q, uv.0), b.project_near(q, uv.1));
            a.normal(ua.x, ua.y).cross(b.normal(ub.x, ub.y)).norm() <= tol::TANGENT
                || super::arrange::folded(a, ua)
                || super::arrange::folded(b, ub)
        })
        // Not at even parts of the chord alone: the turns of a twisted sheet pass it evenly spaced.
        .filter(|&q| {
            let parts = [0.25, 0.382, 0.5, 0.618, 0.75];
            parts
                .iter()
                .all(|&f| on_both(p.lerp(q, f)) <= 0.5 * tol::LINEAR)
        })
        .max_by(|x, y| (*x - p).dot(t).total_cmp(&(*y - p).dot(t)))
}

/// Whether surface `s` comes to a sharp point at `uv`: a line of `u` drawn to a point there,
/// along which its normal turns, as at a cone's apex or where a turned curve meets the axis at an
/// angle. Where the curve meets the axis square, as at a sphere's pole, the normal is the axis
/// all along the line, and the surface is smooth.
fn sharp(s: &Surface, uv: Vec2) -> bool {
    s.line_is_point(uv, false)
        && (1..4).any(|k| {
            let u = uv.x + std::f64::consts::FRAC_PI_2 * k as f64;
            s.normal(uv.x, uv.y).cross(s.normal(u, uv.y)).norm() > tol::TANGENT
        })
}

/// The intersection of `a` and `b` followed in the parameters of the one of them that folds, where
/// it stays regular however sharply the curve turns in space: along a fold's two flanks it runs out
/// and back with a tip between them that can be far narrower than the tolerance, and a step taken
/// in space lands on either flank.
struct Flanks<'a> {
    sheet: &'a Surface,
    other: &'a Surface,
    /// Whether the sheet is `b`.
    swapped: bool,
    sides: (Vec2, Vec2),
}

/// A tip of the intersection at a fold, and its two flanks: points of each out from the tip.
struct Tip {
    at: (Point3, UvPair),
    flanks: [Vec<(Point3, UvPair)>; 2],
}

impl<'a> Flanks<'a> {
    fn at(a: &'a Surface, b: &'a Surface, uv: UvPair) -> Option<Self> {
        [(a, b, uv.0, false), (b, a, uv.1, true)]
            .into_iter()
            .find_map(|(sheet, other, at, swapped)| {
                let Surface::Nurbs(n) = sheet else {
                    return None;
                };
                let ((u0, u1), (v0, v1)) = n.domain();
                super::arrange::folded(sheet, at).then_some(Flanks {
                    sheet,
                    other,
                    swapped,
                    sides: (Vec2::new(u0, v0), Vec2::new(u1 - u0, v1 - v0)),
                })
            })
    }

    /// `uv` with the sheet's parameters first, or back in the order of `a` and `b`.
    fn order(&self, (x, y): UvPair) -> UvPair {
        if self.swapped { (y, x) } else { (x, y) }
    }

    /// From `x` to `y` in the sheet's parameters, each over the length of its range.
    fn apart(&self, x: UvPair, y: UvPair) -> Vec2 {
        let d = self.order(y).0 - self.order(x).0;
        let turns = |d: f64, per: Option<f64>| per.map_or(d, |p| d - (d / p).round() * p);
        Vec2::new(
            turns(d.x, self.sheet.u_period()) / self.sides.1.x,
            turns(d.y, self.sheet.v_period()) / self.sides.1.y,
        )
    }

    /// Whether the point with parameters `uv` lies on the branch `br`: whether it is beside the
    /// chord of `br` nearest it in the sheet's parameters, and the intersection, followed toward it
    /// from that chord's nearer end, comes to it within the chord's length. Followed farther, one
    /// flank of a fold leads round its tip onto the other.
    fn on_branch(&self, uv: UvPair, br: &Branch) -> bool {
        let n = br.uvs.len();
        let feet = (0..if br.closed { n } else { n - 1 }).map(|i| {
            let (x, y) = (br.uvs[i], br.uvs[(i + 1) % n]);
            let (d, e) = (self.apart(x, y), self.apart(x, uv));
            let t = (e.dot(d) / d.dot(d).max(f64::MIN_POSITIVE)).clamp(0.0, 1.0);
            ((e - d * t).norm(), if t < 0.5 { x } else { y }, d.norm())
        });
        let Some((off, mut at, chord)) = feet.min_by(|x, y| x.0.total_cmp(&y.0)) else {
            return false;
        };
        if off > 0.25 * chord {
            return false;
        }
        let mut left = chord;
        while left > 0.0 {
            let gap = self.apart(at, uv);
            if gap.norm() <= 1e-9 {
                return true;
            }
            let way = self.way(at).0;
            let way = Vec2::new(way.x / self.sides.1.x, way.y / self.sides.1.y);
            let t = gap.dot(way) / way.dot(way);
            // No farther at once than a part of the chord, along which the curve can bend.
            let most = 0.25 * chord / way.norm();
            let t = t.clamp(-most, most);
            left -= (t.abs() * way.norm()).max(0.01 * chord);
            match self.on(at, t) {
                Some(q) => at = q.1,
                None => return false,
            }
        }
        false
    }

    /// The way the intersection runs in the sheet's parameters, and in space.
    fn way(&self, uv: UvPair) -> (Vec2, Vec3) {
        let (w, o) = self.order(uv);
        let (_, du, dv) = self.sheet.d1(w.x, w.y);
        let n = self.other.normal(o.x, o.y);
        let d = Vec2::new(dv.dot(n), -du.dot(n));
        (d, du * d.x + dv * d.y)
    }

    /// The point `t` times [`Flanks::way`] on from `uv`, settled onto the other surface across the
    /// way in the sheet's parameters. None past the edge of them.
    fn on(&self, uv: UvPair, t: f64) -> Option<(Point3, UvPair)> {
        let (lo, size) = self.sides;
        let (w, mut o) = self.order(uv);
        let mut w = w + self.way(uv).0 * t;
        for _ in 0..16 {
            let wrap =
                |x: f64, lo: f64, per: Option<f64>| per.map_or(x, |p| lo + (x - lo).rem_euclid(p));
            w.x = wrap(w.x, lo.x, self.sheet.u_period());
            w.y = wrap(w.y, lo.y, self.sheet.v_period());
            let (x, y) = ((w.x - lo.x) / size.x, (w.y - lo.y) / size.y);
            if !(0.0..=1.0).contains(&x) || !(0.0..=1.0).contains(&y) {
                return None;
            }
            let (q, du, dv) = self.sheet.d1(w.x, w.y);
            let (foot, qo, n) = self.other.project_onward_at(q, o);
            o = foot;
            let gap = (q - qo).dot(n);
            if gap.abs() <= (1e-6 * tol::LINEAR).max(tol::rounding(q)) {
                return (q.dist(qo) <= 1e-3 * tol::LINEAR).then(|| (q, self.order((w, o))));
            }
            let g = Vec2::new(du.dot(n) * size.x, dv.dot(n) * size.y);
            let k = gap / g.dot(g);
            if !k.is_finite() {
                return None;
            }
            w = w - Vec2::new(g.x * size.x, g.y * size.y) * k;
        }
        None
    }

    /// Points from `from` out to `reach` from it, on the side `sign` of it, by steps of `h` in
    /// space that grow with the distance.
    fn out(
        &self,
        from: (Point3, UvPair),
        sign: f64,
        h: f64,
        reach: f64,
    ) -> Option<Vec<(Point3, UvPair)>> {
        let mut pts = Vec::new();
        let (mut at, mut last) = (from, f64::INFINITY);
        for _ in 0..200 {
            let d = at.0.dist(from.0);
            if d >= reach {
                return Some(pts);
            }
            // At a cusp the speed in space falls to nothing; the steps in the parameters do not
            // grow past that without end.
            let t = (h.max(0.5 * d) / self.way(at.1).1.norm()).min(2.0 * last);
            if !t.is_finite() {
                return None;
            }
            at = self.on(at.1, sign * t)?;
            last = t;
            pts.push(at);
        }
        None
    }

    /// The tip within a tenth of `reach` of `p`, where both flanks run that far out from it. A
    /// curve that runs on past `p`, however sharply it bends there, has none.
    fn tip(&self, p: (Point3, UvPair), h: f64, reach: f64) -> Option<Tip> {
        let ends = |p| Some([self.out(p, -1.0, h, reach)?, self.out(p, 1.0, h, reach)?]);
        let [back, on] = ends(p)?;
        let far = [&back, &on].map(|side| (side[side.len() - 1].0 - p.0).unit_or_zero());
        if far[0].dot(far[1]) < 0.5 {
            return None;
        }
        // Along the axis between the flanks the curve runs in on one and out on the other.
        let axis = far[0] + far[1];
        let outward = |uv: UvPair| self.way(uv).1.dot(axis) > 0.0;
        let run: Vec<UvPair> = (back.iter().rev().chain([&p]).chain(&on))
            .map(|x| x.1)
            .collect();
        let turn = run.windows(2).find(|w| !outward(w[0]) && outward(w[1]))?;
        let mut at = (
            self.sheet
                .eval(self.order(turn[0]).0.x, self.order(turn[0]).0.y),
            turn[0],
        );
        let way = self.way(turn[0]).0;
        let way = Vec2::new(way.x / self.sides.1.x, way.y / self.sides.1.y);
        let mut t = self.apart(turn[0], turn[1]).norm() / way.norm();
        for _ in 0..60 {
            t *= 0.5;
            if let Some(q) = self.on(at.1, t)
                && !outward(q.1)
            {
                at = q;
            }
        }
        (at.0.dist(p.0) <= 0.1 * reach).then_some(())?;
        Some(Tip {
            at,
            flanks: ends(at)?,
        })
    }

    /// Which flank of `tip` the point with parameters `uv`, near the tip on one of them, is on.
    fn flank(&self, tip: &Tip, uv: UvPair) -> usize {
        let near = |side: &Vec<(Point3, UvPair)>| {
            let gap = |x: &(Point3, UvPair)| self.apart(x.1, uv).norm();
            side.iter().map(gap).fold(f64::INFINITY, f64::min)
        };
        usize::from(near(&tip.flanks[1]) < near(&tip.flanks[0]))
    }
}

/// The tip at a fold that `p`, a point where a walk ended, is at or beside. Where the surfaces
/// touch at `p` branches cross there instead.
fn fold_tip<'a>(
    a: &'a Surface,
    b: &'a Surface,
    p: (Point3, UvPair),
    h_max: f64,
) -> Option<(Flanks<'a>, Tip)> {
    let (na, nb) = (a.normal(p.1.0.x, p.1.0.y), b.normal(p.1.1.x, p.1.1.y));
    if na.cross(nb).norm() <= tol::TANGENT {
        return None;
    }
    let flanks = Flanks::at(a, b, p.1)?;
    let tip = flanks.tip(p, 1e-7 * h_max, 1e-3 * h_max)?;
    Some((flanks, tip))
}

#[allow(clippy::too_many_arguments)]
fn branch(
    a: &Surface,
    b: &Surface,
    region: &Aabb,
    p0: (Point3, UvPair),
    h_max: f64,
    known: &[Point3],
    crossings: &mut Vec<Point3>,
    kind: Walk,
    leave: Leave,
) -> Branch {
    // A loop back to a seed where a surface comes to a sharp point has a corner there, which a
    // closed fit would round off: the branch starts and ends at the seed instead.
    let tip = sharp(a, p0.1.0) || sharp(b, p0.1.1);
    let (mut fwd, closed, end) = walk(a, b, region, p0, 1.0, h_max, known, kind, leave);
    crossings.extend(end);
    if closed {
        if tip {
            fwd.push(p0);
        }
        return Branch::new(fwd, closed && !tip, Vec::new());
    }
    let (mut back, back_closed, back_end) = walk(a, b, region, p0, -1.0, h_max, known, kind, leave);
    crossings.extend(back_end);
    if back_closed && tip {
        back.push(p0);
        return Branch::new(back, false, Vec::new());
    }
    let mut all: Vec<(Point3, UvPair)> = back.into_iter().skip(1).rev().collect();
    all.extend(fwd);
    Branch::new(all, false, end.into_iter().chain(back_end).collect())
}

/// `p` with its parameters on both surfaces, where it lies within the tolerance of both.
fn on_both(a: &Surface, b: &Surface, p: Point3, hint: Option<UvPair>) -> Option<(Point3, UvPair)> {
    let uv = match hint {
        Some((ha, hb)) => (a.project_near(p, ha), b.project_near(p, hb)),
        None => params(a, b, p),
    };
    let near = |s: &Surface, w: Vec2| s.eval(w.x, w.y).dist(p) <= tol::LINEAR;
    (near(a, uv.0) && near(b, uv.1)).then_some((p, uv))
}

/// Where a seed settles on both surfaces before [`trace`] walks from it.
pub(super) fn settled(a: &Surface, b: &Surface, seed: Point3) -> Option<Point3> {
    settled_near(a, b, seed, None).map(|x| x.0)
}

/// A seed already on both to the tolerance, as an edge's meeting with the other face is, starts a
/// branch where Newton's steps cannot settle it closer: beside a bounded surface's edge, where its
/// nearest point stalls on the boundary, or where the surfaces cross at so shallow an angle that
/// the steps wander along the band they share.
fn settled_near(
    a: &Surface,
    b: &Surface,
    seed: Point3,
    hint: Option<UvPair>,
) -> Option<(Point3, UvPair)> {
    refine_onto_both_near(a, b, seed, hint).or_else(|| on_both(a, b, seed, hint))
}

fn ring_patch(a: &Surface, b: &Surface) -> bool {
    matches!(
        (a, b),
        (Surface::Torus(t), Surface::Nurbs(_))
            | (Surface::Nurbs(_), Surface::Torus(t)) if t.major > t.minor
    )
}

fn max_step(region: &Aabb) -> f64 {
    (region.diagonal() / 40.).max(1e-6)
}

/// What a trace finds.
#[derive(Clone, Debug, Default)]
pub(crate) struct Found {
    pub curves: Vec<SsiCurve>,
    /// Where branches cross because the surfaces touch there.
    pub points: Vec<Point3>,
    /// The branches walked that no curve fits, each with why, the first met first.
    pub lost: Vec<Lost>,
}

/// A branch that was walked and that no curve fits.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Lost {
    pub points: Vec<Point3>,
    pub why: Error,
}

/// Every branch of `a ∩ b` through the seeds, within `region`, and the points where branches
/// cross because the surfaces touch there. The first branch that no curve fits is an error.
///
/// It polls `ctx` before each seed, each crossing and each fit of the branches.
#[cfg(test)]
pub(crate) fn trace(
    ctx: &Ctx,
    a: &Surface,
    b: &Surface,
    region: &Aabb,
    seeds: &[Point3],
) -> Result<(Vec<SsiCurve>, Vec<Point3>)> {
    let mut found = trace_all(ctx, a, b, region, seeds)?;
    if !found.lost.is_empty() {
        return Err(found.lost.swap_remove(0).why);
    }
    Ok((found.curves, found.points))
}

/// Every branch of `a ∩ b` through the seeds, as [`trace`] finds them, those that no curve fits
/// told apart from the rest rather than ending the trace.
pub(super) fn trace_all(
    ctx: &Ctx,
    a: &Surface,
    b: &Surface,
    region: &Aabb,
    seeds: &[Point3],
) -> Result<Found> {
    trace_from(ctx, a, b, region, seeds, None)
}

fn trace_from(
    ctx: &Ctx,
    a: &Surface,
    b: &Surface,
    region: &Aabb,
    seeds: &[Point3],
    prior: Option<(&[Branch], &[Point3])>,
) -> Result<Found> {
    let seeded: Vec<(Point3, Option<UvPair>)> = seeds.iter().map(|&p| (p, None)).collect();
    let (mut branches, mut crossings) =
        walk_branches(ctx, a, b, region, &seeded, seeds, Walk::Traced, None)?;
    let mut retry = matches!(
        (a, b),
        (Surface::Nurbs(_), Surface::Torus(_)) | (Surface::Torus(_), Surface::Nurbs(_))
    );
    let mut lost: Vec<Lost> = Vec::new();
    // A crossing found where the walk stalls in a band the surfaces share within the tolerance can
    // lie off the curve the walk was on, so no curve fits through both; the branch then ends where
    // the walk stopped, as it would have without the crossing.
    let mut fits: Vec<SsiCurve> = Vec::new();
    loop {
        ctx.poll()?;
        match fit_branches(a, b, &branches, &mut fits) {
            Ok(()) => {
                if let Some((previous, junctions)) = prior {
                    // Passing near a junction on a single arm does
                    // not preserve the crossing of two branches.
                    for &p in junctions {
                        ctx.poll()?;
                        if !crossings
                            .iter()
                            .any(|&q| same_crossing(a, b, p, q, max_step(region)))
                        {
                            return Err(Error::Numerical(
                                "retrace missed an intersection crossing".into(),
                            ));
                        }
                    }
                    // A fold may send the two walks along different
                    // arms. Require all samples of the earlier trace,
                    // including seeds it counted as already seen.
                    let within = 0.25 * max_step(region);
                    let covers = |p, (u, v)| {
                        branches
                            .iter()
                            .any(|r| branch_match(a, b, p, (v, u), &r.points, within, true))
                    };
                    for r in previous {
                        ctx.poll()?;
                        if !r.points.iter().zip(&r.uvs).all(|(&p, &uv)| covers(p, uv)) {
                            return Err(Error::Numerical(
                                "retrace missed an intersection branch".into(),
                            ));
                        }
                    }
                    for &s in seeds {
                        ctx.poll()?;
                        if let Some((p, uv)) =
                            refine_onto_both_near(b, a, s, None).or_else(|| on_both(b, a, s, None))
                            && inside(region, p)
                            && tangent(b, a, uv).is_some()
                            && previous
                                .iter()
                                .any(|r| on_branch(b, a, p, uv, &r.points, within))
                            && !covers(p, uv)
                        {
                            return Err(Error::Numerical(
                                "retrace missed an intersection seed".into(),
                            ));
                        }
                    }
                }
                return Ok(Found {
                    curves: fits,
                    points: crossings,
                    lost,
                });
            }
            Err((i, mut e)) => {
                let bad = std::mem::take(&mut branches[i].ends);
                // A walk that leaves a known point of both surfaces and comes back to it within
                // the tolerance found no curve: where a curve leaves a bounded surface at its
                // corner, the points beside the corner are on both only to the tolerance.
                let br = &branches[i];
                let (first, last) = (br.points[0], br.points[br.points.len() - 1]);
                let known = seeds.iter().any(|s| s.dist(first) <= tol::LINEAR);
                let short = matches!(&e, Error::Numerical(m) if m == crate::geom::SHORT_BRANCH);
                let back = !br.closed && br.from.is_none() && first.dist(last) <= tol::LINEAR;
                if bad.is_empty() && short && known && back {
                    branches.remove(i);
                    continue;
                }
                if bad.is_empty() {
                    // The limiting normal at a fold is ill-conditioned.
                    // Guard its turn only if the ordinary walk failed
                    // to fit. Revisit all seeds, including those that
                    // the failed walk appeared to cover.
                    if retry && matches!(&e, Error::Numerical(_)) {
                        retry = false;
                        fits.clear();
                        (branches, crossings) = walk_branches(
                            ctx,
                            a,
                            b,
                            region,
                            &seeded,
                            seeds,
                            Walk::RetryAtFold,
                            None,
                        )?;
                        continue;
                    }
                    // The gap contour on the ring can be regular
                    // where the spline folds, and conversely. Walk
                    // the same seeds once on the other surface.
                    if prior.is_some() {
                        return Err(e);
                    }
                    if lost.is_empty() && matches!(e, Error::Numerical(_)) && ring_patch(a, b) {
                        let again = Some((&branches[..], &crossings[..]));
                        match trace_from(ctx, b, a, region, seeds, again) {
                            Err(Error::Canceled) => return Err(Error::Canceled),
                            Err(other) => e = other,
                            found => return found,
                        }
                    }
                    // The others are fitted without it.
                    lost.push(Lost {
                        points: branches.remove(i).points,
                        why: e,
                    });
                    continue;
                }
                fits.clear();
                let is_bad = |p: Point3| bad.iter().any(|q| q.dist(p) <= tol::LINEAR);
                crossings.retain(|&c| !is_bad(c));
                branches.retain(|br| br.from.is_none_or(|c| !is_bad(c)));
                for br in &mut branches {
                    br.ends.retain(|&c| !is_bad(c));
                    for end in [br.points.len() - 1, 0] {
                        if br.points.len() > 2 && is_bad(br.points[end]) {
                            br.points.remove(end);
                            br.uvs.remove(end);
                        }
                    }
                }
            }
        }
    }
}

/// Walks every branch of `a ∩ b` through `seeds` within `region`, returning raw walked polylines
/// and `(ua, ub)` pairs before curve fitting.
#[allow(clippy::too_many_arguments)]
pub(crate) fn walk_seeded(
    ctx: &Ctx,
    a: &Surface,
    b: &Surface,
    region: &Aabb,
    seeds: &[(Point3, Option<UvPair>)],
    known: &[Point3],
    same_surface: bool,
) -> Result<(Vec<WalkedBranch>, Vec<Point3>)> {
    walk_seeded_within(ctx, a, b, region, seeds, known, same_surface, None)
}

/// [`walk_seeded`], each walk stopped at the first point `leave` holds of. A caller with a seed
/// wherever the curve comes back to where it has a use for it loses nothing by that.
#[allow(clippy::too_many_arguments)]
pub(crate) fn walk_seeded_within(
    ctx: &Ctx,
    a: &Surface,
    b: &Surface,
    region: &Aabb,
    seeds: &[(Point3, Option<UvPair>)],
    known: &[Point3],
    same_surface: bool,
    leave: Leave,
) -> Result<(Vec<WalkedBranch>, Vec<Point3>)> {
    let kind = if same_surface {
        Walk::Sheets
    } else {
        Walk::Seeded
    };
    let (branches, crossings) = walk_branches(ctx, a, b, region, seeds, known, kind, leave)?;
    let out = branches
        .into_iter()
        .map(|br| WalkedBranch {
            points: br.points,
            uvs: br.uvs,
        })
        .collect();
    Ok((out, crossings))
}

#[allow(clippy::too_many_arguments)]
fn walk_branches(
    ctx: &Ctx,
    a: &Surface,
    b: &Surface,
    region: &Aabb,
    seeds: &[(Point3, Option<UvPair>)],
    known: &[Point3],
    kind: Walk,
    leave: Leave,
) -> Result<(Vec<Branch>, Vec<Point3>)> {
    let same_surface = kind == Walk::Sheets;
    let h_max = max_step(region);
    let mut seed_pts: Vec<Point3> = seeds.iter().map(|s| s.0).collect();
    seed_pts.extend_from_slice(known);
    let min_sep = if same_surface { sheet_min_sep(a) } else { 0.0 };
    let mut branches: Vec<Branch> = Vec::new();
    let mut crossings = Vec::new();
    // Seeds no walk leaves.
    let mut stuck: Vec<(Point3, UvPair)> = Vec::new();
    for &(s, uv_hint) in seeds {
        ctx.poll()?;
        let Some((p, uv)) = settled_near(a, b, s, uv_hint) else {
            continue;
        };
        if same_surface && uv_sep(a, uv.0, uv.1) <= min_sep {
            continue;
        }
        if !inside(region, p) || tangent(a, b, uv).is_none() {
            continue;
        }
        let seen = branches.iter().any(|br| {
            if same_surface {
                on_sheets(a, p, uv, br, 0.25 * h_max, min_sep)
            } else {
                on_branch(a, b, p, uv, &br.points, 0.25 * h_max)
            }
        });
        if seen {
            continue;
        }
        if kind.traced()
            && let Some(arms) = cusp_starts(a, b, p, uv, h_max)
        {
            for (r, ruv, sign) in arms {
                let (mut pts, _, end) =
                    walk(a, b, region, (r, ruv), sign, h_max, &seed_pts, kind, leave);
                crossings.extend(end);
                pts.insert(0, (p, uv));
                branches.push(Branch::new(pts, false, end.into_iter().collect()));
            }
            continue;
        }
        let br = branch(
            a,
            b,
            region,
            (p, uv),
            h_max,
            &seed_pts,
            &mut crossings,
            kind,
            leave,
        );
        // A seed on a crossing can walk straight into it both ways: that is a point, not a
        // branch, and the branches through the crossing are traced from it below.
        if br.points.iter().any(|q| q.dist(br.points[0]) > tol::LINEAR) {
            branches.push(br);
        } else if kind.traced() {
            stuck.push((p, uv));
        }
    }
    // A branch that ends at the tip of a fold goes on along the fold's other flank, where no seed
    // may lie: a loop needs one alone where the walk comes round its tips. Nor does a walk leave a
    // seed at a tip, and a loop can have no other: its flanks are followed from there.
    let along = |tip: &Tip, side: usize, (q, quv): (Point3, UvPair)| {
        let on = &tip.flanks[side];
        let r = on[on.len() - 1];
        let sign = tangent(a, b, r.1)?.dot(r.0 - q).signum();
        let (mut walked, closed, last) = walk(a, b, region, r, sign, h_max, &seed_pts, kind, leave);
        if closed {
            // Round the far tip and back past this one, where it ends.
            let half = walked.len() / 2;
            let near = |i: &usize| walked[*i].0.dist(q);
            let back = (half..walked.len()).min_by(|i, j| near(i).total_cmp(&near(j)))?;
            walked.truncate(back);
            while walked.len() > 1 && walked[walked.len() - 1].0.dist(q) <= tol::LINEAR {
                walked.pop();
            }
            walked.push((q, quv));
        }
        let mut all = vec![(q, quv)];
        all.extend(on.iter().filter(|x| x.0.dist(q) > tol::LINEAR));
        all.extend(&walked[1..]);
        Some((all, last))
    };
    let mut tips: Vec<Point3> = Vec::new();
    let mut k = 0;
    while kind.traced() {
        ctx.poll()?;
        if k == branches.len() {
            let Some((q, quv)) = stuck.pop() else {
                break;
            };
            let Some((flanks, tip)) = fold_tip(a, b, (q, quv), h_max) else {
                continue;
            };
            let out = tip.flanks[0][tip.flanks[0].len() - 1].1;
            if tip.at.0.dist(q) > tol::LINEAR || branches.iter().any(|br| flanks.on_branch(out, br))
            {
                continue;
            }
            if let Some((all, last)) = along(&tip, 0, (q, quv)) {
                crossings.extend(last);
                branches.push(Branch::new(all, false, last.into_iter().collect()));
            }
            continue;
        }
        for end in [true, false] {
            let br = &branches[k];
            let n = br.points.len();
            if br.closed || n < 2 {
                continue;
            }
            let (i, beside) = if end { (n - 1, n - 2) } else { (0, 1) };
            let (q, quv) = (br.points[i], br.uvs[i]);
            let Some((flanks, tip)) = fold_tip(a, b, (q, quv), h_max) else {
                continue;
            };
            // A tip has two flanks to go on along, one from each side.
            let met = tips.iter().filter(|x| x.dist(q) <= tol::LINEAR).count();
            if tip.at.0.dist(q) > tol::LINEAR || met >= 2 {
                continue;
            }
            tips.push(q);
            let side = 1 - flanks.flank(&tip, br.uvs[beside]);
            let Some((all, last)) = along(&tip, side, (q, quv)) else {
                continue;
            };
            // The flanks run together at the tips, and are told apart between them.
            let far = |p: Point3| p.dist(q).min(p.dist(all[all.len() - 1].0));
            let mid = all.iter().max_by(|x, y| far(x.0).total_cmp(&far(y.0)));
            if mid.is_some_and(|m| branches.iter().any(|br| flanks.on_branch(m.1, br))) {
                continue;
            }
            crossings.extend(last);
            let ends = crossings
                .iter()
                .copied()
                .filter(|c| c.dist(q) <= tol::LINEAR)
                .take(1)
                .chain(last)
                .collect();
            branches.push(Branch::new(all, false, ends));
        }
        k += 1;
    }
    // Every branch through a crossing is traced from it, since seeds may reach only one of them.
    let mut k = 0;
    while !same_surface && k < crossings.len() {
        ctx.poll()?;
        let c = crossings[k];
        k += 1;
        if crossings[..k - 1]
            .iter()
            .any(|&q| same_crossing(a, b, q, c, h_max))
            || tips.iter().any(|q| q.dist(c) <= tol::LINEAR)
        {
            continue;
        }
        for d in crossing_directions(a, b, c) {
            // Far enough out that the surfaces cross at an angle, near enough to stay on the branch.
            let Some(q) = refine_across(a, b, c + d * (1e-3 * h_max), d) else {
                continue;
            };
            let quv = params(a, b, q);
            let Some(t) = tangent(a, b, quv) else {
                continue;
            };
            let sign = if t.dot(d) >= 0.0 { 1.0 } else { -1.0 };
            let (pts, _, end) = walk(a, b, region, (q, quv), sign, h_max, &seed_pts, kind, leave);
            // At a shallow crossing both branches can still be near the
            // same chord half a step out. Check the refined branch too.
            let (probe, uv) = pts
                .iter()
                .copied()
                .find(|(p, _)| p.dist(c) >= 0.5 * h_max)
                .unwrap_or(pts[pts.len() - 1]);
            if pts.len() < 2
                || branches
                    .iter()
                    .any(|br| on_branch(a, b, probe, uv, &br.points, 0.1 * h_max))
            {
                continue;
            }
            crossings.extend(end);
            let mut all = vec![(c, params(a, b, c))];
            all.extend(&pts[1..]);
            let mut br = Branch::new(all, false, std::iter::once(c).chain(end).collect());
            br.from = Some(c);
            branches.push(br);
        }
    }
    // A loop closed across a sharp tip leaves its seeds there off its chords, and one of them
    // traces the loop again: two closed branches each within reach of the other are one loop where
    // the one's points lie on the other's curve. Reach alone does not tell, since the loops a
    // plane cuts from the turns of a tube can run nearer each other than a step. Two loops share
    // no stretch, so a quarter of the points is enough to ask for: one loop traced twice can miss
    // itself by more than the tolerance at its tips, and where the surfaces are nearly tangent.
    let mut k = 0;
    while k < branches.len() {
        let twin = |o: &Branch, br: &Branch| {
            let along = |x: &Branch, y: &Branch| {
                let mut ring = y.points.clone();
                ring.push(y.points[0]);
                x.points
                    .iter()
                    .all(|&p| near_polyline(p, &ring, 0.25 * h_max))
            };
            let on = |&(&p, &uv): &(&Point3, &UvPair)| {
                if same_surface {
                    return on_sheets(a, p, uv, o, 0.25 * h_max, min_sep);
                }
                // The nearest chord of the loop, its closing one among them.
                let n = o.points.len();
                let chord = |i: usize| [o.points[i], o.points[(i + 1) % n]];
                (0..n)
                    .map(|i| (segment_distance(p, chord(i)[0], chord(i)[1]), i))
                    .min_by(|x, y| x.0.total_cmp(&y.0))
                    .is_some_and(|(_, i)| on_branch(a, b, p, uv, &chord(i), 0.25 * h_max))
            };
            o.closed
                && along(br, o)
                && along(o, br)
                && 4 * br.points.iter().zip(&br.uvs).filter(on).count() > br.points.len()
        };
        if branches[k].closed && branches[..k].iter().any(|o| twin(o, &branches[k])) {
            branches.remove(k);
        } else {
            k += 1;
        }
    }
    // A loop inside which the surfaces never part by more than the tolerance is where they touch:
    // it bounds no region of either.
    branches.retain(|br| !br.closed || lens_deeper(a, b, br, tol::LINEAR));
    let crossings = if same_surface {
        Vec::new()
    } else {
        merge_crossings(a, b, crossings, &mut branches, h_max)
    };
    Ok((branches, crossings))
}

/// Whether the surfaces part by more than `depth` somewhere inside a closed branch: the gap from
/// each to the other midway between each point and the nearest point of the far half of the loop.
/// The answer is whether the deepest of those gaps exceeds `depth`, and it is given at the first
/// gap that does: the deepest is at least that one, and the gaps not yet worked out can only make
/// it deeper. A loop that is a true cut parts at its first point, and is settled there.
fn lens_deeper(a: &Surface, b: &Surface, br: &Branch, depth: f64) -> bool {
    let n = br.points.len();
    for i in 0..n {
        let p = br.points[i];
        let across = (0..n)
            .filter(|&j| {
                let d = (i as isize - j as isize).unsigned_abs();
                d.min(n - d) >= n / 4
            })
            .min_by(|&j, &k| p.dist(br.points[j]).total_cmp(&p.dist(br.points[k])));
        let Some(j) = across else {
            continue;
        };
        // From each surface in turn: a surface that stands square to the chord takes every point
        // of it back onto the loop, where the gap is nothing, and only the other shows the depth.
        let (ha, hb) = br.uvs[i];
        for (from, to, hint_from, hint_to) in [(a, b, ha, hb), (b, a, hb, ha)] {
            for f in [0.25, 0.5, 0.75] {
                let x = p.lerp(br.points[j], f);
                let uf = from.project_onward_at(x, hint_from).0;
                let q = from.eval(uf.x, uf.y);
                let ut = to.project_onward_at(q, hint_to).0;
                let gap = (q - to.eval(ut.x, ut.y)).dot(to.normal(ut.x, ut.y)).abs();
                if gap > depth {
                    return true;
                }
            }
        }
    }
    false
}

/// Whether crossings `p` and `q` are one touching point: within a step of each other with every
/// point between them on both surfaces, and the surfaces not passing through each other across the
/// segment. Walks that stall in a band the surfaces share within the tolerance each end anywhere
/// along it, so the branches through one crossing would miss each other; but two surfaces can hold
/// one straight line and touch at two points of it, crossing along it in between.
pub(super) fn same_crossing(a: &Surface, b: &Surface, p: Point3, q: Point3, h_max: f64) -> bool {
    let d = p.dist(q);
    if d <= tol::LINEAR {
        return true;
    }
    let n = (d / tol::LINEAR).ceil().min(16.0) as usize;
    let along = (q - p) * (1.0 / d);
    d <= h_max
        && (1..n).all(|k| {
            let x = p.lerp(q, k as f64 / n as f64);
            distance_to(a, x) <= tol::LINEAR
                && distance_to(b, x) <= tol::LINEAR
                // Stepping across on a bounded patch can clamp one foot
                // to the shared line. Either sheet can show the crossing.
                && !crosses_across(a, b, x, along, d)
                && !crosses_across(b, a, x, along, d)
        })
}

/// Whether `b` passes through `a` across a line through `x` along `along`: the points of `a` as far
/// out either side of it as `reach` lie on opposite sides of `b`, both beyond the tolerance. Within
/// one touching band the gap there stays within the tolerance, or keeps its sign.
fn crosses_across(a: &Surface, b: &Surface, x: Point3, along: Vec3, reach: f64) -> bool {
    let uv = a.project(x);
    let side = a.normal(uv.x, uv.y).cross(along).unit_or_zero();
    let gap = |s: f64| {
        let uv = a.project(x + side * (s * reach));
        super::csi::signed_distance(b, a.eval(uv.x, uv.y))
    };
    let (g0, g1) = (gap(1.0), gap(-1.0));
    g0.abs() > tol::LINEAR && g1.abs() > tol::LINEAR && (g0 > 0.0) != (g1 > 0.0)
}

/// The crossings with each group of one touching point reduced to its first, and every branch
/// that ends on a later one of a group moved onto the first.
fn merge_crossings(
    a: &Surface,
    b: &Surface,
    crossings: Vec<Point3>,
    branches: &mut [Branch],
    h_max: f64,
) -> Vec<Point3> {
    let mut kept: Vec<Point3> = Vec::new();
    let mut moved: Vec<(Point3, Point3)> = Vec::new();
    for c in crossings {
        match kept.iter().find(|&&k| same_crossing(a, b, k, c, h_max)) {
            Some(&k) if k.dist(c) > tol::LINEAR => moved.push((c, k)),
            Some(_) => {}
            None => kept.push(c),
        }
    }
    if moved.is_empty() {
        return kept;
    }
    let onto = |p: Point3| {
        moved
            .iter()
            .find(|(c, _)| c.dist(p) <= tol::LINEAR)
            .map(|&(_, k)| k)
    };
    for br in branches.iter_mut().filter(|br| !br.closed) {
        for end in [0, br.points.len() - 1] {
            if let Some(k) = onto(br.points[end]) {
                br.points[end] = k;
                br.uvs[end] = params(a, b, k);
            }
        }
        for e in &mut br.ends {
            if let Some(k) = onto(*e) {
                *e = k;
            }
        }
        if let Some(k) = br.from.and_then(onto) {
            br.from = Some(k);
        }
    }
    kept
}

/// Adds each branch's fitted curve to `out`, which holds those of the first ones already, or gives
/// the index of the first branch that does not fit and why.
fn fit_branches(
    a: &Surface,
    b: &Surface,
    branches: &[Branch],
    out: &mut Vec<SsiCurve>,
) -> std::result::Result<(), (usize, Error)> {
    for (i, br) in branches.iter().enumerate().skip(out.len()) {
        if br.closed && br.points.len() < 3 {
            return Err((
                i,
                Error::Numerical("closed intersection branch has too few points".into()),
            ));
        }
        let fit =
            IntersectionCurve::fit_near(&br.points, Some(&br.uvs), a.clone(), b.clone(), br.closed)
                .or_else(|error| {
                    // The forward pass can drop a different member
                    // of a tight cluster from the other end.
                    if !ring_patch(a, b) || !matches!(error, Error::Numerical(_)) {
                        return Err(error);
                    }
                    let pts: Vec<_> = br.points.iter().copied().rev().collect();
                    let uv: Vec<_> = br.uvs.iter().copied().rev().collect();
                    IntersectionCurve::fit_near(&pts, Some(&uv), a.clone(), b.clone(), br.closed)
                        .map_err(|_| error)
                })
                .map_err(|e| (i, e))?;
        let range = fit.approx.domain();
        out.push(SsiCurve {
            curve: Curve::Intersection(Box::new(fit)),
            range,
            closed: br.closed,
            tangent: false,
        });
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        boolean::csi::signed_distance,
        geom::{BSpline, Cylinder, Extrusion, Plane, Torus},
        loft::{Section, loft},
        math::{Frame, Vec2},
        profile::{PointsInterp, Profile},
    };

    #[test]
    fn a_chord_across_a_ring_does_not_account_for_the_inner_circle() {
        let ring = Surface::Torus(Torus {
            frame: Frame::WORLD,
            major: 2.,
            minor: 1.,
        });
        let plane = Surface::Plane(Plane {
            frame: Frame::WORLD,
        });
        let p = Vec3::Y;
        let uv = params(&ring, &plane, p);
        // The foot of p on the outer diameter is one unit away,
        // at the origin, with no unique projection on the ring.
        let diameter = [-Vec3::X * 3., Vec3::X * 3.];
        assert!(!branch_match(&ring, &plane, p, uv, &diameter, 2., true));
        let inner = [Vec3::new(-0.6, 0.8, 0.), Vec3::new(0.6, 0.8, 0.)];
        assert!(branch_match(&ring, &plane, p, uv, &inner, 2., true));
    }

    #[test]
    fn a_regular_step_cannot_span_two_turns_of_a_spline_section() {
        // A cubic x = u^3 - u/2, z = h u, extruded along y.
        // In the plane y=0 both end velocities have positive x,
        // but between u = ±sqrt(1/6) the section runs backwards.
        let patch = |x: [f64; 4]| {
            let h = tol::LINEAR.sqrt();
            let points = x
                .into_iter()
                .zip([-1., -1. / 3., 1. / 3., 1.])
                .flat_map(|(x, u)| [-1., 1.].map(move |y| Vec3::new(x, y, h * u)))
                .collect();
            Surface::Nurbs(Box::new(
                crate::geom::NurbsSurface::new(
                    (3, 1),
                    (
                        vec![-1., -1., -1., -1., 1., 1., 1., 1.],
                        vec![-1., -1., 1., 1.],
                    ),
                    (4, 2),
                    points,
                    None,
                )
                .unwrap(),
            ))
        };
        let plane = Surface::Nurbs(Box::new(
            crate::geom::NurbsSurface::new(
                (1, 1),
                (vec![-1., -1., 1., 1.], vec![-1., -1., 1., 1.]),
                (2, 2),
                [-1., 1.]
                    .into_iter()
                    .flat_map(|x| [-1., 1.].map(move |z| Vec3::new(x, 0., z)))
                    .collect(),
                None,
            )
            .unwrap(),
        ));
        for (x, turn) in [
            ([-0.5, 7. / 6., -7. / 6., 0.5], true),
            ([-0.5, -1. / 6., 1. / 6., 0.5], false),
        ] {
            let s = patch(x);
            for swap in [false, true] {
                let (a, b) = if swap { (&plane, &s) } else { (&s, &plane) };
                let end = |u| {
                    let p = s.eval(u, 0.);
                    let (v, w) = (Vec2::new(u, 0.), Vec2::new(p.x, p.z));
                    (p, if swap { (w, v) } else { (v, w) })
                };
                for u in [-1., 1.] {
                    let (p, uv) = end(u);
                    let (r, ruv) = end(-u);
                    let t = tangent(a, b, uv).unwrap();
                    let sign = t.dot(r - p).signum();
                    assert!(t.dot(tangent(a, b, ruv).unwrap()) > MAX_TURN.cos());
                    assert_eq!(
                        skips_in_patch(a, b, (p, uv, t * sign), (r, ruv, sign), false),
                        turn
                    );
                }
            }
        }
    }

    #[test]
    fn a_walk_stops_at_a_slit_but_passes_a_seam() {
        // Four rational quadratics on the unit circle, swept along z.
        // The plane cuts the wall on the circle from angle h to 2π−h.
        for slit in [0.01, 4e-6, 0.] {
            let h = slit * 0.5;
            let step = (std::f64::consts::TAU - slit) / 8.;
            let mut net = Vec::new();
            let mut weights = Vec::new();
            for i in 0..=8 {
                let angle = h + f64::from(i) * step;
                let weight = if i % 2 == 0 { 1. } else { step.cos() };
                // Scaling the last arc's weights by 1, 2, 4 changes
                // its parameterization but leaves the circle exact.
                let scale = if slit == 0. && i > 6 {
                    2_f64.powi(i - 6)
                } else {
                    1.
                };
                for z in [-1., 1.] {
                    net.push(Vec3::new(angle.cos() / weight, angle.sin() / weight, z));
                    weights.push(weight * scale);
                }
            }
            let wall = Surface::Nurbs(Box::new(
                crate::geom::NurbsSurface::new(
                    (2, 1),
                    (
                        vec![0., 0., 0., 1., 1., 2., 2., 3., 3., 4., 4., 4.],
                        vec![-1., -1., 1., 1.],
                    ),
                    (9, 2),
                    net,
                    Some(weights),
                )
                .unwrap(),
            ));
            let flat = Surface::Plane(Plane {
                frame: Frame::WORLD,
            });
            let region = Aabb {
                min: Vec3::new(-2., -2., -1.),
                max: Vec3::new(2., 2., 1.),
            };
            for (a, b) in [(&wall, &flat), (&flat, &wall)] {
                // A seed near the slit can also close the walk across it.
                for angle in [std::f64::consts::PI, 0.025] {
                    let seed = Vec3::new(angle.cos(), angle.sin(), 0.);
                    let (curves, points) = trace(&Ctx::NONE, a, b, &region, &[seed]).unwrap();
                    assert!(points.is_empty() && curves.len() == 1);
                    let c = &curves[0];
                    assert_eq!(c.closed, slit == 0.);
                    if !c.closed {
                        let mut ends = [c.range.0, c.range.1].map(|t| c.curve.eval(t));
                        ends.sort_by(|p, q| p.y.total_cmp(&q.y));
                        for (end, y) in ends.into_iter().zip([-h.sin(), h.sin()]) {
                            assert!(end.dist(Vec3::new(h.cos(), y, 0.)) <= tol::LINEAR);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn four_arms_meet_at_a_known_shallow_saddle() {
        // Relative to p, y² + (z + R)² = R² meets z = axy on
        // y = 0 and x = −y / (a (R + √(R² − y²))) near the origin.
        // The angle between the arms is less than MAX_TURN.
        let p = Vec3::new(2., 26., 9.4);
        let radius = 10.;
        let cylinder = Surface::Cylinder(Cylinder {
            frame: Frame {
                origin: p - Vec3::Z * radius,
                x: Vec3::Y,
                y: Vec3::Z,
                z: Vec3::X,
            },
            radius,
        });
        let extent = Vec3::new(2., 1., 1.);
        let region = Aabb {
            min: p - extent,
            max: p + extent,
        };
        let h = 0.02;
        for (a, lower) in [(0.0035, -h), (0.004, -h), (0.0035, 0.), (0.004, 0.)] {
            let net = [-1., 1.]
                .into_iter()
                .flat_map(|x| [lower, h].map(move |y| p + Vec3::new(x, y, a * x * y)))
                .collect();
            let patch = Surface::Nurbs(Box::new(
                crate::geom::NurbsSurface::new(
                    (1, 1),
                    (vec![-1., -1., 1., 1.], vec![lower, lower, h, h]),
                    (2, 2),
                    net,
                    None,
                )
                .unwrap(),
            ));
            let at = |y: f64| {
                let x = -y / (a * (radius + (radius * radius - y * y).sqrt()));
                p + Vec3::new(x, y, a * x * y)
            };
            let (seeds, arms) = if lower < 0. {
                ([p, at(h), at(-h), p - Vec3::X, p + Vec3::X], 4)
            } else {
                // A seed on the side just before the crossing is not the crossing.
                (
                    [p, p + Vec3::X, p - Vec3::X, at(h), p + Vec3::X * 0.0005],
                    3,
                )
            };
            for (s, t) in [(&cylinder, &patch), (&patch, &cylinder)] {
                let (curves, points) = trace(&Ctx::NONE, s, t, &region, &seeds).unwrap();
                assert_eq!(points.len(), 1);
                assert!(points[0].dist(p) <= tol::LINEAR);
                assert_eq!(curves.len(), arms);
                for &end in &seeds[1..=arms] {
                    assert!(
                        curves.iter().any(|c| {
                            let x = c.curve.eval(c.range.0);
                            let y = c.curve.eval(c.range.1);
                            x.dist(p).max(y.dist(end)).min(y.dist(p).max(x.dist(end)))
                                <= tol::LINEAR
                        }),
                        "{end:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn a_small_gap_at_a_saddle_keeps_the_two_hyperbola_branches_apart() {
        // z = 0 and z = a x² − b y² + gap meet at y = ±√((a x² + gap)/b).
        // With no gap the two lines meet at the origin and give four
        // arms. A long step in the second case lands close to the turn
        // with the two tips only about half a nanometer apart.
        for (a, b, center, width, offset) in [
            (3.54_f64, 0.28_f64, Vec3::new(4., 1., -3.), 3., 3.33e-13),
            (0.4023, 0.256, Vec3::new(2., 0., 2.), 1.1, 1.7e-14),
        ] {
            let patch = |scale: f64, gap: f64| {
                let square = |v: f64| if v == 0. { -1. } else { 1. };
                let net = [-1., 0., 1.]
                    .into_iter()
                    .flat_map(|x| {
                        [-1., 0., 1.].map(move |y| {
                            center + Vec3::new(x, y, scale * (a * square(x) - b * square(y) + gap))
                        })
                    })
                    .collect();
                let k = vec![-1., -1., -1., 1., 1., 1.];
                Surface::Nurbs(Box::new(
                    crate::geom::NurbsSurface::new((2, 2), (k.clone(), k), (3, 3), net, None)
                        .unwrap(),
                ))
            };
            let d = Vec3::new(width, width, width);
            let region = Aabb {
                min: center - d,
                max: center + d,
            };
            let flat = patch(0., 0.);
            for gap in [0., offset] {
                let saddle = patch(1., gap);
                let y = 0.75;
                let x = ((b * y * y - gap) / a).sqrt();
                let seeds =
                    [(x, y), (-x, y), (x, -y), (-x, -y)].map(|(x, y)| center + Vec3::new(x, y, 0.));
                for (l, r) in [(&flat, &saddle), (&saddle, &flat)] {
                    let (cs, ps) = trace(&Ctx::NONE, l, r, &region, &seeds).unwrap();
                    if gap == 0. {
                        assert_eq!(cs.len(), 4);
                        assert_eq!(ps.len(), 1);
                        assert!(ps[0].dist(center) <= tol::LINEAR);
                        continue;
                    }
                    assert!(ps.is_empty());
                    assert_eq!(cs.len(), 2);
                    for sign in [-1., 1.] {
                        let tip = center + Vec3::Y * (sign * (gap / b).sqrt());
                        assert!(cs.iter().any(|c| {
                            let (lo, hi) = c.range;
                            let p = c.curve.eval(lo) - center;
                            let q = c.curve.eval(hi) - center;
                            let t = c.curve.spline().unwrap().nearest(tip, None, lo, hi);
                            p.x * q.x < 0.
                                && sign * p.y > 0.
                                && sign * q.y > 0.
                                && c.curve.eval(t).dist(tip) <= tol::LINEAR
                        }));
                    }
                }
            }
        }
    }

    #[test]
    fn a_stalled_walk_does_not_snap_past_a_crossing_to_the_patch_edge() {
        // z = xy meets z = 0 on both axes. Heading up the y axis,
        // the edge y = 0.002 is just ahead, but from below the origin
        // the walk must first stop where the x axis crosses it.
        let knots = vec![-1., -1., 1., 1.];
        let top = 0.002;
        let net = [-1., 1.]
            .into_iter()
            .flat_map(|x| [-1., top].map(|y| Vec3::new(x, y, x * y)))
            .collect();
        let patch = Surface::Nurbs(Box::new(
            crate::geom::NurbsSurface::new(
                (1, 1),
                (knots, vec![-1., -1., top, top]),
                (2, 2),
                net,
                None,
            )
            .unwrap(),
        ));
        let plane = Surface::Plane(Plane {
            frame: Frame::WORLD,
        });
        for (a, b) in [(&patch, &plane), (&plane, &patch)] {
            let snap = |y| {
                let p = Vec3::Y * y;
                onto_domain_edge(a, b, p, params(a, b, p), Some(Vec3::Y), 0.006, 0.)
            };
            assert!(snap(-0.003).is_none());
            assert!(snap(0.001).unwrap().0.dist(Vec3::Y * top) < tol::LINEAR);
        }
    }

    #[test]
    fn both_arms_reach_the_known_tip_of_a_shallow_saddle() {
        // On x >= 0 the plane cuts z = 0.001 (y² - 0.02² x²) along
        // y = ±0.02 x. Both arms must end at (0,0,0), even though a
        // range of points on x = 0 lies within tolerance of the plane.
        let square = |a: f64| [(a, a * a), ((a + 1.) / 2., a), (1., 1.)];
        let net = square(0.)
            .into_iter()
            .flat_map(|(x, xx)| {
                square(-1.).map(|(y, yy)| Vec3::new(x, y, 0.001 * (yy - 0.0004 * xx)))
            })
            .collect();
        let knots = (
            vec![0., 0., 0., 1., 1., 1.],
            vec![-1., -1., -1., 1., 1., 1.],
        );
        let patch = Surface::Nurbs(Box::new(
            crate::geom::NurbsSurface::new((2, 2), knots, (3, 3), net, None).unwrap(),
        ));
        let plane = Surface::Plane(Plane {
            frame: Frame::WORLD,
        });
        let region = Aabb {
            min: -Vec3::new(1., 1., 1.),
            max: Vec3::new(1., 1., 1.),
        };
        for (a, b) in [(&patch, &plane), (&plane, &patch)] {
            for slope in [-0.02, 0.02] {
                let p = Vec3::new(0.013, slope * 0.013, 0.);
                let uv = params(a, b, p);
                let sign = tangent(a, b, uv).unwrap().dot(-p).signum();
                let (pts, closed, _) = walk(
                    a,
                    b,
                    &region,
                    (p, uv),
                    sign,
                    0.02,
                    &[Vec3::ZERO],
                    Walk::Traced,
                    None,
                );
                assert!(!closed);
                assert!(pts.last().unwrap().0.norm() <= tol::LINEAR);
            }
        }
    }

    #[test]
    fn a_shallow_cut_follows_a_spline_side_in_both_orders() {
        // S(u,v) = (u + kv, v, 0), u >= 0. The second patch has
        // z = (x - ky)/50, so the whole side u = 0 is the cut.
        // Rounding a step along it can predict a negative u.
        let region = Aabb {
            min: Vec3::new(-1., -1., -1.),
            max: Vec3::new(3., 2., 1.),
        };
        for k in [0.3, 0.4, 0.6, 1.1] {
            let patch = |lo: f64, hi: f64, shift: f64, slope: f64| {
                let net = [lo, hi]
                    .into_iter()
                    .flat_map(|u| {
                        [0., 1.].map(move |v| {
                            let x = u + shift * v;
                            Vec3::new(x, v, slope * (x - k * v))
                        })
                    })
                    .collect();
                Surface::Nurbs(Box::new(
                    crate::geom::NurbsSurface::new(
                        (1, 1),
                        (vec![lo, lo, hi, hi], vec![0., 0., 1., 1.]),
                        (2, 2),
                        net,
                        None,
                    )
                    .unwrap(),
                ))
            };
            let side = patch(0., 1., k, 0.);
            let other = patch(-1., 3., 0., 0.02);
            for (a, b) in [(&side, &other), (&other, &side)] {
                let (curves, _) = trace(&Ctx::NONE, a, b, &region, &[Vec3::ZERO]).unwrap();
                assert_eq!(curves.len(), 1);
                let c = &curves[0];
                let ends = [c.range.0, c.range.1].map(|t| c.curve.eval(t));
                for p in [Vec3::ZERO, Vec3::new(k, 1., 0.)] {
                    assert!(ends.iter().any(|q| q.dist(p) <= tol::LINEAR), "{ends:?}");
                }
            }
        }
    }

    #[test]
    fn walk_seeded_follows_same_surface_self_intersection_on_distinct_sheets() {
        let ts: Vec<f64> = (-6..=6).map(|k| k as f64 * 0.25).collect();
        let pts: Vec<Point3> = ts
            .iter()
            .map(|&t| Point3::new(t * t - 1.0, t * (t * t - 1.0), 0.0))
            .collect();
        let profile = BSpline::interpolate_at(&pts, &ts).unwrap();
        let surf = Surface::Extrusion(Box::new(Extrusion {
            curve: Curve::BSpline(profile),
            dir: Vec3::Z,
        }));
        let region = Aabb {
            min: Point3::new(-2.0, -2.0, 0.0),
            max: Point3::new(2.0, 2.0, 1.0),
        };
        let seeds = [(
            Point3::new(0.0, 0.0, 0.5),
            Some((Vec2::new(-1.0, 0.5), Vec2::new(1.0, 0.5))),
        )];
        let (branches, _) =
            walk_seeded(&Ctx::default(), &surf, &surf, &region, &seeds, &[], true).unwrap();
        assert_eq!(branches.len(), 1);
        let br = &branches[0];
        assert!(br.points.len() >= 3);
        let zmin = br.points.iter().map(|p| p.z).fold(f64::INFINITY, f64::min);
        let zmax = br
            .points
            .iter()
            .map(|p| p.z)
            .fold(f64::NEG_INFINITY, f64::max);
        assert!(zmin <= 0.0 + tol::LINEAR && zmax >= 1.0 - tol::LINEAR);
        for (&p, &(ua, ub)) in br.points.iter().zip(&br.uvs) {
            assert!(p.x.abs() <= tol::LINEAR && p.y.abs() <= tol::LINEAR);
            assert!((ua.x - (-1.0)).abs() <= 1e-6 && (ub.x - 1.0).abs() <= 1e-6);
        }
    }

    /// A gear's tooth space: two flanks from r 21.5 down to a round root at r 17.
    fn tooth_space() -> Vec<Vec2> {
        let flank = |i: usize, s: f64| {
            let t = i as f64 / 12.0;
            let (r, a) = (21.5 - 4.5 * t, s * (0.09 - 0.05 * t * t));
            Vec2::new(r * a.cos(), r * a.sin())
        };
        let mut pts: Vec<Vec2> = (0..=12).map(|i| flank(i, -1.0)).collect();
        pts.extend((1..12).map(|i| {
            let a = -0.04 + 0.08 * i as f64 / 12.0;
            let r = 17.0 - 0.3 * (std::f64::consts::PI * i as f64 / 12.0).sin();
            Vec2::new(r * a.cos(), r * a.sin())
        }));
        pts.extend((0..=12).rev().map(|i| flank(i, 1.0)));
        pts
    }

    // The side of a circle-to-square loft and its copy moved 1e-5 mm along x meet down the side's
    // middle and along its straight top edge. Those cross where the sides coincide within the
    // tolerance for 2e-7 mm, and each walk used to end anywhere in that band: the line down the
    // side missed the crossing the top edge was cut at, and never split its face.
    #[test]
    fn branches_that_stall_in_one_shared_band_end_on_one_crossing() {
        let at_z = |z: f64| Frame::WORLD.translated(Vec3::Z * z);
        let lofted = loft(
            &[
                Section {
                    profile: Profile::circle(Vec2::ZERO, 20.0),
                    frame: at_z(0.0),
                },
                Section {
                    profile: Profile::rect(Vec2::ZERO, 20.0, 20.0),
                    frame: at_z(30.0),
                },
            ],
            false,
            "lf",
        )
        .unwrap();
        let side = lofted
            .face_ids()
            .map(|f| &lofted.face(f).surface)
            .filter(|s| !matches!(s, Surface::Plane(_)))
            .min_by(|s, t| {
                let p = Vec3::new(0.0, -10.0, 15.0);
                distance_to(s, p).total_cmp(&distance_to(t, p))
            })
            .unwrap();
        let moved = side.transformed(&crate::math::Transform::translation(Vec3::X * 1e-5));
        let region = Aabb {
            min: Vec3::new(-12.0, -11.0, -3.0),
            max: Vec3::new(12.0, -5.0, 33.0),
        };
        let seeds = [
            Vec3::new(0.0, -10.0, 15.0),
            Vec3::new(-5.0, -10.0, 30.0),
            Vec3::new(5.0, -10.0, 30.0),
        ];
        let (curves, crossings) = trace(&Ctx::NONE, side, &moved, &region, &seeds).unwrap();
        assert_eq!(crossings.len(), 1, "{crossings:?}");
        let ends: Vec<Point3> = curves
            .iter()
            .flat_map(|c| [c.curve.eval(c.range.0), c.curve.eval(c.range.1)])
            .filter(|p| p.z > 29.0 && p.x.abs() < 1e-3)
            .collect();
        assert_eq!(ends.len(), 3, "{ends:?}");
        for p in ends {
            assert!(p.dist(crossings[0]) <= tol::LINEAR, "{p:?} {crossings:?}");
        }
    }

    // Two lofted cylinders r 5 whose axes lie 10 − 3e-4 apart overlap in a sliver: their sides
    // cross along two lines at y = ±√(r² − (d/2)²) ≈ ±0.0387, nearer each other than a quarter
    // step. The seed on the second line is still on a branch of its own.
    #[test]
    fn two_crossings_nearer_than_a_step_are_both_traced() {
        let (r, d) = (5.0, 10.0 - 3e-4);
        let sections: Vec<Section> = [0.0, 5.0, 10.0, 15.0]
            .iter()
            .map(|&z| Section {
                profile: Profile::circle(Vec2::ZERO, 2.0 * r),
                frame: Frame::WORLD.translated(Vec3::Z * z),
            })
            .collect();
        let can = loft(&sections, false, "can").unwrap();
        let side = can
            .face_ids()
            .map(|f| &can.face(f).surface)
            .find(|s| matches!(s, Surface::Nurbs(_)))
            .unwrap();
        let moved = side.transformed(&crate::math::Transform::translation(Vec3::X * d));
        let y = (r * r - 0.25 * d * d).sqrt();
        let region = Aabb {
            min: Vec3::new(3.0, -2.0, 1.0),
            max: Vec3::new(7.0, 2.0, 14.0),
        };
        let seeds = [Vec3::new(0.5 * d, y, 7.5), Vec3::new(0.5 * d, -y, 7.5)];
        let (curves, _) = trace(&Ctx::NONE, side, &moved, &region, &seeds).unwrap();
        assert_eq!(curves.len(), 2);
        for c in &curves {
            for k in 0..=4 {
                let p = c
                    .curve
                    .eval(c.range.0 + (c.range.1 - c.range.0) * k as f64 / 4.0);
                assert!((p.x - 0.5 * d).abs() <= 1e-6, "{p:?}");
                assert!((p.y.abs() - y).abs() <= 1e-6, "{p:?}");
            }
        }
        let ys: Vec<f64> = curves.iter().map(|c| c.curve.eval(c.range.0).y).collect();
        assert!(ys[0] * ys[1] < 0.0, "{ys:?}");
    }

    // A disc of radius 0.5, its centre 1.5 off z, is carried up z as it turns about it, and the
    // plane x = 0 cuts its wall in two loops a turn, each within a quarter step of the next turns'.
    // Each comes back once from a dozen seeds round it.
    // A disc of radius r, its centre `off` from z, carried up z as it turns about it. The plane x = 0
    // cuts its wall in a thin loop each half turn, from off − r to off + r from z, whose tips turn on
    // radii under the tolerance. Seeded at its outer tip alone, each loop is two flanks, one each
    // side of the line between its tips. Eight turns put every fourth tip at an even part of the
    // way to another, which a walk from it once took for the curve.
    #[test]
    fn a_loop_with_sharp_tips_is_traced_along_both_flanks_from_a_seed_at_one() {
        let (turns, off, r, pitch) = (8, 1.5, 0.5, 0.004);
        let path = Curve::Line(crate::geom::Line {
            origin: Vec3::ZERO,
            dir: Vec3::Z,
        });
        let height = f64::from(turns) * pitch;
        let twist = std::f64::consts::TAU * f64::from(turns);
        let disc = Profile::circle(Vec2::new(off, 0.0), 2.0 * r);
        let range = (0.0, height);
        let tube = crate::sweep::along_curve(&disc, &Frame::WORLD, &path, range, twist, "tube");
        let tube = tube.unwrap();
        let wall = tube
            .face_ids()
            .map(|f| &tube.face(f).surface)
            .find(|s| matches!(s, Surface::Nurbs(_)))
            .unwrap();
        let plane = Surface::Plane(Plane {
            frame: Frame::new(Vec3::ZERO, Vec3::X, Vec3::Y).unwrap(),
        });
        let region = Aabb {
            min: Vec3::new(-2.0, -2.0, 0.0),
            max: Vec3::new(2.0, 2.0, height),
        };
        let tip = |k: i32, s: f64| {
            let y = if k % 2 == 0 { s } else { -s };
            Vec3::new(0.0, y, pitch * (0.25 + 0.5 * f64::from(k)))
        };
        let seeds: Vec<Point3> = (0..2 * turns).map(|k| tip(k, off + r)).collect();
        for (a, b) in [(wall, &plane), (&plane, wall)] {
            let curves = trace(&Ctx::NONE, a, b, &region, &seeds).unwrap().0;
            assert_eq!(curves.len(), 4 * turns as usize);
            for k in 0..2 * turns {
                let (inner, outer) = (tip(k, off - r), tip(k, off + r));
                let mut sides = Vec::new();
                for c in &curves {
                    let (p, q) = (c.curve.eval(c.range.0), c.curve.eval(c.range.1));
                    let joins = |p: Point3, q: Point3| {
                        p.dist(inner) <= tol::LINEAR && q.dist(outer) <= tol::LINEAR
                    };
                    if joins(p, q) || joins(q, p) {
                        let m = c.curve.eval(0.5 * (c.range.0 + c.range.1));
                        // At the distance s from z the disc spans an angle of
                        // 2·acos((s² + off² − r²)/2·s·off).
                        let s = m.y.abs();
                        let half = ((s * s + off * off - r * r) / (2.0 * s * off)).acos();
                        let z = m.z - inner.z;
                        let want = pitch * half / std::f64::consts::TAU;
                        assert!((z.abs() - want).abs() <= 2.0 * tol::LINEAR, "{z} {want}");
                        sides.push(z > 0.0);
                    }
                }
                sides.sort_unstable();
                assert_eq!(sides, [false, true], "loop {k}");
            }
        }
    }

    #[test]
    fn loops_nearer_than_a_step_are_each_traced_once() {
        let (turns, off, r) = (6, 1.5, 0.5);
        let path = Curve::Line(crate::geom::Line {
            origin: Vec3::ZERO,
            dir: Vec3::Z,
        });
        for pitch in [0.02, 0.01] {
            let height = turns as f64 * pitch;
            let twist = std::f64::consts::TAU * turns as f64;
            let disc = Profile::circle(Vec2::new(off, 0.0), 2.0 * r);
            let range = (0.0, height);
            let tube = crate::sweep::along_curve(&disc, &Frame::WORLD, &path, range, twist, "tube");
            let tube = tube.unwrap();
            let wall = tube
                .face_ids()
                .map(|f| &tube.face(f).surface)
                .find(|s| matches!(s, Surface::Nurbs(_)))
                .unwrap();
            let plane = Surface::Plane(Plane {
                frame: Frame::new(Vec3::ZERO, Vec3::X, Vec3::Y).unwrap(),
            });
            let region = Aabb {
                min: Vec3::new(-2.0, -2.0, 0.0),
                max: Vec3::new(2.0, 2.0, height),
            };
            // At the distance s from z the disc spans an angle of 2·acos((s² + off² − r²)/2·s·off).
            let seeds: Vec<Point3> = (0..2 * turns)
                .flat_map(|k| {
                    (0..12).map(move |i| {
                        let (sin, cos) = (std::f64::consts::TAU * f64::from(i) / 12.0).sin_cos();
                        let s = off + r * cos;
                        let c = (s * s + off * off - r * r) / (2.0 * s * off);
                        let turn = c.min(1.0).acos().copysign(sin) / std::f64::consts::TAU;
                        let y = if k % 2 == 0 { s } else { -s };
                        Vec3::new(0.0, y, pitch * (0.25 + 0.5 * k as f64 + turn))
                    })
                })
                .collect();
            for (a, b) in [(wall, &plane), (&plane, wall)] {
                let curves = trace(&Ctx::NONE, a, b, &region, &seeds).unwrap().0;
                let mut at: Vec<f64> = curves
                    .iter()
                    .map(|c| {
                        assert!(c.closed);
                        let (lo, hi) = c.range;
                        let p = |i: usize| c.curve.eval(lo + (hi - lo) * i as f64 / 64.0);
                        let (least, most) = (0..64)
                            .map(p)
                            .fold((height, 0.0_f64), |(l, m), p| (l.min(p.z), m.max(p.z)));
                        0.5 * (least + most) / pitch
                    })
                    .collect();
                at.sort_by(f64::total_cmp);
                assert_eq!(at.len(), 2 * turns, "{at:?}");
                for (k, z) in at.iter().enumerate() {
                    assert!((z - (0.25 + 0.5 * k as f64)).abs() <= 0.01, "{at:?}");
                }
            }
        }
    }

    #[test]
    fn a_plane_across_a_steeply_twisted_loft_never_shuttles_between_points() {
        let twist = 0.3;
        let outline = Profile::points(
            &tooth_space(),
            PointsInterp::Smooth {
                corner: 30f64.to_radians(),
            },
            "space",
        )
        .unwrap();
        let sections: Vec<Section> = (0..=8)
            .map(|i| {
                let z = -0.5 + 11.0 * i as f64 / 8.0;
                let x = Vec3::X * (twist * z).cos() + Vec3::Y * (twist * z).sin();
                Section {
                    profile: outline.clone(),
                    frame: Frame::new(Vec3::Z * z, Vec3::Z, x).unwrap(),
                }
            })
            .collect();
        let tool = loft(&sections, false, "g").unwrap();
        let plane = Surface::Plane(Plane {
            frame: Frame::WORLD,
        });
        let region = Aabb {
            min: Vec3::new(-19.16, -5.37, -0.107),
            max: Vec3::new(19.16, 19.16, 0.107),
        };
        let seeds = [Vec3::new(16.98647297164612, -0.6798377134004823, 0.0)];
        // From this seed on the second side face, refinement used to land each step behind the
        // last, and the walk went back and forth between two points to its 20 000-step cap.
        let side = &tool.face(tool.face_ids().nth(1).unwrap()).surface;
        for c in trace(&Ctx::NONE, &plane, side, &region, &seeds).unwrap().0 {
            let Curve::Intersection(fit) = &c.curve else {
                continue;
            };
            let n = fit.approx.control_points().len();
            assert!(n < 2000, "a branch of {n} points");
        }
    }

    #[test]
    fn a_crossing_no_curve_reaches_is_dropped_rather_than_failing_the_fit() {
        let at_z = |z: f64| Frame::WORLD.translated(Vec3::Z * z);
        let section = |profile, z| Section {
            profile,
            frame: at_z(z),
        };
        let a = loft(
            &[
                section(Profile::circle(Vec2::ZERO, 20.0), 0.0),
                section(Profile::rect(Vec2::ZERO, 20.0, 20.0), 30.0),
            ],
            false,
            "lf",
        )
        .unwrap();
        let mut b = a.clone();
        b.transform(&crate::math::Transform::translation(Vec3::new(
            3e-9, 0.0, 0.0,
        )));
        // The sides either side of the ruling through (10, 0, z) touch along it. Traced from the
        // loft's corners, the walk stalls 0.4 mm up and 0.045 mm across from a touching point.
        let side =
            |x: &crate::topo::Brep, i: usize| x.face(x.face_ids().nth(i).unwrap()).surface.clone();
        let (sa, sb) = (side(&a, 0), side(&b, 4));
        let region = Aabb {
            min: Vec3::new(-11.0, -11.0, -1.0),
            max: Vec3::new(11.0, 11.0, 31.0),
        };
        let seeds: Vec<Point3> = a.vertex_ids().map(|v| a.vertex(v).point).collect();
        let (curves, _) = trace(&Ctx::NONE, &sa, &sb, &region, &seeds).unwrap();
        assert!(!curves.is_empty());
    }

    #[test]
    fn crossing_cylinders_trace_two_closed_loops() {
        let a = Surface::Cylinder(Cylinder {
            frame: Frame::new(Vec3::new(-20.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap(),
            radius: 5.0,
        });
        let b = Surface::Cylinder(Cylinder {
            frame: Frame::new(Vec3::new(0.0, -20.0, 0.0), Vec3::Y, Vec3::Z).unwrap(),
            radius: 3.0,
        });
        let region = Aabb {
            min: Vec3::new(-4.0, -6.0, -6.0),
            max: Vec3::new(4.0, 6.0, 6.0),
        };
        let seeds = [Vec3::new(3.0, 4.0, 0.0), Vec3::new(-3.0, -4.0, 0.0)];
        let curves = trace(&Ctx::NONE, &a, &b, &region, &seeds).unwrap().0;
        assert_eq!(curves.len(), 2);
        for c in &curves {
            assert!(c.closed);
            for i in 0..50 {
                let t = c.range.0 + (c.range.1 - c.range.0) * i as f64 / 50.0;
                let p = c.curve.eval(t);
                assert!(signed_distance(&a, p).abs() < 1e-7);
                assert!(signed_distance(&b, p).abs() < 1e-7);
            }
        }
    }

    #[test]
    fn a_loop_on_a_surface_square_to_the_other_is_a_crossing_whichever_is_first() {
        // A rod of radius 4 cut across at z = 7: every point of the disk is nearest the rod on
        // the circle itself, yet the disk's middle is 4 from it.
        let rod = Surface::Cylinder(Cylinder {
            frame: Frame::WORLD,
            radius: 4.0,
        });
        let across = Surface::Plane(Plane {
            frame: Frame::new(Vec3::new(0.0, 0.0, 7.0), Vec3::Z, Vec3::X).unwrap(),
        });
        let region = Aabb {
            min: Vec3::new(-5.0, -5.0, 6.0),
            max: Vec3::new(5.0, 5.0, 8.0),
        };
        let seeds = [Vec3::new(4.0, 0.0, 7.0)];
        for (a, b) in [(&rod, &across), (&across, &rod)] {
            let curves = trace(&Ctx::NONE, a, b, &region, &seeds).unwrap().0;
            assert_eq!(curves.len(), 1);
            let c = &curves[0];
            assert!(c.closed);
            for i in 0..50 {
                let p = c
                    .curve
                    .eval(c.range.0 + (c.range.1 - c.range.0) * i as f64 / 50.0);
                assert!((p.z - 7.0).abs() < 1e-7 && (p.x.hypot(p.y) - 4.0).abs() < 1e-7);
            }
        }
    }

    fn torus(centre: [f64; 3], major: f64, minor: f64) -> Surface {
        Surface::Torus(Torus {
            frame: Frame::new(Vec3::from_array(centre), Vec3::Z, Vec3::X).unwrap(),
            major,
            minor,
        })
    }

    fn assert_on_both(a: &Surface, b: &Surface, curves: &[SsiCurve]) {
        for c in curves {
            for i in 0..=64 {
                let p = c
                    .curve
                    .eval(c.range.0 + (c.range.1 - c.range.0) * i as f64 / 64.0);
                assert!(signed_distance(a, p).abs() <= tol::LINEAR, "{p:?}");
                assert!(signed_distance(b, p).abs() <= tol::LINEAR, "{p:?}");
            }
        }
    }

    #[test]
    fn branches_through_a_point_where_two_tori_touch_end_on_it() {
        // Two root blends, tubes of radius 3 about circles of radius 5 at z 3, touch the plane
        // z = 0 along circles that cross at (3, ±4, 0); there the tori touch each other too.
        let (a, b) = (
            torus([0.0, 0.0, 3.0], 5.0, 3.0),
            torus([6.0, 0.0, 3.0], 5.0, 3.0),
        );
        let region = Aabb {
            min: Vec3::new(1.5, 2.5, -0.5),
            max: Vec3::new(4.5, 5.5, 1.5),
        };
        // On the mirror plane x = 3, which holds one branch through the touching point.
        let seeds = [Vec3::new(3.0, 4.5, 0.03)];
        let (curves, crossings) = trace(&Ctx::NONE, &a, &b, &region, &seeds).unwrap();
        let touch = Vec3::new(3.0, 4.0, 0.0);
        assert!(
            crossings.iter().any(|c| c.dist(touch) <= 1e-9),
            "{crossings:?}"
        );
        assert_on_both(&a, &b, &curves);
        // Both branches through it reach it from each side.
        let ends = curves
            .iter()
            .flat_map(|c| [c.curve.eval(c.range.0), c.curve.eval(c.range.1)])
            .filter(|p| p.dist(touch) <= tol::LINEAR)
            .count();
        assert_eq!(ends, 4);
    }

    #[test]
    fn a_branch_that_ends_on_a_spline_s_edge_keeps_no_point_too_near_it_to_resolve() {
        // A bicubic patch over the square 3 across, bulged a little, cut by the plane y = 1.3:
        // the curve runs from the patch's edge at x = 0 to its edge at x = 3. Toward each edge
        // the walk's steps shrink until it can take none, by which time its points lie a
        // tolerance apart, and the fitted curve would turn between them by their rounding. The
        // branch still ends on both edges, and no two of its knots are nearer than a hundredth
        // of the length a direction is resolved over.
        let ctrl: Vec<Vec3> = (0..4)
            .flat_map(|i| {
                (0..4).map(move |j| {
                    let lift = if (1..3).contains(&i) && (1..3).contains(&j) {
                        0.6
                    } else {
                        0.0
                    };
                    Vec3::new(i as f64, j as f64, lift)
                })
            })
            .collect();
        let clamped = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let patch =
            crate::geom::NurbsSurface::new((3, 3), (clamped.clone(), clamped), (4, 4), ctrl, None)
                .unwrap();
        let seed = patch.eval(0.5, 1.3 / 3.0);
        let a = Surface::Nurbs(Box::new(patch));
        let b = Surface::Plane(Plane {
            frame: Frame::new(Vec3::new(0.0, 1.3, 0.0), Vec3::Y, Vec3::X).unwrap(),
        });
        let region = Aabb {
            min: Vec3::new(-1.0, -1.0, -1.0),
            max: Vec3::new(4.0, 4.0, 2.0),
        };
        let (curves, _) = trace(&Ctx::NONE, &a, &b, &region, &[seed]).unwrap();
        assert_eq!(curves.len(), 1);
        let c = &curves[0];
        let ends = [c.curve.eval(c.range.0), c.curve.eval(c.range.1)];
        let (lo, hi) = if ends[0].x < ends[1].x {
            (ends[0], ends[1])
        } else {
            (ends[1], ends[0])
        };
        assert!(
            lo.x.abs() <= tol::LINEAR && (hi.x - 3.0).abs() <= tol::LINEAR,
            "{ends:?}"
        );
        let Curve::Intersection(fit) = &c.curve else {
            panic!("a traced branch is a fitted curve");
        };
        let mut knots = fit.approx.knots().to_vec();
        knots.dedup();
        let least = knots
            .windows(2)
            .map(|w| w[1] - w[0])
            .fold(f64::INFINITY, f64::min);
        assert!(least >= 1e-2 * tol::RESOLVED, "{least}: {knots:?}");
    }

    #[test]
    fn a_seed_a_hair_from_where_two_tori_touch_traces_the_branches_through_it() {
        // Tubes of radius 4.5 and 3 about circles of radius 8 and 6 touch the plane y = 0 along
        // circles that cross at (6.4, 0, 4.8). A seed 8e-8 mm away on that plane, as an edge's
        // meeting with a face can land, walks into the crossing both ways.
        let tube = |x: f64, y: f64, major: f64, minor: f64| {
            Surface::Torus(Torus {
                frame: Frame::new(Vec3::new(x, y, 0.0), Vec3::Y, Vec3::X).unwrap(),
                major,
                minor,
            })
        };
        let (a, b) = (tube(0.0, 4.5, 8.0, 4.5), tube(10.0, 3.0, 6.0, 3.0));
        let touch = Vec3::new(6.4, 0.0, 4.8);
        let region = Aabb {
            min: Vec3::new(5.0, -0.5, 3.0),
            max: Vec3::new(8.0, 2.0, 6.5),
        };
        let (s, c) = 22.5f64.to_radians().sin_cos();
        let seed = touch + Vec3::new(c, 0.0, s) * 8e-8;
        let (curves, crossings) = trace(&Ctx::NONE, &a, &b, &region, &[seed]).unwrap();
        assert!(crossings.iter().any(|c| c.dist(touch) <= tol::LINEAR));
        assert_on_both(&a, &b, &curves);
        let ends = curves
            .iter()
            .flat_map(|c| [c.curve.eval(c.range.0), c.curve.eval(c.range.1)])
            .filter(|p| p.dist(touch) <= tol::LINEAR)
            .count();
        assert_eq!(ends, 4);
    }

    #[test]
    fn a_curve_that_folds_back_within_micrometres_fits_through_the_fold() {
        // A cylinder's top fillet against a copy moved 1e-5 mm along x: the tube meets the
        // cylinder near z = 17 ± √(6e-5 cos θ), two arcs that turn back into each other at
        // θ = ±90° with a radius of about 1.5e-6 mm.
        let a = Surface::Cylinder(Cylinder {
            frame: Frame::WORLD,
            radius: 20.0,
        });
        let b = torus([1e-5, 0.0, 17.0], 17.0, 3.0);
        let region = Aabb {
            min: Vec3::new(-21.0, -21.0, 16.9),
            max: Vec3::new(21.0, 21.0, 17.1),
        };
        let seeds = [Vec3::new(20.0, 0.0, 17.0077), Vec3::new(20.0, 0.0, 16.9923)];
        let (curves, _) = trace(&Ctx::NONE, &a, &b, &region, &seeds).unwrap();
        assert!(!curves.is_empty());
        assert_on_both(&a, &b, &curves);
    }

    /// The deepest gap [`lens_deeper`] holds to its depth, worked out over the whole loop.
    fn lens_depth(a: &Surface, b: &Surface, br: &Branch) -> f64 {
        let n = br.points.len();
        let mut deepest: f64 = 0.0;
        for i in 0..n {
            let p = br.points[i];
            let across = (0..n)
                .filter(|&j| {
                    let d = (i as isize - j as isize).unsigned_abs();
                    d.min(n - d) >= n / 4
                })
                .min_by(|&j, &k| p.dist(br.points[j]).total_cmp(&p.dist(br.points[k])));
            let Some(j) = across else {
                continue;
            };
            let (ha, hb) = br.uvs[i];
            for (from, to, hint_from, hint_to) in [(a, b, ha, hb), (b, a, hb, ha)] {
                for f in [0.25, 0.5, 0.75] {
                    let x = p.lerp(br.points[j], f);
                    let uf = from.project_onward_at(x, hint_from).0;
                    let q = from.eval(uf.x, uf.y);
                    let ut = to.project_onward_at(q, hint_to).0;
                    let gap = (q - to.eval(ut.x, ut.y)).dot(to.normal(ut.x, ut.y)).abs();
                    deepest = deepest.max(gap);
                }
            }
        }
        deepest
    }

    #[test]
    fn a_lens_is_deeper_than_a_depth_where_its_deepest_gap_is() {
        // Planes at random tilts and heights across a cylinder cut it in closed loops, and a
        // cylinder round a sphere's equator touches it along one: the loop's points lie on both.
        // A hand-written LCG, so every run draws the same planes.
        let mut s = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next = move || {
            s = s
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        let rod = Surface::Cylinder(Cylinder {
            frame: Frame::WORLD,
            radius: 1.0,
        });
        let loop_on = |a: &Surface, b: &Surface, pts: Vec<Point3>| {
            let all = pts.into_iter().map(|p| (p, params(a, b, p))).collect();
            Branch::new(all, true, Vec::new())
        };
        let mut cases = Vec::new();
        for _ in 0..12 {
            let n = Vec3::new(next() - 0.5, next() - 0.5, 1.0).unit().unwrap();
            let h = 4.0 * next() - 2.0;
            let plane = Surface::Plane(Plane {
                frame: Frame::new(Vec3::Z * h, n, n.cross(Vec3::Y).unit().unwrap()).unwrap(),
            });
            // Round the cylinder, at the height where each line along it meets the plane.
            let pts = (0..48)
                .map(|k| {
                    let u = std::f64::consts::TAU * k as f64 / 48.0;
                    let (x, y) = (u.cos(), u.sin());
                    Vec3::new(x, y, h - (n.x * x + n.y * y) / n.z)
                })
                .collect();
            cases.push((rod.clone(), plane.clone(), loop_on(&rod, &plane, pts)));
        }
        let ball = Surface::Sphere(crate::geom::Sphere {
            frame: Frame::WORLD,
            radius: 1.0,
        });
        let equator = (0..48)
            .map(|k| {
                let u = std::f64::consts::TAU * k as f64 / 48.0;
                Vec3::new(u.cos(), u.sin(), 0.0)
            })
            .collect();
        cases.push((ball.clone(), rod.clone(), loop_on(&ball, &rod, equator)));
        let mut parted = 0;
        for (a, b, br) in &cases {
            let deepest = lens_depth(a, b, br);
            parted += usize::from(deepest > tol::LINEAR);
            for depth in [
                0.0,
                tol::LINEAR,
                0.5 * deepest,
                deepest.next_down(),
                deepest,
                deepest.next_up(),
                2.0 * deepest + 1.0,
            ] {
                assert_eq!(lens_deeper(a, b, br, depth), deepest > depth, "{depth}");
            }
        }
        assert_eq!(parted, 12, "every plane cuts and the sphere only touches");
    }
}
