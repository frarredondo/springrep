//! Transverse intersections that follow a common side of two spline patches.
use super::{Curve, Point3, SsiCurve, Surface, tol};
use crate::geom::{NurbsCurve, NurbsSurface, bezier_runs, nets};
use crate::math::Vec3;
use std::borrow::Cow;

fn sides(s: &NurbsSurface) -> [(bool, f64); 4] {
    let ((u, x), (v, y)) = s.domain();
    [(true, u), (true, x), (false, v), (false, y)]
}

// In the same polynomial basis the gap is a convex combination of the
// control point differences, including between knots.
fn together(a: &NurbsCurve, b: &NurbsCurve, lo: f64, hi: f64) -> bool {
    let mut cuts = vec![lo, hi];
    for c in [a, b] {
        cuts.extend(c.breakpoints(lo, hi));
    }
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let runs =
        |c: &NurbsCurve| bezier_runs(c.degree(), c.knots(), &c.homogeneous(), &cuts).map(|r| r.0);
    let (Some(xs), Some(ys)) = (runs(a), runs(b)) else {
        return false;
    };
    let size = 1 + a.degree().max(b.degree());
    let elevate = |row: Vec<[f64; 4]>| {
        let v: Vec<_> = row
            .into_iter()
            .map(|p| Vec3::new(p[0], p[1], p[2]))
            .collect();
        nets::elevate(1, v.len(), &v, 1, size)
    };
    xs.into_iter().zip(ys).all(|(x, y)| {
        elevate(x)
            .into_iter()
            .zip(elevate(y))
            .all(|(p, q)| p.dist(q) <= tol::LINEAR)
    })
}

pub(super) fn take(
    first: &Surface,
    second: &Surface,
    seeds: &mut Cow<'_, [Point3]>,
) -> Vec<SsiCurve> {
    let (Surface::Nurbs(a), Surface::Nurbs(b)) = (first, second) else {
        return vec![];
    };
    if seeds.is_empty()
        || [a.as_ref(), b.as_ref()]
            .iter()
            .any(|s| s.weights().is_some() || s.u_period().is_some() || s.v_period().is_some())
    {
        return vec![];
    }
    let mut arcs = Vec::new();
    for (along, at) in sides(a) {
        let side = a.iso_curve(along, at);
        let (l, h) = side.domain();
        for (other, fixed) in sides(b) {
            let (from, to) = if other { b.domain().1 } else { b.domain().0 };
            let (lo, hi) = (l.max(from), h.min(to));
            let uv = |v: bool, x: f64, t: f64| if v { (x, t) } else { (t, x) };
            let (u, v) = uv(other, fixed, lo);
            if lo >= hi
                || side.eval(lo).dist(b.eval(u, v)) > tol::LINEAR
                || !together(&side, &b.iso_curve(other, fixed), lo, hi)
            {
                continue;
            }
            let curve = Curve::Nurbs(Box::new(side.clone()));
            // Only consume transverse seeds. At a tangency another branch
            // can pass through the very same point.
            let on = |p: &Point3| {
                let t = curve.project(*p, lo, hi);
                let normal = |s: &NurbsSurface, (u, v)| {
                    let (_, x, y) = s.d1(u, v);
                    x.cross(y).unit_or_zero()
                };
                curve.eval(t).dist(*p) <= tol::LINEAR
                    && normal(a, uv(along, at, t))
                        .cross(normal(b, uv(other, fixed, t)))
                        .norm()
                        > tol::TANGENT
            };
            if seeds.iter().any(on) {
                // The walker refines approximate seeds before starting.
                // Keep a seed at a tangency even if it lies on the side.
                seeds.to_mut().retain(|p| {
                    if on(p) {
                        return false;
                    }
                    let Some((r, (x, y))) =
                        crate::geom::refine_onto_both_near(first, second, *p, None)
                    else {
                        return true;
                    };
                    !on(&r)
                        || first.normal(x.x, x.y).cross(second.normal(y.x, y.y)).norm()
                            <= tol::TANGENT
                });
                arcs.push(SsiCurve {
                    closed: curve.eval(lo).dist(curve.eval(hi)) <= tol::LINEAR,
                    curve,
                    range: (lo, hi),
                    tangent: false,
                });
                break;
            }
        }
    }
    arcs
}

// A walk started at a tangency may trace a short piece of the side again.
// Bound both curves against the same chord. The side covers every projection
// along that chord by continuity, so the two hull radii bound the distance
// from every point of the walk to the side.
pub(super) fn covers(side: &SsiCurve, walk: &SsiCurve) -> bool {
    let (Curve::Nurbs(n), Some(s)) = (&side.curve, walk.curve.spline()) else {
        return false;
    };
    let project = |t| side.curve.project(s.eval(t), side.range.0, side.range.1);
    let (a, b) = (project(walk.range.0), project(walk.range.1));
    let (lo, hi) = (a.min(b), a.max(b));
    let p = n.eval(lo);
    let d = n.eval(hi) - p;
    if d.norm2() == 0.0 {
        return false;
    }
    let gap = |q: Vec3| q.dist(p + d * ((q - p).dot(d) / d.norm2()).clamp(0., 1.));
    let r = s
        .control_points()
        .iter()
        .map(|&q| gap(q))
        .fold(0.0, f64::max);
    if r > tol::LINEAR {
        return false;
    }
    let mut cuts = vec![lo];
    cuts.extend(n.breakpoints(lo, hi));
    cuts.push(hi);
    cuts.dedup();
    let Some((runs, _)) = bezier_runs(n.degree(), n.knots(), &n.homogeneous(), &cuts) else {
        return false;
    };
    runs.iter()
        .flatten()
        .all(|q| gap(Vec3::new(q[0], q[1], q[2])) + r <= tol::LINEAR)
}
