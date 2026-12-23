//! Identify the part of a surface boundary an independently fitted edge follows.

use super::{Curve, Vec3, tol};
use crate::geom::{bernstein::Net, bezier_runs};

type Range = (f64, f64);

/// The edge can have its own knots, parameter scale and direction.
/// Projecting its ends only proposes a correspondence. Accept it
/// only if the two curves stay together over every common span.
pub(super) fn along(edge: &Curve, range: Range, side: &Curve) -> Option<Range> {
    let (a, b) = side.domain();
    if side.period().is_some() {
        return None;
    }
    let (lo, hi) = (range.0.min(range.1), range.0.max(range.1));
    if lo >= hi {
        return None;
    }
    if lo >= a && hi <= b && (edge == side || close(edge, (lo, hi), side, (lo, hi))) {
        return Some((lo, hi));
    }
    let u = side.project(edge.eval(lo), a, b);
    let v = side.project(edge.eval(hi), a, b);
    (u != v && close(edge, (lo, hi), side, (u, v))).then_some((u.min(v), u.max(v)))
}

/// Homogeneous Bézier coefficients in traversal order, splitting at
/// the union of both curves' normalized breakpoints.
fn runs(c: &Curve, (a, b): Range, cuts: &[f64]) -> Option<Vec<Vec<[f64; 4]>>> {
    let (degree, knots, mut pts) = match c {
        Curve::Nurbs(n) => (n.degree(), n.knots(), n.homogeneous()),
        _ => {
            let s = c.spline()?;
            (
                s.degree(),
                s.knots(),
                s.control_points()
                    .iter()
                    .map(|p| [p.x, p.y, p.z, 1.])
                    .collect(),
            )
        }
    };
    let mut k: Vec<_> = knots.iter().map(|&t| (t - a) / (b - a)).collect();
    if b < a {
        k.reverse();
        pts.reverse();
    }
    let (runs, _) = bezier_runs(degree, &k, &pts, cuts)?;
    Some(runs)
}

fn close(edge: &Curve, r: Range, side: &Curve, q: Range) -> bool {
    if edge.eval(r.0).dist(side.eval(q.0)) > tol::LINEAR
        || edge.eval(r.1).dist(side.eval(q.1)) > tol::LINEAR
    {
        return false;
    }
    let mut cuts = vec![0., 1.];
    for (c, (a, b)) in [(edge, r), (side, q)] {
        cuts.extend(
            c.breakpoints(a.min(b), a.max(b))
                .into_iter()
                .map(|t| (t - a) / (b - a)),
        );
    }
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let (Some(x), Some(y)) = (runs(edge, r, &cuts), runs(side, q, &cuts)) else {
        return false;
    };
    // The difference P/W - Q/V has control vectors (PV-QW)ᵢ/(WV)ᵢ
    // and positive weights (WV)ᵢ. Their convex hull bounds the gap
    // even for different degrees or rational weights.
    let net = |row: &[[f64; 4]], i: usize| Net {
        rows: 1,
        cols: row.len(),
        c: row.iter().map(|p| p[i]).collect(),
    };
    x.iter().zip(y.iter()).all(|(p, q)| {
        let (w, v) = (net(p, 3), net(q, 3));
        let den = w.times(&v);
        let [dx, dy, dz] = [0, 1, 2].map(|k| net(p, k).times(&v).minus(&net(q, k).times(&w)));
        den.c.iter().enumerate().all(|(i, &weight)| {
            weight > 0. && Vec3::new(dx.c[i], dy.c[i], dz.c[i]).norm() <= weight * tol::LINEAR
        })
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::{BSpline, NurbsCurve};

    #[test]
    fn different_knots_and_direction_are_allowed_but_an_interior_gap_is_not() {
        let side = Curve::Nurbs(Box::new(
            NurbsCurve::new(
                1,
                vec![0., 0., 0.4, 1., 1.],
                vec![Vec3::ZERO, Vec3::X * 0.4, Vec3::X],
                None,
            )
            .unwrap(),
        ));
        let edge = |lift| {
            Curve::BSpline(
                BSpline::new(
                    2,
                    vec![2., 2., 2., 3., 3., 3.],
                    vec![Vec3::X, Vec3::X * 0.5 + Vec3::Y * lift, Vec3::ZERO],
                )
                .unwrap(),
            )
        };
        assert_eq!(along(&edge(4e-9), (2., 3.), &side), Some((0., 1.)));
        assert!(along(&edge(4. * tol::LINEAR), (2., 3.), &side).is_none());
    }
}
