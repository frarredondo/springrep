//! Tangency along a spline boundary that runs across the other
//! spline with the same free parameter.
use super::{Curve, Point3, SsiCurve, Vec3, tol};
use crate::geom::{Bezier, NurbsSurface, bernstein::Net, nets};

fn cross(a: &[Net; 3], b: &[Net; 3]) -> [Net; 3] {
    [0, 1, 2].map(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        a[j].times(&b[k]).minus(&a[k].times(&b[j]))
    })
}

fn slice(p: &Bezier, v: f64, lo: f64, hi: f64) -> (Vec<Vec3>, [Net; 3]) {
    let u = |x: f64| (x - p.lo.x) / (p.hi.x - p.lo.x);
    let t = (v - p.lo.y) / (p.hi.y - p.lo.y);
    let row = |i, j| {
        let (r, c, n) = nets::partial(p, i, j);
        nets::cut(r, c, &n, (u(lo), u(hi)), (t, t))
            .into_iter()
            .step_by(c)
            .collect::<Vec<_>>()
    };
    let net = |pts: Vec<Vec3>| {
        [0, 1, 2].map(|k| Net {
            rows: 1,
            cols: pts.len(),
            c: pts.iter().map(|p| p[k]).collect(),
        })
    };
    (row(0, 0), cross(&net(row(1, 0)), &net(row(0, 1))))
}

/// On each common knot span compare the elevated position coefficients.
/// Bound the sine relative to the cosine using the two normal fields:
/// |N × M| < TANGENT |N · M| also rules out either normal vanishing.
fn certified(a: &NurbsSurface, b: &NurbsSurface, x: f64, y: f64) -> bool {
    let row = |p: &Bezier, v: f64| p.lo.y <= v && v <= p.hi.y;
    let mut compared = false;
    for p in a.beziers().iter().filter(|p| row(p, x)) {
        for q in b.beziers().iter().filter(|q| row(q, y)) {
            let lo = p.lo.x.max(q.lo.x);
            let hi = p.hi.x.min(q.hi.x);
            if lo >= hi {
                continue;
            }
            let (c, n) = slice(p, x, lo, hi);
            let (d, m) = slice(q, y, lo, hi);
            let len = c.len().max(d.len());
            let elevate = |v: &[Vec3]| nets::elevate(1, v.len(), v, 1, len);
            if elevate(&c)
                .iter()
                .zip(elevate(&d))
                .any(|(a, b)| a.dist(b) > tol::LINEAR)
            {
                return false;
            }
            let (min, max) = n[0]
                .times(&m[0])
                .plus(&n[1].times(&m[1]))
                .plus(&n[2].times(&m[2]))
                .range();
            let norm = cross(&n, &m).map(|v| {
                let (l, h) = v.range();
                l.abs().max(h.abs())
            });
            let bound = min.max(-max);
            if !(bound > 0.0 && Vec3::from_array(norm).norm() < tol::TANGENT * bound) {
                return false;
            }
            compared = true;
        }
    }
    compared
}

pub(super) fn take(
    a: &NurbsSurface,
    b: &NurbsSurface,
    seeds: &mut std::borrow::Cow<'_, [Point3]>,
) -> (Vec<SsiCurve>, bool) {
    if seeds.is_empty()
        || [a, b]
            .iter()
            .any(|s| s.weights().is_some() || s.u_period().is_some() || s.v_period().is_some())
    {
        return (vec![], false);
    }
    let ((a0, a1), _) = a.domain();
    let ((b0, b1), _) = b.domain();
    let (lo, hi) = (a0.max(b0), a1.min(b1));
    if lo >= hi {
        return (vec![], false);
    }
    let mut arcs = Vec::new();
    let mut swap = false;
    for (p, q, reverse) in [(a, b, false), (b, a, true)] {
        let (x0, x1) = p.domain().1;
        for x in [x0, x1] {
            for u in [lo, hi] {
                let start = p.eval(u, x);
                if !seeds.iter().any(|s| s.dist(start) <= tol::LINEAR) {
                    continue;
                }
                let y = q.project(start).y;
                if start.dist(q.eval(u, y)) > tol::LINEAR || !certified(p, q, x, y) {
                    continue;
                }
                let curve = Curve::Nurbs(Box::new(p.iso_curve(false, x)));
                let before = seeds.len();
                seeds
                    .to_mut()
                    .retain(|&s| curve.eval(curve.project(s, lo, hi)).dist(s) > tol::LINEAR);
                if seeds.len() < before {
                    if arcs.is_empty() {
                        swap = reverse;
                    }
                    arcs.push(SsiCurve {
                        closed: curve.eval(lo).dist(curve.eval(hi)) <= tol::LINEAR,
                        curve,
                        range: (lo, hi),
                        tangent: true,
                    });
                }
                break;
            }
        }
    }
    (arcs, swap)
}

#[cfg(test)]
mod tests {
    use super::super::{Aabb, Ssi, Surface, intersect};
    use super::*;

    #[test]
    fn a_tangent_patch_edge_and_a_separate_crossing() {
        // z = v²(v-1) on [0,2] meets z=0 along v=0 and v=1.
        // Only the first is tangent. The second sheet extends past v=0.
        let net = [0., 1.]
            .into_iter()
            .flat_map(|u| {
                [0., 0., -4. / 3., 4.]
                    .into_iter()
                    .enumerate()
                    .map(move |(i, z)| Vec3::new(u, 2. * i as f64 / 3., z))
            })
            .collect();
        let a = Surface::Nurbs(Box::new(
            NurbsSurface::new(
                (1, 3),
                (vec![0., 0., 1., 1.], vec![0., 0., 0., 0., 2., 2., 2., 2.]),
                (2, 4),
                net,
                None,
            )
            .unwrap(),
        ));
        let net = [0.25, 0.5, 0.75]
            .into_iter()
            .flat_map(|u| [-1., 2.].map(|v| Vec3::new(u, v, 0.)))
            .collect();
        let b = Surface::Nurbs(Box::new(
            NurbsSurface::new(
                (1, 1),
                (vec![0.25, 0.25, 0.5, 0.75, 0.75], vec![-1., -1., 2., 2.]),
                (3, 2),
                net,
                None,
            )
            .unwrap(),
        ));
        let region = Aabb {
            min: Vec3::new(0., -1., -1.),
            max: Vec3::new(1., 2., 4.),
        };
        for (p, q) in [(&a, &b), (&b, &a)] {
            let Ssi::Curves { curves, .. } = intersect(p, q, &region, &mut || {
                vec![Vec3::X * 0.25, Vec3::X * 0.5 + Vec3::Y]
            })
            .unwrap() else {
                panic!()
            };
            assert_eq!(curves.len(), 2);
            assert_eq!(curves.iter().filter(|c| c.tangent).count(), 1);
            for c in curves {
                let y = if c.tangent { 0. } else { 1. };
                for x in [0.25, 0.5, 0.75] {
                    let r = Vec3::new(x, y, 0.);
                    let t = c.curve.project(r, c.range.0, c.range.1);
                    assert!(c.curve.eval(t).dist(r) <= tol::LINEAR);
                }
            }
        }
    }

    #[test]
    fn a_gap_or_a_tilt_between_the_ends_rules_out_tangency() {
        let sheet = |gap: f64, tilt: f64| {
            let net = [0., 0.5, 1.]
                .into_iter()
                .flat_map(|u| {
                    [0., 1.].map(|v| Vec3::new(u, v, 4. * u * (1. - u) * (gap + v * tilt)))
                })
                .collect();
            NurbsSurface::new(
                (2, 1),
                (vec![0., 0., 0., 1., 1., 1.], vec![0., 0., 1., 1.]),
                (3, 2),
                net,
                None,
            )
            .unwrap()
        };
        let flat = sheet(0., 0.);
        for other in [sheet(1e-4, 0.), sheet(0., 1e-3)] {
            let mut seeds = std::borrow::Cow::Owned(vec![Vec3::ZERO, Vec3::X]);
            assert!(take(&flat, &other, &mut seeds).0.is_empty());
            assert_eq!(seeds.len(), 2);
        }
    }
}
