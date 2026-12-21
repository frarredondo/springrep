//! Stretches of curves as rational Bézier pieces, so that a polynomial in a piece's homogeneous
//! points and their derivatives has Bernstein coefficients whose sign changes find its roots
//! (R. T. Farouki and V. T. Rajan, "Algorithms for polynomials in Bernstein form", CAGD 5, 1988).
//! A spline is cut at its knots, and a circle or ellipse into arcs of at most a quarter turn, each
//! a rational quadratic (L. Piegl and W. Tiller, *The NURBS Book*, 2nd ed., 1997, §5.3 and §7.3).

use std::f64::consts::FRAC_PI_2;

use crate::{
    geom::{
        Curve, Ruled,
        bernstein::{Net, bernstein_roots, scalar_casteljau},
        bezier_runs,
    },
    math::{Point3, Vec3},
};

/// A stretch of a curve as a rational Bézier curve over `s` in `[0, 1]`, with homogeneous control
/// points `(w·x, w·y, w·z, w)`, its parameter running from `t0` to `t1` as `s` rises: in step with
/// it, or round an arc.
#[derive(Clone, Debug)]
pub(super) struct Piece {
    points: Vec<[f64; 4]>,
    t0: f64,
    t1: f64,
    arc: bool,
}

impl Piece {
    /// The curve's parameter at `s`.
    pub(super) fn at(&self, s: f64) -> f64 {
        if !self.arc {
            return self.t0 + (self.t1 - self.t0) * s;
        }
        let mid = self.t0.midpoint(self.t1);
        let [c, w] =
            [f64::cos, f64::sin].map(|f| scalar_casteljau(&[self.t0, mid, self.t1].map(f), s));
        let (sin, cos) = mid.sin_cos();
        mid + (w * cos - c * sin).atan2(c * cos + w * sin)
    }

    /// The coordinate along `axis` measured from `origin`, times the weight, and the weight.
    fn along(&self, origin: Point3, axis: Vec3) -> [Net; 2] {
        let net = |f: &dyn Fn(&[f64; 4]) -> f64| Net {
            rows: self.points.len(),
            cols: 1,
            c: self.points.iter().map(f).collect(),
        };
        [
            net(&|h| (0..3).map(|k| (h[k] - origin[k] * h[3]) * axis[k]).sum()),
            net(&|h| h[3]),
        ]
    }
}

/// How many arcs of at most a quarter turn cover `sweep`.
pub(super) fn quarters(sweep: f64) -> usize {
    (sweep.abs() / FRAC_PI_2).ceil().max(1.0) as usize
}

/// The pieces of `c` from `t0` to `t1`, cut at its knots, a circle or ellipse into `arcs` arcs of
/// equal turns; `None` for an intersection curve, and where the stretch cannot be cut so.
pub(super) fn pieces(c: &Curve, t0: f64, t1: f64, arcs: usize) -> Option<Vec<Piece>> {
    let (origin, x, y) = match c {
        Curve::Line(l) => {
            let points = [t0, t1].map(|t| {
                let p = l.origin + l.dir * t;
                [p.x, p.y, p.z, 1.0]
            });
            let (points, arc) = (points.to_vec(), false);
            return Some(vec![Piece {
                points,
                t0,
                t1,
                arc,
            }]);
        }
        Curve::Circle(c) => (c.frame.origin, c.frame.x * c.radius, c.frame.y * c.radius),
        Curve::Ellipse(e) => (e.frame.origin, e.frame.x * e.major, e.frame.y * e.minor),
        _ => return spline_pieces(c, t0, t1),
    };
    let turn = |k: usize| t0 + (t1 - t0) * k as f64 / arcs as f64;
    let pieces = (0..arcs).map(|k| {
        let (a, z) = (turn(k), turn(k + 1));
        let (mid, half) = (a.midpoint(z), 0.5 * (z - a));
        let points = [(a, 1.0), (mid, half.cos()), (z, 1.0)]
            .map(|(angle, w)| {
                // The middle point lies at `mid` on the tangents at the ends, `1 / cos(half)` out.
                let (sin, cos) = angle.sin_cos();
                let p = origin * w + x * cos + y * sin;
                [p.x, p.y, p.z, w]
            })
            .to_vec();
        Piece {
            points,
            t0: a,
            t1: z,
            arc: true,
        }
    });
    Some(pieces.collect())
}

/// The pieces of a spline from `t0` to `t1`, one to each knot span: an end within rounding of a
/// knot is taken as on it.
fn spline_pieces(c: &Curve, t0: f64, t1: f64) -> Option<Vec<Piece>> {
    let (lo, hi) = (t0.min(t1), t0.max(t1));
    let shift = |d0: f64, period: f64| ((lo - d0) / period).floor() * period;
    let (p, knots, points, shift) = match c {
        Curve::BSpline(b) => {
            let (b, shift) = match b.period() {
                Some(period) => {
                    let shift = shift(b.domain().0, period);
                    (b.opened_at(lo - shift).ok()?, shift)
                }
                None => (b.clone(), 0.0),
            };
            let points = b.control_points().iter().map(|p| [p.x, p.y, p.z, 1.0]);
            (b.degree(), b.knots().to_vec(), points.collect(), shift)
        }
        Curve::Nurbs(n) => match n.period() {
            Some(period) => {
                let (knots, points) = n.unrolled();
                (n.degree(), knots, points, shift(n.domain().0, period))
            }
            None => (n.degree(), n.knots().to_vec(), n.homogeneous(), 0.0),
        },
        _ => return None,
    };
    if points.iter().any(|h: &[f64; 4]| h[3] <= 0.0) {
        return None;
    }
    let near = 1e-12 * (hi - lo).max(lo.abs()).max(hi.abs());
    let snap = |t: f64| {
        let t = t - shift;
        knots
            .iter()
            .copied()
            .find(|k| (k - t).abs() <= near)
            .unwrap_or(t)
    };
    let (lo, hi) = (snap(lo), snap(hi));
    let mut splits = vec![lo];
    splits.extend(knots.iter().copied().filter(|&k| k > lo && k < hi));
    splits.dedup();
    splits.push(hi);
    let (runs, _) = bezier_runs(p, &knots, &points, &splits)?;
    let mut pieces: Vec<Piece> = runs
        .into_iter()
        .zip(splits.windows(2))
        .map(|(points, w)| Piece {
            points,
            t0: w[0] + shift,
            t1: w[1] + shift,
            arc: false,
        })
        .collect();
    if t0 > t1 {
        pieces.reverse();
        for piece in &mut pieces {
            piece.points.reverse();
            (piece.t0, piece.t1) = (piece.t1, piece.t0);
        }
    }
    Some(pieces)
}

/// The two ends of a ruled surface from `u0` to `u1` over each of `stretches`, as pairs of pieces
/// in one `s`, with `u` at each `s`: where both are lines or splines, cut at `stretches`, the
/// surface's breakpoints, or both circles or ellipses turning at one rate, or one of them a point,
/// as any curve over one parameter is.
/// `None` for others, which are polynomial or rational in no one parameter.
pub(super) fn ruled_pieces(r: &Ruled, stretches: &[f64]) -> Option<Vec<(Piece, Piece, Turn)>> {
    let at = |range: (f64, f64), u: f64| range.0 + (range.1 - range.0) * u;
    let fixed = |c: &Curve, range: (f64, f64)| {
        (range.0 == range.1).then(|| {
            let p = c.eval(range.0);
            [p.x, p.y, p.z, 1.0]
        })
    };
    let held = |point| Piece {
        points: vec![point],
        t0: 0.0,
        t1: 0.0,
        arc: false,
    };
    let arc = |c: &Curve, range| {
        matches!(c, Curve::Circle(_) | Curve::Ellipse(_)) && fixed(c, range).is_none()
    };
    let (u0, u1) = (stretches[0], stretches[stretches.len() - 1]);
    let turning = |c: &Curve, range: (f64, f64), n| pieces(c, at(range, u0), at(range, u1), n);
    let point = |c: &Curve, range| {
        if let Some(point) = fixed(c, range) {
            return Some(point);
        }
        let pieces = turning(c, range, 1)?;
        let first = pieces[0].points[0];
        let held = |h: &[f64; 4]| (0..3).all(|k| h[k] / h[3] == first[k] / first[3]);
        pieces
            .iter()
            .all(|piece| piece.points.iter().all(held))
            .then(|| first.map(|x| x / first[3]))
    };
    let rate = |range: (f64, f64)| range.1 - range.0;
    let mut out = Vec::new();
    let (a_arc, b_arc) = (arc(&r.a, r.a_range), arc(&r.b, r.b_range));
    match (a_arc, b_arc) {
        (false, false) => {
            for w in stretches.windows(2) {
                let one = |c: &Curve, range| match fixed(c, range) {
                    Some(point) => Some(held(point)),
                    None => match pieces(c, at(range, w[0]), at(range, w[1]), 1) {
                        Some(mut p) if p.len() == 1 => p.pop(),
                        _ => None,
                    },
                };
                let (a, b) = (one(&r.a, r.a_range)?, one(&r.b, r.b_range)?);
                let (from, to) = (w[0], w[1]);
                out.push((a, b, Turn::Even(from, to)));
            }
        }
        (true, true)
            if (rate(r.a_range).abs() - rate(r.b_range).abs()).abs()
                <= 1e-12 * rate(r.a_range).abs() =>
        {
            let n = quarters(rate(r.a_range) * (u1 - u0));
            let (a, b) = (turning(&r.a, r.a_range, n)?, turning(&r.b, r.b_range, n)?);
            for (a, b) in a.into_iter().zip(b) {
                let turn = Turn::Arc(a.clone(), r.a_range);
                out.push((a, b, turn));
            }
        }
        (true, false) | (false, true) => {
            let (round, range, point) = if a_arc {
                (&r.a, r.a_range, point(&r.b, r.b_range)?)
            } else {
                (&r.b, r.b_range, point(&r.a, r.a_range)?)
            };
            let n = quarters(rate(range) * (u1 - u0));
            for piece in turning(round, range, n)? {
                let held = held(point);
                let turn = Turn::Arc(piece.clone(), range);
                out.push(if a_arc {
                    (piece, held, turn)
                } else {
                    (held, piece, turn)
                });
            }
        }
        (true, true) => return None,
    }
    Some(out)
}

/// How `u` runs with `s` over a pair of ruled pieces: in step, or with the angle of an arc of an
/// end over its range.
pub(super) enum Turn {
    Even(f64, f64),
    Arc(Piece, (f64, f64)),
}

impl Turn {
    pub(super) fn u(&self, s: f64) -> f64 {
        match self {
            Turn::Even(from, to) => from + (to - from) * s,
            Turn::Arc(piece, range) => (piece.at(s) - range.0) / (range.1 - range.0),
        }
    }
}

/// `(S_u × S_v)·d` along the ends `v = 0` and `v = 1` of a ruled surface whose ends are `a` and
/// `b` in one `s`, times positive factors, with `x × y = d`: with `a = X / W` and `b = Y / V`,
/// `S_u = (X′W − XW′) / W²` or `(Y′V − YV′) / V²` and `S_v = (YW − XV) / (WV)`.
pub(super) fn ruled_ends(a: &Piece, b: &Piece, x: Vec3, y: Vec3) -> [Net; 2] {
    let first = a.points[0];
    let origin = Point3::new(first[0], first[1], first[2]) / first[3];
    let rate =
        |[p, w]: &[Net; 2]| less(&p.derivative(true).times(w), &p.times(&w.derivative(true)));
    let (ax, ay, bx, by) = (
        a.along(origin, x),
        a.along(origin, y),
        b.along(origin, x),
        b.along(origin, y),
    );
    let across = |[p, w]: &[Net; 2], [q, v]: &[Net; 2]| less(&q.times(w), &p.times(v));
    let (sv_x, sv_y) = (across(&ax, &bx), across(&ay, &by));
    let end = |su_x: Net, su_y: Net| less(&su_x.times(&sv_y), &su_y.times(&sv_x));
    [end(rate(&ax), rate(&ay)), end(rate(&bx), rate(&by))]
}

/// The sign, where the meridian `m` is not square to the axis, of how much faster an angled
/// revolution's outline turns round the axis than it runs along the meridian. With `h = (x, y, w)`
/// the meridian in `radial` and `axis` from `origin`, its point is `(x, y) / w`, its tangent
/// `(X, Y) / w²` with `X = x′w − xw′` and `Y = y′w − yw′`, and its curvature's numerator
/// `det(h, h′, h″) / w³`, so `(r·slope_v)² − |C′|²·slope_u²` times `Y²·w⁸` is
/// `d_z²·x²·det²·w⁴ − (X² + Y²)(A²·Y² − d_z²·X²)·Y²`, `d_z` the view's part along the axis and `A`
/// its part across it.
pub(super) fn revolution_faster(
    m: &Piece,
    origin: Point3,
    radial: Vec3,
    axis: Vec3,
    axial: f64,
    amplitude: f64,
) -> Net {
    let ([x, w], [y, _]) = (m.along(origin, radial), m.along(origin, axis));
    let d = |n: &Net| n.derivative(true);
    let (x1, y1, w1) = (d(&x), d(&y), d(&w));
    let (x2, y2, w2) = (d(&x1), d(&y1), d(&w1));
    let det = less(
        &x.times(&less(&y1.times(&w2), &y2.times(&w1))),
        &y.times(&less(&x1.times(&w2), &x2.times(&w1))),
    );
    let det = plus(&det, &w.times(&less(&x1.times(&y2), &x2.times(&y1))));
    let (sx, sy) = (
        less(&x1.times(&w), &x.times(&w1)),
        less(&y1.times(&w), &y.times(&w1)),
    );
    let w2 = w.times(&w);
    let (xx, yy) = (sx.times(&sx), sy.times(&sy));
    let first = x.times(&x).times(&det.times(&det)).times(&w2.times(&w2));
    let across = less(&yy.scaled(amplitude * amplitude), &xx.scaled(axial * axial));
    less(
        &first.scaled(axial * axial),
        &plus(&xx, &yy).times(&across).times(&yy),
    )
}

/// Where each of consecutive pieces' polynomials, given by their Bernstein coefficients, changes
/// sign: inside a piece, as `(piece, s)`, or where one meets the next, as `(piece, 1)`, as where
/// one that is zero throughout meets one that is not.
pub(super) fn sign_changes(nets: &[Net]) -> Vec<(usize, f64)> {
    let mut out = Vec::new();
    for (i, net) in nets.iter().enumerate() {
        let mut roots = Vec::new();
        bernstein_roots(&net.c, 0.0, 1.0, 32, &mut roots);
        out.extend(roots.into_iter().map(|s| (i, s)));
        if let Some(next) = nets.get(i + 1) {
            let before = net.c.iter().rev().find(|c| **c != 0.0);
            let after = next.c.iter().find(|c| **c != 0.0);
            if before.map(|a| *a > 0.0) != after.map(|b| *b > 0.0) {
                out.push((i, 1.0));
            }
        }
    }
    out
}

/// `a − b`, the one of lower degree raised to the other's.
fn less(a: &Net, b: &Net) -> Net {
    plus(a, &b.scaled(-1.0))
}

fn plus(a: &Net, b: &Net) -> Net {
    let raised = |n: &Net, rows: usize| {
        n.times(&Net {
            rows: rows + 1 - n.rows,
            cols: 1,
            c: vec![1.0; rows + 1 - n.rows],
        })
    };
    let rows = a.rows.max(b.rows);
    raised(a, rows).plus(&raised(b, rows))
}
