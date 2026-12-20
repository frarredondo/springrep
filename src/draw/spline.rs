//! Outlines of spline faces: where `g = (S_u × S_v)·d` changes sign. On a Bézier patch with
//! homogeneous coordinates `X` and weight `W`, `W⁴·(S_u × S_v) = W·(W·X_u × X_v − W_u·X × X_v −
//! W_v·X_u × X)`, so the sign of `g` is that of a polynomial whose Bernstein coefficients bound it
//! (R. T. Farouki and V. T. Rajan, "Algorithms for polynomials in Bernstein form", CAGD 5, 1988).
//! Halving the patch until each piece is clear of zero, or monotone across one parameter, finds
//! every branch and closed loop, since a loop inside a piece would hold a point where both of
//! the polynomial's derivatives vanish.

use super::{StrokeCurve, grazing};
use crate::{
    geom::{
        Bezier, NurbsSurface, Surface,
        bernstein::{Net, bernstein_roots},
    },
    math::{Point3, Vec2, Vec3},
    measure::uv_bounds,
    numeric::bisect,
    tol,
};

/// The most pieces one face's search looks at before it leaves the rest out.
const BUDGET: usize = 1 << 14;

/// Halvings of a patch before a piece whose polynomial changes sign and is monotone across
/// neither parameter is taken as a point where its gradient vanishes, and left out.
const DEPTH: u32 = 32;

/// Steps of each arc traced across a piece.
const STEPS: usize = 8;

/// A branch of a spline face's outline, as a polyline traced on it in its parameters, taken by its
/// length. Its point is the polyline's, moved onto `g = 0` along the gradient of `g`, and its
/// tangent runs square to that gradient at the polyline's speed.
#[derive(Clone, Debug)]
pub(super) struct SplineOutline {
    surface: Surface,
    view: Vec3,
    path: Vec<Vec2>,
    lengths: Vec<f64>,
}

impl SplineOutline {
    pub(super) fn surface(&self) -> &Surface {
        &self.surface
    }

    pub(super) fn uv(&self, t: f64) -> Vec2 {
        self.at(t).0
    }

    pub(super) fn d1(&self, t: f64) -> (Point3, Vec3) {
        let (uv, along) = self.at(t);
        let (_, g_u, g_v) = grazing(&self.surface, self.view, uv.x, uv.y);
        let square = Vec2::new(-g_v, g_u);
        let rate = match square.norm() {
            0.0 => along,
            norm if square.dot(along) < 0.0 => -square / norm,
            norm => square / norm,
        };
        let (p, su, sv) = self.surface.d1(uv.x, uv.y);
        (p, su * rate.x + sv * rate.y)
    }

    /// The point at `t` and the polyline's direction there.
    fn at(&self, t: f64) -> (Vec2, Vec2) {
        let k = self
            .lengths
            .partition_point(|&l| l <= t)
            .clamp(1, self.lengths.len() - 1);
        let (a, b) = (self.path[k - 1], self.path[k]);
        let along = (b - a) / (self.lengths[k] - self.lengths[k - 1]);
        let start = a + along * (t - self.lengths[k - 1]);
        let (_, g_u, g_v) = grazing(&self.surface, self.view, start.x, start.y);
        let normal = Vec2::new(g_u, g_v);
        let mut reach = 0.0;
        for _ in 0..30 {
            let q = start + normal * reach;
            let (g, g_u, g_v) = grazing(&self.surface, self.view, q.x, q.y);
            let slope = Vec2::new(g_u, g_v).dot(normal);
            if slope == 0.0 {
                break;
            }
            let step = g / slope;
            reach -= step;
            if (normal * step).norm() <= 1e-15 * (1.0 + q.norm()) {
                break;
            }
        }
        (start + normal * reach, along)
    }
}

/// The branches and loops of the outline of `n` seen along `d`, over the parameter box of
/// `polys`, joined across the pieces of the search.
pub(super) fn outlines(
    s: &Surface,
    n: &NurbsSurface,
    polys: &[Vec<Vec2>],
    d: Vec3,
) -> Vec<(StrokeCurve, f64, f64)> {
    let (lo, hi) = uv_bounds(polys);
    if !(lo.x < hi.x && lo.y < hi.y) {
        return Vec::new();
    }
    let mut search = Search {
        lo,
        hi,
        periodic: (n.u_period().is_some(), n.v_period().is_some()),
        negligible: 0.0,
        pieces: 0,
        arcs: Vec::new(),
    };
    let x = d.any_perpendicular();
    let y = d.cross(x);
    for bz in n.beziers() {
        if !search.reaches(bz.lo, bz.hi) {
            continue;
        }
        let Some((net, negligible)) = numerator(bz, n.weights().is_some(), x, y) else {
            continue;
        };
        search.negligible = negligible;
        search.split(net, bz.lo, bz.hi, 0);
    }
    let near = 1e-8 * (hi - lo).norm();
    chains(search.arcs, near)
        .into_iter()
        .filter_map(|path| {
            let mut lengths = vec![0.0];
            for w in path.windows(2) {
                lengths.push(lengths[lengths.len() - 1] + w[0].dist(w[1]));
            }
            let length = lengths[lengths.len() - 1];
            let outline = SplineOutline {
                surface: s.clone(),
                view: d,
                path,
                lengths,
            };
            (length > 0.0).then(|| (StrokeCurve::SplineOutline(outline), 0.0, length))
        })
        .collect()
}

/// The numerator of `g` over the patch `bz`, with `x` and `y` square to the view: `g` depends
/// only on the patch's projection `P = X·x`, `Q = X·y`, taken about the middle of its box. With
/// it, the size below which a coefficient counts as zero: `tol::ANGULAR` times a bound on the
/// numerator of `|S_u × S_v|`, so that where the view lies within that angle of the surface
/// throughout, as along a flat face seen edge on, nothing is drawn.
fn numerator(bz: &Bezier, rational: bool, x: Vec3, y: Vec3) -> Option<(Net, f64)> {
    let (rows, cols) = bz.shape();
    let points = bz.points();
    let bb = bz.bbox();
    let centre = (bb.min + bb.max) * 0.5;
    let net = |f: &dyn Fn(&[f64; 4]) -> f64| Net {
        rows,
        cols,
        c: points.iter().map(f).collect(),
    };
    let w = net(&|h| h[3]);
    if w.range().0 <= 0.0 {
        return None;
    }
    let along = |axis: Vec3| {
        net(&|h| {
            (0..3)
                .map(|k| (h[k] - centre[k] * h[3]) * axis[k])
                .sum::<f64>()
        })
    };
    let (p, q) = (along(x), along(y));
    let (p_u, p_v, q_u, q_v) = (
        p.derivative(true),
        p.derivative(false),
        q.derivative(true),
        q.derivative(false),
    );
    let jacobian = p_u.times(&q_v).minus(&q_u.times(&p_v));
    let (w_u, w_v) = (w.derivative(true), w.derivative(false));
    let numerator = if rational {
        w.times(&jacobian)
            .minus(&w_u.times(&p.times(&q_v).minus(&q.times(&p_v))))
            .minus(&w_v.times(&p_u.times(&q).minus(&q_u.times(&p))))
    } else {
        jacobian
    };
    let size = |n: &Net| {
        let (lo, hi) = n.range();
        lo.abs().max(hi.abs())
    };
    let (sx, sx_u, sx_v) = [x, y, x.cross(y)]
        .into_iter()
        .fold((0.0, 0.0, 0.0), |m, axis| {
            let c = along(axis);
            (
                f64::max(m.0, size(&c)),
                f64::max(m.1, size(&c.derivative(true))),
                f64::max(m.2, size(&c.derivative(false))),
            )
        });
    let scale = size(&w) * sx_u * sx_v + size(&w_u) * sx * sx_v + size(&w_v) * sx_u * sx;
    Some((numerator, tol::ANGULAR * scale))
}

struct Search {
    lo: Vec2,
    hi: Vec2,
    periodic: (bool, bool),
    negligible: f64,
    pieces: usize,
    arcs: Vec<Vec<Vec2>>,
}

impl Search {
    /// Whether the piece `lo`–`hi` reaches the face's box, along a periodic parameter wherever it
    /// lies.
    fn reaches(&self, lo: Vec2, hi: Vec2) -> bool {
        (self.periodic.0 || (lo.x <= self.hi.x && hi.x >= self.lo.x))
            && (self.periodic.1 || (lo.y <= self.hi.y && hi.y >= self.lo.y))
    }

    fn split(&mut self, net: Net, lo: Vec2, hi: Vec2, depth: u32) {
        if self.pieces >= BUDGET || !self.reaches(lo, hi) {
            return;
        }
        self.pieces += 1;
        let clear = |(min, max): (f64, f64)| min > self.negligible || max < -self.negligible;
        let (min, max) = net.range();
        if clear((min, max)) || min.abs().max(max.abs()) <= self.negligible {
            return;
        }
        for along_u in [true, false] {
            if clear(net.derivative_range(!along_u))
                && let Some(arcs) = arcs(&net, lo, hi, along_u, self.negligible)
            {
                self.arcs.extend(arcs);
                return;
            }
        }
        if depth >= DEPTH {
            return;
        }
        let across_u = depth.is_multiple_of(2);
        let [first, second] = net.halves(across_u);
        let mid = (lo + hi) * 0.5;
        let (first_hi, second_lo) = if across_u {
            (Vec2::new(mid.x, hi.y), Vec2::new(mid.x, lo.y))
        } else {
            (Vec2::new(hi.x, mid.y), Vec2::new(lo.x, mid.y))
        };
        self.split(first, lo, first_hi, depth + 1);
        self.split(second, second_lo, hi, depth + 1);
    }
}

/// The arcs where `net` is zero over its piece `lo`–`hi`, where it is monotone across `v` if
/// `along_u`, and across `u` otherwise: each line across meets it at most once, so its crossings
/// of the piece's sides, in order along it, pair off as the ends of the arcs. `None` where they
/// do not pair off. A side along which it is zero within `negligible` is itself the arc, which
/// the piece on its high side draws and the one on its low side leaves to it.
fn arcs(net: &Net, lo: Vec2, hi: Vec2, along_u: bool, negligible: f64) -> Option<Vec<Vec<Vec2>>> {
    // `(i, j)` along and across.
    let (count, depth) = if along_u {
        (net.rows, net.cols)
    } else {
        (net.cols, net.rows)
    };
    let at = |i: usize, j: usize| if along_u { net.at(i, j) } else { net.at(j, i) };
    let place = |s: f64, t: f64| {
        let (u, v) = if along_u { (s, t) } else { (t, s) };
        Vec2::new(lo.x + (hi.x - lo.x) * u, lo.y + (hi.y - lo.y) * v)
    };
    let value = |s: f64, t: f64| {
        let (u, v) = if along_u { (s, t) } else { (t, s) };
        net.eval(u, v)
    };
    let zero = |j: usize| (0..count).all(|i| at(i, j).abs() <= negligible);
    if zero(depth - 1) {
        return Some(Vec::new());
    }
    if zero(0) {
        let side = (0..=STEPS).map(|k| place(k as f64 / STEPS as f64, 0.0));
        return Some(vec![side.collect()]);
    }
    let mut ends: Vec<(f64, f64)> = Vec::new();
    for (t, j) in [(0.0, 0), (1.0, depth - 1)] {
        let side: Vec<f64> = (0..count).map(|i| at(i, j)).collect();
        let mut found = Vec::new();
        bernstein_roots(&side, 0.0, 1.0, 32, &mut found);
        ends.extend(found.into_iter().map(|s| (s, t)));
    }
    for (s, i) in [(0.0, 0), (1.0, count - 1)] {
        let side: Vec<f64> = (0..depth).map(|j| at(i, j)).collect();
        let mut found = Vec::new();
        bernstein_roots(&side, 0.0, 1.0, 32, &mut found);
        ends.extend(found.into_iter().map(|t| (s, t)));
    }
    ends.sort_by(|a, b| a.0.total_cmp(&b.0));
    // A crossing at a corner is found on both of its sides.
    ends.dedup_by(|b, a| (b.0 - a.0).abs() + (b.1 - a.1).abs() <= 1e-12);
    if !ends.len().is_multiple_of(2) {
        return None;
    }
    let traced = ends
        .chunks(2)
        .map(|pair| {
            let ((s0, t0), (s1, t1)) = (pair[0], pair[1]);
            let mut path = vec![place(s0, t0)];
            for k in 1..STEPS {
                let s = s0 + (s1 - s0) * k as f64 / STEPS as f64;
                let (a, z) = (value(s, 0.0), value(s, 1.0));
                let t = if (a < 0.0) != (z < 0.0) {
                    bisect(&mut |t| value(s, t), 0.0, 1.0)
                } else {
                    t0 + (t1 - t0) * k as f64 / STEPS as f64
                };
                path.push(place(s, t));
            }
            path.push(place(s1, t1));
            path
        })
        .collect();
    Some(traced)
}

/// The arcs joined end to end where their ends lie within `near` of each other.
fn chains(mut arcs: Vec<Vec<Vec2>>, near: f64) -> Vec<Vec<Vec2>> {
    let mut out = Vec::new();
    while let Some(mut chain) = arcs.pop() {
        for _ in 0..2 {
            while let Some(&end) = chain.last() {
                let nearest = arcs
                    .iter()
                    .enumerate()
                    .flat_map(|(i, arc)| {
                        [(i, false, arc[0]), (i, true, arc[arc.len() - 1])]
                            .map(|(i, reversed, p)| (i, reversed, p.dist(end)))
                    })
                    .filter(|&(_, _, gap)| gap <= near)
                    .min_by(|a, b| a.2.total_cmp(&b.2));
                let Some((i, reversed, _)) = nearest else {
                    break;
                };
                let mut arc = arcs.swap_remove(i);
                if reversed {
                    arc.reverse();
                }
                chain.extend(arc.into_iter().skip(1));
            }
            chain.reverse();
        }
        chain.dedup_by(|b, a| a.dist(*b) <= near);
        if chain.len() >= 2 {
            out.push(chain);
        }
    }
    out
}
