//! Outlines of spline faces: where `g = (S_u × S_v)·d` changes sign. On a Bézier patch with
//! homogeneous coordinates `X` and weight `W`, `W⁴·(S_u × S_v) = W·(W·X_u × X_v − W_u·X × X_v −
//! W_v·X_u × X)`, so the sign of `g` is that of a polynomial whose Bernstein coefficients bound it
//! (R. T. Farouki and V. T. Rajan, "Algorithms for polynomials in Bernstein form", CAGD 5, 1988).
//! Halving the patch until each piece is clear of zero, or monotone across one parameter, finds
//! every branch and closed loop, since a loop inside a piece would hold a point where both of
//! the polynomial's derivatives vanish.

use std::rc::Rc;

use super::{StrokeCurve, grazing};
use crate::{
    ctx::Ctx,
    error::{Error, Result},
    geom::{
        Bezier, NurbsSurface, Surface,
        bernstein::{Net, bernstein_roots},
    },
    math::{Point3, Vec2, Vec3},
    measure::uv_bounds,
    numeric::bisect,
    tol,
};

/// Halvings of a patch before a piece whose polynomial may change sign and is monotone across
/// neither parameter is taken as a point where its gradient vanishes too. Where the polynomial
/// keeps one sign over the piece, nothing grazes there; where it lies within the margin for zero,
/// the view grazes the piece throughout, as beside a round's tangent edge, and nothing is drawn;
/// elsewhere the search fails.
const DEPTH: u32 = 32;

/// Steps of each arc traced across a piece.
const STEPS: usize = 8;

/// A branch of a spline face's outline, as a polyline traced on it in its parameters, taken by its
/// length. Its point is the polyline's, moved onto `g = 0` along the gradient of `g`, and its
/// tangent runs square to that gradient at the polyline's speed.
#[derive(Clone, Debug)]
pub(super) struct SplineOutline {
    surface: Rc<Surface>,
    view: Vec3,
    path: Rc<[Vec2]>,
    lengths: Rc<[f64]>,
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
        for _ in 0..8 {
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
/// `polys`, joined across the pieces of the search, which polls `ctx` at each piece.
pub(super) fn outlines(
    ctx: &Ctx,
    s: &Surface,
    n: &NurbsSurface,
    polys: &[Vec<Vec2>],
    d: Vec3,
) -> Result<Vec<(StrokeCurve, f64, f64)>> {
    let (lo, hi) = uv_bounds(polys);
    if !(lo.x < hi.x && lo.y < hi.y) {
        return Ok(Vec::new());
    }
    let mut search = Search {
        lo,
        hi,
        periodic: (n.u_period().is_some(), n.v_period().is_some()),
        patch: (lo, hi),
        negligible: 0.0,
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
        search.patch = (bz.lo, bz.hi);
        search.negligible = negligible;
        search.split(ctx, net, bz.lo, bz.hi, 0)?;
    }
    let near = 1e-8 * (hi - lo).norm();
    let surface = Rc::new(s.clone());
    Ok(chains(search.arcs, near)
        .into_iter()
        .filter_map(|path| {
            let mut lengths = vec![0.0];
            for w in path.windows(2) {
                lengths.push(lengths[lengths.len() - 1] + w[0].dist(w[1]));
            }
            let length = lengths[lengths.len() - 1];
            let outline = SplineOutline {
                surface: surface.clone(),
                view: d,
                path: path.into(),
                lengths: lengths.into(),
            };
            (length > 0.0).then(|| (StrokeCurve::SplineOutline(outline), 0.0, length))
        })
        .collect())
}

/// The numerator of `g` over the patch `bz`, with `x` and `y` square to the view: `g` depends
/// only on the patch's projection `P = X·x`, `Q = X·y`, taken about the middle of its box. With
/// it, the size below which a coefficient counts as zero: `tol::TANGENT` times a bound on the
/// numerator of `|S_u × S_v|`, the angle within which the drawing takes an edge as grazed, so
/// that where the view lies within it of the surface throughout, as along a flat face seen edge
/// on or beside a round's tangent edge, nothing is drawn.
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
    Some((numerator, tol::TANGENT * scale))
}

struct Search {
    lo: Vec2,
    hi: Vec2,
    periodic: (bool, bool),
    /// The patch searched, and the size below which a coefficient over it counts as zero.
    patch: (Vec2, Vec2),
    negligible: f64,
    arcs: Vec<Vec<Vec2>>,
}

impl Search {
    /// Whether the piece `lo`–`hi` reaches the face's box, along a periodic parameter wherever it
    /// lies.
    fn reaches(&self, lo: Vec2, hi: Vec2) -> bool {
        (self.periodic.0 || (lo.x <= self.hi.x && hi.x >= self.lo.x))
            && (self.periodic.1 || (lo.y <= self.hi.y && hi.y >= self.lo.y))
    }

    fn split(&mut self, ctx: &Ctx, net: Net, lo: Vec2, hi: Vec2, depth: u32) -> Result<()> {
        ctx.poll()?;
        if !self.reaches(lo, hi) {
            return Ok(());
        }
        let clear = |(min, max): (f64, f64), margin: f64| min > margin || max < -margin;
        let within = |(min, max): (f64, f64), margin: f64| min.abs().max(max.abs()) <= margin;
        // A slope across the piece's own unit square shrinks with the piece, and so does its margin.
        let (from, to) = self.patch;
        let margins = [
            self.negligible * (hi.x - lo.x) / (to.x - from.x),
            self.negligible * (hi.y - lo.y) / (to.y - from.y),
        ];
        let slopes = [net.derivative_range(true), net.derivative_range(false)];
        let range = net.range();
        let flat = within(range, self.negligible)
            && within(slopes[0], margins[0])
            && within(slopes[1], margins[1]);
        if clear(range, self.negligible) || flat {
            return Ok(());
        }
        for along_u in [true, false] {
            let across = usize::from(along_u);
            if clear(slopes[across], margins[across]) {
                self.arcs
                    .extend(arcs(&net, lo, hi, along_u, self.negligible));
                return Ok(());
            }
        }
        if depth >= DEPTH {
            return if clear(range, 0.0) || within(range, self.negligible) {
                Ok(())
            } else {
                Err(Error::Numerical(
                    "a spline face's outline is not resolved by halving".into(),
                ))
            };
        }
        let across_u = depth.is_multiple_of(2);
        let [first, second] = net.halves(across_u);
        let mid = (lo + hi) * 0.5;
        let (first_hi, second_lo) = if across_u {
            (Vec2::new(mid.x, hi.y), Vec2::new(mid.x, lo.y))
        } else {
            (Vec2::new(hi.x, mid.y), Vec2::new(lo.x, mid.y))
        };
        self.split(ctx, first, lo, first_hi, depth + 1)?;
        self.split(ctx, second, second_lo, hi, depth + 1)
    }
}

/// The arcs where `net` is zero over its piece `lo`–`hi`, where it is monotone across `v` if
/// `along_u`, and across `u` otherwise, so each line across meets it at most once. An arc runs
/// along the piece wherever the two sides across differ in sign, between the piece's ends and
/// the roots of those sides, so a zero at a corner ends an arc as one inside a side does. A side
/// along which it is zero within `negligible` is itself the arc, which the piece on its high side
/// draws and the one on its low side leaves to it.
fn arcs(net: &Net, lo: Vec2, hi: Vec2, along_u: bool, negligible: f64) -> Vec<Vec<Vec2>> {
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
        return Vec::new();
    }
    if zero(0) {
        let side = (0..=STEPS).map(|k| place(k as f64 / STEPS as f64, 0.0));
        return vec![side.collect()];
    }
    let mut cuts = vec![0.0, 1.0];
    for j in [0, depth - 1] {
        let side: Vec<f64> = (0..count).map(|i| at(i, j)).collect();
        bernstein_roots(&side, 0.0, 1.0, 32, &mut cuts);
    }
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let differ = |s: f64| (value(s, 0.0) < 0.0) != (value(s, 1.0) < 0.0);
    let mut spans: Vec<(f64, f64)> = Vec::new();
    for w in cuts.windows(2).filter(|w| differ(w[0].midpoint(w[1]))) {
        match spans.last_mut() {
            Some(span) if span.1 == w[0] => span.1 = w[1],
            _ => spans.push((w[0], w[1])),
        }
    }
    // Where the sides agree in sign, at an end, the zero is on the side nearer it.
    let across = |s: f64| {
        let (a, z) = (value(s, 0.0), value(s, 1.0));
        if (a < 0.0) != (z < 0.0) && a != 0.0 && z != 0.0 {
            bisect(&mut |t| value(s, t), 0.0, 1.0)
        } else if a.abs() <= z.abs() {
            0.0
        } else {
            1.0
        }
    };
    spans
        .into_iter()
        .map(|(s0, s1)| {
            (0..=STEPS)
                .map(|k| {
                    let s = s0 + (s1 - s0) * k as f64 / STEPS as f64;
                    place(s, across(s))
                })
                .collect()
        })
        .collect()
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
