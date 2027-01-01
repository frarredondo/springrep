//! Outlines of spline faces: where `g = (S_u × S_v)·d` changes sign. On a Bézier patch with
//! homogeneous coordinates `X` and weight `W`, `W⁴·(S_u × S_v) = W·(W·X_u × X_v − W_u·X × X_v −
//! W_v·X_u × X)`, so the sign of `g` is that of a polynomial whose Bernstein coefficients bound it
//! (R. T. Farouki and V. T. Rajan, "Algorithms for polynomials in Bernstein form", CAGD 5, 1988).
//! Halving the patch until each piece is clear of zero, or monotone across one parameter, finds
//! every branch and closed loop, since a loop inside a piece would hold a point where both of
//! the polynomial's derivatives vanish. Where the surface has a crease along a knot, `g` may change
//! sign from one patch to the next and be zero in neither, so the signs on the two sides of each
//! knot line are compared too.

use std::{
    collections::{BTreeMap, BTreeSet},
    sync::Arc,
};

use super::{StrokeCurve, grazing_with_d1_cached, parameter_line_on_face};
use crate::{
    ctx::Ctx,
    error::{Error, Result},
    geom::{
        Bezier, NurbsSurface, Surface,
        bernstein::{Net, bernstein_roots, scalar_casteljau},
    },
    math::{Point3, Vec2, Vec3},
    measure::uv_bounds,
    numeric::bisect,
    tol,
};

/// Halvings of a patch before a piece whose polynomial may change sign and is monotone across
/// neither parameter is taken as a point where its gradient vanishes too. Where the polynomial
/// keeps one sign over the piece, nothing grazes there; elsewhere the search fails.
const DEPTH: u32 = 32;

/// Steps of each arc traced across a piece.
const STEPS: usize = 8;

/// A branch of a spline face's outline, as a polyline traced on it in its parameters, taken by its
/// length. Its point is the polyline's, moved onto `g = 0` along the gradient of `g`, and its
/// tangent runs square to that gradient at the polyline's speed. Along a crease `g` jumps past
/// zero, so there the point is the polyline's own.
#[derive(Clone, Debug)]
pub(super) struct SplineOutline {
    surface: Arc<Surface>,
    view: Vec3,
    path: Arc<[Vec2]>,
    lengths: Arc<[f64]>,
    crease: bool,
}

impl SplineOutline {
    /// The two sides of an outline crease face opposite ways along
    /// the sightline. At a reentrant crease each side extends into
    /// the outward half-space of the other, hiding the crease itself.
    pub(super) fn inward(&self, t: f64, reversed: bool) -> bool {
        if !self.crease {
            return false;
        }
        let q = self.uv(t);
        let along_v = self.path[0].x == self.path[1].x;
        let (a, b) = if along_v {
            (
                Vec2::new(q.x.next_down(), q.y),
                Vec2::new(q.x.next_up(), q.y),
            )
        } else {
            (
                Vec2::new(q.x, q.y.next_down()),
                Vec2::new(q.x, q.y.next_up()),
            )
        };
        let side = |uv: Vec2| {
            let (_, u, v) = self.surface.d1(uv.x, uv.y);
            let n = u.cross(v).unit_or_zero();
            (if reversed { -n } else { n }, if along_v { u } else { v })
        };
        let ((left, before), (right, after)) = (side(a), side(b));
        left.dot(self.view) * right.dot(self.view) < 0.
            && left.dot(after) > 0.
            && right.dot(before) < 0.
    }

    pub(super) fn eval(&self, t: f64) -> Point3 {
        let mut hint = None;
        self.at_with_d1_cached(t, &mut hint).2
    }

    pub(super) fn uv(&self, t: f64) -> Vec2 {
        let mut hint = None;
        self.at_with_d1_cached(t, &mut hint).0
    }

    #[cfg(test)]
    pub(super) fn d1(&self, t: f64) -> (Point3, Vec3) {
        let mut hint = None;
        self.d1_cached(t, &mut hint)
    }

    pub(super) fn d1_uv(&self, t: f64) -> (Point3, Vec3, Vec2) {
        let mut hint = None;
        self.d1_uv_cached(t, &mut hint)
    }

    pub(super) fn d1_cached<'a>(
        &'a self,
        t: f64,
        hint: &mut Option<crate::geom::NurbsSpanHint<'a>>,
    ) -> (Point3, Vec3) {
        let (p, d, _) = self.d1_uv_cached(t, hint);
        (p, d)
    }

    fn d1_uv_cached<'a>(
        &'a self,
        t: f64,
        hint: &mut Option<crate::geom::NurbsSpanHint<'a>>,
    ) -> (Point3, Vec3, Vec2) {
        let (uv, along, p, su, sv, g_u, g_v) = self.at_with_d1_cached(t, hint);
        let square = Vec2::new(-g_v, g_u);
        let rate = match square.norm() {
            _ if self.crease => along,
            0.0 => along,
            norm if square.dot(along) < 0.0 => -square / norm,
            norm => square / norm,
        };
        (p, su * rate.x + sv * rate.y, uv)
    }

    /// The point at `t`, the polyline's direction there, and the surface point, first partials,
    /// and grazing gradient at that exact point, sharing every surface evaluation and reusing
    /// `hint` across Newton steps.
    fn at_with_d1_cached<'a>(
        &'a self,
        t: f64,
        hint: &mut Option<crate::geom::NurbsSpanHint<'a>>,
    ) -> (Vec2, Vec2, Point3, Vec3, Vec3, f64, f64) {
        let k = self
            .lengths
            .partition_point(|&l| l <= t)
            .clamp(1, self.lengths.len() - 1);
        let (a, b) = (self.path[k - 1], self.path[k]);
        let along = (b - a) / (self.lengths[k] - self.lengths[k - 1]);
        let start = a + along * (t - self.lengths[k - 1]);
        if self.crease {
            let (p, su, sv) = self.surface.d1(start.x, start.y);
            return (start, along, p, su, sv, 0.0, 0.0);
        }
        let (mut p, mut su, mut sv, mut g, mut g_u, mut g_v) =
            grazing_with_d1_cached(&self.surface, self.view, start.x, start.y, hint);
        let normal = Vec2::new(g_u, g_v);
        let mut q = start;
        let mut reach = 0.0;
        for _ in 0..8 {
            let slope = Vec2::new(g_u, g_v).dot(normal);
            if slope == 0.0 {
                break;
            }
            let step = g / slope;
            if (normal * step).norm() <= 1e-15 * (1.0 + q.norm()) {
                break;
            }
            reach -= step;
            q = start + normal * reach;
            (p, su, sv, g, g_u, g_v) =
                grazing_with_d1_cached(&self.surface, self.view, q.x, q.y, hint);
        }
        (q, along, p, su, sv, g_u, g_v)
    }
}

/// The branches and loops of the outline of `n` seen along `d`, over the parameter box of
/// `polys`, joined across the pieces of the search, which polls `ctx` at each piece, and the
/// stretches of it along the creases of `n`, each on its own.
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
        span: (lo, hi),
        negligible: 0.0,
        pieces: 0,
        arcs: Vec::new(),
        sides: Vec::new(),
    };
    let x = d.any_perpendicular();
    let y = d.cross(x);
    let ((u0, u1), (v0, v1)) = n.domain();
    let knots = [
        [vec![u0], n.u_breakpoints(u0, u1), vec![u1]].concat(),
        [vec![v0], n.v_breakpoints(v0, v1), vec![v1]].concat(),
    ];
    let span_of = |bz: &Bezier| {
        let [(a, b), (c, d)] = [(&knots[0], bz.lo.x), (&knots[1], bz.lo.y)].map(|(knots, at)| {
            let next = knots
                .partition_point(|&k| k <= at)
                .clamp(1, knots.len() - 1);
            (knots[next - 1], knots[next])
        });
        (Vec2::new(a, c), Vec2::new(b, d))
    };
    let mut patches = Vec::new();
    for bz in n.beziers() {
        if !search.reaches(bz.lo, bz.hi) {
            continue;
        }
        let Some((net, negligible)) = numerator(bz, n.weights().is_some(), x, y) else {
            continue;
        };
        patches.push((bz, span_of(bz), net, negligible));
    }
    // A knot span is grazed throughout as a whole. So is one sign taken for the whole of a flat wall
    // at about the tolerance, where rounding would part one patch from the next.
    let mut spans: BTreeMap<_, (bool, (f64, f64))> = BTreeMap::new();
    let key = |(lo, _): (Vec2, Vec2)| (lo.x.to_bits(), lo.y.to_bits());
    for (_, span, net, negligible) in &patches {
        let (low, high) = net.range();
        let (grazed, range) = spans
            .entry(key(*span))
            .or_insert((true, (f64::INFINITY, f64::NEG_INFINITY)));
        *grazed &= within((low, high), *negligible);
        *range = (
            range.0.min(low / negligible),
            range.1.max(high / negligible),
        );
    }
    let mut passed = BTreeSet::new();
    for (bz, span, net, negligible) in patches {
        let (grazed, range) = spans[&key(span)];
        let at_tolerance = clear(range, 0.5) && within(range, 2.0);
        if !grazed {
            search.patch = (bz.lo, bz.hi);
            search.span = span;
            search.negligible = if at_tolerance { 0.0 } else { negligible };
            search.split(ctx, net, bz.lo, bz.hi, 0)?;
        } else if passed.insert(key(span)) {
            search.pass(span);
        }
    }
    let near = 1e-8 * (hi - lo).norm();
    let creases = search.meet_across_sides(n.domain(), near);
    let ends: Vec<Vec2> = creases
        .iter()
        .flat_map(|c| [c.place(c.from), c.place(c.to)])
        .collect();
    let surface = Arc::new(s.clone());
    let branches = chains(search.arcs(), near, &ends);
    let creases = creases.iter().flat_map(|c| {
        let period = if c.along_v {
            n.v_period()
        } else {
            n.u_period()
        };
        parameter_line_on_face(s, polys, c.at, c.along_v)
            .into_iter()
            .flat_map(move |(a, z)| {
                let turns = period.map_or(0..=0, |p| {
                    ((c.from - z) / p).ceil() as i64..=((c.to - a) / p).floor() as i64
                });
                turns.map(move |k| {
                    let turn = k as f64 * period.unwrap_or(0.0);
                    (c.from.max(a + turn), c.to.min(z + turn))
                })
            })
            .filter(|(from, to)| from < to)
            .map(|(from, to)| (vec![c.place(from), c.place(to)], true))
    });
    Ok(branches
        .into_iter()
        .map(|path| (path, false))
        .chain(creases)
        .filter_map(|(path, crease)| {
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
                crease,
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

fn clear((min, max): (f64, f64), margin: f64) -> bool {
    min > margin || max < -margin
}

fn within((min, max): (f64, f64), margin: f64) -> bool {
    min.abs().max(max.abs()) <= margin
}

struct Search {
    lo: Vec2,
    hi: Vec2,
    periodic: (bool, bool),
    /// The patch searched, and the size below which a coefficient over it counts as zero.
    patch: (Vec2, Vec2),
    negligible: f64,
    /// The knot span that holds the patch.
    span: (Vec2, Vec2),
    /// How many pieces have been looked at, which numbers them.
    pieces: usize,
    /// The arcs found, each with the number of its piece.
    arcs: Vec<(usize, Vec<Vec2>)>,
    sides: Vec<Side>,
}

/// Whether `g` is zero all along a side, within what is negligible.
#[derive(Clone, Copy, PartialEq)]
enum Zero {
    No,
    Yes,
    /// It is, and all over the piece too.
    Grazed,
    /// It is, and an arc runs along the side unless the span below has the same sign there.
    Arc,
}

/// A stretch of a side of a knot span, from `from` to `to` along it, over which `g` has one sign
/// just inside the span.
#[derive(Clone, Copy)]
struct Side {
    /// Whether the side runs along `v` at `u = at`, or along `u` at `v = at`.
    along_v: bool,
    at: f64,
    from: f64,
    to: f64,
    /// Whether the span lies above `at`, or below it.
    above: bool,
    positive: bool,
    zero: Zero,
    /// Where the span ends on the way up from `at`, if the view grazes it throughout, so that it has
    /// no sign.
    through: Option<f64>,
    piece: usize,
}

impl Side {
    /// Whether `next` takes up where this stretch ends, and is like it in all else.
    fn goes_on_into(&self, next: &Side) -> bool {
        let like = |s: &Side| (s.along_v, s.above, s.positive, s.zero, s.through);
        self.at == next.at
            && self.to == next.from
            && self.zero != Zero::Arc
            && like(self) == like(next)
    }

    fn place(&self, t: f64) -> Vec2 {
        if self.along_v {
            Vec2::new(self.at, t)
        } else {
            Vec2::new(t, self.at)
        }
    }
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
        let range = net.range();
        self.pieces += 1;
        if clear(range, self.negligible) {
            self.one_sided(&net, lo, hi, range.0 > 0.0, false);
            return Ok(());
        }
        if within(range, self.negligible) {
            self.grazed(&net, lo, hi);
            return Ok(());
        }
        // A slope across the piece's own unit square shrinks with the piece, and so does its margin.
        let (from, to) = self.patch;
        let margins = [
            self.negligible * (hi.x - lo.x) / (to.x - from.x),
            self.negligible * (hi.y - lo.y) / (to.y - from.y),
        ];
        for along_u in [true, false] {
            let across = usize::from(along_u);
            let slope = net.derivative_range(across == 0);
            if clear(slope, margins[across]) {
                self.crossed(&net, lo, hi, along_u, slope.0 > 0.0);
                return Ok(());
            }
        }
        if depth >= DEPTH {
            return if clear(range, 0.0) {
                self.one_sided(&net, lo, hi, range.0 > 0.0, false);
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

    /// Whether the line at `at`, along `v` or along `u`, holds a side of the span searched.
    fn on_knot_line(&self, along_v: bool, at: f64) -> bool {
        let (first, last) = self.span;
        if along_v {
            at == first.x || at == last.x
        } else {
            at == first.y || at == last.y
        }
    }

    /// Notes a stretch of a side of the piece `lo`–`hi`, if that is on a knot line: the side across
    /// which `u` (`along_v`) or `v` is the piece's lowest (`above`) or highest, from `from` to `to`
    /// of its length.
    fn side(
        &mut self,
        (lo, hi): (Vec2, Vec2),
        (along_v, above): (bool, bool),
        (from, to): (f64, f64),
        (positive, zero): (bool, Zero),
    ) {
        let end = if above { lo } else { hi };
        let (at, a, z) = if along_v {
            (end.x, lo.y, hi.y)
        } else {
            (end.y, lo.x, hi.x)
        };
        if from < to && self.on_knot_line(along_v, at) {
            let side = Side {
                along_v,
                at,
                from: a + (z - a) * from,
                to: a + (z - a) * to,
                above,
                positive,
                zero,
                through: None,
                piece: self.pieces,
            };
            match self.sides.last_mut() {
                Some(last) if last.goes_on_into(&side) => last.to = side.to,
                _ => self.sides.push(side),
            }
        }
    }

    /// Notes a piece over which `g` has one sign, and whether it `draws` a lowest side of zero.
    fn one_sided(&mut self, net: &Net, lo: Vec2, hi: Vec2, positive: bool, draws: bool) {
        for (above, end) in [(true, lo), (false, hi)] {
            for (along_v, at) in [(true, end.x), (false, end.y)] {
                if self.on_knot_line(along_v, at) {
                    let zero = match zero_along(net, along_v, above, self.negligible) {
                        false => Zero::No,
                        true if draws && above => Zero::Arc,
                        true => Zero::Yes,
                    };
                    let sign = (positive, zero);
                    self.side((lo, hi), (along_v, above), (0.0, 1.0), sign);
                }
            }
        }
    }

    /// Notes a knot span that the view grazes throughout.
    fn pass(&mut self, (lo, hi): (Vec2, Vec2)) {
        for (along_v, at, from, to, far) in [
            (true, lo.x, lo.y, hi.y, hi.x),
            (false, lo.y, lo.x, hi.x, hi.y),
        ] {
            self.sides.push(Side {
                along_v,
                at,
                from,
                to,
                above: true,
                positive: false,
                zero: Zero::Grazed,
                through: Some(far),
                piece: self.pieces,
            });
        }
    }

    /// Notes a piece that the view grazes throughout, in a span where it does not: the signs that
    /// `net` has along its knot lines or, where those are only rounding, all over the piece.
    fn grazed(&mut self, net: &Net, lo: Vec2, hi: Vec2) {
        let rounding = self.negligible * tol::ANGULAR / tol::TANGENT;
        let (min, max) = net.range();
        let all_over = if min >= -rounding {
            max
        } else if max <= rounding {
            min
        } else {
            0.0
        };
        for (above, end) in [(true, lo), (false, hi)] {
            for (along_v, at) in [(true, end.x), (false, end.y)] {
                if !self.on_knot_line(along_v, at) {
                    continue;
                }
                let side = side_of(net, along_v, above);
                let mut cuts = vec![0.0, 1.0];
                bernstein_roots(&side, 0.0, 1.0, 32, &mut cuts);
                cuts.sort_by(f64::total_cmp);
                for w in cuts.windows(2) {
                    let on_side = sign_between(w[0], w[1], |t| scalar_casteljau(&side, t));
                    let g = if on_side.abs() > rounding {
                        on_side
                    } else {
                        all_over
                    };
                    if g.abs() > rounding {
                        let sign = (g > 0.0, Zero::Grazed);
                        self.side((lo, hi), (along_v, above), (w[0], w[1]), sign);
                    }
                }
            }
        }
    }

    /// Notes the arcs where `net` is zero over its piece `lo`–`hi`, where it is monotone across `v`
    /// if `along_u`, and across `u` otherwise, and `rises` or falls, so each line across meets it at
    /// most once. An arc runs along the piece wherever the two sides across differ in sign, between
    /// the piece's ends and the roots of those sides, so a zero at a corner ends an arc as one inside
    /// a side does. Where it is zero along just one of those sides within what is negligible, the
    /// whole piece is taken as on one side of zero, and the side is left to be compared with the
    /// piece beyond it.
    fn crossed(&mut self, net: &Net, lo: Vec2, hi: Vec2, along_u: bool, rises: bool) {
        let zero = [true, false].map(|above| zero_along(net, !along_u, above, self.negligible));
        let place = |s: f64, t: f64| {
            let (u, v) = if along_u { (s, t) } else { (t, s) };
            Vec2::new(lo.x + (hi.x - lo.x) * u, lo.y + (hi.y - lo.y) * v)
        };
        if zero[0] || zero[1] {
            if zero[0] && !self.on_knot_line(!along_u, if along_u { lo.y } else { lo.x }) {
                let side = (0..=STEPS).map(|k| place(k as f64 / STEPS as f64, 0.0));
                self.arcs.push((self.pieces, side.collect()));
            }
            return self.one_sided(net, lo, hi, rises == zero[0], true);
        }
        // `(i, j)` along and across.
        let (count, depth) = if along_u {
            (net.rows, net.cols)
        } else {
            (net.cols, net.rows)
        };
        let at = |i: usize, j: usize| if along_u { net.at(i, j) } else { net.at(j, i) };
        let side0: Vec<f64> = (0..count).map(|i| at(i, 0)).collect();
        let side1: Vec<f64> = (0..count).map(|i| at(i, depth - 1)).collect();
        let mut cuts = vec![0.0, 1.0];
        bernstein_roots(&side0, 0.0, 1.0, 32, &mut cuts);
        bernstein_roots(&side1, 0.0, 1.0, 32, &mut cuts);
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let mut spans: Vec<(f64, f64)> = Vec::new();
        for w in cuts.windows(2) {
            let ends = [
                sign_between(w[0], w[1], |s| scalar_casteljau(&side0, s)) > 0.0,
                sign_between(w[0], w[1], |s| scalar_casteljau(&side1, s)) > 0.0,
            ];
            for (above, positive) in [(true, ends[0]), (false, ends[1])] {
                self.side(
                    (lo, hi),
                    (!along_u, above),
                    (w[0], w[1]),
                    (positive, Zero::No),
                );
            }
            if ends[0] == ends[1] {
                continue;
            }
            match spans.last_mut() {
                Some(span) if span.1 == w[0] => span.1 = w[1],
                _ => spans.push((w[0], w[1])),
            }
        }
        // Collapse the 2D net along fixed `s` into a 1D Bernstein slice before solving across `t`.
        let mut slice = Vec::with_capacity(depth);
        let mut across_eval = |s: f64| {
            let a = scalar_casteljau(&side0, s);
            let z = scalar_casteljau(&side1, s);
            if (a < 0.0) != (z < 0.0) && a != 0.0 && z != 0.0 {
                net.slice_along(along_u, s, &mut slice);
                monotone_bernstein_root(&slice)
            } else if a.abs() <= z.abs() {
                0.0
            } else {
                1.0
            }
        };
        let end_roots = [across_eval(0.0), across_eval(1.0)];
        for (above, end, end_root, end_idx) in [
            (true, lo, end_roots[0], 0),
            (false, hi, end_roots[1], count - 1),
        ] {
            if !self.on_knot_line(along_u, if along_u { end.x } else { end.y }) {
                continue;
            }
            let zero = match zero_along(net, along_u, above, self.negligible) {
                false => Zero::No,
                true if above => Zero::Arc,
                true => Zero::Yes,
            };
            let ends = [at(end_idx, 0) >= 0.0, at(end_idx, depth - 1) >= 0.0];
            let root = if ends[0] == ends[1] { 1.0 } else { end_root };
            for (from, to, positive) in [(0.0, root, ends[0]), (root, 1.0, ends[1])] {
                self.side((lo, hi), (along_u, above), (from, to), (positive, zero));
            }
        }
        for (s0, s1) in spans {
            let arc: Vec<Vec2> = (0..=STEPS)
                .map(|k| {
                    let s = s0 + (s1 - s0) * k as f64 / STEPS as f64;
                    let t = match s {
                        0.0 => end_roots[0],
                        1.0 => end_roots[1],
                        _ => across_eval(s),
                    };
                    place(s, t)
                })
                .collect();
            self.arcs.push((self.pieces, arc));
        }
    }

    /// The outline along the knot lines, where `g` has one sign just below and the other just above.
    /// Where it is zero there from both, that is an arc of its own. Elsewhere it jumps, along a
    /// crease, and each stretch of crease longer than `near` is returned: a shorter one comes from a
    /// root found twice, once from either span.
    ///
    /// What lies below a span that the view grazes throughout is carried through it to what lies
    /// above. Where nothing lies below, as at the face's end, a side that is zero is an arc.
    fn meet_across_sides(&mut self, domain: ((f64, f64), (f64, f64)), near: f64) -> Vec<Side> {
        let mut sides = std::mem::take(&mut self.sides);
        // Both ends of a closed surface are one line.
        let ends = [(self.periodic.1, domain.1), (self.periodic.0, domain.0)];
        let unrolled = |along_v: bool, at: f64| match ends[usize::from(along_v)] {
            (true, (first, last)) if at == last => first,
            _ => at,
        };
        for side in &mut sides {
            side.at = unrolled(side.along_v, side.at);
            side.through = side.through.map(|far| unrolled(side.along_v, far));
        }
        let by_place = |a: &Side, b: &Side| {
            (a.along_v.cmp(&b.along_v))
                .then(a.at.total_cmp(&b.at))
                .then(a.from.total_cmp(&b.from))
        };
        sides.sort_by(by_place);
        let mut creases: Vec<Side> = Vec::new();
        for lines in sides.chunk_by(|a, b| a.along_v == b.along_v) {
            let (periodic, _) = ends[usize::from(lines[0].along_v)];
            let lines: Vec<&[Side]> = lines.chunk_by(|a, b| a.at == b.at).collect();
            let place = |at: f64| {
                lines
                    .binary_search_by(|line| line[0].at.total_cmp(&at))
                    .ok()
            };
            let mut carried: Vec<Vec<Side>> = vec![Vec::new(); lines.len()];
            // The first time round a closed surface only finds what is carried up to its seam.
            for joins in [false, true].into_iter().skip(usize::from(!periodic)) {
                for (i, line) in lines.iter().enumerate() {
                    let mut below = std::mem::take(&mut carried[i]);
                    below.extend(line.iter().filter(|s| !s.above).copied());
                    below.sort_by(|a, b| a.from.total_cmp(&b.from));
                    for side in line.iter().filter(|s| s.above) {
                        let start = below.partition_point(|s| s.to <= side.from);
                        let under = below[start..].iter().take_while(|s| s.from < side.to);
                        let under = under.map(|&s| Side {
                            from: s.from.max(side.from),
                            to: s.to.min(side.to),
                            ..s
                        });
                        if let Some(far) = side.through {
                            if let Some(far) = place(far) {
                                carried[far].extend(under);
                            }
                            continue;
                        }
                        if !joins {
                            continue;
                        }
                        let mut arcs = Vec::new();
                        let mut from = side.from;
                        for s in under {
                            if side.zero == Zero::Arc {
                                arcs.push((from, s.from));
                            }
                            from = s.to;
                            let changes = s.positive != side.positive;
                            match (s.zero, side.zero) {
                                (Zero::No, _) | (_, Zero::No) if changes => creases.push(Side {
                                    from: s.from,
                                    to: s.to,
                                    ..*side
                                }),
                                (Zero::No, _) => {}
                                // The sign of a grazed piece says too little to leave the arc out.
                                (below, Zero::Arc) if changes || below == Zero::Grazed => {
                                    arcs.push((s.from, s.to));
                                }
                                _ => {}
                            }
                        }
                        if side.zero == Zero::Arc {
                            arcs.push((from, side.to));
                        }
                        for (a, z) in arcs.into_iter().filter(|(a, z)| a < z) {
                            let arc = (0..=STEPS)
                                .map(|k| side.place(a + (z - a) * k as f64 / STEPS as f64));
                            self.arcs.push((side.piece, arc.collect()));
                        }
                    }
                }
            }
        }
        creases.sort_by(by_place);
        let join = |next: &mut Side, side: &mut Side| {
            let joins = (next.along_v, next.at, next.positive)
                == (side.along_v, side.at, side.positive)
                && next.from - side.to <= near;
            if joins {
                side.to = side.to.max(next.to);
            }
            joins
        };
        creases.dedup_by(join);
        creases.retain(|side| side.to - side.from > near);
        creases.dedup_by(join);
        creases
    }

    /// The arcs found, in the order of their pieces.
    fn arcs(mut self) -> Vec<Vec<Vec2>> {
        self.arcs.sort_by_key(|(piece, _)| *piece);
        self.arcs.into_iter().map(|(_, arc)| arc).collect()
    }
}

/// A value of `f` between `a` and `z`, where it may touch zero but does not cross it: the largest of
/// three, whose sign is the one `f` has there.
fn sign_between(a: f64, z: f64, f: impl Fn(f64) -> f64) -> f64 {
    [0.25, 0.5, 0.75]
        .map(|k| f(a + (z - a) * k))
        .into_iter()
        .fold(0.0, |m: f64, x| if x.abs() > m.abs() { x } else { m })
}

/// The coefficients of `net` along its side where `u` (`along_v`) or `v` is lowest (`above`) or
/// highest.
fn side_of(net: &Net, along_v: bool, above: bool) -> Vec<f64> {
    let end = |count: usize| if above { 0 } else { count - 1 };
    if along_v {
        (0..net.cols).map(|j| net.at(end(net.rows), j)).collect()
    } else {
        (0..net.rows).map(|i| net.at(i, end(net.cols))).collect()
    }
}

/// Whether `net` is zero, within `negligible`, all along a side that [`side_of`] takes.
fn zero_along(net: &Net, along_v: bool, above: bool, negligible: f64) -> bool {
    let side = side_of(net, along_v, above);
    side.iter().all(|g| g.abs() <= negligible)
}

/// Root of a monotone 1D Bernstein polynomial over `[0, 1]` whose endpoints have opposite signs,
/// found via safeguarded Illinois secant iteration (Dowell and Jarratt, "A modified regula falsi
/// method for computing the root of an equation", BIT 11, 1971) with bisection fallback.
fn monotone_bernstein_root(c: &[f64]) -> f64 {
    monotone_bernstein_root_with(c, &mut scalar_casteljau)
}

fn monotone_bernstein_root_with(c: &[f64], eval: &mut impl FnMut(&[f64], f64) -> f64) -> f64 {
    let n = c.len();
    if n < 2 {
        return 0.5;
    }
    let mut lo = 0.0f64;
    let mut hi = 1.0f64;
    let f_lo = c[0];
    let f_hi = c[n - 1];
    if f_lo == 0.0 {
        return 0.0;
    }
    if f_hi == 0.0 {
        return 1.0;
    }
    let lo_neg = f_lo < 0.0;
    if lo_neg == (f_hi < 0.0) {
        return bisect(&mut |t| eval(c, t), 0.0, 1.0);
    }
    let mut w_lo = f_lo;
    let mut w_hi = f_hi;
    let mut last_side = 0i8;
    for iter in 0..64 {
        let width = hi - lo;
        if width <= 1e-15 * (1.0 + lo.abs().max(hi.abs())) {
            return 0.5 * (lo + hi);
        }
        let denom = w_hi - w_lo;
        let mut m = if denom != 0.0 && iter % 4 != 3 {
            (lo * w_hi - hi * w_lo) / denom
        } else {
            0.5 * (lo + hi)
        };
        if !(m > lo && m < hi) {
            m = 0.5 * (lo + hi);
        }
        let fm = eval(c, m);
        if fm == 0.0 {
            return m;
        }
        if (fm < 0.0) == lo_neg {
            lo = m;
            w_lo = fm;
            if last_side == -1 {
                w_hi *= 0.5;
            }
            last_side = -1;
        } else {
            hi = m;
            w_hi = fm;
            if last_side == 1 {
                w_lo *= 0.5;
            }
            last_side = 1;
        }
    }
    if hi - lo > 1e-15 * (1.0 + lo.abs().max(hi.abs())) {
        return bisect(&mut |t| eval(c, t), lo, hi);
    }
    0.5 * (lo + hi)
}

/// The arcs joined end to end where their ends lie within `near` of each other, but not where the
/// outline goes on along a crease from one of `stops`.
fn chains(mut arcs: Vec<Vec<Vec2>>, near: f64, stops: &[Vec2]) -> Vec<Vec<Vec2>> {
    let mut out = Vec::new();
    while let Some(mut chain) = arcs.pop() {
        for _ in 0..2 {
            while let Some(&end) = chain.last() {
                if stops.iter().any(|stop| stop.dist(end) <= near) {
                    break;
                }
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_side_that_touches_zero_at_its_middle_keeps_its_sign() {
        // Over the unit square, −(1 − 2v)² on the side u = 1 and lower everywhere else.
        let net = Net {
            rows: 2,
            cols: 3,
            c: vec![-2.0, -2.0, -2.0, -1.0, 1.0, -1.0],
        };
        let square = (Vec2::new(0.0, 0.0), Vec2::new(1.0, 1.0));
        let mut search = Search {
            lo: square.0,
            hi: square.1,
            periodic: (false, false),
            patch: square,
            span: square,
            negligible: 1e-6,
            pieces: 0,
            arcs: Vec::new(),
            sides: Vec::new(),
        };
        search.crossed(&net, square.0, square.1, false, true);
        assert!(search.sides.iter().all(|side| !side.positive));
        assert!(search.arcs.is_empty());
    }

    #[test]
    fn chains_joins_many_arcs_into_one_branch() {
        let n = 40usize;
        let arcs: Vec<Vec<Vec2>> = (0..n)
            .map(|i| {
                let a = Vec2::new(i as f64 * 0.1, (i as f64 * 0.1).sin());
                let b = Vec2::new((i + 1) as f64 * 0.1, ((i + 1) as f64 * 0.1).sin());
                if i % 2 == 0 { vec![a, b] } else { vec![b, a] }
            })
            .collect();
        let joined = chains(arcs, 1e-6, &[]);
        assert_eq!(joined.len(), 1);
        assert_eq!(joined[0].len(), n + 1);
    }

    #[test]
    fn chains_is_deterministic_at_shared_junctions_and_crease_stops() {
        // Three arcs meet at `(1.0, 0.0)` with equal 0.0 endpoint gap, plus a fourth arc stopped
        // by a crease at `(2.0, 0.0)`. Repeated calls must produce identical chain geometry.
        let base = vec![
            vec![Vec2::new(0.0, 0.0), Vec2::new(1.0, 0.0)],
            vec![Vec2::new(1.0, 0.0), Vec2::new(1.0, 1.0)],
            vec![Vec2::new(1.0, 0.0), Vec2::new(2.0, 0.0)],
            vec![Vec2::new(2.0, 0.0), Vec2::new(3.0, 0.0)],
        ];
        let stops = [Vec2::new(2.0, 0.0)];
        let first = chains(base.clone(), 1e-6, &stops);
        for _ in 0..8 {
            assert_eq!(chains(base.clone(), 1e-6, &stops), first);
        }
        // The stop at `(2.0, 0.0)` must prevent joining across it.
        assert!(
            first
                .iter()
                .all(|c| !(c.contains(&Vec2::new(1.0, 0.0)) && c.contains(&Vec2::new(3.0, 0.0)))),
            "chain crossed stop point: {first:?}"
        );
    }

    #[test]
    fn spline_outline_eval_uv_and_d1_stay_on_grazing_locus_of_curved_surfaces() {
        use std::f64::consts::TAU;

        let ell = crate::primitive::ellipsoid(
            &crate::math::Frame::WORLD,
            Vec3::new(3.0, 2.0, 1.5),
            "ell",
        )
        .unwrap();
        let wire = crate::profile::Profile::circle(Vec2::new(6.0, 0.0), 2.0);
        let screw = crate::sweep::Helix {
            origin: Point3::ZERO,
            axis: Vec3::Z,
            rise: 5.0 / TAU,
            sign: 1.0,
        };
        let frame = crate::math::Frame::new(Point3::ZERO, Vec3::Y, Vec3::X).unwrap();
        let spring = crate::sweep::helix(&wire, &frame, &screw, 2.0 * TAU, "spring").unwrap();
        let d = Vec3::new(0.3, -0.4, -0.86).unit().unwrap();

        let mut checked = 0usize;
        for body in [&ell, &spring] {
            for f in body.face_ids() {
                let s = &body.face(f).surface;
                let Surface::Nurbs(ns) = s else { continue };
                let polys = crate::measure::uv_polygons(body, f);
                let curves = outlines(&Ctx::NONE, s, ns, &polys, d).unwrap();
                for (curve, t0, t1) in curves {
                    let StrokeCurve::SplineOutline(o) = curve else {
                        continue;
                    };
                    let h = 1e-6 * (t1 - t0).min(1.0);
                    for k in 1..6 {
                        let t = t0 + (t1 - t0) * k as f64 / 6.0;
                        let p = o.eval(t);
                        let uv = o.uv(t);
                        let (pd, td) = o.d1(t);
                        assert!(p.dist(pd) <= 1e-12);
                        let (ps, su, sv) = s.d1(uv.x, uv.y);
                        assert!(ps.dist(p) <= tol::LINEAR);
                        let n = su.cross(sv);
                        if !o.crease && n.norm() > 1e-6 {
                            assert!(
                                n.dot(d).abs() <= 1e-9 * n.norm(),
                                "grazing residual {} at t={t} (uv={uv:?}, |n|={})",
                                n.dot(d).abs() / n.norm(),
                                n.norm()
                            );
                            if t - h > t0 && t + h < t1 {
                                let fd = (o.eval(t + h) - o.eval(t - h)) * (0.5 / h);
                                if fd.norm() > 1e-6
                                    && let (Some(u_td), Some(u_fd)) = (td.unit(), fd.unit())
                                {
                                    assert!(
                                        u_td.dot(u_fd) > 1.0 - 1e-4,
                                        "tangent mismatch at t={t}: {u_td:?} vs {u_fd:?}"
                                    );
                                }
                            }
                            checked += 1;
                        }
                    }
                }
            }
        }
        assert!(
            checked >= 20,
            "expected >=20 spline outline checks, got {checked}"
        );
    }

    #[test]
    fn monotone_bernstein_root_matches_bisect_on_monotone_polynomials() {
        let smooth_cases: &[&[f64]] = &[
            &[-1.0, 3.0],
            &[-0.001, 0.2, 5.0],
            &[-10.0, -4.0, 0.5, 2.0],
            &[-3.0, -1.0, 0.2, 1.5, 4.0],
            &[-4.0, -1.5, -0.2, 0.6, 2.5, 6.0],
            &[8.0, 5.0, 2.0, 0.1, -0.2, -3.0, -9.0],
        ];
        for &c in smooth_cases {
            let mut bisect_evals = 0usize;
            let expected = bisect(
                &mut |t| {
                    bisect_evals += 1;
                    scalar_casteljau(c, t)
                },
                0.0,
                1.0,
            );
            let mut illinois_evals = 0usize;
            let got = monotone_bernstein_root_with(c, &mut |coeffs, t| {
                illinois_evals += 1;
                scalar_casteljau(coeffs, t)
            });
            assert!(
                (got - expected).abs() <= 1e-14,
                "root mismatch: got={got}, expected={expected}, coeffs={c:?}"
            );
            assert!(
                illinois_evals * 2 < bisect_evals,
                "expected Illinois secant ({illinois_evals}) to use fewer than half of bisect evals ({bisect_evals}) on {c:?}"
            );
        }

        // Steep endpoint roots (up to 1e24 slope ratio) fall back to `bisect` to keep full precision.
        let steep_cases: &[&[f64]] = &[
            &[-1e-9, 1e-4, 0.5, 2.0, 10.0, 50.0],
            &[-1e-12, 1.0, 1e6, 1e9, 1e12],
            &[1e12, 1e9, 1e6, 1.0, -1e-12],
        ];
        for &c in steep_cases {
            let expected = bisect(&mut |t| scalar_casteljau(c, t), 0.0, 1.0);
            let got = monotone_bernstein_root(c);
            assert!(
                (got - expected).abs() <= 1e-14,
                "steep root mismatch: got={got}, expected={expected}, coeffs={c:?}"
            );
        }
    }

    #[test]
    fn spline_outline_d1_uv_and_d1_cached_match_eval_uv_and_d1() {
        use std::f64::consts::TAU;

        let wire = crate::profile::Profile::circle(Vec2::new(6.0, 0.0), 2.0);
        let screw = crate::sweep::Helix {
            origin: Point3::ZERO,
            axis: Vec3::Z,
            rise: 5.0 / TAU,
            sign: 1.0,
        };
        let frame = crate::math::Frame::new(Point3::ZERO, Vec3::Y, Vec3::X).unwrap();
        let spring = crate::sweep::helix(&wire, &frame, &screw, 2.0 * TAU, "spring").unwrap();
        let d = Vec3::new(0.3, -0.4, -0.86).unit().unwrap();
        let mut checked = 0usize;
        for f in spring.face_ids() {
            let s = &spring.face(f).surface;
            let Surface::Nurbs(ns) = s else { continue };
            let polys = crate::measure::uv_polygons(&spring, f);
            for (curve, t0, t1) in outlines(&Ctx::NONE, s, ns, &polys, d).unwrap() {
                let StrokeCurve::SplineOutline(o) = curve else {
                    continue;
                };
                let mut hint = None;
                // Visit monotonically forward, then jump backwards across spans to test cache miss.
                let fracs = [0.05, 0.15, 0.25, 0.5, 0.75, 0.9, 0.2, 0.85, 0.1];
                for frac in fracs {
                    let t = t0 + (t1 - t0) * frac;
                    let (p_uv, d_uv, uv) = o.d1_uv(t);
                    let (p_c, d_c) = o.d1_cached(t, &mut hint);
                    let (p_ref, d_ref) = o.d1(t);
                    assert!(p_uv.dist(p_ref) <= 1e-12);
                    assert!(d_uv.dist(d_ref) <= 1e-12);
                    assert!(p_c.dist(p_ref) <= 1e-12);
                    assert!(d_c.dist(d_ref) <= 1e-12);
                    assert!(uv.dist(o.uv(t)) <= 1e-12);
                    assert!(p_uv.dist(o.eval(t)) <= 1e-12);
                    checked += 1;
                }
            }
        }
        assert!(checked >= 18, "expected >=18 cached checks, got {checked}");
    }
}
