//! Outlines of spline faces: where `g = (S_u × S_v)·d` changes sign. On a Bézier patch with
//! homogeneous coordinates `X` and weight `W`, `W⁴·(S_u × S_v) = W·(W·X_u × X_v − W_u·X × X_v −
//! W_v·X_u × X)`, so the sign of `g` is that of a polynomial whose Bernstein coefficients bound it
//! (R. T. Farouki and V. T. Rajan, "Algorithms for polynomials in Bernstein form", CAGD 5, 1988).
//! Halving the patch until each piece is clear of zero, or monotone across one parameter, finds
//! every branch and closed loop, since a loop inside a piece would hold a point where both of
//! the polynomial's derivatives vanish. Where the surface has a crease along a knot, `g` may change
//! sign from one patch to the next and be zero in neither, so the signs on the two sides of each
//! knot line are compared too.

use std::rc::Rc;

use super::{StrokeCurve, grazing, parameter_line_on_face};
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
    surface: Rc<Surface>,
    view: Vec3,
    path: Rc<[Vec2]>,
    lengths: Rc<[f64]>,
    crease: bool,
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
            _ if self.crease => along,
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
        if self.crease {
            return (start, along);
        }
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
        negligible: 0.0,
        pieces: 0,
        arcs: Vec::new(),
        sides: Vec::new(),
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
    let creases = search.meet_across_sides(n.domain(), near);
    let ends: Vec<Vec2> = creases
        .iter()
        .flat_map(|c| [c.place(c.from), c.place(c.to)])
        .collect();
    let surface = Rc::new(s.clone());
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

struct Search {
    lo: Vec2,
    hi: Vec2,
    periodic: (bool, bool),
    /// The patch searched, and the size below which a coefficient over it counts as zero.
    patch: (Vec2, Vec2),
    negligible: f64,
    /// How many pieces have been looked at, which numbers them.
    pieces: usize,
    /// The arcs found, each with the number of its piece.
    arcs: Vec<(usize, Vec<Vec2>)>,
    sides: Vec<Side>,
}

/// A stretch of a side of a patch, from `from` to `to` along it, over which `g` has one sign just
/// inside the patch.
#[derive(Clone, Copy)]
struct Side {
    /// Whether the side runs along `v` at `u = at`, or along `u` at `v = at`.
    along_v: bool,
    at: f64,
    from: f64,
    to: f64,
    /// Whether the patch lies above `at`, or below it.
    above: bool,
    positive: bool,
    /// Whether `g` is zero all along the side, within what is negligible.
    zero: bool,
    /// Whether the side is drawn as an arc if nothing lies beyond it.
    draws: bool,
    /// Where the patch ends on the way up from `at`, if the view grazes it throughout, so that it has
    /// no sign.
    through: Option<f64>,
    piece: usize,
}

impl Side {
    /// Whether `next` takes up where this stretch ends, and is like it in all else.
    fn goes_on_into(&self, next: &Side) -> bool {
        let like = |s: &Side| (s.along_v, s.above, s.positive, s.zero, s.draws, s.through);
        self.at == next.at && self.to == next.from && !self.draws && like(self) == like(next)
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
        self.pieces += 1;
        if clear(range, self.negligible) {
            self.one_sided(&net, lo, hi, range.0 > 0.0, false);
            return Ok(());
        }
        if within(range, self.negligible) {
            self.grazed(&net, lo, hi);
            return Ok(());
        }
        for along_u in [true, false] {
            let across = usize::from(along_u);
            if clear(slopes[across], margins[across]) {
                self.crossed(&net, lo, hi, along_u, slopes[across].0 > 0.0);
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

    /// Whether the line at `at`, along `v` or along `u`, holds a side of the patch searched.
    fn on_patch_side(&self, along_v: bool, at: f64) -> bool {
        let (first, last) = self.patch;
        if along_v {
            at == first.x || at == last.x
        } else {
            at == first.y || at == last.y
        }
    }

    /// Notes a stretch of a side of the piece `lo`–`hi`, if that is on a side of its patch: the side across which `u` (`along_v`) or
    /// `v` is the piece's lowest (`above`) or highest, from `from` to `to` of its length.
    fn side(
        &mut self,
        (lo, hi): (Vec2, Vec2),
        (along_v, above): (bool, bool),
        (from, to): (f64, f64),
        (positive, zero, draws): (bool, bool, bool),
    ) {
        let end = if above { lo } else { hi };
        let (at, a, z) = if along_v {
            (end.x, lo.y, hi.y)
        } else {
            (end.y, lo.x, hi.x)
        };
        if from < to && self.on_patch_side(along_v, at) {
            let side = Side {
                along_v,
                at,
                from: a + (z - a) * from,
                to: a + (z - a) * to,
                above,
                positive,
                zero,
                draws,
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
                if self.on_patch_side(along_v, at) {
                    let zero = zero_along(net, along_v, above, self.negligible);
                    let sign = (positive, zero, draws && above && zero);
                    self.side((lo, hi), (along_v, above), (0.0, 1.0), sign);
                }
            }
        }
    }

    /// Notes a piece that the view grazes throughout. A whole patch has no sign, and a piece of one
    /// has the sign that all its coefficients share.
    fn grazed(&mut self, net: &Net, lo: Vec2, hi: Vec2) {
        let range = net.range();
        if (lo, hi) == self.patch {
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
                    zero: true,
                    draws: false,
                    through: Some(far),
                    piece: self.pieces,
                });
            }
        } else if range.0 > 0.0 || range.1 < 0.0 {
            self.one_sided(net, lo, hi, range.0 > 0.0, false);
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
            if zero[0] && !self.on_patch_side(!along_u, if along_u { lo.y } else { lo.x }) {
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
        let value = |s: f64, t: f64| {
            let (u, v) = if along_u { (s, t) } else { (t, s) };
            net.eval(u, v)
        };
        let positive = |s: f64, t: f64| value(s, t) >= 0.0;
        let mut cuts = vec![0.0, 1.0];
        for j in [0, depth - 1] {
            let side: Vec<f64> = (0..count).map(|i| at(i, j)).collect();
            bernstein_roots(&side, 0.0, 1.0, 32, &mut cuts);
        }
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let mut spans: Vec<(f64, f64)> = Vec::new();
        for w in cuts.windows(2) {
            let ends = [0.0, 1.0].map(|t| sign_between(w[0], w[1], |s| value(s, t)) > 0.0);
            for (above, positive) in [(true, ends[0]), (false, ends[1])] {
                self.side(
                    (lo, hi),
                    (!along_u, above),
                    (w[0], w[1]),
                    (positive, false, false),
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
        for (s, above) in [(0.0, true), (1.0, false)] {
            let zero = zero_along(net, along_u, above, self.negligible);
            let draws = above && zero;
            let ends = [0.0, 1.0].map(|t| positive(s, t));
            let root = if ends[0] == ends[1] { 1.0 } else { across(s) };
            for (from, to, positive) in [(0.0, root, ends[0]), (root, 1.0, ends[1])] {
                self.side(
                    (lo, hi),
                    (along_u, above),
                    (from, to),
                    (positive, zero, draws),
                );
            }
        }
        for (s0, s1) in spans {
            let arc = (0..=STEPS).map(|k| {
                let s = s0 + (s1 - s0) * k as f64 / STEPS as f64;
                place(s, across(s))
            });
            self.arcs.push((self.pieces, arc.collect()));
        }
    }

    /// The outline along the knot lines, where `g` has one sign just below and the other just above.
    /// Where it is zero there from both, that is an arc of its own. Elsewhere it jumps, along a
    /// crease, and each stretch of crease longer than `near` is returned: a shorter one comes from a
    /// root found twice, once from either patch.
    ///
    /// What lies below a patch that the view grazes throughout is carried through it to what lies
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
                            if side.draws {
                                arcs.push((from, s.from));
                            }
                            from = s.to;
                            if s.positive == side.positive {
                                continue;
                            }
                            if !(s.zero && side.zero) {
                                creases.push(Side {
                                    from: s.from,
                                    to: s.to,
                                    ..*side
                                });
                            } else if side.draws {
                                arcs.push((s.from, s.to));
                            }
                        }
                        if side.draws {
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
        creases.dedup_by(|next, side| {
            let joins = (next.along_v, next.at, next.positive)
                == (side.along_v, side.at, side.positive)
                && next.from - side.to <= near;
            if joins {
                side.to = side.to.max(next.to);
            }
            joins
        });
        creases.retain(|side| side.to - side.from > near);
        creases
    }

    /// The arcs found, in the order of their pieces.
    fn arcs(mut self) -> Vec<Vec<Vec2>> {
        self.arcs.sort_by_key(|(piece, _)| *piece);
        self.arcs.into_iter().map(|(_, arc)| arc).collect()
    }
}

/// The value of `f` with the sign it has from `a` to `z`, between which it may touch zero but does not
/// cross it: the largest of three.
fn sign_between(a: f64, z: f64, f: impl Fn(f64) -> f64) -> f64 {
    [0.25, 0.5, 0.75]
        .map(|k| f(a + (z - a) * k))
        .into_iter()
        .fold(0.0, |m: f64, x| if x.abs() > m.abs() { x } else { m })
}

/// Whether `net` is zero, within `negligible`, all along its side where `u` (`along_v`) or `v` is
/// lowest (`above`) or highest.
fn zero_along(net: &Net, along_v: bool, above: bool, negligible: f64) -> bool {
    let end = |count: usize| if above { 0 } else { count - 1 };
    if along_v {
        (0..net.cols).all(|j| net.at(end(net.rows), j).abs() <= negligible)
    } else {
        (0..net.rows).all(|i| net.at(i, end(net.cols)).abs() <= negligible)
    }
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
            negligible: 1e-6,
            pieces: 0,
            arcs: Vec::new(),
            sides: Vec::new(),
        };
        search.crossed(&net, square.0, square.1, false, true);
        assert!(search.sides.iter().all(|side| !side.positive));
        assert!(search.arcs.is_empty());
    }
}
