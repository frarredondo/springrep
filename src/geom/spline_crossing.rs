//! Where splines in a plane cross, alone or in pairs, proven by subdivision: each stretch of a
//! spline lies in the strip about its chord that holds its control points, and two stretches each
//! running from one side of the other's strip to the other side cross.

use std::f64::consts::{PI, TAU};

use crate::{
    Result,
    ctx::Ctx,
    geom::{BSpline, NurbsCurve, spline_piece},
    math::{Aabb, Vec2, Vec3},
    tol,
};

pub(crate) fn box_of(points: impl IntoIterator<Item = Vec2>) -> Aabb {
    let mut out = Aabb::EMPTY;
    for p in points {
        out.add(Vec3::new(p.x, p.y, 0.0));
    }
    out
}

pub(crate) fn boxes_meet(a: &Aabb, b: &Aabb) -> bool {
    (0..2).all(|k| a.min[k] <= b.max[k] + tol::LINEAR && b.min[k] <= a.max[k] + tol::LINEAR)
}

/// A spline in the plane, rational or not, by its control points scaled by their weights, each with
/// its weight, searched over `domain`.
pub(crate) struct Spline {
    pub(crate) degree: usize,
    pub(crate) knots: Vec<f64>,
    pub(crate) homogeneous: Vec<[f64; 4]>,
    pub(crate) domain: (f64, f64),
}

/// A stretch of a spline: the spline, its parameters, its control points with their box and strip, and how
/// many splits made it.
#[derive(Clone)]
pub(crate) struct Stretch<'a> {
    spline: &'a Spline,
    range: (f64, f64),
    points: Vec<Vec2>,
    bounds: Aabb,
    strip: Option<Strip>,
    depth: u32,
}

/// The strip between two lines parallel to a chord that holds some points: its unit normal and
/// their least and greatest offsets along it. A chord of no length has none.
#[derive(Clone)]
struct Strip {
    origin: Vec2,
    normal: Vec2,
    offsets: (f64, f64),
}

impl Strip {
    fn about(points: &[Vec2]) -> Option<Strip> {
        let (start, end) = (points[0], points[points.len() - 1]);
        let normal = (end - start).perp() / start.dist(end);
        let along = points.iter().map(|&p| normal.dot(p - start));
        let offsets = along.fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), x| {
            (l.min(x), h.max(x))
        });
        normal.x.is_finite().then_some(Strip {
            origin: start,
            normal,
            offsets,
        })
    }

    /// Which side of the strip, `margin` wider either way, `p` is on.
    fn side(&self, p: Vec2, margin: f64) -> i8 {
        let x = self.normal.dot(p - self.origin);
        i8::from(x > self.offsets.1 + margin) - i8::from(x < self.offsets.0 - margin)
    }

    fn holds_none_of(&self, points: &[Vec2], margin: f64) -> bool {
        let side = self.side(points[0], margin);
        side != 0 && points.iter().all(|&p| self.side(p, margin) == side)
    }
}

impl Stretch<'_> {
    pub(crate) fn range(&self) -> (f64, f64) {
        self.range
    }

    /// The direction from its start to its end, zero where they are one point.
    pub(crate) fn chord(&self) -> Vec2 {
        let (start, end) = self.ends();
        (end - start) / start.dist(end).max(f64::MIN_POSITIVE)
    }

    /// Whether it may come within `reach` of `p`.
    pub(crate) fn may_reach(&self, p: Vec2, reach: f64) -> bool {
        let (lo, hi) = (self.bounds.min, self.bounds.max);
        p.x >= lo.x - reach
            && p.x <= hi.x + reach
            && p.y >= lo.y - reach
            && p.y <= hi.y + reach
            && self.strip.as_ref().is_none_or(|s| s.side(p, reach) == 0)
    }

    fn is_finite(&self) -> bool {
        self.points
            .iter()
            .all(|p| p.x.is_finite() && p.y.is_finite())
    }

    fn ends(&self) -> (Vec2, Vec2) {
        (self.points[0], self.points[self.points.len() - 1])
    }

    fn is_flat(&self) -> bool {
        let width = self.strip.as_ref().map(|s| s.offsets.1 - s.offsets.0);
        width.unwrap_or_else(|| self.bounds.diagonal()) <= tol::LINEAR
    }
}

/// Whether the steps between consecutive control points of `stretches` all point forward along one
/// direction: their directions leave a gap of more than half a turn, past rounding.
fn steps_point_one_way(stretches: &[&Stretch]) -> bool {
    let mut angles: Vec<f64> = stretches
        .iter()
        .flat_map(|s| s.points.windows(2).map(|w| w[1] - w[0]))
        .filter(|&step| step != Vec2::ZERO)
        .map(|step| step.y.atan2(step.x))
        .collect();
    angles.sort_by(f64::total_cmp);
    let (Some(&first), Some(&last)) = (angles.first(), angles.last()) else {
        return false;
    };
    let widest_gap = angles
        .windows(2)
        .map(|w| w[1] - w[0])
        .fold(first + TAU - last, f64::max);
    widest_gap > PI + tol::ANGULAR
}

/// Whether `x` and `y` don't cross, and the strips say so by more than `margin`.
fn apart(x: &Stretch, y: &Stretch, margin: f64) -> bool {
    let strip_parts = |s: &Stretch, t: &Stretch| {
        s.strip
            .as_ref()
            .is_some_and(|strip| strip.holds_none_of(&t.points, margin))
    };
    !boxes_meet(&x.bounds, &y.bounds) || strip_parts(x, y) || strip_parts(y, x)
}

/// Where `x` and `y` cross, when each runs from one side of the other's strip to the other side:
/// within the strips' overlap, each then joins the two sides of it the other joins not, so they
/// meet there. Their chords meet there too.
fn proven_crossing(x: &Stretch, y: &Stretch) -> Option<Vec2> {
    let (sx, sy) = (x.strip.as_ref()?, y.strip.as_ref()?);
    let crosses = |s: &Strip, (p, q): (Vec2, Vec2)| s.side(p, 0.0) * s.side(q, 0.0) == -1;
    if !(crosses(sx, y.ends()) && crosses(sy, x.ends())) {
        return None;
    }
    let ((p, p1), (q, q1)) = (x.ends(), y.ends());
    let (r, s) = (p1 - p, q1 - q);
    Some(p + r * ((q - p).cross(s) / r.cross(s)))
}

/// A pair of parameters beside each place where `spline` crosses itself, by the subdivision of
/// [`search`]. Two stretches within the tolerance of their chords that are still not proven apart
/// may cross there or only pass near each other, which is left to the caller. Stretches may cross
/// at the knot both end on, where only a gap of more than the tolerance proves them apart.
pub(crate) fn own_crossings(ctx: &Ctx, spline: &Spline) -> Result<Vec<(f64, f64)>> {
    let mut near = Vec::new();
    cross_alone(ctx, &spline.whole(), &mut near)?;
    Ok(near)
}

fn cross_alone(ctx: &Ctx, x: &Stretch, near: &mut Vec<(f64, f64)>) -> Result<()> {
    ctx.poll()?;
    if !x.is_finite() || x.is_flat() || steps_point_one_way(&[x]) {
        return Ok(());
    }
    if let Some((a, b)) = x.split_at_knot() {
        cross_alone(ctx, &a, near)?;
        cross_alone(ctx, &b, near)?;
        cross_in_pair(ctx, &a, &b, true, near)?;
    }
    Ok(())
}

fn cross_in_pair(
    ctx: &Ctx,
    x: &Stretch,
    y: &Stretch,
    joined: bool,
    near: &mut Vec<(f64, f64)>,
) -> Result<()> {
    ctx.poll()?;
    if apart(x, y, tol::LINEAR)
        || (joined && steps_point_one_way(&[x, y]))
        || never_cross_abreast(x, y)
    {
        return Ok(());
    }
    if x.is_flat() && y.is_flat() {
        if !joined {
            let middle = |s: &Stretch| s.range.0.midpoint(s.range.1);
            near.push((middle(x), middle(y)));
        }
    } else if x.bounds.diagonal() >= y.bounds.diagonal() {
        if let Some((a, b)) = x.split_at_knot() {
            cross_in_pair(ctx, &a, y, false, near)?;
            cross_in_pair(ctx, &b, y, joined, near)?;
        }
    } else if let Some((c, d)) = y.split_at_knot() {
        cross_in_pair(ctx, x, &d, false, near)?;
        cross_in_pair(ctx, x, &c, joined, near)?;
    }
    Ok(())
}

/// `spline` cut, in order, into stretches that each keep within 60° of the way from their start to
/// their end, as their control steps do, and so pass any point at most once. Where it turns back
/// or stops, a stretch is instead cut down until its control points lie within `smallest`.
pub(crate) fn one_way<'a>(
    ctx: &Ctx,
    spline: &'a Spline,
    smallest: f64,
) -> Result<Vec<Stretch<'a>>> {
    let mut out = Vec::new();
    let mut left = vec![spline.whole()];
    while let Some(x) = left.pop() {
        ctx.poll()?;
        let along = x.chord();
        let keeps_on = steps(&x.points).all(|step| step.dot(along) >= 0.5 * step.norm());
        let done = keeps_on || !x.is_finite() || x.bounds.diagonal() <= smallest;
        match (!done).then(|| x.split_at_knot()).flatten() {
            Some((a, b)) => left.extend([b, a]),
            None => out.push(x),
        }
    }
    Ok(out)
}

/// Whether two stretches of one polynomial piece each are proven not to cross, by the gap between
/// them across `y`'s chord wherever they lie abreast along it: it stays more than the tolerance to
/// one side, or within the tolerance while they keep to one direction within [`tol::TANGENT`]. The
/// second may still be a crossing, at an angle too slight for the caller to take as one. A curve seen
/// edge on, or nearly, has many such pairs. The differences between the control points of the parts
/// abreast bound the gap between their points at one parameter, and the steepest control steps bound
/// what the gap along the chord between those points adds to it.
fn never_cross_abreast(x: &Stretch, y: &Stretch) -> bool {
    let one_polynomial = |s: &Stretch| {
        let weights = &s.spline.homogeneous;
        s.points.len() == s.spline.degree + 1 && weights.iter().all(|h| h[3] == weights[0][3])
    };
    if !(one_polynomial(x) && one_polynomial(y)) {
        return false;
    }
    let ((a, b), (p, q)) = (y.ends(), x.ends());
    let length = a.dist(b);
    if length == 0.0 {
        return false;
    }
    let chord = (b - a) / length;
    let [from, to] = [p, q].map(|end| (end - a).dot(chord) / length);
    let way = (to - from).signum();
    // A stretch with a step back along the chord may lie over itself, so no part of it is known.
    let runs_on = |s: &Stretch, way: f64| {
        let mut steps = steps(&s.points);
        steps.all(|step| step.dot(chord) * way > 0.0 || step == Vec2::ZERO)
    };
    if from == to || !(runs_on(x, way) && runs_on(y, 1.0)) {
        return false;
    }
    let on_y = [from.min(to).max(0.0), from.max(to).min(1.0)];
    // Two that only follow each other don't cross, but for rounding. Where both end on a crossing,
    // the pairs that lie abreast up to it have it.
    if (on_y[1] - on_y[0]) * length <= tol::LINEAR * 1e-3 {
        return true;
    }
    let mut on_x = on_y.map(|f| ((f - from) / (to - from)).clamp(0.0, 1.0));
    on_x.sort_by(f64::total_cmp);
    let part = |s: &Stretch, on: [f64; 2]| {
        let [start, end] = on.map(|f| s.range.0 + (s.range.1 - s.range.0) * f);
        (start < end).then(|| s.spline.stretch((start, end), 0).points)
    };
    let (Some(mut beside), Some(over)) = (part(x, on_x), part(y, on_y)) else {
        return false;
    };
    if way < 0.0 {
        beside.reverse();
    }
    let slope = |s: &Stretch| {
        steps(&s.points)
            .map(|step| (chord.cross(step) / step.dot(chord)).abs())
            .fold(0.0, f64::max)
    };
    let gaps = |axis: Vec2| {
        let gaps = beside.iter().zip(&over).map(|(&p, &q)| (p - q).dot(axis));
        gaps.fold((f64::INFINITY, f64::NEG_INFINITY), |(least, most), gap| {
            (least.min(gap), most.max(gap))
        })
    };
    let (along, across) = (gaps(chord), gaps(chord.perp()));
    let steepest = slope(x) + slope(y);
    let shift = along.1.max(-along.0);
    let (least, most) = (across.0 - steepest * shift, across.1 + steepest * shift);
    if least > tol::LINEAR || most < -tol::LINEAR {
        return true;
    }
    // Where the parameters agree, the directions differ by at most what the control steps do, over
    // the shortest step. Where they are `shift` apart along the chord, `y` turns between them by at
    // most that times its curvature, which its control steps and their differences bound.
    let (steps_x, steps_y): (Vec<_>, Vec<_>) = (steps(&beside).collect(), steps(&over).collect());
    let shortest = steps_x
        .iter()
        .chain(&steps_y)
        .map(|step| step.dot(chord))
        .fold(f64::INFINITY, f64::min);
    let differing = steps_x
        .iter()
        .zip(&steps_y)
        .map(|(&u, &v)| u - v)
        .map(|by| by.dot(chord.perp()).abs() + steepest * by.dot(chord).abs())
        .fold(0.0, f64::max);
    let bend = steps(&steps_y)
        .flat_map(|by| steps_y.iter().map(move |step| by.cross(*step).abs()))
        .fold(0.0, f64::max);
    let turn = differing / shortest + shift * bend / shortest.powi(3);
    most.max(-least) <= tol::LINEAR && turn <= tol::TANGENT
}

fn steps(points: &[Vec2]) -> impl Iterator<Item = Vec2> {
    points.windows(2).map(|w| w[1] - w[0])
}

pub(crate) enum Search<'a> {
    Alone(Stretch<'a>),
    Pair {
        first: Stretch<'a>,
        second: Stretch<'a>,
        first_ends_where_second_starts: bool,
    },
}

impl<'a> Search<'a> {
    pub(crate) fn pair(
        first: Stretch<'a>,
        second: Stretch<'a>,
        first_ends_where_second_starts: bool,
    ) -> Self {
        Search::Pair {
            first,
            second,
            first_ends_where_second_starts,
        }
    }
}

/// A stretch is split this far along its parameters: a transcendental fraction, so no knot, seam
/// or simple fraction of a spline, where a design would put a crossing, ever becomes a split,
/// where no strip shows it.
pub(crate) const SPLIT: f64 = PI / 7.0;

/// No stretch is split more often than this, so the search ends on any input.
const MOST_SPLITS: u32 = 64;

impl Spline {
    /// `center + u cos θ + v sin θ` from `start` through `sweep`, each piece of a quarter turn or
    /// less a rational quadratic whose middle point is the tangents' meeting, weighted by the
    /// cosine of half the piece's turn.
    pub(crate) fn conic(center: Vec2, (u, v): (Vec2, Vec2), start: f64, sweep: f64) -> Spline {
        let pieces = (sweep.abs() / (PI / 2.0)).ceil().max(1.0) as usize;
        let turn = sweep / pieces as f64;
        let w = (turn / 2.0).cos();
        let at = |a: f64, w: f64| {
            let p = center + (u * a.cos() + v * a.sin()) * (1.0 / w);
            [w * p.x, w * p.y, 0.0, w]
        };
        let mut homogeneous = vec![at(start, 1.0)];
        let mut knots = vec![0.0; 3];
        for k in 0..pieces {
            let a = start + turn * k as f64;
            homogeneous.extend([at(a + turn / 2.0, w), at(a + turn, 1.0)]);
            knots.extend([(k + 1) as f64; 2]);
        }
        knots.push(pieces as f64);
        Spline {
            degree: 2,
            knots,
            homogeneous,
            domain: (0.0, pieces as f64),
        }
    }

    pub(crate) fn bspline(curve: &BSpline, reversed: bool) -> Spline {
        let (p, (lo, hi)) = (curve.degree(), curve.domain());
        let (mut knots, mut ctrl) = (curve.knots().to_vec(), curve.control_points().to_vec());
        let mut domain = (lo, hi);
        if let Some(period) = curve.period() {
            let n = ctrl.len() - p;
            let later: Vec<f64> = knots[knots.len() - n..]
                .iter()
                .map(|k| k + period)
                .collect();
            knots.extend(later);
            ctrl.extend_from_within(p..);
            domain = (lo + period * SPLIT, lo + period * (1.0 + SPLIT));
        }
        if reversed {
            knots = knots.iter().rev().map(|k| -k).collect();
            ctrl.reverse();
            domain = (-domain.1, -domain.0);
        }
        Spline {
            degree: p,
            knots,
            homogeneous: ctrl.iter().map(|q| [q.x, q.y, 0.0, 1.0]).collect(),
            domain,
        }
    }

    pub(crate) fn nurbs(curve: &NurbsCurve, reversed: bool) -> Spline {
        let (lo, hi) = curve.domain();
        let mut domain = (lo, hi);
        let (mut knots, mut homogeneous) = if let Some(period) = curve.period() {
            domain = (lo + period * SPLIT, hi + period * SPLIT);
            curve.unrolled()
        } else {
            (curve.knots().to_vec(), curve.homogeneous())
        };
        if reversed {
            knots = knots.iter().rev().map(|k| -k).collect();
            homogeneous.reverse();
            domain = (-domain.1, -domain.0);
        }
        Spline {
            degree: curve.degree(),
            knots,
            homogeneous,
            domain,
        }
    }

    pub(crate) fn whole(&self) -> Stretch<'_> {
        self.stretch(self.domain, 0)
    }

    fn stretch(&self, (s, e): (f64, f64), depth: u32) -> Stretch<'_> {
        let p = self.degree;
        let first = self.knots.partition_point(|&k| k <= s).max(p + 1) - 1;
        let last = (self.knots.partition_point(|&k| k < e) - 1).min(self.homogeneous.len() - 1);
        let knots = &self.knots[first - p..=last + p + 1];
        let (_, points) = spline_piece(p, knots, &self.homogeneous[first - p..=last], (s, e));
        let points: Vec<Vec2> = points
            .iter()
            .map(|h| Vec2::new(h[0] / h[3], h[1] / h[3]))
            .collect();
        Stretch {
            spline: self,
            range: (s, e),
            bounds: box_of(points.iter().copied()),
            strip: Strip::about(&points),
            points,
            depth,
        }
    }
}

impl<'a> Stretch<'a> {
    fn split(&self) -> Option<(Stretch<'a>, Stretch<'a>)> {
        let (s, e) = self.range;
        self.split_at(s + (e - s) * SPLIT)
    }

    /// Split at the middle one of its knots, and as [`Stretch::split`] does once it has none.
    fn split_at_knot(&self) -> Option<(Stretch<'a>, Stretch<'a>)> {
        let (s, e) = self.range;
        let knots = &self.spline.knots;
        let inside = &knots[knots.partition_point(|&k| k <= s)..knots.partition_point(|&k| k < e)];
        match inside.get(inside.len() / 2) {
            Some(&knot) => self.split_at(knot),
            None => self.split(),
        }
    }

    fn split_at(&self, m: f64) -> Option<(Stretch<'a>, Stretch<'a>)> {
        let (s, e) = self.range;
        (self.depth < MOST_SPLITS && s < m && m < e).then(|| {
            (
                self.spline.stretch((s, m), self.depth + 1),
                self.spline.stretch((m, e), self.depth + 1),
            )
        })
    }
}

/// Where the stretches in `searches` cross, alone or in pairs, at a point `keep` takes, by
/// subdivision. A stretch whose
/// control steps all point forward along one direction runs forward along it, rational or not, so
/// it can't meet itself: inserting knots keeps its pieces' steps among positive sums of its steps,
/// and a rational Bézier's derivative is a positive sum of its steps (M. S. Floater, "Derivatives
/// of rational Bézier curves", CAGD 9, 1992). Two joined stretches whose steps together do meet
/// only at their join, and stretches whose boxes, or strips, part can't meet. The larger stretch of
/// any other pair is split, until a crossing is proven, or both lie within the tolerance of their
/// chords, where a touch is left unsearched.
pub(crate) fn search(mut searches: Vec<Search>, keep: &dyn Fn(&Vec2) -> bool) -> Option<Vec2> {
    let mut finest: Option<(f64, Vec2)> = None;
    while let Some(search) = searches.pop() {
        match search {
            Search::Alone(x) => {
                if !x.is_finite() || x.is_flat() || steps_point_one_way(&[&x]) {
                    continue;
                }
                if let Some((a, b)) = x.split() {
                    searches.push(Search::Alone(a.clone()));
                    searches.push(Search::Alone(b.clone()));
                    searches.push(Search::pair(a, b, true));
                }
            }
            Search::Pair {
                first: x,
                second: y,
                first_ends_where_second_starts: joined,
            } => {
                if !(x.is_finite() && y.is_finite())
                    || apart(&x, &y, 0.0)
                    || (joined && steps_point_one_way(&[&x, &y]))
                {
                    continue;
                }
                let both_flat = x.is_flat() && y.is_flat();
                match proven_crossing(&x, &y).filter(|p| !joined && keep(p)) {
                    Some(p) if both_flat => return Some(p),
                    Some(p) => {
                        let size = x.bounds.diagonal().max(y.bounds.diagonal());
                        finest = finest.filter(|&(s, _)| s <= size).or(Some((size, p)));
                    }
                    None if both_flat => continue,
                    None => {}
                }
                if x.bounds.diagonal() >= y.bounds.diagonal() {
                    if let Some((a, b)) = x.split() {
                        searches.push(Search::pair(a, y.clone(), false));
                        searches.push(Search::pair(b, y, joined));
                    }
                } else if let Some((c, d)) = y.split() {
                    searches.push(Search::pair(x.clone(), d, false));
                    searches.push(Search::pair(x, c, joined));
                }
            }
        }
    }
    finest.map(|(_, p)| p)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// y = x²/10 for |x| ≤ 1, a loop back below it, and y = x²/10 + `slope`·(x − `at`).
    fn there_and_back(slope: f64, at: f64) -> Spline {
        let line = |x: f64| slope * (x - at);
        let points = [
            (-1.0, 0.1),
            (-1.0 / 3.0, -0.1 / 3.0),
            (1.0 / 3.0, -0.1 / 3.0),
            (1.0, 0.1),
            (4.0, 1.0),
            (-4.0, 4.0),
            (-1.0, 0.1 + line(-1.0)),
            (-1.0 / 3.0, -0.1 / 3.0 + line(-1.0 / 3.0)),
            (1.0 / 3.0, -0.1 / 3.0 + line(1.0 / 3.0)),
            (1.0, 0.1 + line(1.0)),
        ];
        Spline {
            degree: 3,
            knots: [vec![0.0; 4], vec![1.0; 3], vec![2.0; 3], vec![3.0; 4]].concat(),
            homogeneous: points.iter().map(|&(x, y)| [x, y, 0.0, 1.0]).collect(),
            domain: (0.0, 3.0),
        }
    }

    #[test]
    fn strands_that_cross_at_a_slight_angle_are_found_wherever_they_do() {
        // An angle above `tol::TANGENT` is a crossing, however near the strands stay to each other.
        for slope in [1.05e-6, 1.6e-6, 1e-5, 1e-3] {
            for k in 0..200 {
                let at = 0.009 * (f64::from(k) - 99.5);
                let beside = |t: f64| (2.0 * t - 1.0 - at).abs() < 0.05;
                assert!(
                    own_crossings(&Ctx::NONE, &there_and_back(slope, at))
                        .unwrap()
                        .iter()
                        .any(|&(a, b)| beside(a) && beside(b - 2.0)),
                    "slope {slope} at x = {at}"
                );
            }
        }
    }
}
