//! Where the segments of a profile meet away from the vertices they share. Lines, arcs and circles
//! meet in closed form, as a region's do; an ellipse or a spline meets a line where it meets planes
//! through the line; a segment whose ends meet, or a conic past a full turn, meets itself; and any
//! other two curves, or a spline and itself, are refused where subdivision proves they cross. Two
//! curves that touch without crossing over are not searched.

use std::f64::consts::{PI, TAU};

use super::{
    NamedSegment, Profile, Segment,
    region::{Geom, meetings},
};
use crate::{
    Result,
    error::invalid,
    geom::{BSpline, plane_meets, spline_piece},
    math::{Aabb, Frame, Point3, Vec2, Vec3},
    tol,
};

pub(super) fn refuse_crossings(profile: &Profile) -> Result<()> {
    let segments: Vec<(usize, usize, &NamedSegment)> = profile
        .loops
        .iter()
        .enumerate()
        .flat_map(|(l, lp)| lp.segments.iter().enumerate().map(move |(i, s)| (l, i, s)))
        .collect();
    for (_, _, s) in &segments {
        if let Some(p) = self_crossing(&s.segment) {
            let name = s.label();
            return invalid(format!(
                "profile segment {name} meets itself at ({:.6}, {:.6})",
                p.x, p.y
            ));
        }
    }
    let boxes: Vec<Aabb> = segments.iter().map(|s| segment_box(&s.2.segment)).collect();
    for (i, j) in pairs_of_meeting_boxes(&boxes) {
        let ((la, ia, a), (lb, ib, b)) = (segments[i], segments[j]);
        let loop_len = profile.loops[la].segments.len();
        let (a_then_b, b_then_a) = (
            la == lb && ib == (ia + 1) % loop_len,
            la == lb && ia == (ib + 1) % loop_len,
        );
        let mut shared = Vec::new();
        if a_then_b {
            shared.extend([a.segment.end(), b.segment.start()]);
        }
        if b_then_a {
            shared.extend([b.segment.end(), a.segment.start()]);
        }
        let off_shared = |p: &Vec2| shared.iter().all(|v| v.dist(*p) > tol::LINEAR);
        if let Some(p) = meeting_points(&a.segment, &b.segment, (a_then_b, b_then_a), &off_shared)
            .into_iter()
            .find(off_shared)
        {
            let (first, second) = (a.label(), b.label());
            return invalid(format!(
                "profile segments {first} and {second} meet at ({:.6}, {:.6})",
                p.x, p.y
            ));
        }
    }
    Ok(())
}

fn box_of(points: impl IntoIterator<Item = Vec2>) -> Aabb {
    let mut out = Aabb::EMPTY;
    for p in points {
        out.add(Vec3::new(p.x, p.y, 0.0));
    }
    out
}

fn segment_box(segment: &Segment) -> Aabb {
    let square = |c: Vec2, r: f64| box_of([c - Vec2::new(r, r), c + Vec2::new(r, r)]);
    match segment {
        Segment::Line { a, b } => box_of([*a, *b]),
        Segment::Arc { center, radius, .. } | Segment::Circle { center, radius, .. } => {
            square(*center, *radius)
        }
        Segment::Ellipse {
            center,
            major,
            minor,
            ..
        } => square(*center, major.max(*minor)),
        Segment::Spline { curve, .. } => {
            box_of(curve.control_points().iter().map(|q| Vec2::new(q.x, q.y)))
        }
        Segment::Bezier { ctrl, .. } => box_of(ctrl.iter().copied()),
    }
}

fn boxes_meet(a: &Aabb, b: &Aabb) -> bool {
    (0..2).all(|k| a.min[k] <= b.max[k] + tol::LINEAR && b.min[k] <= a.max[k] + tol::LINEAR)
}

/// The pairs `(i, j)`, `i < j`, of `boxes` that meet, sorted.
fn pairs_of_meeting_boxes(boxes: &[Aabb]) -> Vec<(usize, usize)> {
    let mut by_left: Vec<usize> = (0..boxes.len()).collect();
    by_left.sort_by(|&i, &j| boxes[i].min.x.total_cmp(&boxes[j].min.x));
    let mut out = Vec::new();
    for (k, &i) in by_left.iter().enumerate() {
        let reach = boxes[i].max.x + tol::LINEAR;
        for &j in by_left[k + 1..]
            .iter()
            .take_while(|&&j| boxes[j].min.x <= reach)
        {
            if boxes_meet(&boxes[i], &boxes[j]) {
                out.push((i.min(j), i.max(j)));
            }
        }
    }
    out.sort_unstable();
    out
}

/// The points where two segments meet, their ends included, for lines and arcs; where a line meets
/// a curve; and where two other curves are proven to cross at a point `keep` takes, the first's
/// end the second's start when `joins` says so.
fn meeting_points(
    a: &Segment,
    b: &Segment,
    joins: (bool, bool),
    keep: &dyn Fn(&Vec2) -> bool,
) -> Vec<Vec2> {
    match (Geom::of(a), Geom::of(b)) {
        (Some(g), Some(h)) => meetings(&g, &h).into_iter().map(|(s, _)| g.at(s)).collect(),
        (Some(Geom::Line { a: p, b: q }), _) => line_meetings(p, q, b),
        (_, Some(Geom::Line { a: p, b: q })) => line_meetings(p, q, a),
        _ => {
            let (x, y) = (Spline::of(a), Spline::of(b));
            let pair = match joins {
                (true, _) => Search::Pair(x.whole(), y.whole(), true),
                (_, true) => Search::Pair(y.whole(), x.whole(), true),
                _ => Search::Pair(x.whole(), y.whole(), false),
            };
            search(vec![pair], keep).into_iter().collect()
        }
    }
}

/// Where an ellipse or a spline comes within the tolerance of the line from `a` to `b`: where it
/// meets the plane through the line square to the sketch, or the planes square to the line at its
/// ends, which a stretch running along the line onto it crosses, and its own ends.
fn line_meetings(a: Vec2, b: Vec2, curve: &Segment) -> Vec<Vec2> {
    let line = Geom::Line { a, b };
    let along = (b - a) / a.dist(b);
    let placed = curve.place(&Frame::WORLD);
    let plane = |o: Vec2, n: Vec2| (Point3::new(o.x, o.y, 0.0), Vec3::new(n.x, n.y, 0.0));
    let (t0, t1) = placed.range;
    [plane(a, along.perp()), plane(a, along), plane(b, along)]
        .into_iter()
        .flat_map(|pl| plane_meets(&placed.curve, placed.range, pl, tol::LINEAR))
        .chain([t0, t1])
        .map(|t| {
            let p = placed.curve.eval(t);
            Vec2::new(p.x, p.y)
        })
        .filter(|&p| line.closest(p).0 <= tol::LINEAR)
        .collect()
}

fn self_crossing(segment: &Segment) -> Option<Vec2> {
    let ends_meet = !segment.is_closed() && segment.start().dist(segment.end()) <= tol::LINEAR;
    match segment {
        _ if ends_meet => Some(segment.start()),
        Segment::Arc { sweep, .. } | Segment::Ellipse { sweep, .. } if sweep.abs() >= TAU => {
            Some(segment.start())
        }
        Segment::Spline { .. } | Segment::Bezier { .. } => {
            search(vec![Search::Alone(Spline::of(segment).whole())], &|_| true)
        }
        _ => None,
    }
}

/// A spline, rational or not, by its control points scaled by their weights, each with its weight.
struct Spline {
    degree: usize,
    knots: Vec<f64>,
    points: Vec<[f64; 4]>,
    domain: (f64, f64),
}

/// A stretch of a spline: the spline, its parameters, its control points with their box and strip, and how
/// many splits made it.
#[derive(Clone)]
struct Stretch<'a> {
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

    fn side(&self, p: Vec2) -> i8 {
        let x = self.normal.dot(p - self.origin);
        i8::from(x > self.offsets.1) - i8::from(x < self.offsets.0)
    }

    fn holds_none_of(&self, points: &[Vec2]) -> bool {
        let side = self.side(points[0]);
        side != 0 && points.iter().all(|&p| self.side(p) == side)
    }
}

impl Stretch<'_> {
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

fn apart(x: &Stretch, y: &Stretch) -> bool {
    let strip_parts = |s: &Stretch, t: &Stretch| {
        s.strip
            .as_ref()
            .is_some_and(|strip| strip.holds_none_of(&t.points))
    };
    !boxes_meet(&x.bounds, &y.bounds) || strip_parts(x, y) || strip_parts(y, x)
}

/// Where `x` and `y` cross, when each runs from one side of the other's strip to the other side:
/// within the strips' overlap, each then joins the two sides of it the other joins not, so they
/// meet there. Their chords meet there too.
fn proven_crossing(x: &Stretch, y: &Stretch) -> Option<Vec2> {
    let (sx, sy) = (x.strip.as_ref()?, y.strip.as_ref()?);
    let crosses = |s: &Strip, (p, q): (Vec2, Vec2)| s.side(p) * s.side(q) == -1;
    if !(crosses(sx, y.ends()) && crosses(sy, x.ends())) {
        return None;
    }
    let ((p, p1), (q, q1)) = (x.ends(), y.ends());
    let (r, s) = (p1 - p, q1 - q);
    Some(p + r * ((q - p).cross(s) / r.cross(s)))
}

enum Search<'a> {
    Alone(Stretch<'a>),
    /// Two stretches, the first's end the second's start when joined.
    Pair(Stretch<'a>, Stretch<'a>, bool),
}

/// A stretch is split this far along its parameters: a transcendental fraction, so no knot, seam
/// or simple fraction of a spline, where a design would put a crossing, ever becomes a split,
/// where no strip shows it.
const SPLIT: f64 = PI / 7.0;

/// No stretch is split more often than this, so the search ends on any input.
const MOST_SPLITS: u32 = 64;

impl Spline {
    /// The spline `segment` is, running its way, or a rational quadratic one through each quarter
    /// turn of a conic; a closed spline unrolled over two periods and taken over one starting
    /// `SPLIT` of a period in, and a whole circle from `SPLIT` of a turn, so a seam, where a design
    /// may put a crossing, is never a split.
    fn of(segment: &Segment) -> Spline {
        let polar = |r: f64| (Vec2::new(r, 0.0), Vec2::new(0.0, r));
        match *segment {
            Segment::Arc {
                center,
                radius,
                start,
                sweep,
            } => Spline::conic(center, polar(radius), start, sweep),
            Segment::Circle {
                center,
                radius,
                ccw,
            } => Spline::conic(
                center,
                polar(radius),
                TAU * SPLIT,
                if ccw { TAU } else { -TAU },
            ),
            Segment::Ellipse {
                center,
                rotation,
                major,
                minor,
                start,
                sweep,
            } => {
                let m = Vec2::new(rotation.cos(), rotation.sin());
                Spline::conic(center, (m * major, m.perp() * minor), start, sweep)
            }
            Segment::Spline {
                ref curve,
                reversed,
            } => Spline::bspline(curve, reversed),
            Segment::Bezier {
                ref ctrl,
                ref weights,
            } => {
                let (degree, most) = (ctrl.len() - 1, weights.iter().copied().fold(0.0, f64::max));
                let points = ctrl.iter().zip(weights).map(|(q, w)| {
                    let w = w / most;
                    [w * q.x, w * q.y, 0.0, w]
                });
                Spline {
                    degree,
                    knots: [vec![0.0; degree + 1], vec![1.0; degree + 1]].concat(),
                    points: points.collect(),
                    domain: (0.0, 1.0),
                }
            }
            Segment::Line { .. } => unreachable!("a line is met in closed form"),
        }
    }

    /// `center + u cos θ + v sin θ` from `start` through `sweep`, each piece of a quarter turn or
    /// less a rational quadratic whose middle point is the tangents' meeting, weighted by the
    /// cosine of half the piece's turn.
    fn conic(center: Vec2, (u, v): (Vec2, Vec2), start: f64, sweep: f64) -> Spline {
        let pieces = (sweep.abs() / (PI / 2.0)).ceil().max(1.0) as usize;
        let turn = sweep / pieces as f64;
        let w = (turn / 2.0).cos();
        let at = |a: f64, w: f64| {
            let p = center + (u * a.cos() + v * a.sin()) * (1.0 / w);
            [w * p.x, w * p.y, 0.0, w]
        };
        let mut points = vec![at(start, 1.0)];
        let mut knots = vec![0.0; 3];
        for k in 0..pieces {
            let a = start + turn * k as f64;
            points.extend([at(a + turn / 2.0, w), at(a + turn, 1.0)]);
            knots.extend([(k + 1) as f64; 2]);
        }
        knots.push(pieces as f64);
        Spline {
            degree: 2,
            knots,
            points,
            domain: (0.0, pieces as f64),
        }
    }

    fn bspline(curve: &BSpline, reversed: bool) -> Spline {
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
            points: ctrl.iter().map(|q| [q.x, q.y, 0.0, 1.0]).collect(),
            domain,
        }
    }

    fn whole(&self) -> Stretch<'_> {
        self.stretch(self.domain, 0)
    }

    fn stretch(&self, (s, e): (f64, f64), depth: u32) -> Stretch<'_> {
        let p = self.degree;
        let first = self.knots.partition_point(|&k| k <= s).max(p + 1) - 1;
        let last = (self.knots.partition_point(|&k| k < e) - 1).min(self.points.len() - 1);
        let knots = &self.knots[first - p..=last + p + 1];
        let (_, points) = spline_piece(p, knots, &self.points[first - p..=last], (s, e));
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
        let m = s + (e - s) * SPLIT;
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
fn search(mut searches: Vec<Search>, keep: &dyn Fn(&Vec2) -> bool) -> Option<Vec2> {
    let mut finest: Option<(f64, Vec2)> = None;
    while let Some(search) = searches.pop() {
        match search {
            Search::Alone(x) => {
                if x.is_flat() || steps_point_one_way(&[&x]) {
                    continue;
                }
                if let Some((a, b)) = x.split() {
                    searches.push(Search::Alone(a.clone()));
                    searches.push(Search::Alone(b.clone()));
                    searches.push(Search::Pair(a, b, true));
                }
            }
            Search::Pair(x, y, joined) => {
                if apart(&x, &y) || (joined && steps_point_one_way(&[&x, &y])) {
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
                        searches.push(Search::Pair(a, y.clone(), false));
                        searches.push(Search::Pair(b, y, joined));
                    }
                } else if let Some((c, d)) = y.split() {
                    searches.push(Search::Pair(x.clone(), d, false));
                    searches.push(Search::Pair(x, c, joined));
                }
            }
        }
    }
    finest.map(|(_, p)| p)
}
