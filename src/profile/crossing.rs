//! Where the segments of a profile meet away from the vertices they share. Lines, arcs and circles
//! meet in closed form, as a region's do; an ellipse or a spline meets a line where it meets planes
//! through the line; a segment whose ends meet, or a conic past a full turn, meets itself; and any
//! other two curves, or a spline and itself, are refused where subdivision proves they cross. Two
//! curves that touch without crossing over are not searched.

use std::f64::consts::TAU;

use super::{
    NamedSegment, Profile, Segment,
    region::{Geom, meetings},
};
use crate::{
    Result,
    error::invalid,
    geom::{
        plane_meets,
        spline_crossing::{SPLIT, Search, Spline, box_of, boxes_meet, search},
    },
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
                (true, _) => Search::pair(x.whole(), y.whole(), true),
                (_, true) => Search::pair(y.whole(), x.whole(), true),
                _ => Search::pair(x.whole(), y.whole(), false),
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
                    homogeneous: points.collect(),
                    domain: (0.0, 1.0),
                }
            }
            Segment::Line { .. } => unreachable!("a line is met in closed form"),
        }
    }
}
