//! The sweep of a right prism that a motion moves only across its axis, turning about lines
//! along it at one rate: a flat problem. Every instant's prism stands over its outline carried in
//! one plane, so the solid is the prism over the region the outline passes through.
//!
//! The boundary of what a moving flat region passes through lies on its outline where the motion
//! starts and ends, on the paths of its corners, and on the envelope of each side. A side touches
//! its envelope at its one point whose velocity has no part across the side, and in a plane that
//! point is the foot of the perpendicular from the instant's turning center to the side
//! (K. Abdel-Malek, J. Yang, D. Blackmore and K. Joy, "Swept volumes: foundation, perspectives,
//! and applications", Int. J. Shape Modeling 12(1), 2006).
//!
//! Which stretches of those curves can bound the region, and which side of each the region is
//! on, is read in closed form from where each side's foot lies along it:
//!
//! - A point of a side moves out of the outline on one side of the foot and into it on the
//!   other. The outline as the motion starts bounds the region where it moves in, and as it
//!   ends where it moves out.
//! - A corner's path can bound the region only while the outline lies to one side of the
//!   corner's way, which is while its two sides move opposite ways across themselves there, and
//!   only at a corner that juts out; the outline's side of the way is the region's.
//! - A side's envelope can bound the region only where it bends away from the side's inner
//!   side, and the region is on that inner side.
//!
//! The instants a foot comes to an end of its side, and those an envelope turns back on itself,
//! are proved roots ([`isolate`]). The curves are cut where they cross, a piece is kept where
//! the motion does not reach its middle ([`Reach`]), and the kept pieces close into loops by the
//! places they share.

use std::f64::consts::FRAC_PI_4;

use super::{
    Motion,
    funnel::{
        iv::{D, D2, D3, Iv},
        twist, twist2,
    },
    moving::{
        fit_curve,
        roots::{Bound, Event, isolate},
    },
    trim::{Reach, prism},
};
use crate::{
    Error, Result,
    boolean::csi::{curve_curve, curve_curve_near},
    geom::{Curve, Line},
    hash::HashMap,
    math::{Frame, Point3, Transform, Vec2, Vec3},
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    tol,
    topo::Brep,
};

/// `body` swept under `motion` as the prism over a flat region. `Ok(None)` leaves the job to the
/// general sweep: `body` is no right prism, `motion` takes it out of its plane or does not turn
/// it at one rate, the region did not come out as one outer loop with holes, or the solid over
/// it fails the checks.
pub(super) fn sweep(body: &Brep, motion: &Motion, feature: &str) -> Result<Option<Brep>> {
    // The line the motion turns about runs along the prism's axis, and the motion keeps the
    // prism's planes in themselves: both read from the motion as it is written.
    let Some(turning) = motion.turns_about() else {
        return Ok(None);
    };
    let Some(prism) = prism(body, Some(turning)) else {
        return Ok(None);
    };
    let (axis, x, y) = (prism.axis, prism.x, prism.y);
    if !motion.keeps_planes_across(axis) {
        return Ok(None);
    }
    // A side's envelope is read below as the path of the foot of the center the outline turns
    // about, which is there, and moves smoothly, only while the outline turns: at an instant
    // it does not, a side whose way runs along it is on the boundary whole. So the motion turns
    // at one rate throughout, and not at none.
    let Some(turn) = motion.steady_turn_about(axis) else {
        return Ok(None);
    };
    if turn.abs() <= tol::ANGULAR {
        return Ok(None);
    }
    let Some(reach) = Reach::new(body, motion, (0.0, 1.0)) else {
        return Ok(None);
    };
    let mid = 0.5 * (prism.low + prism.high);
    match region(motion, &prism.sides, turn, (axis, x, y), mid, &reach) {
        Ok(loops) => {
            let Some(profile) = profile(loops) else {
                return Ok(None);
            };
            let frame = Frame::new(Point3::ZERO + axis * prism.low, axis, x)?;
            let mut solid =
                crate::sweep::extrude(&profile, &frame, prism.high - prism.low, feature)?;
            solid.transform(&motion.rate(0.0).0);
            // The crossings and the kept pieces are read at sampled places, so a crossing can
            // be missed: a solid the checks fault is left to the general sweep too.
            if !crate::check::check(&solid).is_empty() {
                return Ok(None);
            }
            Ok(Some(solid))
        }
        Err(Error::Canceled) => Err(Error::Canceled),
        Err(_) => Ok(None),
    }
}

/// A place two candidate curves share by how they are made, or where two were found to cross.
#[derive(Clone, Copy, Eq, Hash, PartialEq)]
enum Place {
    /// A corner of the outline at an instant, the instant by its bits.
    Corner(usize, u64),
    /// The foot on a side at an instant.
    Foot(usize, u64),
}

/// What a candidate curve is.
#[derive(Clone, Copy)]
enum Kind {
    /// A side of the outline as the motion starts, at instant 0, or ends, at 1.
    Side(usize, f64),
    /// A corner's path.
    Corner(usize),
    /// A side's envelope.
    Envelope(usize),
}

/// A candidate curve of the boundary: a stretch of a curve that can bound the region, with the
/// region on one known side of it.
struct Candidate<'a> {
    kind: Kind,
    /// Its point at each parameter over `range`.
    at: Box<dyn Fn(f64) -> Vec2 + 'a>,
    range: (f64, f64),
    /// The curve the crossings are found on, a line or the spline fitted through `at`, whose
    /// parameter is `scale` times this one's.
    curve: Curve,
    scale: f64,
    /// Whether the region lies on its left as its parameter rises.
    forward: bool,
    ends: (Place, Place),
}

impl Candidate<'_> {
    /// Its range in its curve's parameter.
    fn span(&self) -> (f64, f64) {
        (self.range.0 * self.scale, self.range.1 * self.scale)
    }

    /// A box that holds it: a line's ends, a spline's control points.
    fn hull(&self) -> (Vec2, Vec2) {
        let ends = [
            flat3((self.at)(self.range.0)),
            flat3((self.at)(self.range.1)),
        ];
        let pts: &[Point3] = match &self.curve {
            Curve::BSpline(b) => b.control_points(),
            _ => &ends,
        };
        pts.iter().fold(
            (
                Vec2::new(f64::INFINITY, f64::INFINITY),
                Vec2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
            ),
            |(lo, hi), p| {
                (
                    Vec2::new(lo.x.min(p.x), lo.y.min(p.y)),
                    Vec2::new(hi.x.max(p.x), hi.y.max(p.y)),
                )
            },
        )
    }
}

fn flat3(q: Vec2) -> Point3 {
    Point3::new(q.x, q.y, 0.0)
}

/// A piece of a candidate curve kept on the boundary, between two of its cuts, run with the
/// region on its left from the node `from` to the node `to`.
struct Piece {
    cand: usize,
    lo: f64,
    hi: f64,
    from: usize,
    to: usize,
    /// Its point halfway between its cuts.
    middle: Vec2,
}

/// Where a side's foot lies along it over the motion, as stretches of instants: on the side
/// past its start (`above`) or short of it (`under`), short of its end (`below`) or past it
/// (`over`), the instants it is at the start (`at0`) and at the end (`at1`), and the stretches
/// over which the side's envelope bends away from its inner side (`bends`).
struct Feet {
    above: Vec<(f64, f64)>,
    under: Vec<(f64, f64)>,
    below: Vec<(f64, f64)>,
    over: Vec<(f64, f64)>,
    at0: Vec<f64>,
    at1: Vec<f64>,
    bends: Vec<(f64, f64)>,
}

/// The loops of the region the outline `sides` passes through, in the plane of the prism as the
/// motion starts. Each side runs with the outline's inside on its left.
fn region(
    motion: &Motion,
    sides: &[(Vec2, Vec2)],
    turn: f64,
    (axis, x, y): (Vec3, Vec3, Vec3),
    mid: f64,
    reach: &Reach,
) -> Result<Vec<ProfileLoop>> {
    let start = motion.rate(0.0).0;
    let back = start.inverse();
    let lift = move |q: Vec2| Point3::ZERO + x * q.x + y * q.y;
    let drop = move |p: Point3| {
        let p = p - Point3::ZERO;
        Vec2::new(p.dot(x), p.dot(y))
    };
    // The outline's point `q` at `tau`, in the plane as the motion starts.
    let carried = move |tau: f64, q: Vec2| -> Vec2 {
        let pose: Transform = motion.rate(tau).0;
        drop(back.point(pose.point(lift(q))))
    };
    // The velocity of the outline's point `q` at `tau`, as the outline is drawn: `turn·perp(q)`
    // and the velocity at the origin.
    let velocity = move |tau: f64, q: Vec2| -> Vec2 {
        let v = motion.body_twist(tau).v;
        Vec2::new(v.dot(x), v.dot(y)) + q.perp() * turn
    };
    // Where the foot of the turning center lies along side `(a, b)` at `tau`, as a share of it:
    // where the velocity has no part across the side.
    let foot = move |tau: f64, a: Vec2, b: Vec2| -> f64 {
        let d = b - a;
        -velocity(tau, a).dot(d.perp()) / (turn * d.dot(d))
    };
    // The corners, each with the side that runs into it and the side that runs out of it: the
    // same corner where two sides' ends are the same to the bit, as one vertex's are.
    let mut corners: Vec<(Vec2, Option<usize>, Option<usize>)> = Vec::new();
    let mut ends: Vec<(usize, usize)> = Vec::new();
    {
        let mut index: HashMap<(u64, u64), usize> = HashMap::default();
        for (i, &(a, b)) in sides.iter().enumerate() {
            let mut id = |q: Vec2| {
                *index
                    .entry((q.x.to_bits(), q.y.to_bits()))
                    .or_insert_with(|| {
                        corners.push((q, None, None));
                        corners.len() - 1
                    })
            };
            let (ia, ib) = (id(a), id(b));
            if corners[ia].2.replace(i).is_some() || corners[ib].1.replace(i).is_some() {
                return Err(failed("has an outline that forks at a corner"));
            }
            ends.push((ia, ib));
        }
    }
    let mut feet: Vec<Feet> = Vec::with_capacity(sides.len());
    for &(a, b) in sides {
        let share = Share {
            motion,
            turn,
            axes: (x, y),
            side: (a, b),
        };
        let lost = |_| failed("has a side whose foot rests on its end");
        let e0 = isolate(&share.less(0.0)).map_err(lost)?;
        let e1 = isolate(&share.less(1.0)).map_err(lost)?;
        let es = isolate(&Speed(&share))
            .map_err(|_| failed("has a side whose envelope turns back where it rests"))?;
        feet.push(Feet {
            above: kept(&e0, 1),
            under: kept(&e0, -1),
            below: kept(&e1, -1),
            over: kept(&e1, 1),
            at0: roots(&e0),
            at1: roots(&e1),
            bends: kept(&es, if turn > 0.0 { -1 } else { 1 }),
        });
    }
    let mut curves: Vec<Candidate> = Vec::new();
    // The outline as the motion starts and as it ends. A side's point at share `s` moves across
    // the side at `turn·|d|·(s − t)`, `t` the foot's share, to the inside where that is positive:
    // the start bounds the region where the outline moves in from it, the end where it moved
    // out to it.
    for (i, &(a, b)) in sides.iter().enumerate() {
        for tau in [0.0, 1.0] {
            let t = foot(tau, a, b);
            let past = (turn > 0.0) == (tau == 0.0);
            let (s0, s1) = if past {
                (t.max(0.0), 1.0)
            } else {
                (0.0, t.min(1.0))
            };
            if s0 >= s1 {
                continue;
            }
            let (p, q) = (carried(tau, a), carried(tau, b));
            let Some(dir) = (flat3(q) - flat3(p)).unit() else {
                return Err(failed("has a side of no length"));
            };
            let place = |s: f64| {
                if s == 0.0 {
                    Place::Corner(ends[i].0, tau.to_bits())
                } else if s == 1.0 {
                    Place::Corner(ends[i].1, tau.to_bits())
                } else {
                    Place::Foot(i, tau.to_bits())
                }
            };
            curves.push(Candidate {
                kind: Kind::Side(i, tau),
                at: Box::new(move |s| p.lerp(q, s)),
                range: (s0, s1),
                curve: Curve::Line(Line {
                    origin: flat3(p),
                    dir,
                }),
                scale: p.dist(q),
                forward: true,
                ends: (place(s0), place(s1)),
            });
        }
    }
    // The corners' paths. A corner that juts out bounds the region while the outline lies to
    // one side of its way: while the side into it moves in at the corner and the side out of it
    // moves out, or the other way about. The outline is on the left of the way in the first
    // case when it turns counter-clockwise.
    for (k, &(q, into, out)) in corners.iter().enumerate() {
        let (Some(into), Some(out)) = (into, out) else {
            return Err(failed("has an outline that does not close"));
        };
        let (d0, d1) = (sides[into].1 - sides[into].0, sides[out].1 - sides[out].0);
        if d0.cross(d1) <= tol::ANGULAR * d0.norm() * d1.norm() {
            continue;
        }
        let ways = [
            (both(&feet[into].below, &feet[out].above), turn > 0.0),
            (both(&feet[into].over, &feet[out].under), turn < 0.0),
        ];
        for (stretches, forward) in ways {
            for stretch in stretches {
                for part in parts(stretch, turn) {
                    let mut cuts = vec![part.0];
                    one_way(motion, turn, (x, y), q, part, &mut cuts)?;
                    cuts.push(part.1);
                    for w in cuts.windows(2) {
                        let at = move |tau: f64| carried(tau, q);
                        curves.push(Candidate {
                            kind: Kind::Corner(k),
                            curve: fit_curve(&|tau| flat3(at(tau)), (w[0], w[1]))?,
                            at: Box::new(at),
                            range: (w[0], w[1]),
                            scale: 1.0,
                            forward,
                            ends: (
                                Place::Corner(k, w[0].to_bits()),
                                Place::Corner(k, w[1].to_bits()),
                            ),
                        });
                    }
                }
            }
        }
    }
    // The sides' envelopes: the foot's path while the foot is on the side and the envelope bends
    // away from the side's inner side. The foot then runs along the side against the turn, so
    // with the inside on its left where the outline turns clockwise.
    for (i, &(a, b)) in sides.iter().enumerate() {
        let on = both(&both(&feet[i].above, &feet[i].below), &feet[i].bends);
        for stretch in on {
            for (t0, t1) in parts(stretch, turn) {
                let place = |tau: f64| {
                    let same = |r: &f64| r.to_bits() == tau.to_bits();
                    if feet[i].at0.iter().any(same) {
                        Place::Corner(ends[i].0, tau.to_bits())
                    } else if feet[i].at1.iter().any(same) {
                        Place::Corner(ends[i].1, tau.to_bits())
                    } else {
                        Place::Foot(i, tau.to_bits())
                    }
                };
                let at = move |tau: f64| carried(tau, a.lerp(b, foot(tau, a, b)));
                curves.push(Candidate {
                    kind: Kind::Envelope(i),
                    curve: fit_curve(&|tau| flat3(at(tau)), (t0, t1))?,
                    at: Box::new(at),
                    range: (t0, t1),
                    scale: 1.0,
                    forward: turn < 0.0,
                    ends: (place(t0), place(t1)),
                });
            }
        }
    }
    // The nodes: the places the curves end at, then the crossings.
    let position = |place: Place| match place {
        Place::Corner(k, tau) => carried(f64::from_bits(tau), corners[k].0),
        Place::Foot(i, tau) => {
            let (tau, (a, b)) = (f64::from_bits(tau), sides[i]);
            carried(tau, a.lerp(b, foot(tau, a, b)))
        }
    };
    let mut nodes: Vec<Vec2> = Vec::new();
    let mut ids: HashMap<Place, usize> = HashMap::default();
    let mut cuts: Vec<Vec<(f64, usize)>> = Vec::with_capacity(curves.len());
    for c in &curves {
        let mut id = |place: Place| {
            *ids.entry(place).or_insert_with(|| {
                nodes.push(position(place));
                nodes.len() - 1
            })
        };
        cuts.push(vec![(c.range.0, id(c.ends.0)), (c.range.1, id(c.ends.1))]);
    }
    let hulls: Vec<(Vec2, Vec2)> = curves.iter().map(Candidate::hull).collect();
    for i in 0..curves.len() {
        for j in i + 1..curves.len() {
            let ((lo, hi), (lp, hp)) = (hulls[i], hulls[j]);
            let gap = (lo.x - hp.x)
                .max(lp.x - hi.x)
                .max(lo.y - hp.y)
                .max(lp.y - hi.y);
            if gap > tol::LINEAR {
                continue;
            }
            let (c, e) = (&curves[i], &curves[j]);
            if touch_only(motion, turn, (x, y), sides, &ends, &carried, (c, e))? {
                continue;
            }
            let (rc, re) = (c.span(), e.span());
            for p in curve_curve(&c.curve, rc, &e.curve, re) {
                // Settled on both curves, and no crossing where they only run together.
                let t = e.curve.project(p, re.0, re.1);
                let Some((p, t, _)) = curve_curve_near(&c.curve, rc, &e.curve, re, p, t, None)
                else {
                    continue;
                };
                let s = c.curve.project(p, rc.0, rc.1);
                nodes.push(Vec2::new(p.x, p.y));
                cuts[i].push((s / c.scale, nodes.len() - 1));
                cuts[j].push((t / e.scale, nodes.len() - 1));
            }
        }
    }
    // A node on a curve it was not found on cuts that curve too: where two curves run along
    // each other, as the paths of two corners a turn of the outline carries into one another
    // do, neither crosses the other, and each ends within the other.
    for (c, i) in curves.iter().zip(0..) {
        let ((lo, hi), span) = (hulls[i], c.span());
        for (n, &q) in nodes.iter().enumerate() {
            let outside = (lo.x - q.x).max(q.x - hi.x).max(lo.y - q.y).max(q.y - hi.y);
            if outside > tol::LINEAR || cuts[i].iter().any(|&(_, m)| m == n) {
                continue;
            }
            let s = c.curve.project(flat3(q), span.0, span.1);
            if c.curve.eval(s).dist(flat3(q)) <= tol::LINEAR {
                cuts[i].push((s / c.scale, n));
            }
        }
    }
    // Nodes within the tolerance of each other are one point.
    // Each node stands for the first node within the tolerance of it.
    let mut same: Vec<usize> = Vec::with_capacity(nodes.len());
    for (j, q) in nodes.iter().enumerate() {
        let first = (0..j).find(|&i| nodes[i].dist(*q) <= tol::LINEAR);
        same.push(first.map_or(j, |i| same[i]));
    }
    // A piece is on the boundary where the motion does not reach its middle: every candidate
    // bounds what the outline passes through beside it, and is inside the region only where
    // the outline reaches it at another instant.
    let held = |q: Vec2| reach.holds(start.point(lift(q) + axis * mid));
    let mut pieces: Vec<Piece> = Vec::new();
    for (c, i) in curves.iter().zip(0..) {
        cuts[i].sort_by(|a, b| a.0.total_cmp(&b.0));
        for w in cuts[i].windows(2) {
            let ((lo, a), (hi, b)) = (w[0], w[1]);
            let (a, b) = (same[a], same[b]);
            let middle = (c.at)(0.5 * (lo + hi));
            // Two cuts at one point with nothing between them.
            if a == b && middle.dist(nodes[a]) <= tol::LINEAR {
                continue;
            }
            let (from, to) = if c.forward { (a, b) } else { (b, a) };
            // One piece where two curves run along each other between the same nodes.
            let twin =
                |p: &Piece| p.from == from && p.to == to && p.middle.dist(middle) <= tol::LINEAR;
            if pieces.iter().any(twin) || held(middle) {
                continue;
            }
            pieces.push(Piece {
                cand: i,
                lo,
                hi,
                from,
                to,
                middle,
            });
        }
    }
    if pieces.is_empty() {
        return Err(failed("bounds nothing"));
    }
    // The kept pieces close into loops: each ends at the node exactly one other starts at.
    let mut starts: HashMap<usize, Vec<usize>> = HashMap::default();
    for (k, p) in pieces.iter().enumerate() {
        starts.entry(p.from).or_default().push(k);
    }
    if starts.values().any(|s| s.len() != 1) {
        return Err(failed("has a boundary that forks"));
    }
    let mut used = vec![false; pieces.len()];
    let mut loops = Vec::new();
    for first in 0..pieces.len() {
        if used[first] {
            continue;
        }
        // The loop's pieces in order.
        let mut chain = vec![first];
        loop {
            let k = chain[chain.len() - 1];
            used[k] = true;
            if pieces[k].to == pieces[first].from {
                break;
            }
            match starts.get(&pieces[k].to).map(|s| s[0]) {
                Some(next) if !used[next] => chain.push(next),
                _ => return Err(failed("has a boundary that does not close")),
            }
        }
        // Pieces that follow one another along one corner's path, or one side's envelope, are
        // one curve: the parts it was cut into to find its crossings are not the solid's.
        let follows = |p: &Piece, q: &Piece| {
            let (c, e) = (&curves[p.cand], &curves[q.cand]);
            let one = match (c.kind, e.kind) {
                (Kind::Corner(a), Kind::Corner(b)) | (Kind::Envelope(a), Kind::Envelope(b)) => {
                    a == b
                }
                _ => false,
            };
            let (end, next) = if c.forward {
                (p.hi, q.lo)
            } else {
                (p.lo, q.hi)
            };
            one && c.forward == e.forward && end.to_bits() == next.to_bits()
        };
        let mut segments = Vec::new();
        let mut n = 0;
        while n < chain.len() {
            let mut m = n;
            while m + 1 < chain.len() && follows(&pieces[chain[m]], &pieces[chain[m + 1]]) {
                m += 1;
            }
            let (head, tail) = (&pieces[chain[n]], &pieces[chain[m]]);
            let c = &curves[head.cand];
            let (a, b) = (nodes[head.from], nodes[tail.to]);
            segments.push(NamedSegment::new(
                match c.kind {
                    Kind::Side(..) => Segment::Line { a, b },
                    Kind::Corner(_) | Kind::Envelope(_) => {
                        // The curve from node to node: between its cuts, its ends the nodes'.
                        let (lo, hi, first, last) = if c.forward {
                            (head.lo, tail.hi, a, b)
                        } else {
                            (tail.lo, head.hi, b, a)
                        };
                        let at = |s: f64| {
                            flat3(if s <= lo {
                                first
                            } else if s >= hi {
                                last
                            } else {
                                (c.at)(s)
                            })
                        };
                        let Curve::BSpline(curve) = fit_curve(&at, (lo, hi))? else {
                            return Err(failed("has a boundary curve that is no spline"));
                        };
                        Segment::Spline {
                            curve,
                            reversed: !c.forward,
                        }
                    }
                },
                "side",
            ));
            n = m + 1;
        }
        loops.push(ProfileLoop { segments });
    }
    Ok(loops)
}

fn failed(why: &str) -> Error {
    Error::Numerical(format!("a prism's flat sweep {why}"))
}

/// `stretch` in equal parts over each of which the outline turns no more than an eighth of a
/// turn: any part of less than a quarter would do for what is proved of a part.
fn parts((t0, t1): (f64, f64), turn: f64) -> Vec<(f64, f64)> {
    let n = (turn.abs() * (t1 - t0) / FRAC_PI_4).ceil().max(1.0) as usize;
    let at = |k: usize| {
        if k == 0 {
            t0
        } else if k == n {
            t1
        } else {
            t0 + (t1 - t0) * k as f64 / n as f64
        }
    };
    (0..n).map(|k| (at(k), at(k + 1))).collect()
}

/// The velocity of the outline's point `q` as the outline is drawn, bounded with its rate over
/// the instants `lo` to `hi`: its parts along the two axes.
fn velocity_over(
    motion: &Motion,
    turn: f64,
    (x, y): (Vec3, Vec3),
    q: Vec2,
    (lo, hi): (f64, f64),
) -> Option<(D, D)> {
    let (_, v) = twist(motion, D::var(lo, hi))?;
    Some((
        D3::constant(x).dot(v).plus(-turn * q.y),
        D3::constant(y).dot(v).plus(turn * q.x),
    ))
}

/// Instants pushed onto `cuts` that part the stretch `lo` to `hi` so that over each part the
/// corner `q` keeps to one side of a line across its way: its path then cannot cross itself
/// within a part. Proved from bounds of the corner's velocity as the outline is drawn, which the
/// outline's turn carries round by `turn` a unit of the motion: the velocity over the part,
/// turned by up to half the part's turn either way, has a part along the velocity at the part's
/// middle that stays above zero. A part too short to halve that is not proved is a corner that
/// comes to rest.
fn one_way(
    motion: &Motion,
    turn: f64,
    axes: (Vec3, Vec3),
    q: Vec2,
    (lo, hi): (f64, f64),
    cuts: &mut Vec<f64>,
) -> Result<()> {
    let mid = 0.5 * (lo + hi);
    let proved = || {
        let (vx, vy) = velocity_over(motion, turn, axes, q, (lo, hi))?;
        let (wx, wy) = velocity_over(motion, turn, axes, q, (mid, mid))?;
        let w = Vec2::new(wx.v.mid(), wy.v.mid());
        let half = (0.5 * turn * (hi - lo)).abs();
        let angle = Iv::new(-half, half).spread(f64::EPSILON * half);
        // `Rot(φ)·v = v·cos φ + perp(v)·sin φ`, along `w`.
        let along = vx.v.scale(w.x).add(vy.v.scale(w.y));
        let across = vy.v.scale(w.x).sub(vx.v.scale(w.y));
        let least = angle.cos().mul(along).sub(angle.sin().mul(across));
        Some(least.lo > 0.0)
    };
    if proved() == Some(true) {
        return Ok(());
    }
    if !(lo < mid && mid < hi) {
        return Err(failed("has a corner that comes to rest"));
    }
    one_way(motion, turn, axes, q, (lo, mid), cuts)?;
    cuts.push(mid);
    one_way(motion, turn, axes, q, (mid, hi), cuts)
}

/// Whether the candidates `c` and `e` are proved to meet nowhere but at a place they share by
/// how they are made, so that no crossing of theirs is searched for: the search cannot tell two
/// curves that touch there from two that cross beside it.
///
/// - Two sides of the outline at one instant meet only at corners.
/// - A side's envelope and that side as the motion starts or ends, where the envelope starts or
///   ends there, or at the motion's other end where the side lies there again. The envelope's way along the side's own line is `σ·sin(turn·(τ − τ₀))` a unit
///   of the motion, `σ` its speed along the side, which keeps one sign over a part: the envelope
///   leaves the line at once and does not come back.
/// - A side's envelope and the path of a corner of that side, where one ends at the instant the
///   foot is at the corner and the other starts or ends there. They touch at that point along
///   the side's line as it lies then. The two are told apart along the line where they run off
///   opposite ways, and across it where the corner's path is proved to leave on the side's
///   inner side, the envelope leaving always on its outer side. Neither proved is an error:
///   the route is left.
fn touch_only(
    motion: &Motion,
    turn: f64,
    axes: (Vec3, Vec3),
    sides: &[(Vec2, Vec2)],
    ends: &[(usize, usize)],
    carried: &dyn Fn(f64, Vec2) -> Vec2,
    (c, e): (&Candidate, &Candidate),
) -> Result<bool> {
    let (i, envelope, other) = match (c.kind, e.kind) {
        (Kind::Side(_, s), Kind::Side(_, t)) => return Ok(s == t),
        (Kind::Envelope(i), _) => (i, c, e),
        (_, Kind::Envelope(i)) => (i, e, c),
        _ => return Ok(false),
    };
    let (t0, t1) = envelope.range;
    match other.kind {
        Kind::Side(j, tau) => {
            // The side lies at `tau` where it lies at the envelope's end: at that instant, or
            // at the motion's other end where the motion closes on itself.
            let (a, b) = sides[i];
            let there = |at: f64| {
                (at == 0.0 || at == 1.0)
                    && (at == tau
                        || (carried(at, a).dist(carried(tau, a)) <= tol::LINEAR
                            && carried(at, b).dist(carried(tau, b)) <= tol::LINEAR))
            };
            Ok(j == i && (there(t0) || there(t1)))
        }
        Kind::Corner(k) if k == ends[i].0 || k == ends[i].1 => {
            let (c0, c1) = other.range;
            // The instant they share: an end of each at one place.
            let shared = [(envelope.ends.0, t0), (envelope.ends.1, t1)]
                .into_iter()
                .find(|&(place, _)| place == other.ends.0 || place == other.ends.1);
            let Some((_, at)) = shared else {
                return Ok(false);
            };
            let (a, b) = sides[i];
            let d = b - a;
            let len = d.norm();
            let q = if k == ends[i].0 { a } else { b };
            let Some((vx, vy)) = velocity_over(motion, turn, axes, q, (c0, c1)) else {
                return Err(failed("has a motion whose velocity has no bound"));
            };
            // The corner's velocity along the side, as the outline is drawn.
            let along = vx.v.scale(d.x / len).add(vy.v.scale(d.y / len));
            // The foot's share of the side less the corner's, and its rate.
            let share = Share {
                motion,
                turn,
                axes,
                side: (a, b),
            };
            let Some(&gap) = share
                .less(if k == ends[i].0 { 0.0 } else { 1.0 })
                .over(Iv::new(c0, c1))
                .first()
            else {
                return Err(failed("has a motion whose velocity has no bound"));
            };
            // The turn of the outline from the shared instant, over the corner's part.
            let angle = Iv::new(turn * (c0 - at), turn * (c1 - at));
            // Along the side's line as it lies at the shared instant, the corner moves at
            // `along·cos φ − across·sin φ`, `across = −turn·|d|·gap` its velocity across the
            // side.
            let across = gap.v.scale(-turn * len);
            let run = angle.cos().mul(along).sub(angle.sin().mul(across));
            if run.holds_zero() {
                return Err(failed(
                    "has a corner's path that turns back beside a side's envelope",
                ));
            }
            // Which way from the shared point each lies along that line: the way it runs where
            // it starts there, against it where it ends there. The envelope kept runs along the
            // side against the turn.
            let side_of = |runs: f64, starts: bool| if starts { runs } else { -runs };
            let corner_side = side_of(run.lo.signum(), c0 == at);
            let envelope_side = side_of(-turn.signum(), t0 == at);
            if corner_side != envelope_side {
                return Ok(true);
            }
            // Across the line the corner moves at `(τ − at)·g`, with
            // `g = turn·(along·sin φ / φ − |d|·gap′·cos φ)` and `gap′` the gap's rate somewhere
            // between: to the side's inner side throughout where `g` stays above zero.
            let widest = angle.mag();
            let sinc = if widest > 0.0 {
                Iv::new(widest.sin() / widest, 1.0).spread(4.0 * f64::EPSILON)
            } else {
                Iv::point(1.0)
            };
            let g = along
                .mul(sinc)
                .sub(angle.cos().mul(gap.d).scale(len))
                .scale(turn);
            if g.lo > 0.0 {
                return Ok(true);
            }
            Err(failed(
                "has a corner's path and a side's envelope that part too closely to tell apart",
            ))
        }
        _ => Ok(false),
    }
}

/// Where along side `(a, b)` the foot of the center the outline turns about lies, as a share of
/// the side, less a constant: a function of the instant, bounded with its rate over a stretch of
/// instants by the motion's twist there. The center is `perp(v)/turn`, `v` the body's velocity at
/// the origin, so the share is linear in the twist.
struct Share<'a> {
    motion: &'a Motion,
    turn: f64,
    axes: (Vec3, Vec3),
    side: (Vec2, Vec2),
}

struct Less<'a>(&'a Share<'a>, f64);

impl<'a> Share<'a> {
    fn less(&'a self, k: f64) -> Less<'a> {
        Less(self, k)
    }
}

impl Bound for Less<'_> {
    fn over(&self, s: Iv) -> Vec<D> {
        let Less(share, k) = self;
        let Some((_, v)) = twist(share.motion, D::var(s.lo, s.hi)) else {
            return Vec::new();
        };
        let (a, b) = share.side;
        let d = b - a;
        let scale = 1.0 / (share.turn * d.dot(d));
        let (vx, vy) = (
            D3::constant(share.axes.0).dot(v),
            D3::constant(share.axes.1).dot(v),
        );
        // `(c − a)·d / d·d` with `c = (−v_y, v_x)/turn`.
        let t = vx
            .scale(d.y * scale)
            .sub(vy.scale(d.x * scale))
            .plus(-a.dot(d) / d.dot(d) - k);
        vec![t]
    }
}

/// The speed of a side's foot along the side: the velocity there of the outline as it is drawn,
/// which runs along the side, and the foot's own rate along it, `|d|` times its share's. Where it
/// passes zero the envelope turns back on itself, and it bends toward the side's inner side
/// where the speed has the turn's sign.
struct Speed<'a>(&'a Share<'a>);

impl Bound for Speed<'_> {
    fn over(&self, s: Iv) -> Vec<D> {
        let share = self.0;
        let Some((_, v)) = twist2(share.motion, D2::var(s.lo, s.hi)) else {
            return Vec::new();
        };
        let (a, b) = share.side;
        let d = b - a;
        let len = d.norm();
        // The velocity at the origin along each axis, at one order of its rates.
        let part = |axis: Vec3, order: &dyn Fn(D2) -> Iv| {
            (0..3).fold(Iv::ZERO, |sum, i| sum.add(order(v[i]).scale(axis[i])))
        };
        let both =
            |order: &dyn Fn(D2) -> Iv| (part(share.axes.0, order), part(share.axes.1, order));
        let (v0, v1, v2) = (both(&|c| c.v), both(&|c| c.d), both(&|c| c.dd));
        // `û·(v + turn·perp(a))`, and `|d|·t′` with `t′ = (v′_x·d_y − v′_y·d_x) / (turn·|d|²)`.
        let k = 1.0 / (share.turn * len);
        let value =
            v0.0.scale(d.x / len)
                .add(v0.1.scale(d.y / len))
                .add(Iv::point(share.turn * a.cross(d) / len))
                .add(v1.0.scale(d.y * k))
                .sub(v1.1.scale(d.x * k));
        let rate =
            v1.0.scale(d.x / len)
                .add(v1.1.scale(d.y / len))
                .add(v2.0.scale(d.y * k))
                .sub(v2.1.scale(d.x * k));
        vec![D { v: value, d: rate }]
    }
}

/// The roots among the events of a search.
fn roots(events: &[Event]) -> Vec<f64> {
    events
        .iter()
        .filter_map(|e| match e {
            Event::Root(r) => Some(*r),
            Event::Sign(_) => None,
        })
        .collect()
}

/// The stretches of `[0, 1]` over which a function keeps the sign `want`, from the events its
/// search gave in order.
fn kept(events: &[Event], want: i8) -> Vec<(f64, f64)> {
    let mut out = Vec::new();
    let mut from = 0.0;
    for (n, e) in events.iter().enumerate() {
        match *e {
            Event::Root(r) => from = r,
            Event::Sign(s) if s == want => {
                let to = roots(&events[n + 1..]).first().copied().unwrap_or(1.0);
                if to > from {
                    out.push((from, to));
                }
            }
            Event::Sign(_) => {}
        }
    }
    out
}

/// The stretches that lie in a stretch of each list.
fn both(first: &[(f64, f64)], second: &[(f64, f64)]) -> Vec<(f64, f64)> {
    first
        .iter()
        .flat_map(|p| second.iter().map(move |q| (p.0.max(q.0), p.1.min(q.1))))
        .filter(|(from, to)| from < to)
        .collect()
}

/// The profile of the loops: the one that runs counter-clockwise outside, the rest its holes.
/// `None` where they are not one outer loop with holes.
fn profile(loops: Vec<ProfileLoop>) -> Option<Profile> {
    let outer: Vec<usize> = (0..loops.len())
        .filter(|&i| loops[i].signed_area2() > 0.0)
        .collect();
    let [outer] = outer[..] else {
        return None;
    };
    let mut loops = loops;
    loops.swap(0, outer);
    Some(Profile { loops })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts;

    // A side's foot under two turns about upright lines at once, as a cutter turns in mesh: the
    // instants its share of the side passes 0 and 1 are each a root of the share read straight
    // from the motion, the share keeps the proved sign between them, and no change of sign read
    // at a thousand instants is without its root.
    #[test]
    fn every_instant_a_foot_comes_to_an_end_of_its_side_is_found() {
        let motion = Motion::Then(
            Box::new(Motion::Turn {
                origin: Point3::ZERO,
                axis: Vec3::Z,
                from: 0.0,
                to: 3.0 * consts::PI,
            }),
            Box::new(Motion::Turn {
                origin: Point3::new(-14.0, 0.0, 0.0),
                axis: Vec3::Z,
                from: 0.0,
                to: 2.0 * consts::PI,
            }),
        );
        let turn = motion.steady_turn_about(Vec3::Z).unwrap();
        assert!((turn - 5.0 * consts::PI).abs() < 1e-12);
        let (a, b) = (Vec2::new(9.0, -1.0), Vec2::new(9.0, 1.0));
        let share = Share {
            motion: &motion,
            turn,
            axes: (Vec3::X, Vec3::Y),
            side: (a, b),
        };
        let direct = |tau: f64| {
            let v = motion.body_twist(tau).v;
            let c = Vec2::new(-v.y / turn, v.x / turn);
            (c - a).dot(b - a) / (b - a).dot(b - a)
        };
        let mut found = 0;
        for (k, want) in [(0.0, 1), (1.0, -1)] {
            let events = isolate(&share.less(k)).unwrap();
            let roots = roots(&events);
            found += roots.len();
            for &r in &roots {
                assert!((direct(r) - k).abs() < 1e-9, "{r} {}", direct(r));
            }
            let stretches = kept(&events, want);
            for i in 0..=1000 {
                let tau = i as f64 / 1000.0;
                if roots.iter().any(|r| (r - tau).abs() < 1e-6) {
                    continue;
                }
                let inside = stretches.iter().any(|&(lo, hi)| lo <= tau && tau <= hi);
                assert_eq!(inside, (direct(tau) - k) * f64::from(want) > 0.0, "{tau}");
            }
        }
        assert!(found > 0);
        assert_eq!(
            both(&[(0.0, 0.4), (0.6, 1.0)], &[(0.3, 0.7)]),
            vec![(0.3, 0.4), (0.6, 0.7)]
        );
    }

    // The speed of a side's foot along the side under the same two turns: the bound's value and
    // rate hold the speed read from the foot's own place a little apart in time, and each
    // instant the speed passes zero is a root of it.
    #[test]
    fn the_speed_of_a_foot_along_its_side_is_bounded() {
        let motion = Motion::Then(
            Box::new(Motion::Turn {
                origin: Point3::ZERO,
                axis: Vec3::Z,
                from: 0.0,
                to: 3.0 * consts::PI,
            }),
            Box::new(Motion::Turn {
                origin: Point3::new(-14.0, 0.0, 0.0),
                axis: Vec3::Z,
                from: 0.0,
                to: 2.0 * consts::PI,
            }),
        );
        let turn = motion.steady_turn_about(Vec3::Z).unwrap();
        let (a, b) = (Vec2::new(9.0, -1.0), Vec2::new(8.0, 3.0));
        let d = b - a;
        let share = Share {
            motion: &motion,
            turn,
            axes: (Vec3::X, Vec3::Y),
            side: (a, b),
        };
        // The foot as the outline is drawn, and the outline's velocity there along the side.
        let foot = |tau: f64| {
            let v = motion.body_twist(tau).v;
            let c = Vec2::new(-v.y / turn, v.x / turn);
            (c - a).dot(d) / d.dot(d)
        };
        let direct = |tau: f64| {
            let v = motion.body_twist(tau).v;
            let h = 1e-5;
            let rate = (foot(tau + h) - foot(tau - h)) / (2.0 * h);
            (Vec2::new(v.x, v.y) + a.perp() * turn).dot(d) / d.norm() + d.norm() * rate
        };
        for i in 0..100 {
            let (lo, hi) = (i as f64 / 100.0, (i + 1) as f64 / 100.0);
            let bound = Speed(&share).over(Iv::new(lo, hi))[0];
            for tau in [lo, 0.5 * (lo + hi), hi] {
                let got = direct(tau);
                let slack = 1e-6 * (1.0 + got.abs());
                assert!(
                    bound.v.lo - slack <= got && got <= bound.v.hi + slack,
                    "{tau}"
                );
            }
            let slope = (direct(hi) - direct(lo)) / (hi - lo);
            let slack = 1e-4 * (1.0 + slope.abs());
            assert!(
                bound.d.lo - slack <= slope && slope <= bound.d.hi + slack,
                "{lo}"
            );
        }
        let events = isolate(&Speed(&share)).unwrap();
        for r in roots(&events) {
            assert!(direct(r).abs() < 1e-5 * turn.abs() * d.norm(), "{r}");
        }
    }

    // A unit square from x = 3 to 4 astride the x axis, 2 tall, turned a sixth of a turn about
    // the z axis in two turns at once. A circle about the axis of radius up to 4 meets the
    // square in one arc, which the turn lengthens by a sixth of a turn; a wider one meets it in
    // two, either side of the far side, and the turn fills the gap between them as well. So the
    // region's area is the square's, `(π/3)·(R² − r²)/2` more, `r = 3` the near side's foot and
    // `R² = 16.25` the far corners', and the segment the far corners' circle cuts off past the
    // far side, `R²·atan(1/8) − 2`. Both far corners run round that one circle, each ending
    // within the other's path.
    #[test]
    fn a_square_turned_about_a_far_line_sweeps_its_ring_sector_more() {
        let pts: Vec<Vec2> = [(3.0, -0.5), (4.0, -0.5), (4.0, 0.5), (3.0, 0.5)]
            .iter()
            .map(|&(x, y)| Vec2::new(x, y))
            .collect();
        let square = Profile::polygon(&pts, &["square"]);
        let body = crate::sweep::extrude(&square, &Frame::WORLD, 2.0, "tool").unwrap();
        let turn = |to: f64| Motion::Turn {
            origin: Point3::ZERO,
            axis: Vec3::Z,
            from: 0.0,
            to,
        };
        let motion = Motion::Then(
            Box::new(turn(consts::PI / 9.0)),
            Box::new(turn(2.0 * consts::PI / 9.0)),
        );
        let solid = sweep(&body, &motion, "swept")
            .unwrap()
            .expect("a prism turned in its own plane");
        assert!(crate::check::check(&solid).is_empty());
        let segment = 16.25 * 0.125_f64.atan() - 2.0;
        let want = 2.0 * (1.0 + (consts::PI / 3.0) * (16.25 - 9.0) / 2.0 + segment);
        let got = crate::measure::volume(&solid);
        assert!((got - want).abs() < 1e-7 * want, "{got} {want}");
    }
}
