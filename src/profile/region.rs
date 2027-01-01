//! Planar regions bounded by lines and circular arcs, in sketch millimetres: outlines combined,
//! their corners rounded and the whole offset in the sketch plane, before one sweep makes the
//! solid. Every boundary piece carries the names of the outline edges it lies on, so a piece where
//! two outlines' edges coincide carries both.

use std::f64::consts::{PI, TAU};

use super::{NamedSegment, Names, Profile, ProfileLoop, Segment};
use crate::{
    error::{Error, Result, invalid},
    math::Vec2,
    tol,
};

#[derive(Clone, Debug, PartialEq)]
pub enum Geom {
    Line {
        a: Vec2,
        b: Vec2,
    },
    /// From angle `a0` about `c` through `sweep`, counter-clockwise when positive; a whole circle
    /// when `|sweep|` is a full turn.
    Arc {
        c: Vec2,
        r: f64,
        a0: f64,
        sweep: f64,
    },
}

#[derive(Clone, Debug, PartialEq)]
pub struct Seg {
    pub geom: Geom,
    pub names: Names,
}

/// A closed chain of segments with the region on its left.
#[derive(Clone, Debug, PartialEq)]
pub struct Loop {
    pub segs: Vec<Seg>,
}

/// Loops with material on their left: outer boundaries counter-clockwise, holes clockwise.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Region {
    pub loops: Vec<Loop>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Op {
    Add,
    Cut,
    Intersect,
}

fn polar(c: Vec2, r: f64, a: f64) -> Vec2 {
    Vec2::new(c.x + r * a.cos(), c.y + r * a.sin())
}

/// `a` wrapped into (-π, π].
fn wrap(a: f64) -> f64 {
    let w = a.rem_euclid(TAU);
    if w > PI { w - TAU } else { w }
}

fn unsupported<T>(m: impl Into<String>) -> Result<T> {
    Err(Error::Unsupported(m.into()))
}

impl Geom {
    pub fn at(&self, t: f64) -> Vec2 {
        match *self {
            Geom::Line { a, b } => a.lerp(b, t),
            Geom::Arc { c, r, a0, sweep } => polar(c, r, a0 + sweep * t),
        }
    }

    pub fn start(&self) -> Vec2 {
        self.at(0.0)
    }

    pub fn end(&self) -> Vec2 {
        self.at(1.0)
    }

    pub fn len(&self) -> f64 {
        match *self {
            Geom::Line { a, b } => a.dist(b),
            Geom::Arc { r, sweep, .. } => r * sweep.abs(),
        }
    }

    pub fn is_full(&self) -> bool {
        matches!(*self, Geom::Arc { sweep, .. } if sweep.abs() >= TAU - tol::ANGULAR)
    }

    /// The unit direction of travel at `t`.
    pub fn tangent(&self, t: f64) -> Vec2 {
        match *self {
            Geom::Line { a, b } => (b - a) / a.dist(b).max(1e-300),
            Geom::Arc { a0, sweep, .. } => {
                let a = a0 + sweep * t;
                Vec2::new(-a.sin(), a.cos()) * sweep.signum()
            }
        }
    }

    pub fn sub(&self, t0: f64, t1: f64) -> Geom {
        match *self {
            Geom::Line { .. } => Geom::Line {
                a: self.at(t0),
                b: self.at(t1),
            },
            Geom::Arc { c, r, a0, sweep } => Geom::Arc {
                c,
                r,
                a0: a0 + sweep * t0,
                sweep: sweep * (t1 - t0),
            },
        }
    }

    pub fn reversed(&self) -> Geom {
        match *self {
            Geom::Line { a, b } => Geom::Line { a: b, b: a },
            Geom::Arc { c, r, a0, sweep } => Geom::Arc {
                c,
                r,
                a0: a0 + sweep,
                sweep: -sweep,
            },
        }
    }

    /// The parameter of the point of the carrier nearest `p`. On an arc, angles past either end
    /// come back as the nearer of `t < 0` and `t > 1`.
    pub fn param(&self, p: Vec2) -> f64 {
        match *self {
            Geom::Line { a, b } => {
                let d = b - a;
                (p - a).dot(d) / d.dot(d).max(1e-300)
            }
            Geom::Arc { c, a0, sweep, .. } => {
                let s = sweep.signum() * ((p.y - c.y).atan2(p.x - c.x) - a0);
                let s = s.rem_euclid(TAU);
                let span = sweep.abs();
                if self.is_full() {
                    return s / TAU;
                }
                if s > span && s - span > TAU - s {
                    (s - TAU) / span
                } else {
                    s / span
                }
            }
        }
    }

    /// The distance from `p` to the segment and the parameter of its nearest point.
    pub fn closest(&self, p: Vec2) -> (f64, f64) {
        let t = self.param(p).clamp(0.0, 1.0);
        let mut best = (p.dist(self.at(t)), t);
        for e in [0.0, 1.0] {
            let d = p.dist(self.at(e));
            if d < best.0 {
                best = (d, e);
            }
        }
        best
    }

    /// The angle the segment turns through as seen from `p`, which is not on it.
    fn winding(&self, p: Vec2) -> f64 {
        let chord = |a: Vec2, b: Vec2| {
            let (u, v) = (a - p, b - p);
            u.cross(v).atan2(u.dot(v))
        };
        match *self {
            Geom::Line { a, b } => chord(a, b),
            Geom::Arc { c, r, sweep, .. } => {
                let (a, b) = (self.start(), self.end());
                let inside_disc = p.dist(c) < r;
                if self.is_full() {
                    return if inside_disc {
                        TAU * sweep.signum()
                    } else {
                        0.0
                    };
                }
                // The arc and its chord back bound a circular segment, wound the arc's way. One
                // cross product decides both the chord's angle and the side, so rounding cannot
                // split them; a point on the chord sees the arc turn half a turn its way.
                let (u, v) = (a - p, b - p);
                let x = (b - a).cross(p - a);
                if x == 0.0 && u.dot(v) < 0.0 {
                    return PI * sweep.signum();
                }
                let m = self.at(0.5);
                let side = x * (b - a).cross(m - a) > 0.0;
                let corr = if inside_disc && side {
                    TAU * sweep.signum()
                } else {
                    0.0
                };
                x.atan2(u.dot(v)) + corr
            }
        }
    }
}

/// Points where the carriers of two segments (infinite line, whole circle) meet. Tangent contact
/// within the linear tolerance is one point.
fn carrier_crossings(g: &Geom, h: &Geom) -> Vec<Vec2> {
    match (g, h) {
        (Geom::Line { a, b }, Geom::Line { a: p, b: q }) => {
            let (d, e) = (*b - *a, *q - *p);
            let den = d.cross(e);
            if den.abs() <= tol::ANGULAR * d.norm() * e.norm() {
                return vec![];
            }
            let t = (*p - *a).cross(e) / den;
            vec![*a + d * t]
        }
        (Geom::Line { a, b }, Geom::Arc { c, r, .. })
        | (Geom::Arc { c, r, .. }, Geom::Line { a, b }) => {
            let d = (*b - *a) / a.dist(*b);
            let foot = *a + d * (*c - *a).dot(d);
            let h = foot.dist(*c);
            if (h - r).abs() <= tol::LINEAR {
                vec![foot]
            } else if h < *r {
                let s = (r * r - h * h).sqrt();
                vec![foot + d * s, foot - d * s]
            } else {
                vec![]
            }
        }
        (Geom::Arc { c: c1, r: r1, .. }, Geom::Arc { c: c2, r: r2, .. }) => {
            let dv = *c2 - *c1;
            let d = dv.norm();
            if d <= tol::LINEAR {
                return vec![];
            }
            if d > r1 + r2 + tol::LINEAR || d < (r1 - r2).abs() - tol::LINEAR {
                return vec![];
            }
            let a = (r1 * r1 - r2 * r2 + d * d) / (2.0 * d);
            let h2 = r1 * r1 - a * a;
            let m = *c1 + dv * (a / d);
            let n = dv.perp() / d;
            if h2 <= 0.0
                || (d - (r1 + r2)).abs() <= tol::LINEAR
                || (d - (r1 - r2).abs()).abs() <= tol::LINEAR
            {
                vec![m]
            } else {
                let h = h2.sqrt();
                vec![m + n * h, m - n * h]
            }
        }
    }
}

/// Whether `g` from `s[0]` to `s[1]` and `h` from `t[0]` to `t[1]`, within the tolerance of one
/// another at both ends, stay so in between: lines and arcs lie farthest apart at their middles.
fn together(g: &Geom, s: [f64; 2], h: &Geom, t: [f64; 2]) -> bool {
    let middle = |g: &Geom, [a, b]: [f64; 2]| {
        // Across a whole circle's seam, the shorter way round.
        let over = if g.is_full() && (a - b).abs() > 0.5 {
            0.5
        } else {
            0.0
        };
        g.at((a + b) / 2.0 + over)
    };
    middle(g, s).dist(middle(h, t)) <= tol::LINEAR
}

/// Parameters on `g` and on `h` where the two segments meet, ends included. Two that are tangent
/// where one of them ends run together well beyond the tolerance from there, and a hair of
/// rounding makes them cross again on the way: that is the one meeting, at the end.
pub(super) fn meetings(g: &Geom, h: &Geom) -> Vec<(f64, f64)> {
    let meet = |p: Vec2| {
        let (dg, tg) = g.closest(p);
        let (dh, th) = h.closest(p);
        (dg <= tol::LINEAR && dh <= tol::LINEAR).then_some((tg, th))
    };
    let ends = [g.start(), g.end(), h.start(), h.end()];
    let ends: Vec<(f64, f64)> = ends.into_iter().filter_map(meet).collect();
    carrier_crossings(g, h)
        .into_iter()
        .filter_map(meet)
        .filter(|&(s, t)| !ends.iter().any(|&(u, v)| together(g, [s, u], h, [t, v])))
        .chain(ends.iter().copied())
        .collect()
}

/// The segment cut at the parameters `ts`; a whole circle is cut into arcs between them.
fn split(seg: &Seg, ts: &[f64]) -> Vec<Seg> {
    let len = seg.geom.len().max(1e-300);
    let close = |a: f64, b: f64| (a - b).abs() * len <= tol::LINEAR;
    let mut ts: Vec<f64> = ts.iter().map(|t| t.clamp(0.0, 1.0)).collect();
    ts.sort_by(f64::total_cmp);
    let piece = |g: Geom| Seg {
        geom: g,
        names: seg.names.clone(),
    };
    if seg.geom.is_full() {
        let mut cuts: Vec<f64> = Vec::new();
        for t in ts {
            let t = if close(t, 1.0) { 0.0 } else { t };
            if !cuts.iter().any(|&c| close(c, t)) {
                cuts.push(t);
            }
        }
        cuts.sort_by(f64::total_cmp);
        if cuts.is_empty() {
            return vec![seg.clone()];
        }
        let n = cuts.len();
        return (0..n)
            .map(|i| {
                let t1 = if i + 1 < n {
                    cuts[i + 1]
                } else {
                    cuts[0] + 1.0
                };
                piece(seg.geom.sub(cuts[i], t1))
            })
            .collect();
    }
    let mut cuts = vec![0.0];
    for t in ts {
        if !close(t, *cuts.last().unwrap_or(&0.0)) && !close(t, 1.0) {
            cuts.push(t);
        }
    }
    cuts.push(1.0);
    cuts.windows(2)
        .map(|w| piece(seg.geom.sub(w[0], w[1])))
        .collect()
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Class {
    Inside,
    Outside,
    /// On the other region's boundary, running the same way as it or against it.
    On {
        same: bool,
    },
}

impl Region {
    pub fn segs(&self) -> impl Iterator<Item = &Seg> {
        self.loops.iter().flat_map(|l| l.segs.iter())
    }

    pub fn winding(&self, p: Vec2) -> f64 {
        self.segs().map(|s| s.geom.winding(p)).sum::<f64>() / TAU
    }

    pub fn contains(&self, p: Vec2) -> bool {
        self.winding(p).round() != 0.0
    }

    /// Where a piece of boundary lies against this region, and the names of the boundary it lies
    /// on.
    fn classify(&self, g: &Geom) -> (Class, Names) {
        let m = g.at(0.5);
        for s in self.segs() {
            let (d, t) = s.geom.closest(m);
            if d <= tol::LINEAR {
                let same = g.tangent(0.5).dot(s.geom.tangent(t)) > 0.0;
                return (Class::On { same }, s.names.clone());
            }
        }
        let class = if self.contains(m) {
            Class::Inside
        } else {
            Class::Outside
        };
        (class, Names::new())
    }

    /// This region combined with `other`.
    pub fn combine(&self, other: &Region, op: Op) -> Result<Region> {
        let a: Vec<&Seg> = self.segs().collect();
        let b: Vec<&Seg> = other.segs().collect();
        let mut ta = vec![Vec::new(); a.len()];
        let mut tb = vec![Vec::new(); b.len()];
        for (i, sa) in a.iter().enumerate() {
            for (j, sb) in b.iter().enumerate() {
                for (s, t) in meetings(&sa.geom, &sb.geom) {
                    ta[i].push(s);
                    tb[j].push(t);
                }
            }
        }
        let mut kept: Vec<Seg> = Vec::new();
        for (side, (segs, ts)) in [(a, ta), (b, tb)].into_iter().enumerate() {
            let against = if side == 0 { other } else { self };
            for (s, t) in segs.iter().zip(ts) {
                for piece in split(s, &t) {
                    let (class, on_names) = against.classify(&piece.geom);
                    let keep = match (op, side, class) {
                        (_, _, Class::On { .. }) if side == 1 => None,
                        (Op::Add, _, Class::Outside) => Some(false),
                        (Op::Add, _, Class::On { same: true }) => Some(false),
                        (Op::Cut, 0, Class::Outside) => Some(false),
                        (Op::Cut, 0, Class::On { same: false }) => Some(false),
                        (Op::Cut, 1, Class::Inside) => Some(true),
                        (Op::Intersect, _, Class::Inside) => Some(false),
                        (Op::Intersect, 0, Class::On { same: true }) => Some(false),
                        _ => None,
                    };
                    if let Some(rev) = keep {
                        let mut names = piece.names.clone();
                        names.extend(on_names);
                        kept.push(Seg {
                            geom: if rev {
                                piece.geom.reversed()
                            } else {
                                piece.geom.clone()
                            },
                            names,
                        });
                    }
                }
            }
        }
        Ok(Region { loops: link(kept)? })
    }

    /// Rounds the corner where an edge named `a` meets one named `b`, at every such corner, with
    /// an arc of `radius` tangent to both. Returns how many corners it rounded.
    pub fn fillet(&mut self, a: &str, b: &str, radius: f64) -> Result<usize> {
        let mut done = 0;
        loop {
            let mut found = None;
            'search: for (li, lp) in self.loops.iter().enumerate() {
                let n = lp.segs.len();
                for i in 0..n {
                    let (p, q) = (&lp.segs[(i + n - 1) % n], &lp.segs[i]);
                    let named = |s: &Seg, x: &str| s.names.contains(x);
                    if n > 1 && ((named(p, a) && named(q, b)) || (named(p, b) && named(q, a))) {
                        found = Some((li, i));
                        break 'search;
                    }
                }
            }
            let Some((li, i)) = found else {
                return Ok(done);
            };
            round_corner(&mut self.loops[li], i, radius, a, b)?;
            done += 1;
        }
    }

    /// Rounds the corner at `p` with an arc of `radius` tangent to both edges.
    /// Errors unless exactly one corner lies within the linear tolerance of `p`.
    pub fn fillet_at(&mut self, p: Vec2, radius: f64) -> Result<()> {
        if !(radius.is_finite() && radius > tol::LINEAR) {
            return invalid("a fillet's radius must be finite and above the linear tolerance");
        }
        let mut found = None;
        for (li, lp) in self.loops.iter().enumerate() {
            let n = lp.segs.len();
            for i in 0..n {
                let (a, b) = (&lp.segs[(i + n - 1) % n].geom, &lp.segs[i].geom);
                if n > 1
                    && b.start().dist(p) <= tol::LINEAR
                    && a.tangent(1.0).dist(b.tangent(0.0)) > tol::ANGULAR
                {
                    if found.is_some() {
                        return invalid(format!("more than one corner at ({}, {})", p.x, p.y));
                    }
                    found = Some((li, i));
                }
            }
        }
        let Some((li, i)) = found else {
            return invalid(format!("no corner at ({}, {})", p.x, p.y));
        };
        round_corner(&mut self.loops[li], i, radius, "one edge", "the next")
    }

    /// The region grown by `d` all round (shrunk when negative), each corner it grows round
    /// becoming an arc about the corner.
    pub fn offset(&self, d: f64) -> Result<Region> {
        let mut loops = Vec::new();
        for lp in &self.loops {
            loops.push(offset_loop(lp, d)?);
        }
        let out = Region { loops };
        out.check_simple()?;
        Ok(out)
    }

    /// Errors unless no two segments of the region cross or touch except at their shared ends.
    pub fn check_simple(&self) -> Result<()> {
        let all: Vec<(usize, usize, &Seg)> = self
            .loops
            .iter()
            .enumerate()
            .flat_map(|(l, lp)| lp.segs.iter().enumerate().map(move |(i, s)| (l, i, s)))
            .collect();
        for (x, &(la, ia, sa)) in all.iter().enumerate() {
            for &(lb, ib, sb) in &all[x + 1..] {
                let n = self.loops[la].segs.len();
                let near = |t: f64, at: f64, g: &Geom| (t - at).abs() * g.len() <= tol::LINEAR;
                for (s, t) in meetings(&sa.geom, &sb.geom) {
                    let shared = la == lb
                        && ((ib == (ia + 1) % n
                            && near(s, 1.0, &sa.geom)
                            && near(t, 0.0, &sb.geom))
                            || (ia == (ib + 1) % n
                                && near(s, 0.0, &sa.geom)
                                && near(t, 1.0, &sb.geom)));
                    if !shared {
                        let p = sa.geom.at(s);
                        return unsupported(format!(
                            "the region crosses itself near ({:.6}, {:.6})",
                            p.x, p.y
                        ));
                    }
                }
            }
        }
        Ok(())
    }

    /// Joins neighbouring segments of each loop that lie on one line or circle, their names
    /// united.
    pub fn merged(&self) -> Region {
        Region {
            loops: self.loops.iter().map(merge_loop).collect(),
        }
    }

    /// The region of one outline drawn either way round, turned counter-clockwise.
    pub fn outline_ccw(mut self) -> Region {
        for l in &mut self.loops {
            let pts = polygon(l);
            let a: f64 = (0..pts.len())
                .map(|i| pts[i].cross(pts[(i + 1) % pts.len()]))
                .sum();
            if a < 0.0 {
                l.segs.reverse();
                for s in &mut l.segs {
                    s.geom = s.geom.reversed();
                }
            }
        }
        self
    }

    /// The outer loops, each with the holes inside it.
    pub fn faces(&self) -> Vec<(Loop, Vec<Loop>)> {
        self.faces_and_unassigned_holes().0
    }

    fn faces_and_unassigned_holes(&self) -> (Vec<(Loop, Vec<Loop>)>, Vec<Loop>) {
        let area = |l: &Loop| -> f64 {
            let pts = polygon(l);
            (0..pts.len())
                .map(|i| pts[i].cross(pts[(i + 1) % pts.len()]))
                .sum::<f64>()
        };
        let mut outers: Vec<(Loop, f64, Vec<Loop>)> = Vec::new();
        let mut holes = Vec::new();
        for l in &self.loops {
            let a = area(l);
            if a > 0.0 {
                outers.push((l.clone(), a, Vec::new()));
            } else {
                holes.push(l.clone());
            }
        }
        let mut unassigned = Vec::new();
        for h in holes {
            let p = h.segs[0].geom.at(0.5);
            let probe = h.segs[0].geom.at(0.5) + h.segs[0].geom.tangent(0.5).perp() * -1e-6;
            let owner = outers
                .iter_mut()
                .filter(|(o, _, _)| {
                    let r = Region {
                        loops: vec![o.clone()],
                    };
                    r.contains(probe) || r.contains(p)
                })
                .min_by(|x, y| x.1.total_cmp(&y.1));
            if let Some(o) = owner {
                o.2.push(h);
            } else {
                unassigned.push(h);
            }
        }
        let faces = outers.into_iter().map(|(o, _, h)| (o, h)).collect();
        (faces, unassigned)
    }
}

impl Geom {
    /// The line, arc or whole circle `segment` is, or `None` for another curve.
    pub(super) fn of(segment: &Segment) -> Option<Geom> {
        match *segment {
            Segment::Line { a, b } => Some(Geom::Line { a, b }),
            Segment::Arc {
                center,
                radius,
                start,
                sweep,
            } => Some(Geom::Arc {
                c: center,
                r: radius,
                a0: start,
                sweep,
            }),
            Segment::Circle {
                center,
                radius,
                ccw,
            } => Some(Geom::Arc {
                c: center,
                r: radius,
                a0: 0.0,
                sweep: if ccw { TAU } else { -TAU },
            }),
            _ => None,
        }
    }

    fn segment(&self) -> Segment {
        match *self {
            Geom::Line { a, b } => Segment::Line { a, b },
            Geom::Arc { c, r, sweep, .. } if sweep.abs() >= TAU - 1e-9 => Segment::Circle {
                center: c,
                radius: r,
                ccw: sweep > 0.0,
            },
            Geom::Arc { c, r, a0, sweep } => Segment::Arc {
                center: c,
                radius: r,
                start: a0,
                sweep,
            },
        }
    }
}

impl Region {
    /// The polygon through `points`, its edges unnamed.
    pub fn polygon(points: &[Vec2]) -> Region {
        let n = points.len();
        let area2: f64 = (0..n).map(|i| points[i].cross(points[(i + 1) % n])).sum();
        let mut pts = points.to_vec();
        if area2 < 0.0 {
            pts.reverse();
        }
        let segs = (0..n)
            .map(|i| Seg {
                geom: Geom::Line {
                    a: pts[i],
                    b: pts[(i + 1) % n],
                },
                names: Names::new(),
            })
            .collect();
        Region {
            loops: vec![Loop { segs }],
        }
    }

    /// The region `profile` encloses. Only lines, arcs and whole circles bound a region.
    pub fn of(profile: &Profile) -> Result<Region> {
        let mut loops = Vec::new();
        for lp in &profile.normalized_apart()?.loops {
            let mut segs = Vec::new();
            for s in &lp.segments {
                let Some(geom) = Geom::of(&s.segment) else {
                    return unsupported("a region bounded by a curve other than a line or arc");
                };
                segs.push(Seg {
                    geom,
                    names: s.names.clone(),
                });
            }
            loops.push(Loop { segs });
        }
        Ok(Region { loops })
    }

    /// The region as one profile for each outer loop, with the holes inside it, every edge with
    /// its names. Refuses a hole outside every outer loop.
    pub fn profiles(&self) -> Result<Vec<Profile>> {
        let (faces, unassigned) = self.faces_and_unassigned_holes();
        if let Some(hole) = unassigned.first() {
            let name = hole.segs.iter().find_map(|s| s.names.first());
            return Err(Error::InvalidInput(match name {
                Some(n) => format!("the hole {n} lies outside every outline"),
                None => "a hole lies outside every outline".into(),
            }));
        }
        let lp = |l: &Loop| ProfileLoop {
            segments: l
                .segs
                .iter()
                .map(|s| NamedSegment {
                    segment: s.geom.segment(),
                    names: s.names.clone(),
                })
                .collect(),
        };
        let out: Vec<Profile> = faces
            .iter()
            .map(|(outer, holes)| Profile {
                loops: std::iter::once(outer).chain(holes).map(lp).collect(),
            })
            .collect();
        if out.is_empty() {
            return Err(Error::InvalidInput("the region encloses nothing".into()));
        }
        Ok(out)
    }
}

fn polygon(l: &Loop) -> Vec<Vec2> {
    let mut out = Vec::new();
    for s in &l.segs {
        let n = match s.geom {
            Geom::Line { .. } => 1,
            Geom::Arc { .. } => 32,
        };
        out.extend((0..n).map(|i| s.geom.at(i as f64 / n as f64)));
    }
    out
}

/// Kept boundary pieces joined end to end into loops. Where several pieces leave one point, the
/// one turning most to the left from the way in is taken, so each loop bounds one face.
fn link(mut pieces: Vec<Seg>) -> Result<Vec<Loop>> {
    pieces.retain(|s| s.geom.len() > tol::LINEAR || s.geom.is_full());
    let mut used = vec![false; pieces.len()];
    let mut loops = Vec::new();
    for first in 0..pieces.len() {
        if used[first] {
            continue;
        }
        used[first] = true;
        let mut lp = vec![pieces[first].clone()];
        let start = pieces[first].geom.start();
        let mut guard = 0;
        while lp.last().unwrap().geom.end().dist(start) > tol::LINEAR {
            let last = &lp.last().unwrap().geom;
            let (end, back) = (last.end(), -last.tangent(1.0));
            let mut best: Option<(usize, f64)> = None;
            for (k, p) in pieces.iter().enumerate() {
                if used[k] || p.geom.start().dist(end) > tol::LINEAR {
                    continue;
                }
                // Clockwise angle from the way back to the way out, in (0, 2π].
                let out = p.geom.tangent(0.0);
                let mut cw = (-(back.cross(out))).atan2(back.dot(out));
                if cw <= 0.0 {
                    cw += TAU;
                }
                if best.is_none_or(|(_, b)| cw < b) {
                    best = Some((k, cw));
                }
            }
            let Some((k, _)) = best else {
                return Err(Error::InvalidResult(vec![format!(
                    "a region boundary is open at ({:.6}, {:.6})",
                    end.x, end.y
                )]));
            };
            used[k] = true;
            lp.push(pieces[k].clone());
            guard += 1;
            if guard > pieces.len() {
                return Err(Error::Numerical("region boundary did not close".into()));
            }
        }
        loops.push(merge_loop(&Loop { segs: lp }));
    }
    Ok(loops)
}

fn same_carrier(g: &Geom, h: &Geom) -> bool {
    match (g, h) {
        (Geom::Line { a, b }, Geom::Line { a: p, b: q }) => {
            let d = (*b - *a) / a.dist(*b).max(1e-300);
            let off = |x: Vec2| (x - *a).cross(d).abs();
            off(*p) <= tol::LINEAR && off(*q) <= tol::LINEAR && d.dot(*q - *p) > 0.0
        }
        (
            Geom::Arc {
                c, r, sweep: s1, ..
            },
            Geom::Arc {
                c: c2,
                r: r2,
                sweep: s2,
                ..
            },
        ) => c.dist(*c2) <= tol::LINEAR && (r - r2).abs() <= tol::LINEAR && s1 * s2 > 0.0,
        _ => false,
    }
}

fn join(g: &Geom, h: &Geom) -> Geom {
    match (g, h) {
        (Geom::Line { a, .. }, Geom::Line { b, .. }) => Geom::Line { a: *a, b: *b },
        (Geom::Arc { c, r, a0, sweep }, Geom::Arc { sweep: s2, .. }) => {
            let total = sweep + s2;
            Geom::Arc {
                c: *c,
                r: *r,
                a0: if total.abs() >= TAU - 1e-9 { 0.0 } else { *a0 },
                sweep: if total.abs() >= TAU - 1e-9 {
                    TAU * total.signum()
                } else {
                    total
                },
            }
        }
        _ => g.clone(),
    }
}

fn merge_loop(l: &Loop) -> Loop {
    let mut segs = l.segs.clone();
    let mut changed = true;
    while changed && segs.len() > 1 {
        changed = false;
        let n = segs.len();
        for i in 0..n {
            let j = (i + 1) % n;
            if same_carrier(&segs[i].geom, &segs[j].geom) {
                let geom = join(&segs[i].geom, &segs[j].geom);
                let mut names = segs[i].names.clone();
                names.extend(segs[j].names.iter().cloned());
                segs[i] = Seg { geom, names };
                segs.remove(j);
                changed = true;
                break;
            }
        }
    }
    Loop { segs }
}

/// The carriers of `g` moved `r` to either side: a line's two parallels, a circle's two
/// concentric circles of positive radius.
fn parallels(g: &Geom, r: f64) -> Vec<Geom> {
    match *g {
        Geom::Line { a, b } => {
            let n = ((b - a) / a.dist(b)).perp() * r;
            vec![
                Geom::Line { a: a + n, b: b + n },
                Geom::Line { a: a - n, b: b - n },
            ]
        }
        Geom::Arc { c, r: rr, .. } => [rr + r, rr - r]
            .into_iter()
            .filter(|&x| x > tol::LINEAR)
            .map(|x| Geom::Arc {
                c,
                r: x,
                a0: 0.0,
                sweep: TAU,
            })
            .collect(),
    }
}

fn foot(g: &Geom, x: Vec2) -> Vec2 {
    match *g {
        Geom::Line { a, b } => {
            let d = (b - a) / a.dist(b);
            a + d * (x - a).dot(d)
        }
        Geom::Arc { c, r, .. } => c + (x - c) * (r / x.dist(c)),
    }
}

fn round_corner(lp: &mut Loop, i: usize, radius: f64, na: &str, nb: &str) -> Result<()> {
    let n = lp.segs.len();
    let ip = (i + n - 1) % n;
    let (p, q) = (lp.segs[ip].clone(), lp.segs[i].clone());
    let corner = q.geom.start();
    let mut best: Option<(f64, Geom, f64, f64)> = None;
    for op in parallels(&p.geom, radius) {
        for oq in parallels(&q.geom, radius) {
            for c in carrier_crossings(&op, &oq) {
                let (fp, fq) = (foot(&p.geom, c), foot(&q.geom, c));
                let (dp, tp) = p.geom.closest(fp);
                let (dq, tq) = q.geom.closest(fq);
                let on = dp <= tol::LINEAR && dq <= tol::LINEAR;
                let apart = fp.dist(corner) > tol::LINEAR && fq.dist(corner) > tol::LINEAR;
                let d = c.dist(corner);
                if !on || !apart || best.as_ref().is_some_and(|b| b.0 <= d) {
                    continue;
                }
                let (fp, fq) = (p.geom.at(tp), q.geom.at(tq));
                let a0 = (fp.y - c.y).atan2(fp.x - c.x);
                let arc = Geom::Arc {
                    c,
                    r: radius,
                    a0,
                    sweep: wrap((fq.y - c.y).atan2(fq.x - c.x) - a0),
                };
                if arc.tangent(0.0).dot(p.geom.tangent(tp)) > 0.0
                    && arc.tangent(1.0).dot(q.geom.tangent(tq)) > 0.0
                {
                    best = Some((d, arc, tp, tq));
                }
            }
        }
    }
    let Some((_, arc, tp, tq)) = best else {
        return Err(Error::InvalidInput(format!(
            "a fillet of {radius} mm does not fit where {na} meets {nb}"
        )));
    };
    let mut new = Vec::new();
    for (k, s) in lp.segs.iter().enumerate() {
        if k == ip {
            if tp * s.geom.len() > tol::LINEAR {
                new.push(Seg {
                    geom: s.geom.sub(0.0, tp),
                    names: s.names.clone(),
                });
            }
            new.push(Seg {
                geom: arc.clone(),
                names: Names::new(),
            });
        } else if k == i {
            if (1.0 - tq) * s.geom.len() > tol::LINEAR {
                new.push(Seg {
                    geom: s.geom.sub(tq, 1.0),
                    names: s.names.clone(),
                });
            }
        } else {
            new.push(s.clone());
        }
    }
    // A fillet on the loop's last corner puts its arc after the last segment; keep the loop's
    // start where it was.
    lp.segs = new;
    Ok(())
}

fn offset_geom(g: &Geom, d: f64) -> Result<Geom> {
    Ok(match *g {
        Geom::Line { a, b } => {
            let n = -((b - a) / a.dist(b)).perp() * d;
            Geom::Line { a: a + n, b: b + n }
        }
        Geom::Arc { c, r, a0, sweep } => {
            let r2 = r + d * sweep.signum();
            if r2 <= tol::LINEAR {
                return unsupported("an offset that swallows an arc");
            }
            Geom::Arc {
                c,
                r: r2,
                a0,
                sweep,
            }
        }
    })
}

/// `g` with its end moved along its carrier to `p` (its start, when `at_end` is false).
fn trim_to(g: &Geom, p: Vec2, at_end: bool) -> Geom {
    match *g {
        Geom::Line { a, b } => {
            if at_end {
                Geom::Line { a, b: p }
            } else {
                Geom::Line { a: p, b }
            }
        }
        Geom::Arc { c, r, a0, sweep } => {
            let ap = (p.y - c.y).atan2(p.x - c.x);
            let k = sweep.signum();
            if at_end {
                let s = k * (k * (ap - a0)).rem_euclid(TAU);
                Geom::Arc { c, r, a0, sweep: s }
            } else {
                let s = k * (k * (a0 + sweep - ap)).rem_euclid(TAU);
                Geom::Arc {
                    c,
                    r,
                    a0: ap,
                    sweep: s,
                }
            }
        }
    }
}

/// Which way a loop turns where `g` ends and `h` starts, positive to the left, and whether it
/// turns back there. At a cusp it turns half round, and only rounding makes the angle between the
/// two what it is: the side that `g` bends to from `h` tells the way.
fn turn_at(g: &Geom, h: &Geom) -> (f64, bool) {
    let bend = |g: &Geom| match *g {
        Geom::Line { .. } => 0.0,
        Geom::Arc { r, sweep, .. } => sweep.signum() / r,
    };
    let (u, v) = (g.tangent(1.0), h.tangent(0.0));
    let (turn, bend) = (u.cross(v), -bend(g) - bend(h));
    let back = u.dot(v) < 0.0;
    if back && tol::bend_decides(turn, bend, g.len().min(h.len())) {
        (bend, back)
    } else {
        (turn, back)
    }
}

fn offset_loop(lp: &Loop, d: f64) -> Result<Loop> {
    let n = lp.segs.len();
    if n == 1 {
        return Ok(Loop {
            segs: vec![Seg {
                geom: offset_geom(&lp.segs[0].geom, d)?,
                names: Names::new(),
            }],
        });
    }
    let mut segs: Vec<Geom> = lp
        .segs
        .iter()
        .map(|s| offset_geom(&s.geom, d))
        .collect::<Result<_>>()?;
    let mut joins: Vec<Option<Geom>> = vec![None; n];
    for i in 0..n {
        let j = (i + 1) % n;
        let v = lp.segs[j].geom.start();
        let (e, s) = (segs[i].end(), segs[j].start());
        if e.dist(s) <= tol::LINEAR {
            continue;
        }
        let (turn, back) = turn_at(&lp.segs[i].geom, &lp.segs[j].geom);
        if turn * d > 0.0 {
            let a0 = (e.y - v.y).atan2(e.x - v.x);
            let mut sweep = wrap((s.y - v.y).atan2(s.x - v.x) - a0);
            if back && sweep * d < 0.0 {
                sweep += TAU * d.signum();
            }
            joins[i] = Some(Geom::Arc {
                c: v,
                r: d.abs(),
                a0,
                sweep,
            });
        } else {
            // Where the two run back along each other at `v`, their carriers cross as near to it
            // on the side where neither lies.
            let off = |p: Vec2| segs[i].closest(p).0.max(segs[j].closest(p).0) > tol::LINEAR;
            let Some(p) = carrier_crossings(&segs[i], &segs[j])
                .into_iter()
                .min_by(|&x, &y| (off(x).cmp(&off(y))).then(x.dist(v).total_cmp(&y.dist(v))))
            else {
                return unsupported("an offset corner whose edges never meet");
            };
            segs[i] = trim_to(&segs[i], p, true);
            segs[j] = trim_to(&segs[j], p, false);
        }
    }
    let mut out = Vec::new();
    for (i, g) in segs.into_iter().enumerate() {
        let orig = &lp.segs[i].geom;
        let same_way = match (&g, orig) {
            (Geom::Line { a, b }, Geom::Line { a: p, b: q }) => (*b - *a).dot(*q - *p) > 0.0,
            (Geom::Arc { sweep, .. }, Geom::Arc { sweep: s0, .. }) => sweep * s0 > 0.0,
            _ => false,
        };
        if !same_way || g.len() <= tol::LINEAR {
            return unsupported("an offset that swallows an edge");
        }
        out.push(Seg {
            geom: g,
            names: Names::new(),
        });
        if let Some(j) = joins[i].take() {
            out.push(Seg {
                geom: j,
                names: Names::new(),
            });
        }
    }
    Ok(Loop { segs: out })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn names(n: &str) -> Names {
        [n.to_string()].into_iter().collect()
    }

    fn rect(x0: f64, y0: f64, x1: f64, y1: f64, p: &str) -> Region {
        let pts = [
            Vec2::new(x0, y0),
            Vec2::new(x1, y0),
            Vec2::new(x1, y1),
            Vec2::new(x0, y1),
        ];
        let side = ["v_min", "u_max", "v_max", "u_min"];
        Region {
            loops: vec![Loop {
                segs: (0..4)
                    .map(|i| Seg {
                        geom: Geom::Line {
                            a: pts[i],
                            b: pts[(i + 1) % 4],
                        },
                        names: names(&format!("{p}_{}", side[i])),
                    })
                    .collect(),
            }],
        }
    }

    fn circle(c: Vec2, r: f64, p: &str) -> Region {
        Region {
            loops: vec![Loop {
                segs: vec![Seg {
                    geom: Geom::Arc {
                        c,
                        r,
                        a0: 0.0,
                        sweep: TAU,
                    },
                    names: names(&format!("{p}_side")),
                }],
            }],
        }
    }

    fn area(r: &Region) -> f64 {
        // Green's theorem, exact on lines and arcs.
        r.segs()
            .map(|s| match s.geom {
                Geom::Line { a, b } => a.cross(b) / 2.0,
                Geom::Arc { c, r, a0, sweep } => {
                    let a1 = a0 + sweep;
                    (r * r * sweep + c.x * r * (a1.sin() - a0.sin())
                        - c.y * r * (a1.cos() - a0.cos()))
                        / 2.0
                }
            })
            .sum()
    }

    #[test]
    fn overlapping_rects_union_cut_and_intersect() {
        let a = rect(0.0, 0.0, 4.0, 2.0, "a");
        let b = rect(2.0, 0.0, 6.0, 3.0, "b");
        let u = a.combine(&b, Op::Add).unwrap();
        assert_eq!(u.loops.len(), 1);
        assert!((area(&u) - 16.0).abs() < 1e-12);
        // The two bottoms lie on one line: one segment carrying both names.
        let bottom: Vec<&Seg> = u
            .segs()
            .filter(|s| s.names.contains("a_v_min") || s.names.contains("b_v_min"))
            .collect();
        assert_eq!(bottom.len(), 1);
        assert!(bottom[0].names.contains("a_v_min") && bottom[0].names.contains("b_v_min"));
        let c = a.combine(&b, Op::Cut).unwrap();
        assert!((area(&c) - 4.0).abs() < 1e-12);
        let i = a.combine(&b, Op::Intersect).unwrap();
        assert!((area(&i) - 4.0).abs() < 1e-12);
    }

    #[test]
    fn a_circle_through_a_notchs_corners_tangent_to_its_sides_rounds_its_end() {
        // A cable channel as a design gives it, in metres: the floor circle's chord and
        // then the pillar's end run through the centre of the circle cut next, where an arc's
        // winding used to come out a half turn wrong and drop the pillar's end.
        let m = |x: f64| x * 1000.0;
        let poly = |pts: &[(f64, f64)], p: &str| {
            let v: Vec<Vec2> = pts.iter().map(|&(x, y)| Vec2::new(m(x), m(y))).collect();
            Region {
                loops: vec![Loop {
                    segs: (0..v.len())
                        .map(|i| Seg {
                            geom: Geom::Line {
                                a: v[i],
                                b: v[(i + 1) % v.len()],
                            },
                            names: names(&format!("{p}_{i}")),
                        })
                        .collect(),
                }],
            }
        };
        let channel = poly(
            &[
                (0.0524, 0.0305),
                (0.0524, 0.0335),
                (0.0514, 0.0335),
                (0.0514, 0.0415),
                (0.0524, 0.0415),
                (0.0524, 0.0445),
                (0.056, 0.0445),
                (0.056, 0.0305),
            ],
            "ch",
        );
        let c = Vec2::new(m(0.0514), m(0.0375));
        let steps: Vec<(Region, Op)> = vec![
            (circle(c, m(0.008) / 2.0, "floor"), Op::Add),
            (
                poly(
                    &[
                        (0.0514, 0.0355),
                        (0.0514, 0.0395),
                        (0.057, 0.0395),
                        (0.057, 0.0355),
                    ],
                    "pil",
                )
                .outline_ccw(),
                Op::Cut,
            ),
            (circle(c, m(0.004) / 2.0, "back"), Op::Cut),
        ];
        let mut r = channel.outline_ccw();
        for (s, op) in steps {
            r = r.combine(&s, op).unwrap();
        }
        assert_eq!(r.loops.len(), 1);
        assert!((area(&r) - (40.0 + 6.0 * PI)).abs() < 1e-9, "{}", area(&r));
    }

    #[test]
    fn hole_and_slot_of_circles() {
        let plate = rect(-5.0, -5.0, 5.0, 5.0, "p");
        let holed = plate
            .combine(&circle(Vec2::ZERO, 2.0, "h"), Op::Cut)
            .unwrap();
        assert_eq!(holed.loops.len(), 2);
        assert!((area(&holed) - (100.0 - 4.0 * PI)).abs() < 1e-9);
        assert_eq!(holed.faces().len(), 1);
        // A stadium: the rect's sides are tangent to both end circles.
        let slot = rect(-3.0, -1.0, 3.0, 1.0, "r")
            .combine(&circle(Vec2::new(-3.0, 0.0), 1.0, "a"), Op::Add)
            .unwrap()
            .combine(&circle(Vec2::new(3.0, 0.0), 1.0, "b"), Op::Add)
            .unwrap();
        assert_eq!(slot.loops.len(), 1);
        assert_eq!(slot.loops[0].segs.len(), 4);
        assert!((area(&slot) - (12.0 + PI)).abs() < 1e-9);
    }

    #[test]
    fn a_fillet_follows_the_disc_at_either_inside_corner() {
        let body = rect(0.0, 0.0, 10.0, 10.0, "b")
            .combine(&circle(Vec2::new(11.5, -1.5), 2.5, "d"), Op::Add)
            .unwrap();
        // The bottom fillet is centred at (5.5, -4). The two centres, the foot (5.5, 0)
        // and the corner (9.5, 0) enclose 15 mm². Subtract the two circular sectors.
        let tilt = (2.5_f64 / 6.0).atan();
        let added = 15.0 - 8.0 * (PI / 2.0 - tilt) - 2.5 * 2.5 * (0.75_f64.atan() + tilt) / 2.0;
        for side in ["b_v_min", "b_u_max"] {
            let mut r = body.clone();
            assert_eq!(r.fillet(side, "d_side", 4.0).unwrap(), 1);
            r.check_simple().unwrap();
            assert!((area(&r) - area(&body) - added).abs() < 1e-9);
        }
    }

    #[test]
    fn profiles_refuse_a_hole_left_outside_by_a_fillet() {
        let mut plate = rect(0.0, 0.0, 10.0, 10.0, "p")
            .combine(&circle(Vec2::new(1.0, 1.0), 0.5, "bore"), Op::Cut)
            .unwrap();
        plate.fillet("p_u_min", "p_v_min", 9.0).unwrap();
        let err = plate.profiles().unwrap_err();
        assert!(matches!(err, Error::InvalidInput(m) if m.contains("bore_side")));
    }

    #[test]
    fn fillets_and_offsets() {
        let mut r = rect(0.0, 0.0, 10.0, 6.0, "b");
        assert_eq!(r.fillet("b_u_max", "b_v_max", 2.0).unwrap(), 1);
        assert!((area(&r) - (60.0 - (4.0 - PI))).abs() < 1e-9);
        // A concave corner is filled.
        let mut l = rect(0.0, 0.0, 10.0, 10.0, "a")
            .combine(&rect(5.0, 5.0, 10.0, 10.0, "c"), Op::Cut)
            .unwrap();
        assert_eq!(l.fillet("c_u_min", "c_v_min", 1.0).unwrap(), 1);
        assert!((area(&l) - (75.0 + (1.0 - PI / 4.0))).abs() < 1e-9);
        let grown = rect(0.0, 0.0, 4.0, 2.0, "x").offset(1.0).unwrap();
        assert!((area(&grown) - (8.0 + 2.0 * 6.0 + PI)).abs() < 1e-9);
        let shrunk = rect(0.0, 0.0, 4.0, 2.0, "x").offset(-0.5).unwrap();
        assert!((area(&shrunk) - 3.0).abs() < 1e-12);
    }

    #[test]
    fn fillet_at_rounds_only_one_corner_of_a_half_disc() {
        let top = Vec2::new(0.0, 8.0);
        let bottom = Vec2::new(0.0, -8.0);
        let mut half = Region::of(&Profile::outline(vec![
            NamedSegment::arc(Vec2::ZERO, 8.0, -PI / 2.0, PI, "round"),
            NamedSegment::line(top, bottom, "flat"),
        ]))
        .unwrap();
        half.fillet_at(top, 3.0).unwrap();
        assert!(
            half.segs()
                .any(|s| s.geom.start().dist(bottom) <= tol::LINEAR)
        );
        // The fillet centre (3, 4) is 8 - 3 from the origin. Two sectors and the
        // right triangle between their centres and (0, 4) make up the area.
        let a = 3.0_f64.atan2(4.0);
        let expected = (64.0 * (PI - a) + 9.0 * (PI / 2.0 + a) + 3.0 * 4.0) / 2.0;
        assert!((area(&half) - expected).abs() < 1e-9);
        assert!(matches!(
            half.fillet_at(top, 3.0),
            Err(Error::InvalidInput(_))
        ));
    }

    /// Between the line x = -2 and the circle of radius 5 about (3, 4), from y = 0 up to their
    /// cusp at (-2, 4), the circle turned about the cusp by `a`: over the line for a positive one,
    /// so that they cross again `10 sin a` below it, at most `5 (1 - cos a)` deep in between.
    fn cusped(a: f64) -> Region {
        let cusp = Vec2::new(-2.0, 4.0);
        let round = Geom::Arc {
            c: cusp + Vec2::new(a.cos(), -a.sin()) * 5.0,
            r: 5.0,
            a0: PI - a,
            sweep: 0.8f64.asin(),
        };
        let (near, foot) = (round.end(), Vec2::new(-2.0, 0.0));
        let line = |a, b| Geom::Line { a, b };
        let geoms = [
            ("wall", line(cusp, foot)),
            ("foot", line(foot, near)),
            ("round", round.reversed()),
        ];
        let segs = geoms.map(|(name, geom)| Seg {
            geom,
            names: names(name),
        });
        Region {
            loops: vec![Loop {
                segs: segs.to_vec(),
            }],
        }
    }

    /// `r` with every loop run the other way.
    fn backward(r: &Region) -> Region {
        let mut r = r.clone();
        for l in &mut r.loops {
            l.segs.reverse();
            for s in &mut l.segs {
                s.geom = s.geom.reversed();
            }
        }
        r
    }

    /// Turns of [`cusped`]'s circle that rounding might leave.
    const HAIRS: [f64; 7] = [0.0, 1e-9, -1e-9, 1e-7, -1e-7, 1e-6, -1e-6];

    #[test]
    fn a_cusp_whose_edges_cross_within_the_tolerance_is_a_corner() {
        // 5 (1 - cos a) is the tolerance at a = 2e-4.
        for a in HAIRS.into_iter().chain([1.98e-4, -1.98e-4, -1e-2]) {
            assert!(cusped(a).check_simple().is_ok(), "{a}");
            assert!(backward(&cusped(a)).check_simple().is_ok(), "{a}");
        }
        for a in [2.02e-4, 1e-3, 1e-2] {
            assert!(cusped(a).check_simple().is_err(), "{a}");
            assert!(backward(&cusped(a)).check_simple().is_err(), "{a}");
        }
    }

    #[test]
    fn edges_that_run_along_each_other_from_their_corner_to_an_end_are_no_cusp() {
        let p = Vec2::new;
        // A triangle less than the tolerance high: each side runs along another.
        let flat = Region::polygon(&[p(0.0, 0.0), p(10.0, 0.0), p(5.0, 5e-8)]);
        assert!(flat.check_simple().is_err());
        // A spike as thin on a square.
        let spike = Region::polygon(&[
            p(0.0, 0.0),
            p(4.0, 0.0),
            p(4.0, 4.0),
            p(9.0, 4.0),
            p(4.0, 4.0 + 5e-8),
            p(0.0, 4.0),
        ]);
        assert!(spike.check_simple().is_err());
    }

    #[test]
    fn a_meeting_beside_the_end_of_a_tangent_edge_is_the_one_there() {
        for a in HAIRS {
            let r = cusped(a);
            let (wall, round) = (&r.loops[0].segs[0].geom, &r.loops[0].segs[2].geom);
            let cusp = Vec2::new(-2.0, 4.0);
            // The cusp's edges, and the arc's end on the inside of a line that runs on past it.
            let long = Geom::Line {
                a: Vec2::new(-2.0, 9.0),
                b: Vec2::new(-2.0, 0.0),
            };
            // The circle's start, half a turn from where its angle starts.
            let Geom::Arc { c, r, .. } = *round else {
                unreachable!()
            };
            let circle = Geom::Arc {
                c,
                r,
                a0: PI - a,
                sweep: TAU,
            };
            for (g, h) in [(wall, round), (&long, round), (wall, &circle)] {
                for (s, t) in meetings(g, h) {
                    assert!(g.at(s).dist(cusp) <= tol::LINEAR, "{a}: {s}");
                    assert!(h.at(t).dist(cusp) <= tol::LINEAR, "{a}: {t}");
                }
                assert!(!meetings(g, h).is_empty());
            }
        }
    }

    #[test]
    fn a_cusp_is_offset_to_either_side() {
        let turn = 0.8f64.asin();
        let whole = 14.0 - 12.5 * turn;
        // Moved out by d all round, the boundary turning once: the strip along it and a disc.
        let grown = |d: f64| whole + (6.0 + 5.0 * turn) * d + PI * d * d;
        // Moved in, between x = d - 2 and the circle of radius 5 + d, from y = d up to where the
        // two meet, √(20 d) below the cusp's level.
        let shrunk = |d: f64| {
            let r = 5.0 + d;
            let strip = |u: f64| 0.5 * (u * (r * r - u * u).sqrt() + r * r * (u / r).asin());
            let (from, to) = ((20.0 * d).sqrt(), 4.0 - d);
            (5.0 - d) * (to - from) - (strip(to) - strip(from))
        };
        let near = |r: &Region, want: f64| assert!((area(r) - want).abs() < 2e-5, "{want}");
        for a in HAIRS {
            let r = cusped(a);
            for d in [0.01, 0.1, 0.3] {
                near(&r.offset(d).unwrap(), grown(d));
                near(&r.offset(-d).unwrap(), shrunk(d));
                // The same as a hole in a plate, which grows into it.
                let mut plate = rect(-8.0, -6.0, 8.0, 10.0, "p");
                plate.loops.extend(backward(&r).loops);
                let side = 16.0f64;
                let out = side * side + 4.0 * side * d + PI * d * d;
                near(&plate.offset(d).unwrap(), out - shrunk(d));
                let within = side - 2.0 * d;
                near(&plate.offset(-d).unwrap(), within * within - grown(d));
            }
        }
    }

    #[test]
    fn a_cusp_is_rounded() {
        // The circle of radius q that touches the line and the big one from outside has its center
        // √(20 q) below the cusp's level. It takes off what the two centers, the cusp and the point
        // it touches the line at hold between them, less both circles' sectors there.
        for a in HAIRS {
            for q in [0.001, 0.01, 0.1, 0.3] {
                for backwards in [false, true] {
                    let r = cusped(a);
                    let mut r = if backwards { backward(&r) } else { r };
                    let before = area(&r).abs();
                    assert_eq!(r.fillet("wall", "round", q).unwrap(), 1);
                    let down = (20.0 * q).sqrt();
                    let turn = down.atan2(5.0 - q);
                    let taken = (5.0 + q) / 2.0 * down - (25.0 * turn + q * q * (PI - turn)) / 2.0;
                    let got = before - area(&r).abs();
                    assert!((got - taken).abs() < 1e-5, "{a} {q}: {got} vs {taken}");
                    assert!(r.check_simple().is_ok(), "{a} {q}");
                }
            }
        }
    }
}
