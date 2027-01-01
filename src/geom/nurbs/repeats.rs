//! A spline wall swept by a screw is one short piece repeated: its `u` runs over pieces of equal
//! length, and the net of each is the first one's carried along the screw by the pieces before it
//! (see `sweep::helix`). So what is worked out on one turn of the wall holds on every other, moved.
//!
//! A point's nearest point lies within about a turn of the point's own height along the axis, so
//! projection searches one turn of the wall, the point carried back to it, and carries the answer
//! forward ([`Repeats::turn_of`]). Its cost does not grow with the turns.

use std::f64::consts::TAU;

use super::{NurbsSurface, Steady};
use crate::{
    math::{Point3, Vec2},
    sweep::SCREW_FIT,
};

/// A wall's equal pieces, and the stretch of them a projection searches.
#[derive(Debug)]
pub(crate) struct Repeats {
    /// How many pieces the wall's `u` runs over, and the length of each.
    pub pieces: usize,
    pub step: f64,
    /// The screw that carries the wall at one `u` to the wall further on.
    pub motion: Steady,
    /// The heights along the axis, from the motion's origin, that the wall's first row of control
    /// points lies between.
    rows: (f64, f64),
    /// The wall's first `taken` pieces, as a surface of its own with the wall's parameters.
    first: NurbsSurface,
    taken: usize,
    /// The start and end of the wall's `u`.
    u: (f64, f64),
}

impl Repeats {
    /// How `s` repeats, where it is a wall swept by a screw whose pieces are copies of the first
    /// to within the fit every such wall is built to, and runs for at least twice the pieces one
    /// projection searches; `None` for any other surface.
    pub(super) fn of(s: &NurbsSurface) -> Option<Repeats> {
        let motion = s.swept()?.motion;
        let whole = motion.turn.abs() * motion.rise.abs();
        if !(whole > 0.0 && whole.is_finite()) || s.u_period.is_some() {
            return None;
        }
        let p = s.bu.degree;
        let (u0, u1) = s.bu.domain();
        let pieces = (s.bu.n - 1) / p;
        let step = (u1 - u0) / pieces as f64;
        if s.bu.n != pieces * p + 1 || step.is_nan() || step <= 0.0 {
            return None;
        }
        // Each piece ends at a knot of the full multiplicity, and no other knot lies inside one.
        let knots = &s.bu.knots;
        let even = (0..=pieces).all(|k| {
            let at = u0 + step * k as f64;
            let run = &knots[1 + k * p..1 + (k + 1) * p];
            run.iter()
                .all(|t| *t == run[0] && (t - at).abs() <= 1e-12 * (u1 - u0))
        });
        if !even || knots[0] != knots[1] || knots[knots.len() - 1] != knots[knots.len() - 2] {
            return None;
        }
        let heights = s.ctrl[..s.bv.n]
            .iter()
            .map(|&q| (q - motion.origin).dot(motion.axis));
        let rows = heights.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), h| {
            (a.min(h), b.max(h))
        });
        // The stretch `turn_of` asks for, and a piece more, as the stretch starts inside one.
        let reach = TAU / motion.turn.abs() + (rows.1 - rows.0) / motion.rise.abs();
        let taken = (reach * (1.0 + 1e-9) / step).ceil() + 1.0;
        if taken.is_nan() || 2.0 * taken > pieces as f64 {
            return None;
        }
        let taken = taken as usize;
        // Both are spline pieces with the same basis and positive weights, so one is as near the
        // other, moved, as their control points are.
        let nv = s.bv.n;
        let row = p * nv;
        let copied = (1..pieces).all(|k| {
            let pose = motion.pose(step * k as f64);
            (0..row + nv).all(|i| {
                let j = k * row + i;
                pose.point(s.ctrl[i]).dist(s.ctrl[j]) <= SCREW_FIT
                    && (s.weights.as_ref()).is_none_or(|w| w[i] == w[j] && w[i] > 0.0)
            })
        });
        if !copied {
            return None;
        }
        let n = taken * p + 1;
        let mut knots = knots[..n + p].to_vec();
        knots.push(knots[n + p - 1]);
        let first = NurbsSurface::new(
            (p, s.bv.degree),
            (knots, s.bv.knots.clone()),
            (n, nv),
            s.ctrl[..n * nv].to_vec(),
            s.weights().map(|w| w[..n * nv].to_vec()),
        )
        .ok()?;
        (first.u_period.is_none() && first.v_period == s.v_period).then_some(Repeats {
            pieces,
            step,
            motion,
            rows,
            first,
            taken,
            u: (u0, u1),
        })
    }

    /// The stretch of the wall that holds the point nearest `p`: the wall's first pieces, `p`
    /// carried back beside them, and how much the stretch's `u` is to be raised by.
    ///
    /// Let a point of the wall's first row, at height `h` along the axis, be carried through `u`
    /// to `h + r·u`, and let `T` be the `u` of a whole turn. Carried a whole turn on or back it
    /// keeps its distance from the axis and its angle about it, and so its distance from `p` but
    /// for the part along the axis. Where that part is more than half the rise of a turn, the
    /// point a turn nearer `p`'s height is nearer `p`. So the nearest point on its path is at
    /// most that far from `p` along the axis, `|h + r·u − z| ≤ |r|·T/2`, or within a turn of an
    /// end of the wall, where the path has no point a turn nearer. Over every `h` of the first row
    /// the two hold all such `u` between the ends below, never more than `T` and the spread of
    /// the heights over `|r|` apart.
    pub(super) fn turn_of(&self, p: Point3) -> (&NurbsSurface, Point3, f64) {
        let m = &self.motion;
        let (u0, u1) = self.u;
        let turn = TAU / m.turn.abs();
        let z = (p - m.origin).dot(m.axis);
        let middle = u0 + (z - 0.5 * (self.rows.0 + self.rows.1)) / m.rise;
        let half = 0.5 * (turn + (self.rows.1 - self.rows.0) / m.rise.abs());
        let from = (middle - half).min(u1 - turn).max(u0);
        let last = (self.pieces - self.taken) as f64;
        let k = ((from - u0) / self.step).floor().clamp(0.0, last);
        let by = self.step * k;
        (&self.first, m.pose(-by).point(p), by)
    }

    /// `uv` on the first pieces, raised by `by`, on the wall.
    pub(super) fn raised(&self, uv: Vec2, by: f64) -> Vec2 {
        Vec2::new((uv.x + by).clamp(self.u.0, self.u.1), uv.y)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        geom::{Circle, Curve, Line},
        loft::rail::Rail,
        math::{Frame, Transform, Vec3},
        sweep::{Helix, screw_sheet},
        tol,
    };

    fn sheet(curve: &Curve, range: (f64, f64), screw: &Helix, turns: f64) -> NurbsSurface {
        let rail = Rail::of_curve(curve, range.0, range.1).unwrap();
        screw_sheet(&rail, screw, TAU * turns).unwrap()
    }

    /// A disc's rim beside the axis, and a line that leans along it, each screwed up and down it,
    /// either way round.
    fn walls() -> Vec<NurbsSurface> {
        let rim = Curve::Circle(Circle {
            frame: Frame::new(Vec3::X * 1.5, Vec3::Z, Vec3::X).unwrap(),
            radius: 0.5,
        });
        let (a, b) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(1.6, 0.1, 0.4));
        let line = Curve::Line(Line {
            origin: a,
            dir: (b - a).unit().unwrap(),
        });
        let mut out = Vec::new();
        for (pitch, sign) in [(0.6, 1.0), (-0.6, 1.0), (0.3, -1.0)] {
            let screw = Helix {
                origin: Vec3::ZERO,
                axis: Vec3::Z,
                rise: pitch / TAU,
                sign,
            };
            out.push(sheet(&rim, (0.0, TAU), &screw, 12.0));
            out.push(sheet(&line, (0.0, a.dist(b)), &screw, 9.5));
        }
        out
    }

    /// Projection on one turn against projection on the whole spline, with the record of the
    /// sweep dropped: each is within `LINEAR` of the nearest distance, so the two distances are
    /// within twice that, and where the nearest point is not one of two as near, they give the
    /// same point. The points asked about stand all round the wall, past both its ends, on its
    /// axis, on it, and midway between two of its turns, which are then equally near.
    #[test]
    fn a_wall_of_many_turns_projects_as_its_whole_spline() {
        let tilt = Transform::rotation(Vec3::new(1.0, 2.0, 0.0), Vec3::new(0.6, 0.0, 0.8), 1.1);
        let (mut same, mut asked) = (0, 0);
        for (w, s) in walls().iter().enumerate() {
            let s = if w % 2 == 0 {
                s.transformed(&tilt)
            } else {
                s.clone()
            };
            let whole = s.with_control_points(s.control_points().to_vec()).unwrap();
            let wall = s.repeats().expect("a wall of many turns");
            assert!(whole.repeats().is_none());
            let ((u0, u1), (v0, v1)) = s.domain();
            let m = &wall.motion;
            let rise = m.rise * (u1 - u0);
            let side = m.axis.any_perpendicular();
            let mut points = Vec::new();
            for k in 0..240 {
                let h = |base: f64| (k as f64 * base).fract();
                let (a, b, c) = (
                    h(0.618_033_988_75),
                    h(0.414_213_562_37),
                    h(0.732_050_807_57),
                );
                // All round, from a quarter of its length short of it to as far past it.
                let at = m.origin + m.axis * (rise * (1.5 * a - 0.25)) + side * (3.0 * b);
                points.push(Transform::rotation(m.origin, m.axis, TAU * c).point(at));
                if k % 8 == 0 {
                    points.push(m.origin + m.axis * (rise * (1.5 * a - 0.25)));
                    let (u, v) = (u0 + (u1 - u0) * a, v0 + (v1 - v0) * b);
                    let on = s.eval(u, v);
                    points.push(on);
                    points.push(on + m.axis * (0.5 * m.rise * TAU / m.turn.abs()));
                }
            }
            for (k, end) in [u0, u1].into_iter().enumerate() {
                let on = s.eval(end, 0.3 * v0 + 0.7 * v1);
                let out = if k == 0 { -m.rise } else { m.rise };
                points.extend([1e-9, 1e-4, 0.05].map(|d| on + m.axis * (d * out.signum())));
            }
            for p in points {
                let (one, all) = (s.project(p), whole.project(p));
                let (x, y) = (s.eval(one.x, one.y), whole.eval(all.x, all.y));
                let (dx, dy) = (x.dist(p), y.dist(p));
                assert!(
                    (dx - dy).abs() <= 2.0 * tol::LINEAR,
                    "{w}: {p:?}: {dx} {dy}"
                );
                asked += 1;
                same += usize::from(x.dist(y) <= 1e-5);
                // Near the wall a hint's foot is checked on one turn as on all of them.
                let hint = Vec2::new(one.x, 0.5 * (v0 + v1));
                let near = s.project_nearest(p, hint);
                let near = s.eval(near.x, near.y).dist(p);
                assert!(
                    (near - dy).abs() <= 2.0 * tol::LINEAR,
                    "{w}: {p:?}: {near} {dy}"
                );
                assert_eq!(
                    s.point_within(p, 0.0437).is_some(),
                    whole.point_within(p, 0.0437).is_some()
                );
            }
        }
        // Points on the axis have a nearest point on a helix's every turn or few apart.
        assert!(same * 10 >= asked * 7, "{same} of {asked}");
    }

    /// A wall of a few turns, one turned without rising, and one whose points were moved are
    /// searched whole.
    #[test]
    fn only_a_wall_as_screwed_repeats() {
        let walls = walls();
        let s = &walls[0];
        let mut moved = s.control_points().to_vec();
        moved[200] += Vec3::X * 1e-3;
        assert!(s.with_control_points(moved).unwrap().repeats().is_none());
        let line = Curve::Line(Line {
            origin: Vec3::X,
            dir: Vec3::Y,
        });
        for (rise, turns) in [(0.1, 1.0), (0.0, 0.9)] {
            let screw = Helix {
                origin: Vec3::ZERO,
                axis: Vec3::Z,
                rise,
                sign: 1.0,
            };
            let few = sheet(&line, (0.0, 1.0), &screw, turns);
            assert!(few.swept().is_some() && few.repeats().is_none());
        }
        // The pieces searched are a turn's and two more at most, however many there are.
        let wall = s.repeats().unwrap();
        assert!((wall.taken as f64 - 2.0) * wall.step <= TAU / wall.motion.turn.abs() + 1e-9);
        assert!(wall.pieces > 11 * (wall.taken - 2));
    }
}
