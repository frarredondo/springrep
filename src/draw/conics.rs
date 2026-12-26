//! Where strokes along lines, circles and ellipses cross in the drawing, in closed form. Seen along
//! the view a circle or an ellipse is an ellipse, or a segment where it is seen edge on.

use std::f64::consts::{PI, TAU};

use super::{Stroke, StrokeCurve, rational::quarters};
use crate::{
    geom::{Curve, bernstein::bernstein_roots},
    math::{Frame, Point3, Vec2, Vec3},
    tol,
};

/// The width of an ellipse, as a part of its length, below which it is a segment as far as rounding
/// tells.
const EDGE_ON: f64 = 1e-12;

/// A stroke along a line, a circle or an ellipse as the drawing shows it.
pub(super) struct Shape {
    origin: Point3,
    form: Form,
    lo: f64,
    hi: f64,
}

#[derive(Clone, Copy)]
enum Form {
    /// `origin + along·t`.
    Line { along: Vec2 },
    /// `origin + x·cos t + y·sin t`.
    Conic(Conic),
}

#[derive(Clone, Copy)]
struct Conic {
    x: Vec2,
    y: Vec2,
}

/// A place where a conic crosses or touches another shape: the conic's angle there, and the place
/// from the other's origin.
struct Meeting {
    angle: f64,
    place: Vec2,
}

impl Conic {
    fn at(self, angle: f64) -> Vec2 {
        self.x * angle.cos() + self.y * angle.sin()
    }

    /// Half its length, or up to √2 times that.
    fn length(self) -> f64 {
        self.x.norm().hypot(self.y.norm())
    }

    /// Its width as a part of its length, to within a factor of two.
    fn roundness(self) -> f64 {
        self.x.cross(self.y).abs() / (self.x.dot(self.x) + self.y.dot(self.y))
    }

    /// The rate of its point at `angle` with the angle.
    fn rate(self, angle: f64) -> Vec2 {
        self.y * angle.cos() - self.x * angle.sin()
    }

    /// The angle at which it reaches farthest along `way`, and how far.
    fn farthest(self, way: Vec2) -> (f64, f64) {
        let (a, b) = (self.x.dot(way), self.y.dot(way));
        (b.atan2(a), a.hypot(b))
    }

    /// The coordinates of `q`, from its center, in which it is the unit circle.
    fn on_unit_circle(self, q: Vec2) -> Vec2 {
        Vec2::new(q.cross(self.y), self.x.cross(q)) / self.x.cross(self.y)
    }

    /// The angle of its point at `q` from its center.
    fn angle_of(self, q: Vec2) -> f64 {
        let at = self.on_unit_circle(q);
        at.y.atan2(at.x)
    }
}

impl Shape {
    /// The shape of `s` in the drawing along `view`; `None` where it runs along another curve.
    pub(super) fn of(s: &Stroke, view: &Frame) -> Option<Self> {
        let flat = |v: Vec3| Vec2::new(v.dot(view.x), v.dot(view.y));
        let conic = |frame: &Frame, major: f64, minor: f64| {
            let [x, y] = [frame.x * major, frame.y * minor].map(flat);
            (frame.origin, Form::Conic(Conic { x, y }))
        };
        let (origin, form) = match &s.curve {
            StrokeCurve::Kernel(Curve::Line(l)) => (l.origin, Form::Line { along: flat(l.dir) }),
            StrokeCurve::Kernel(Curve::Circle(c)) => conic(&c.frame, c.radius, c.radius),
            StrokeCurve::Kernel(Curve::Ellipse(e)) => conic(&e.frame, e.major, e.minor),
            _ => return None,
        };
        Some(Self {
            origin,
            form,
            lo: s.t0.min(s.t1),
            hi: s.t0.max(s.t1),
        })
    }

    /// Adds to `out` the parameters where `other` crosses or touches it, within the ranges of both.
    /// Adds none and returns `false` where rounding leaves too little of the two to tell.
    ///
    /// Curves touch where they pass each other within the tolerance. Two crossings that no more
    /// than `near` lies between, or that tolerance, are one touch: an end of the other between
    /// them is as near.
    pub(super) fn crossings(
        &self,
        other: &Self,
        view: &Frame,
        near: f64,
        out: &mut Vec<f64>,
    ) -> bool {
        if self.is_end_on() || other.is_end_on() {
            return true;
        }
        let between = self.origin - other.origin;
        let from = Vec2::new(between.dot(view.x), between.dot(view.y));
        match (self.form, other.form) {
            (Form::Line { along: a }, Form::Line { along: b }) => {
                let den = a.cross(b);
                // How far each leans off the other's direction over the whole of its range.
                let lean = [(self, b), (other, a)]
                    .map(|(line, way)| den.abs() * (line.hi - line.lo) / way.norm());
                let (t, u) = (b.cross(from) / den, a.cross(from) / den);
                let met = lean.iter().all(|&l| l > near.min(tol::LINEAR))
                    && self.holds(a, t)
                    && other.holds(b, u);
                out.extend(met.then_some(t));
            }
            (Form::Line { along }, Form::Conic(conic)) => {
                let ts = other
                    .on_straight(conic, -from, along, near)
                    .map(|m| m.place.dot(along) / along.dot(along));
                out.extend(ts.filter(|&t| self.holds(along, t)));
            }
            (Form::Conic(conic), Form::Line { along }) => {
                let on = |m: &Meeting| other.holds(along, m.place.dot(along) / along.dot(along));
                let met = self.on_straight(conic, from, along, near).filter(on);
                out.extend(met.map(|m| m.angle));
            }
            (Form::Conic(a), Form::Conic(b)) => {
                return self.conics_cross(a, other, b, from, near, out);
            }
        }
        true
    }

    fn conics_cross(
        &self,
        a: Conic,
        other: &Self,
        b: Conic,
        from: Vec2,
        near: f64,
        out: &mut Vec<f64>,
    ) -> bool {
        if b.roundness() <= EDGE_ON {
            let along = if b.x.dot(b.x) >= b.y.dot(b.y) {
                b.x
            } else {
                b.y
            };
            let (farthest, reach) = b.farthest(along);
            let slack = tol::LINEAR * along.norm();
            let on = |met: &Meeting| {
                let at = met.place.dot(along);
                let off = (at / reach).clamp(-1.0, 1.0).acos();
                // The half of it nearer the viewer and the one behind both pass there.
                let halves = [farthest - off, farthest + off];
                at.abs() <= reach + slack && halves.iter().any(|&t| other.angle(t).is_some())
            };
            let met = self.on_straight(a, from, along, near).filter(on);
            out.extend(met.map(|m| m.angle));
            return true;
        }
        // Either can be the one in whose coordinates the two are compared. A large one in those of
        // a small or a thin one is so far away there that rounding hides where they cross.
        let [on_other, on_self] = [OnRound::new(a, from, b), OnRound::new(b, -from, a)];
        let rounding = [&on_other, &on_self].map(OnRound::rounding);
        let most = tol::LINEAR.max(64.0 * f64::EPSILON * a.length().max(b.length()));
        match least_rounded(rounding, most) {
            Some(0) => {
                let met = on_other.meetings((self.lo, self.hi), near);
                out.extend(met.filter(|m| other.angle(m[1]).is_some()).map(|m| m[0]));
            }
            Some(_) => {
                let met = on_self.meetings((other.lo, other.hi), near);
                out.extend(met.filter_map(|m| self.angle(m[1])));
            }
            None => return false,
        }
        true
    }

    /// Where it, along `conic`, meets the straight line along `along` with its center at `from`
    /// from a point of the line.
    fn on_straight(
        &self,
        conic: Conic,
        from: Vec2,
        along: Vec2,
        near: f64,
    ) -> impl Iterator<Item = Meeting> {
        let across = along.perp() / along.norm();
        let (farthest, reach) = conic.farthest(across);
        let off_center = from.dot(across);
        let past = reach - off_center.abs();
        let touch = (past.abs() <= 2.0 * tol::LINEAR)
            .then_some(farthest + if off_center > 0.0 { PI } else { 0.0 })
            .and_then(|angle| self.angle(angle));
        let turn = (-off_center / reach).acos();
        let crossed = [farthest - turn, farthest + turn].map(|angle| {
            let t = self.angle(angle).filter(|_| past > near.min(tol::LINEAR))?;
            // On a large circle an angle near its range is finer than the turns it comes from.
            let off = |t: f64| off_center + conic.at(t).dot(across);
            let next = (t - off(t) / conic.rate(t).dot(across)).clamp(self.lo, self.hi);
            Some(if off(next).abs() < off(t).abs() {
                next
            } else {
                t
            })
        });
        let angles = [touch, crossed[0], crossed[1]].into_iter().flatten();
        angles.map(move |angle| Meeting {
            angle,
            place: from + conic.at(angle),
        })
    }

    /// Whether it is a line that is no more than a point of the drawing.
    fn is_end_on(&self) -> bool {
        matches!(self.form, Form::Line { along }
            if along.norm() * (self.hi - self.lo) <= tol::LINEAR)
    }

    /// Whether the line's range holds `t`, or its end is within the tolerance of there.
    fn holds(&self, along: Vec2, t: f64) -> bool {
        let slack = tol::param(along.norm());
        t >= self.lo - slack && t <= self.hi + slack
    }

    /// The parameter of the conic's range at `angle`.
    fn angle(&self, angle: f64) -> Option<f64> {
        let t = self.lo + (angle - self.lo).rem_euclid(TAU);
        (t <= self.hi).then_some(t)
    }
}

/// Which of two ways to compare two conics is rounded less, if by no more than `most`. In the
/// coordinates of one seen edge on nothing has a place, and `rounding` is not a number.
fn least_rounded(rounding: [f64; 2], most: f64) -> Option<usize> {
    // The lesser of a number and what is not one is the number.
    if rounding[0] <= most.min(rounding[1]) {
        Some(0)
    } else {
        (rounding[1] <= most).then_some(1)
    }
}

/// A conic in the coordinates in which another, `round`, is the unit circle. With `q` its point at
/// an angle, it is inside, on or outside `round` as `f = q·q − 1` is below, at or above zero.
struct OnRound {
    conic: Conic,
    from: Vec2,
    round: Conic,
    center: Vec2,
    x: Vec2,
    y: Vec2,
}

impl OnRound {
    /// `conic`, its center at `from` from that of `round`.
    fn new(conic: Conic, from: Vec2, round: Conic) -> Self {
        let [center, x, y] = [from, conic.x, conic.y].map(|q| round.on_unit_circle(q));
        Self {
            conic,
            from,
            round,
            center,
            x,
            y,
        }
    }

    /// How far apart rounding may show the two where they meet.
    fn rounding(&self) -> f64 {
        let long = self.round.length();
        let reach = self.from.norm().hypot(self.conic.length());
        let size = self.center.norm().hypot(self.x.norm().hypot(self.y.norm()));
        // `q` is rounded by the first two factors, `f` by `q` times that, and at the ends of a thin
        // `round` one unit of `f` is as much as half its length.
        let q = f64::EPSILON * long * reach / self.round.x.cross(self.round.y).abs();
        q * size * long
    }

    /// Where it meets `round` at angles from `lo` to `hi`: its own angle and that of `round`.
    fn meetings(self, (lo, hi): (f64, f64), near: f64) -> impl Iterator<Item = [f64; 2]> {
        let touch = near.min(tol::LINEAR);
        // No farther than the tolerance from `round`, `f` is no farther from zero than this.
        let clear =
            8.0 * tol::LINEAR * self.round.length() / self.round.x.cross(self.round.y).abs();
        let arcs = quarters(hi - lo);
        let turn = |k: usize| lo + (hi - lo) * k as f64 / arcs as f64;
        let (mut crossings, mut turns) = (Roots::default(), Roots::default());
        for k in 0..arcs {
            let arc = (turn(k), turn(k + 1));
            let (quartic, size) = self.quartic(arc);
            let far = |sign: f64| quartic.iter().all(|c| sign * c > clear);
            // All along the arc the two are apart.
            if far(1.0) || far(-1.0) {
                crossings.last = 0.0;
                turns.last = 0.0;
                continue;
            }
            let most = quartic.iter().fold(0.0, |most: f64, c| most.max(c.abs()));
            // Halved more often than this, rounding is all that is left of a double root.
            let depth = (0.5 * (most / (f64::EPSILON * size)).log2()).clamp(0.0, 26.0) as u32;
            crossings.add(&quartic, arc, depth);
            let slopes: [f64; 4] = std::array::from_fn(|i| quartic[i + 1] - quartic[i]);
            turns.add(&slopes, arc, depth);
        }
        crossings.at.retain(|&t| {
            // A parabola with these rates goes `slope² / 2·bend` past zero beside its root.
            let [_, slope, bend] = self.distance(t);
            slope * slope > 2.0 * bend.abs() * touch
        });
        // Twice the tolerance, so that no pass is too deep for a touch and too shallow for two
        // crossings by rounding. One that leaves the other so slowly runs along it instead.
        turns.at.retain(|&t| {
            let [off, _, bend] = self.distance(t);
            off.abs() <= 2.0 * tol::LINEAR && bend.abs() > 4.0 * tol::LINEAR
        });
        let crossed = crossings.at.into_iter().map(|t| (t, true));
        let all = crossed.chain(turns.at.into_iter().map(|t| (t, false)));
        all.map(move |(t, crosses)| {
            let on_round = self.round.angle_of(self.from + self.conic.at(t));
            if !crosses {
                return [t, on_round];
            }
            let [t, on_round] = self.settle([t, on_round]);
            [t.clamp(lo, hi), on_round]
        })
    }

    /// The angles of a crossing, of its own and of `round`, closer than the coordinates of `round`
    /// tell them: by Newton's method for one place on both.
    fn settle(&self, mut angles: [f64; 2]) -> [f64; 2] {
        let gap = |[t, u]: [f64; 2]| self.from + self.conic.at(t) - self.round.at(u);
        let mut apart = gap(angles);
        for _ in 0..4 {
            let rates = [self.conic.rate(angles[0]), self.round.rate(angles[1])];
            let steps = [rates[1], rates[0]].map(|r| r.cross(apart) / rates[0].cross(rates[1]));
            let next = [angles[0] + steps[0], angles[1] + steps[1]];
            let closer = gap(next);
            // Neither rounding nor curves that run along each other may lead it away.
            if closer.dot(closer) < apart.dot(apart) {
                (angles, apart) = (next, closer);
            } else {
                break;
            }
        }
        angles
    }

    /// The Bernstein coefficients of `w²·f` over an arc of at most a quarter turn, along which
    /// `w·q` and `w` are quadratics (L. Piegl and W. Tiller, *The NURBS Book*, 2nd ed., 1997,
    /// §7.3), and the size of what they are summed from.
    fn quartic(&self, (a, z): (f64, f64)) -> ([f64; 5], f64) {
        let net = [(a, 1.0), (a.midpoint(z), (0.5 * (z - a)).cos()), (z, 1.0)]
            .map(|(t, w)| (self.center * w + self.x * t.cos() + self.y * t.sin(), w));
        let term = |i: usize, j: usize| net[i].0.dot(net[j].0) - net[i].1 * net[j].1;
        let quartic = [
            term(0, 0),
            term(0, 1),
            (term(0, 2) + 2.0 * term(1, 1)) / 3.0,
            term(1, 2),
            term(2, 2),
        ];
        let size = net.map(|(q, w)| q.dot(q) + w * w);
        (quartic, size.into_iter().fold(0.0, f64::max))
    }

    /// How far outside `round` its point at `t` is, for one close to it, and the first and second
    /// rates of that.
    fn distance(&self, t: f64) -> [f64; 3] {
        let (sin, cos) = t.sin_cos();
        let q = self.center + self.x * cos + self.y * sin;
        let (rate, bend) = (self.y * cos - self.x * sin, self.x * -cos - self.y * sin);
        let gradient = (self.round.x.perp() * q.y - self.round.y.perp() * q.x) * 2.0;
        let steepness = gradient.norm() / self.round.x.cross(self.round.y).abs();
        [
            q.dot(q) - 1.0,
            2.0 * q.dot(rate),
            2.0 * (rate.dot(rate) + q.dot(bend)),
        ]
        .map(|f| f / steepness)
    }
}

/// The roots of a function from its Bernstein coefficients over one arc after another.
#[derive(Default)]
struct Roots {
    at: Vec<f64>,
    /// The function's sign at the end of the last arc: any value of that sign.
    last: f64,
}

impl Roots {
    fn add(&mut self, net: &[f64], (a, z): (f64, f64), depth: u32) {
        // A root where two arcs join is an end of both, which neither reports.
        let first = net.iter().find(|&&c| c != 0.0);
        if first.is_some_and(|c| c * self.last < 0.0) {
            self.at.push(a);
        }
        self.last = *net.iter().rfind(|&&c| c != 0.0).unwrap_or(&0.0);
        let found = self.at.len();
        bernstein_roots(net, 0.0, 1.0, depth, &mut self.at);
        let (middle, tan) = (a.midpoint(z), (0.25 * (z - a)).tan());
        for s in &mut self.at[found..] {
            *s = middle + 2.0 * ((2.0 * *s - 1.0) * tan).atan();
        }
    }
}

#[cfg(test)]
mod tests {
    use std::f64::consts::FRAC_PI_2;

    use super::*;

    const X: Vec2 = Vec2::new(1.0, 0.0);
    const Y: Vec2 = Vec2::new(0.0, 1.0);

    fn conic(center: Vec2, x: Vec2, y: Vec2) -> Shape {
        Shape {
            origin: Point3::new(center.x, center.y, 0.0),
            form: Form::Conic(Conic { x, y }),
            lo: 0.0,
            hi: TAU,
        }
    }

    /// Its ends lie at (3/5, 4/5) of its radius from its center.
    fn circle(x: f64, y: f64, radius: f64) -> Shape {
        let way = Vec2::new(0.6, 0.8) * radius;
        conic(Vec2::new(x, y), way, way.perp())
    }

    fn line(from: Vec2, to: Vec2) -> Shape {
        Shape {
            origin: Point3::new(from.x, from.y, 0.0),
            form: Form::Line { along: to - from },
            lo: 0.0,
            hi: 1.0,
        }
    }

    fn at(shape: &Shape, t: f64) -> Vec2 {
        let origin = Vec2::new(shape.origin.x, shape.origin.y);
        origin
            + match shape.form {
                Form::Line { along } => along * t,
                Form::Conic(conic) => conic.at(t),
            }
    }

    fn crossings(a: &Shape, b: &Shape) -> Vec<f64> {
        let mut ts = Vec::new();
        assert!(a.crossings(b, &Frame::WORLD, 1e-9, &mut ts));
        ts
    }

    fn found(a: &Shape, b: &Shape) -> Vec<Vec2> {
        crossings(a, b).into_iter().map(|t| at(a, t)).collect()
    }

    /// Checks that the two cross at `expected` and nowhere else, found from either.
    #[track_caller]
    fn assert_cross(a: &Shape, b: &Shape, expected: &[Vec2], within: f64) {
        for places in [found(a, b), found(b, a)] {
            assert_eq!(places.len(), expected.len(), "{places:?}, not {expected:?}");
            for e in expected {
                let off = places.iter().map(|p| p.dist(*e)).fold(f64::MAX, f64::min);
                assert!(off <= within, "{places:?}, not {e:?}: {off} off");
            }
        }
    }

    #[test]
    fn a_line_crosses_an_ellipse_where_its_equation_says() {
        // x² / 25 + y² / 9 = 1 at y = 9/5.
        let oval = conic(Vec2::ZERO, X * 5.0, Y * 3.0);
        let [left, right] = [-4.0, 4.0].map(|x| Vec2::new(x, 1.8));
        let through = line(Vec2::new(-9.0, 1.8), Vec2::new(9.0, 1.8));
        assert_cross(&oval, &through, &[left, right], 1e-14);
        let half_way = line(Vec2::new(0.0, 1.8), Vec2::new(9.0, 1.8));
        assert_cross(&oval, &half_way, &[right], 1e-14);
        let inside = line(Vec2::new(-1.0, 1.8), Vec2::new(1.0, 1.8));
        assert_cross(&oval, &inside, &[], 0.0);
        let above = line(Vec2::new(-9.0, 3.1), Vec2::new(9.0, 3.1));
        assert_cross(&oval, &above, &[], 0.0);
        let upper = Shape { hi: PI, ..oval };
        let across = line(Vec2::new(0.0, -9.0), Vec2::new(0.0, 9.0));
        assert_cross(&upper, &across, &[Y * 3.0], 1e-14);
        assert_cross(&through, &across, &[Y * 1.8], 1e-14);
    }

    #[test]
    fn two_ellipses_cross_four_times_at_every_size_and_place() {
        // x² / 4 + y² = 1 and its mirror image in y = x cross where x² = y² = 4/5.
        let half = f64::sqrt(0.8);
        for size in [0.01, 1.0, 300.0, 1e5] {
            for away in [Vec2::ZERO, Vec2::new(3e3, -1e3) * size] {
                let wide = conic(away, X * (2.0 * size), Y * size);
                let tall = conic(away, X * size, Y * (2.0 * size));
                let corners = [(half, half), (-half, half), (-half, -half), (half, -half)];
                let expected = corners.map(|(x, y)| away + Vec2::new(x, y) * size);
                assert_cross(&wide, &tall, &expected, 1e-11 * size);
            }
        }
    }

    #[test]
    fn crossings_where_quarter_turns_join_are_found_once() {
        // Both circles pass (0, 5), a quarter turn round the first, and (3, -4) across the line
        // through their centers.
        let expected = [Y * 5.0, Vec2::new(3.0, -4.0)];
        let rim = conic(Vec2::ZERO, X * 5.0, Y * 5.0);
        assert_cross(&rim, &circle(3.0, 1.0, 5.0), &expected, 1e-14);
    }

    #[test]
    fn a_tiny_circle_crosses_a_huge_rim_twice() {
        // The tiny one's center is on the rim, inside a quarter turn of both.
        let out = Vec2::new(5.0, 12.0) / 13.0;
        for (huge, tiny) in [
            (1e3, 1e-6),
            (1e5, 0.1),
            (1e6, 1e-2),
            (1e6, 1e-4),
            (1e8, 1e-2),
        ] {
            let center = out * -huge;
            let rim = circle(center.x, center.y, huge);
            let part = 0.5 * tiny / huge;
            let across = out.perp() * (tiny * f64::sqrt((1.0 - part) * (1.0 + part)));
            let middle = out * (-part * tiny);
            // Places on the rim are rounded in proportion to its size.
            let within = 4.0 * f64::EPSILON * huge;
            let expected = [middle + across, middle - across];
            assert_cross(&rim, &circle(0.0, 0.0, tiny), &expected, within);
        }
    }

    #[test]
    fn discs_seen_nearly_edge_on_cross_on_both_rims_or_are_left_to_their_chords() {
        // Each lies along its own direction, 456 and 300 mm long to either side, and passes
        // through the other away from the middles of both.
        let [first, second] = [Vec2::new(5.0, 12.0) / 13.0, Vec2::new(4.0, -3.0) / 5.0];
        let between = first * 70.0 + second * 40.0;
        for (thin, thinner) in [(0.1, 0.01), (1.1e-3, 1.1e-4), (1e-4, 1e-5), (2e-6, 2e-7)] {
            let discs = [
                (Vec2::ZERO, first, 456.0, 456.0 * thin),
                (between, second, 300.0, 300.0 * thinner),
            ];
            let shapes = discs.map(|(center, way, long, wide)| {
                // Radii at right angles in space that lie nearly along each other in the drawing.
                let radius = |t: f64| way * (long * t.cos()) + way.perp() * (wide * t.sin());
                conic(center, radius(1.0), radius(1.0 + FRAC_PI_2))
            });
            // How far a place is from the rim, by the rim's equation along its own axes.
            let off = |place: Vec2, (center, way, long, wide): (Vec2, Vec2, f64, f64)| {
                let q = place - center;
                let (x, y) = (q.dot(way) / long, q.dot(way.perp()) / wide);
                (x * x + y * y - 1.0) / (2.0 * (x / long).hypot(y / wide))
            };
            for (one, other) in [(0, 1), (1, 0)] {
                let mut ts = Vec::new();
                if !shapes[one].crossings(&shapes[other], &Frame::WORLD, 1e-9, &mut ts) {
                    assert!(ts.is_empty() && thin < 1e-3, "{thin}");
                    continue;
                }
                assert_eq!(ts.len(), 4, "{thin}");
                for t in ts {
                    let off = discs.map(|disc| off(at(&shapes[one], t), disc));
                    assert!(off.iter().all(|o| o.abs() <= 1e-11), "{thin}: {off:?} mm");
                }
            }
        }
    }

    #[test]
    fn rims_about_one_center_do_not_cross() {
        for inner in [299.999, 100.0, 300.0] {
            assert_cross(&circle(1.0, 2.0, 300.0), &circle(1.0, 2.0, inner), &[], 0.0);
        }
    }

    #[test]
    fn circles_that_barely_overlap_cross_on_their_common_chord() {
        let (a, b): (f64, f64) = (300.0, 20.0);
        for over in [1e-2, 1e-4, 1e-6] {
            for (r, distance) in [(b, a + b - over), (-b, a - b + over)] {
                let x = 0.5 * (distance + (a - r) * (a + r) / distance);
                let y = f64::sqrt((a - x) * (a + x));
                let expected = [Vec2::new(x, y), Vec2::new(x, -y)];
                // The gap between them grows with the square of the distance along them.
                let within = 1e-10 / y;
                let small = circle(distance, 0.0, b);
                assert_cross(&circle(0.0, 0.0, a), &small, &expected, within);
            }
        }
    }

    #[test]
    fn holes_through_parallel_planes_seen_at_a_slant_cross_twice_touch_once_or_not_at_all() {
        // Along the view the plane 12 above shifts by (3, 4), so that both holes are circles in
        // the lower one, the second about `x`, `y`.
        let view = Frame::from_axis(Point3::ZERO, Vec3::new(3.0, 4.0, 12.0)).unwrap();
        let hole = |center: Point3, radius: f64, (lo, hi): (f64, f64)| {
            let [x, y] = [Vec3::X, Vec3::Y].map(|v| {
                let v = v * radius;
                Vec2::new(v.dot(view.x), v.dot(view.y))
            });
            Shape {
                origin: center,
                form: Form::Conic(Conic { x, y }),
                lo,
                hi,
            }
        };
        let corner = f64::atan2(4.0, 3.0);
        let (all, upper, lower) = ((0.0, TAU), (0.0, PI), (PI, TAU));
        for (x, y, radius, range, expected) in [
            (6.0, 0.0, 5.0, all, vec![corner, TAU - corner]),
            (6.0, 0.0, 5.0, upper, vec![corner]),
            (6.0, 0.0, 5.0, lower, vec![TAU - corner]),
            (6.0, 8.0, 5.0, all, vec![corner]),
            (1.8, 2.4, 2.0, all, vec![corner]),
            (6.6, 8.8, 5.0, all, vec![]),
            (1.0, 0.0, 2.0, all, vec![]),
            (0.0, 0.0, 5.0, all, vec![]),
        ] {
            let below = hole(Point3::ZERO, 5.0, range);
            let above = hole(Point3::new(x + 3.0, y + 4.0, 12.0), radius, all);
            let (mut ts, mut back) = (Vec::new(), Vec::new());
            assert!(below.crossings(&above, &view, 1e-9, &mut ts));
            assert!(above.crossings(&below, &view, 1e-9, &mut back));
            ts.sort_by(f64::total_cmp);
            assert_eq!(ts.len(), expected.len(), "{x}, {y}: {ts:?}");
            assert_eq!(back.len(), expected.len(), "{x}, {y}: {back:?}");
            for (t, e) in ts.iter().zip(&expected) {
                assert!((t - e).abs() <= 1e-7, "{x}, {y}: {t}, not {e}");
            }
        }
    }

    #[test]
    fn curves_within_the_tolerance_of_each_other_touch_once() {
        let rim = circle(0.0, 0.0, 300.0);
        for gap in [-1e-10, 0.0, 1e-10, 5e-8] {
            let touch = [X * 300.0];
            assert_cross(&rim, &circle(320.0 + gap, 0.0, 20.0), &touch, 1e-6);
            assert_cross(&rim, &circle(280.0 - gap, 0.0, 20.0), &touch, 1e-6);
            let side = 300.0 + gap;
            let beside = line(Vec2::new(side, -400.0), Vec2::new(side, 400.0));
            assert_cross(&rim, &beside, &touch, 1e-6);
        }
        assert_cross(&rim, &circle(320.0 + 1e-5, 0.0, 20.0), &[], 0.0);
        assert_cross(&rim, &circle(280.0 - 1e-5, 0.0, 20.0), &[], 0.0);
    }

    #[test]
    fn a_disc_seen_edge_on_crosses_both_halves_of_what_it_passes() {
        let seen = conic(Vec2::new(1.8, 0.0), Y * 6.0, Vec2::ZERO);
        let oval = conic(Vec2::ZERO, X * 3.0, Y * 5.0);
        let ts = crossings(&oval, &seen);
        let expected = [Vec2::new(1.8, 4.0), Vec2::new(1.8, -4.0)];
        assert_eq!(ts.len(), 2);
        for e in expected {
            assert!(ts.iter().any(|&t| at(&oval, t).dist(e) <= 1e-14), "{ts:?}");
        }
        // Each crossing is on the half of the disc's rim that is nearer and on the one behind.
        let ts = crossings(&seen, &oval);
        assert_eq!(ts.len(), 4);
        for t in ts {
            assert!((at(&seen, t).y.abs() - 4.0).abs() <= 1e-14, "{t}");
        }
    }

    #[test]
    fn a_way_that_is_not_a_number_is_never_taken_whatever_its_sign() {
        // Which sign it has where a calculation yields it depends on the processor.
        let nan = f64::NAN.copysign(1.0);
        for none in [nan, -nan, f64::INFINITY] {
            assert_eq!(least_rounded([1e-9, none], 1e-7), Some(0), "{none}");
            assert_eq!(least_rounded([none, 1e-9], 1e-7), Some(1), "{none}");
            assert_eq!(least_rounded([none, none], 1e-7), None, "{none}");
        }
        assert_eq!(least_rounded([1e-9, 1e-8], 1e-7), Some(0));
        assert_eq!(least_rounded([1e-8, 1e-9], 1e-7), Some(1));
        assert_eq!(least_rounded([1e-6, 1e-6], 1e-7), None);
    }

    #[test]
    fn discs_seen_edge_on_cross_far_from_their_middles() {
        // Their middles lie 0.1 mm apart across them, and they close in by 1 in 10,000.
        let slope = 1e-4;
        let low = conic(Vec2::ZERO, X * 3000.0, Vec2::ZERO);
        let high = conic(
            Vec2::new(0.0, 0.1),
            Vec2::ZERO,
            Vec2::new(-1.0, slope) * 3000.0,
        );
        let expected = X * 1000.0;
        for (a, b) in [(&low, &high), (&high, &low)] {
            let places = found(a, b);
            assert_eq!(places.len(), 2, "on the nearer half and the one behind");
            assert!(
                places.iter().all(|p| p.dist(expected) <= 1e-9),
                "{places:?}"
            );
        }
        // Shorter than that, they end before they meet.
        let short = conic(Vec2::ZERO, X * 999.0, Vec2::ZERO);
        assert!(found(&short, &high).is_empty());
        assert!(found(&high, &short).is_empty());
    }

    #[test]
    fn a_narrow_ellipse_too_thin_for_rounding_is_left_to_its_chords() {
        let thin = |y: f64| conic(Vec2::new(0.0, y), X * 100.0, Y * 1e-6);
        let mut ts = Vec::new();
        assert!(!thin(0.0).crossings(&thin(1e-6), &Frame::WORLD, 1e-9, &mut ts));
        assert!(ts.is_empty());
        // Against a rounder one it is not.
        let rim = circle(0.0, 0.0, 60.0);
        assert_eq!(found(&rim, &thin(0.0)).len(), 4);
        assert_eq!(found(&thin(0.0), &rim).len(), 4);
    }

    #[test]
    fn every_crossing_of_turned_ellipses_is_where_a_search_along_them_finds_it() {
        let mut state = 7_u64;
        let mut next = move |lo: f64, hi: f64| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            lo + (hi - lo) * (state >> 11) as f64 / (1_u64 << 53) as f64
        };
        let mut most = 0;
        for _ in 0..400 {
            let mut random = || {
                let (long, turn) = (next(1.0, 10.0), next(0.0, TAU));
                let way = Vec2::new(turn.cos(), turn.sin());
                let center = Vec2::new(next(-5.0, 5.0), next(-5.0, 5.0));
                conic(center, way * long, way.perp() * (long * next(0.05, 1.0)))
            };
            let (a, b) = (random(), random());
            let Form::Conic(rim) = b.form else {
                unreachable!()
            };
            let center = Vec2::new(b.origin.x, b.origin.y);
            let outside = |t: f64| {
                let q = rim.on_unit_circle(at(&a, t) - center);
                q.dot(q) - 1.0
            };
            let steps = 20_000;
            let turn = |k: usize| TAU * k as f64 / steps as f64;
            let crossed: Vec<f64> = (0..steps)
                .filter(|&k| (outside(turn(k)) < 0.0) != (outside(turn(k + 1)) < 0.0))
                .map(|k| turn(k) + 0.5 * TAU / steps as f64)
                .collect();
            let mut ts = crossings(&a, &b);
            ts.sort_by(f64::total_cmp);
            assert_eq!(ts.len(), crossed.len(), "{ts:?}, not {crossed:?}");
            for (t, near) in ts.iter().zip(&crossed) {
                assert!((t - near).abs() <= TAU / steps as f64, "{t}, not {near}");
                assert!(outside(*t).abs() <= 1e-10, "{} at {t}", outside(*t));
            }
            assert_eq!(found(&b, &a).len(), ts.len(), "the other way round");
            most = most.max(ts.len());
        }
        assert_eq!(most, 4);
    }
}
