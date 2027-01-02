//! Distance bounds for face grids and edge samples.

use super::{Aabb, Curve, Domain, Point3, Surface, Vec2, Vec3, csi, ssi, tol};
use crate::mesh::bvh::point_gap;

pub(super) fn apart(from: &Domain, to: &Domain, region: &Aabb, n: usize) -> bool {
    let speed = match profile(from) {
        Some((_, speed)) => speed,
        None if ssi::analytic(&from.surface) => 0.,
        None => return false,
    };
    let far = far_from(&to.surface, profile(to), 0);
    let origin = |s: &Surface| match s {
        Surface::Plane(p) => p.frame.origin.norm(),
        Surface::Revolution(r) => r.origin.norm(),
        _ => s.band_frame().map_or(0., |f| f.origin.norm()),
    };
    let scale = 1. + origin(&from.surface) + origin(&to.surface);
    let clear = |at: Vec2, h: Vec2| {
        let (p, u, v) = from.surface.d1(at.x, at.y);
        let h = h + Vec2::new(at.x.abs(), at.y.abs()) * 1e-13;
        // Travel along u first, then v. On the five analytic surfaces each leg has
        // constant speed and the second's is independent of u, even on a cone.
        let reach = match &from.surface {
            Surface::Revolution(r) => {
                (p - r.origin).cross(r.axis.unit_or_zero()).norm() * h.x + speed * h.y
            }
            Surface::Extrusion(_) => speed * h.x + v.norm() * h.y,
            _ => u.norm() * h.x + v.norm() * h.y,
        };
        let r = reach * (1. + 1e-9) + tol::LINEAR + 1e-12 * (scale + p.norm());
        r.is_finite() && (point_gap(region, p) > r || far(p, r))
    };
    let half = (from.hi - from.lo) * (0.5 / n as f64);
    (0..n).all(|i| {
        (0..n).all(|j| {
            let offset = Vec2::new(half.x * (2 * i + 1) as f64, half.y * (2 * j + 1) as f64);
            cell_apart(&clear, from.lo + offset, half, 3)
        })
    })
}

fn cell_apart(clear: &impl Fn(Vec2, Vec2) -> bool, at: Vec2, h: Vec2, depth: u8) -> bool {
    let half = h * 0.5;
    let (x, y) = (half, Vec2::new(half.x, -half.y));
    let away = |q| cell_apart(clear, q, half, depth - 1);
    clear(at, h) || depth > 0 && [at + x, at - x, at + y, at - y].into_iter().all(away)
}

/// How often an arc of a swept profile is halved to part it from a sample: from a 64th of the
/// profile down to about a four millionth, where a stretch that near is left to be searched.
const HALVINGS: u8 = 16;

/// The most samples left near after one that could not be parted from the surface. A curve that
/// lies along the surface is not tried at every sample.
const MOST_LEFT: usize = 8;

/// Which intervals between samples may reach the surface, of a curve and a swept profile whose
/// speeds are bounded: `None` for others. An interval is cleared only on proof. The curve strays
/// from a sample by no more than its greatest speed times the parameter travelled, and the
/// profile stays farther from the sample than that: each arc of it lies in a ball about its
/// middle, by its own greatest speed, and the balls that reach too near are halved
/// ([`far_from`]). No nearest point is searched for, which could be the wrong one, and no distance
/// is read along the normal at a projected foot, which is nil off the end of an open profile.
pub(super) fn near_intervals(c: &Curve, s: &Surface, at: &[f64]) -> Option<Vec<bool>> {
    let last = at.len() - 1;
    // A projection can run past an open extrusion's end, or read a
    // zero along the end tangent of a bounded meridian.
    let (profile, scale) = match s {
        Surface::Extrusion(e) => (&e.curve, 1.),
        Surface::Revolution(r) => (&r.curve, 1. + r.origin.norm()),
        _ => return None,
    };
    let (Curve::Circle(_) | Curve::Ellipse(_) | Curve::BSpline(_)) = profile else {
        return None;
    };
    let speed = match c {
        Curve::Line(l) => l.dir.norm(),
        _ => speed_bound(c, at[0], at[last])?,
    };
    let (a, b) = profile.domain();
    let far = far_from(s, Some((profile, speed_bound(profile, a, b)?)), HALVINGS);
    let mut near = vec![true; last];
    let mut i = 0;
    let mut left = 1;
    while i < last {
        let p = c.eval(at[i]);
        let pad = 2. * tol::LINEAR + 1e-12 * (scale + p.norm());
        // Double the number of intervals covered from the same point while
        // the distance bound exceeds the most the curve can travel.
        let mut end = i;
        let mut step = 1;
        while end < last {
            let j = (i + step).min(last);
            let h = (at[j] - at[i]).abs() + 1e-13 * (at[i].abs() + at[j].abs());
            let r = speed * h * (1. + 1e-9) + pad;
            if !r.is_finite() || !far(p, r) {
                break;
            }
            end = j;
            step *= 2;
        }
        near[i..end].fill(false);
        if end > i {
            (i, left) = (end, 1);
        } else {
            i += left;
            left = (2 * left).min(MOST_LEFT);
        }
    }
    Some(near)
}

fn profile(d: &Domain) -> Option<(&Curve, f64)> {
    let (c, lo, hi) = match &d.surface {
        Surface::Extrusion(e) => (&e.curve, d.lo.x, d.hi.x),
        Surface::Revolution(r) => (&r.curve, d.lo.y, d.hi.y),
        _ => return None,
    };
    Some((c, speed_bound(c, lo, hi)?))
}

fn speed_bound(c: &Curve, lo: f64, hi: f64) -> Option<f64> {
    let bound = match c {
        Curve::Circle(k) => k.radius.abs(),
        Curve::Ellipse(k) => k.major.abs().max(k.minor.abs()),
        Curve::BSpline(b) if b.is_periodic() || lo >= b.domain().0 && hi <= b.domain().1 => {
            // A spline derivative is a convex combination of these control vectors.
            let (p, k, q) = (b.degree(), b.knots(), b.control_points());
            let mut speed = 0.0_f64;
            for i in 1..q.len() {
                let v = (q[i] - q[i - 1]) * (p as f64 / (k[i + p] - k[i]));
                if !v.is_finite() {
                    return None;
                }
                speed = speed.max(v.norm());
            }
            speed
        }
        _ => return None,
    };
    bound.is_finite().then_some(bound)
}

// Dropping the coordinate along a ruling or taking radius and height cannot
// increase distances. The whole sweep then lies in the image of its profile.
// An arc whose ball comes too near is halved up to `halvings` times.
fn far_from(
    s: &Surface,
    profile: Option<(&Curve, f64)>,
    halvings: u8,
) -> impl Fn(Point3, f64) -> bool {
    let analytic = ssi::analytic(s);
    let flat = |p: Point3| match s {
        Surface::Extrusion(e) => p.cross(e.dir.unit_or_zero()),
        Surface::Revolution(r) => {
            let d = p - r.origin;
            let z = r.axis.unit_or_zero();
            Vec3::new(d.cross(z).norm(), d.dot(z), 0.)
        }
        _ => p,
    };
    // Each arc lies in a ball about its middle of radius half its parameter width
    // times the speed bound. Cover the whole profile once.
    let arcs = profile.map(|(c, speed)| {
        let (a, b) = c.domain();
        let pad = 1e-13 * (a.abs() + b.abs());
        let ball = move |mid: f64, h: f64| {
            let p = c.eval(mid);
            let radius = speed * (h + pad) * (1. + 1e-9);
            (flat(p), radius + 1e-12 * p.norm())
        };
        const N: usize = 64;
        let h = (b - a) / (2 * N) as f64;
        let cover = std::array::from_fn::<_, N, _>(|i| {
            let mid = a + (2 * i + 1) as f64 * h;
            (mid, ball(mid, h))
        });
        (ball, h, cover)
    });
    move |p, r| {
        if analytic {
            return csi::signed_distance(s, p).abs() > r;
        }
        let Some((ball, h, cover)) = &arcs else {
            return false;
        };
        let q = flat(p);
        let gap = r + 1e-12 * q.norm();
        cover
            .iter()
            .all(|&(mid, b)| arc_apart(ball, (mid, *h), b, (q, gap), halvings))
    }
}

/// Whether the arc of half width `h` about `mid`, within the ball given, stays farther than `gap`
/// from `q`. An arc whose middle lies that near does not, and is not halved.
fn arc_apart(
    ball: &impl Fn(f64, f64) -> (Vec3, f64),
    (mid, h): (f64, f64),
    (centre, radius): (Vec3, f64),
    (q, gap): (Vec3, f64),
    halvings: u8,
) -> bool {
    let d = centre.dist(q);
    let h = 0.5 * h;
    d > gap + radius
        || halvings > 0
            && d > gap
            && [mid - h, mid + h]
                .into_iter()
                .all(|m| arc_apart(ball, (m, h), ball(m, h), (q, gap), halvings - 1))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        geom::{BSpline, Extrusion, Revolution},
        math::Frame,
    };

    /// A closed wavy outline of 10 control points about the origin, 12 mm across.
    fn outline() -> BSpline {
        let poles: Vec<Vec3> = (0..10)
            .map(|k| {
                let t = std::f64::consts::TAU * k as f64 / 10.;
                Vec3::new(7. * t.cos(), 4. * t.sin() + 2. * (2. * t).cos(), 0.)
            })
            .collect();
        BSpline::periodic_uniform(3, &poles).unwrap()
    }

    fn wall() -> Surface {
        Surface::Extrusion(Box::new(Extrusion {
            curve: Curve::BSpline(outline()),
            dir: Vec3::Z,
        }))
    }

    /// The curve `off(x)` out from the outline at height 1, `x` from 0 to 1 over its parameters
    /// from 0.5 to 8.5, interpolated at `n + 1` points.
    fn beside(n: usize, off: impl Fn(f64) -> f64) -> Curve {
        let line = outline();
        let pts: Vec<Vec3> = (0..=n)
            .map(|i| {
                let x = i as f64 / n as f64;
                let [p, d] = line.eval_ders(0.5 + 8. * x, 1)[..2] else {
                    unreachable!()
                };
                p + d.cross(Vec3::Z).unit().unwrap() * off(x) + Vec3::Z
            })
            .collect();
        Curve::BSpline(BSpline::interpolate(&pts).unwrap())
    }

    /// The samples `numeric_hits` reads `c` at.
    fn samples(c: &Curve) -> Vec<f64> {
        let (a, b) = c.domain();
        let mut cuts = vec![a];
        cuts.extend(c.breakpoints(a, b));
        cuts.push(b);
        cuts.windows(2)
            .flat_map(|w| (0..12).map(move |i| w[0] + (w[1] - w[0]) * i as f64 / 12.))
            .chain([b])
            .collect()
    }

    // A blend's edge beside the wall it rounds keeps one distance from it, where every sample is
    // as near as the next but for rounding: each that came out a hair nearer was searched about.
    #[test]
    fn an_edge_along_a_spline_wall_a_tenth_off_it_is_cleared_whole() {
        let c = beside(1000, |_| 0.1);
        let at = samples(&c);
        assert!(at.len() > 11_000, "{}", at.len());
        let near = near_intervals(&c, &wall(), &at).unwrap();
        assert_eq!(near.iter().filter(|&&n| n).count(), 0);
    }

    // After a stretch of 40 mm a tenth off the wall, the edge nears it to half the tolerance,
    // three quarters of the way along, and draws off again. Or it goes on through.
    #[test]
    fn an_edge_that_nears_a_spline_wall_after_a_long_stretch_beside_it_still_meets_it() {
        let bump = |x: f64| (1. - ((x - 0.75) / 0.05).powi(2)).max(0.).powi(4);
        for (least, hits) in [(0.5 * tol::LINEAR, 1), (-1e-3, 2), (3. * tol::LINEAR, 0)] {
            let c = beside(1000, |x| 0.1 - (0.1 - least) * bump(x));
            let at = samples(&c);
            let near = near_intervals(&c, &wall(), &at).unwrap();
            let left = near.iter().filter(|&&n| n).count();
            assert!(left > 0 && left < at.len() / 20, "{least:e}: {left}");
            let found = csi::curve_surface(&c, c.domain(), &wall());
            assert!(!found.on_surface);
            assert_eq!(found.ts.len(), hits, "{least:e}: {found:?}");
            for t in found.ts {
                let u = wall().project(c.eval(t)).x;
                assert!((u - (0.5 + 8. * 0.75)).abs() < 0.2, "{least:e}: {u}");
                let d = csi::signed_distance(&wall(), c.eval(t)).abs();
                assert!(d <= tol::LINEAR, "{least:e}: {d:e}");
            }
        }
    }

    // Every interval cleared is held to distances read densely along it, for open and closed
    // profiles extruded and turned, and edges that cross them, run beside them and end on them.
    #[test]
    fn no_cleared_interval_comes_within_the_tolerance_of_a_spline_sweep() {
        let open = BSpline::interpolate(&[
            Vec3::new(2., 0., -3.),
            Vec3::new(4., 0., -1.),
            Vec3::new(3., 0., 1.),
            Vec3::new(5., 0., 3.),
        ])
        .unwrap();
        let skew = Vec3::new(0.3, 0.9, 0.2).unit().unwrap();
        let sweeps = [
            wall(),
            Surface::Extrusion(Box::new(Extrusion {
                curve: Curve::BSpline(open.clone()),
                dir: skew,
            })),
            Surface::Revolution(Box::new(Revolution {
                curve: Curve::BSpline(open.clone()),
                origin: Vec3::ZERO,
                axis: Vec3::Z,
            })),
        ];
        let on = open.eval(0.4);
        let mut curves = vec![
            Curve::Circle(crate::geom::Circle {
                frame: Frame::new(Vec3::new(3., 0., 0.), Vec3::Y, Vec3::X).unwrap(),
                radius: 1.5,
            }),
            beside(40, |x| 0.3 - 0.5 * x),
            Curve::BSpline(outline()),
        ];
        for k in 0..12 {
            let a = k as f64;
            let dir = Vec3::new(a.sin(), (1.7 * a).cos(), (2.3 * a).sin());
            let side = Vec3::new((3.1 * a).cos(), (0.7 * a).sin(), 0.4);
            curves.push(Curve::BSpline(
                BSpline::interpolate(&[
                    on,
                    on + dir,
                    on + dir * 3. + side,
                    on + dir * 5. - side * 2.,
                    on + dir * 8.,
                ])
                .unwrap(),
            ));
        }
        let mut cleared = 0;
        for s in &sweeps {
            for c in &curves {
                let at = samples(c);
                let near = near_intervals(c, s, &at).unwrap();
                for (w, _) in at.windows(2).zip(&near).filter(|x| !x.1) {
                    cleared += 1;
                    for k in 0..=6 {
                        let p = c.eval(w[0] + (w[1] - w[0]) * k as f64 / 6.);
                        let uv = s.project(p);
                        let d = s.eval(uv.x, uv.y).dist(p);
                        assert!(d > tol::LINEAR, "{d:e} at {p:?}");
                    }
                }
            }
        }
        assert!(cleared > 1000, "{cleared}");
    }
}
