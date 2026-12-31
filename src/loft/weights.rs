//! One weight along every row of a column. An arc's rail is rational and a line's is not, and to
//! carry homogeneous points across rows of different weights is to carry the weight too: between
//! rows it dips, below zero where they are unevenly spaced, and drags the points along. So each
//! rail is multiplied, numerator and denominator, by the weights of the others. That moves no point
//! and no parameter of it, and leaves every row the same weight, which then stays as it is across
//! the rows while the points alone are carried.

use super::{
    rail::{self, Hom, Rail, binomial, hom, point},
    tangent::{bezier_pieces, product},
};
use crate::{Error, Result, math::Vec3, tol};

/// Weights this close are the same weight: across the model, that is within the linear tolerance.
const SAME: f64 = tol::ANGULAR;

/// The highest degree a column's rails are raised to for one weight. The sides of a higher one are
/// slower to intersect than those of [`polynomial`] rails.
const MAX_DEGREE: usize = 10;

/// How far a polynomial that stands for a rail may be from it.
const NEAR: f64 = 0.1 * tol::LINEAR;

/// The derivatives a polynomial that stands for a rail shares with it at each end of its spans.
const ORDER: usize = 3;

/// The most knot spans such a polynomial takes.
const MAX_SPANS: usize = 1024;

/// Whether every rail of a compatible column has the same weights.
pub(super) fn agree(column: &[Rail]) -> bool {
    column.iter().all(|r| alike(r, &column[0]))
}

fn alike(a: &Rail, b: &Rail) -> bool {
    a.degree == b.degree
        && a.pw.len() == b.pw.len()
        && a.pw
            .iter()
            .zip(&b.pw)
            .all(|(a, b)| (a[3] - b[3]).abs() <= SAME)
}

fn unweighted(r: &Rail) -> bool {
    r.pw.iter().all(|h| (h[3] - 1.0).abs() <= SAME)
}

/// `rails` as one compatible column with the same weights on every row, each the same curve at the
/// same parameters. Its degree is the sum of the distinct weights' degrees, two for each angle an
/// arc turns by, and one more where a row is a line. Where that passes [`MAX_DEGREE`], each
/// rational rail gives way to a polynomial within [`NEAR`] of it.
pub(super) fn shared(mut rails: Vec<Rail>) -> Result<Vec<Rail>> {
    rail::share_breaks(&mut rails);
    for r in &mut rails {
        let w = r.pw[0][3];
        for h in &mut r.pw {
            *h = h.map(|x| x / w);
        }
    }
    // A point, as an apex is, goes with any weights.
    if let Some(weights) = rails.iter().find(|r| !unweighted(r)).cloned() {
        for r in &mut rails {
            let p = r.start();
            if r.pw.iter().all(|&h| point(h) == p) {
                *r = weights.clone();
                for h in &mut r.pw {
                    *h = hom(p, h[3]);
                }
            }
        }
    }
    let mut distinct: Vec<&Rail> = Vec::new();
    for r in rails.iter().filter(|r| !unweighted(r)) {
        if !distinct.iter().any(|d| alike(r, d)) {
            distinct.push(r);
        }
    }
    let others = |r: &Rail| -> Vec<&Rail> {
        let all = distinct.iter().copied();
        all.filter(|d| !alike(r, d)).collect()
    };
    let degree = |r: &Rail| r.degree + others(r).iter().map(|d| d.degree).sum::<usize>();
    let mut out: Vec<Rail> = if rails.iter().all(|r| degree(r) <= MAX_DEGREE) {
        let whole = |r: &Rail| others(r).into_iter().fold(r.clone(), times);
        rails.iter().map(whole).collect()
    } else {
        rails.iter().map(polynomial).collect::<Result<_>>()?
    };
    rail::make_compatible(&mut out);
    Ok(out)
}

/// `r` with its homogeneous points multiplied by the weights of `by`, which has the same breaks.
fn times(r: Rail, by: &Rail) -> Rail {
    let degree = r.degree + by.degree;
    let pieces = bezier_pieces(r)
        .into_iter()
        .zip(bezier_pieces(by.clone()))
        .map(|((span, r), (_, by))| {
            let c: [Vec<f64>; 4] = std::array::from_fn(|k| product(&r, &by, |r, by| r[k] * by[3]));
            let pw = (0..=degree).map(|i| std::array::from_fn(|k| c[k][i]));
            (span, pw.collect())
        });
    joined(degree, pieces.collect())
}

/// The rail of Bézier pieces of `degree`, each on its span and starting where the last ends.
fn joined(degree: usize, pieces: Vec<((f64, f64), Vec<Hom>)>) -> Rail {
    let mut knots = vec![pieces[0].0.0; degree + 1];
    let mut pw = vec![pieces[0].1[0]];
    for ((_, end), piece) in pieces {
        knots.extend(std::iter::repeat_n(end, degree));
        pw.extend_from_slice(&piece[1..]);
    }
    knots.extend(knots.last().copied());
    Rail { degree, knots, pw }
}

/// A polynomial curve within [`NEAR`] of `r` at the same parameters: on each knot span the one with
/// the rail's points and first [`ORDER`] derivatives at both ends (Hermite's), the spans halved
/// until it is.
fn polynomial(r: &Rail) -> Result<Rail> {
    if unweighted(r) {
        return Ok(r.clone());
    }
    let mut r = r.clone();
    loop {
        let pieces = bezier_pieces(r.clone());
        let fits: Vec<_> = pieces.iter().map(|(_, pw)| hermite(pw)).collect();
        let cuts: Vec<f64> = pieces
            .iter()
            .zip(&fits)
            .filter(|((_, pw), fit)| {
                let off = apart(pw, fit);
                off.is_nan() || off > NEAR
            })
            .map(|((span, _), _)| 0.5 * (span.0 + span.1))
            .collect();
        if cuts.is_empty() {
            let spans = pieces.into_iter().map(|(span, _)| span);
            return Ok(joined(2 * ORDER + 1, spans.zip(fits).collect()));
        }
        if pieces.len() + cuts.len() > MAX_SPANS {
            return Err(Error::Numerical(
                "a loft section's edge does not settle into a polynomial".into(),
            ));
        }
        r = r.refined(&cuts);
    }
}

/// The Bézier points of the polynomial of degree `2·ORDER + 1` with the point and the first
/// [`ORDER`] derivatives of the rational Bézier `pw` at both ends.
fn hermite(pw: &[Hom]) -> Vec<Hom> {
    let half = |mut pw: Vec<Hom>| -> Vec<Hom> {
        let p = pw.len() - 1;
        // The powers of the numerator and the denominator by differences, and those of their quotient.
        let mut powers: Vec<Hom> = Vec::new();
        let mut series: Vec<Vec3> = Vec::new();
        for j in 0..=ORDER {
            powers.push(if j <= p {
                pw[0].map(|x| x * binomial(p, j))
            } else {
                [0.0; 4]
            });
            pw = pw
                .windows(2)
                .map(|w| std::array::from_fn(|k| w[1][k] - w[0][k]))
                .collect();
            let [x, y, z, _] = powers[j];
            let taken = (1..=j).fold(Vec3::new(x, y, z), |c, i| c - series[j - i] * powers[i][3]);
            series.push(taken * (1.0 / powers[0][3]));
        }
        let to = |i: usize, j: usize| binomial(i, j) / binomial(2 * ORDER + 1, j);
        (0..=ORDER)
            .map(|i| {
                hom(
                    (0..=i).fold(Vec3::ZERO, |b, j| b + series[j] * to(i, j)),
                    1.0,
                )
            })
            .collect()
    };
    let mut out = half(pw.to_vec());
    out.extend(half(pw.iter().rev().copied().collect()).into_iter().rev());
    out
}

/// A bound on how far apart the rational Bézier `pw` and the polynomial `fit` are at any parameter.
fn apart(pw: &[Hom], fit: &[Hom]) -> f64 {
    let gap: [Vec<f64>; 3] =
        std::array::from_fn(|k| product(pw, fit, |r, f| r[k] * f[3] - f[k] * r[3]));
    let least = pw.iter().fold(f64::INFINITY, |m, h| m.min(h[3]));
    let most = (0..gap[0].len()).fold(0.0, |m: f64, i| {
        m.max(Vec3::new(gap[0][i], gap[1][i], gap[2][i]).norm())
    });
    most / least
}

#[cfg(test)]
mod tests {
    use std::f64::consts::{FRAC_PI_2, PI};

    use super::*;
    use crate::{
        geom::{Circle, Curve, Ellipse, Line, NurbsCurve},
        math::Frame,
    };

    fn arc(radius: f64, t0: f64, t1: f64) -> Rail {
        let frame = Frame::WORLD;
        Rail::of_curve(&Curve::Circle(Circle { frame, radius }), t0, t1).unwrap()
    }

    fn line(length: f64) -> Rail {
        let (origin, dir) = (Vec3::Y, Vec3::X);
        Rail::of_curve(&Curve::Line(Line { origin, dir }), 0.0, length).unwrap()
    }

    /// Asserts that `shared` leaves `rails` within `near` of where they were at every parameter,
    /// with one weight, at a degree of `degree`.
    fn assert_shared(rails: &[Rail], degree: usize, near: f64) {
        let out = shared(rails.to_vec()).unwrap();
        assert!(agree(&out));
        for (r, s) in rails.iter().zip(&out) {
            assert_eq!(s.degree, degree);
            for i in 0..=100 {
                let t = i as f64 / 100.0;
                let gap = r.at(t).dist(s.at(t));
                assert!(gap <= near, "{gap} at {t}");
            }
        }
    }

    #[test]
    fn rails_of_one_weight_are_the_same_curves() {
        let ellipse = Curve::Ellipse(Ellipse {
            frame: Frame::WORLD,
            major: 9.0,
            minor: 4.0,
        });
        let ellipse = Rail::of_curve(&ellipse, 1.0, 1.0 + FRAC_PI_2).unwrap();
        let quarter = arc(10.0, 0.0, FRAC_PI_2);
        assert_shared(&[quarter.clone(), line(7.0), ellipse], 3, 1e-13);
        // Turning further takes the arc two quadratics, and either way round is as good.
        let wide = arc(5.0, 3.0, 0.5);
        assert_shared(&[quarter.clone(), wide.clone()], 4, 1e-13);
        assert_shared(&[wide, line(7.0), quarter.clone(), quarter], 5, 1e-13);
    }

    #[test]
    fn a_point_takes_the_weights_beside_it() {
        let apex = Rail::of_curve(
            &Curve::Line(Line {
                origin: Vec3::Z,
                dir: Vec3::X,
            }),
            0.0,
            0.0,
        );
        assert_shared(&[arc(3.0, 0.0, 2.0 * PI), apex.unwrap()], 2, 1e-14);
    }

    #[test]
    fn weights_that_a_factor_sets_apart_are_shared() {
        let points = vec![
            Vec3::ZERO,
            Vec3::new(1.0, 2.0, 0.0),
            Vec3::new(3.0, 0.0, 1.0),
        ];
        let curve = |w: Vec<f64>| {
            let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
            let curve = NurbsCurve::new(2, knots, points.clone(), Some(w)).unwrap();
            Rail::of_curve(&Curve::Nurbs(Box::new(curve)), 0.0, 1.0).unwrap()
        };
        let (one, two) = (curve(vec![1.0, 2.0, 5.0]), curve(vec![2.0, 4.0, 10.0]));
        assert!(!agree(&[one.clone(), two.clone()]));
        assert_shared(&[one, two, line(2.0)], 3, 1e-14);
    }

    #[test]
    fn arcs_of_more_angles_than_a_degree_takes_are_polynomials() {
        for radius in [1e-3, 1.0, 1e3] {
            let mut rails: Vec<Rail> = (1..=8).map(|k| arc(radius, 0.0, 0.4 * k as f64)).collect();
            rails.push(line(radius));
            assert_shared(&rails, 7, NEAR);
        }
    }
}
