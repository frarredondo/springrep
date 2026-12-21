//! Tangent loft ends: the sides leave an end section along the faces beside it. Each column's
//! derivative across the sections at its control points on the end row is set by collocation at
//! the Greville points of its rail there (C. de Boor, "A Practical Guide to Splines", Springer,
//! 1978). On each knot span the Bernstein coefficients of the derivative's products with the
//! normal of a plane, cylinder, cone or sphere bound how far it leaves the tangent plane; beside
//! any other surface it is checked at [`SAMPLES`] points inside each span. Where the bound or a
//! sample passes the angular tolerance, the column is raised to a cubic and those spans halved by
//! knot insertion until every span is within it.

use super::{
    ColumnEnds,
    rail::{Hom, Rail, basis, binomial},
    skin::nurbs_curve,
};
use crate::{
    Error, Result,
    error::invalid,
    geom::{NurbsCurve, Surface},
    math::{Frame, Point3, Vec3},
    numeric::{BandLu, SparseRow},
    tol,
};

/// The most times a column's spans are halved for its derivative to lie in the tangent planes.
const MAX_HALVINGS: usize = 16;

/// The most knot spans a column's rails are cut into for its derivative to lie in the tangent
/// planes, which keeps a column that does not settle from halving its way to millions of spans.
const MAX_SPANS: usize = 4096;

/// The degree a column is raised to before its spans are halved.
const CUBIC: usize = 3;

/// How many points of each knot span, evenly spaced inside it, are checked beside a surface whose
/// tangent planes the derivative is not bounded into.
const SAMPLES: usize = 16;

/// A loop's tangent end on one row: the surface beside each column's piece there, the section
/// plane's normal along the loft, and the derivative's length at each Greville point.
pub(super) struct End<'a> {
    pub row: usize,
    pub beside: Vec<&'a Surface>,
    pub along: Vec3,
    pub length: f64,
}

/// Each column's derivative at its control points on the row of each end given. Every rail of a
/// column takes the knots that one of its ends needs.
pub(super) fn derivatives(
    columns: &mut [Vec<Rail>],
    ends: &[Option<End>; 2],
) -> Result<Vec<ColumnEnds>> {
    let corners: Vec<Option<Vec<Vec3>>> = ends
        .iter()
        .map(|end| end.as_ref().map(|e| corners(columns, e)).transpose())
        .collect::<Result<_>>()?;
    let k = columns.len();
    let mut out = Vec::with_capacity(k);
    for j in 0..k {
        let mut halvings = 0;
        loop {
            let mut fitted: ColumnEnds = [None, None];
            let mut wanting = Vec::new();
            for (i, (end, corners)) in ends.iter().zip(&corners).enumerate() {
                if let (Some(e), Some(c)) = (end, corners) {
                    let corners = [c[j], c[(j + 1) % k]];
                    let (rows, bad) = fit(&columns[j][e.row], e.beside[j], e, corners)?;
                    fitted[i] = Some(rows);
                    wanting.extend(bad);
                }
            }
            if wanting.is_empty() {
                out.push(fitted);
                break;
            }
            if columns[j][0].degree < CUBIC {
                // Below a cubic the collocation holds the direction only to second order between
                // Greville points, too slowly to halve down to the angular tolerance.
                for rail in &mut columns[j] {
                    *rail = rail.elevated(CUBIC);
                }
                continue;
            }
            let cuts = halved_spans(&columns[j][0].knots, &wanting);
            if halvings == MAX_HALVINGS || columns[j][0].breaks().len() + 1 + cuts.len() > MAX_SPANS
            {
                return Err(Error::Numerical(
                    "a tangent loft end does not settle into the faces beside its section".into(),
                ));
            }
            halvings += 1;
            for rail in &mut columns[j] {
                for &t in &cuts {
                    rail.insert(t);
                }
            }
        }
    }
    Ok(out)
}

/// The middle of every span of `knots` that holds one of `at`, of both spans either side of one
/// that is a knot: never a knot already, so each span is halved evenly.
fn halved_spans(knots: &[f64], at: &[f64]) -> Vec<f64> {
    let mut breaks = knots.to_vec();
    breaks.dedup();
    breaks
        .windows(2)
        .filter(|w| at.iter().any(|&u| w[0] <= u && u <= w[1]))
        .map(|w| 0.5 * (w[0] + w[1]))
        .collect()
}

/// The derivative's direction at the vertex where each column starts on `end`'s row: along the
/// line where the surfaces beside the pieces on either side meet, or square to the section in
/// their one tangent plane where they agree.
fn corners(columns: &[Vec<Rail>], end: &End) -> Result<Vec<Vec3>> {
    let k = columns.len();
    (0..k)
        .map(|j| {
            let before = nurbs_curve(&columns[(j + k - 1) % k][end.row])?;
            let after = nurbs_curve(&columns[j][end.row])?;
            let (p, t_after) = after.d1(0.0);
            let (_, t_before) = before.d1(1.0);
            let n_before = normal_at(end.beside[(j + k - 1) % k], p)?;
            let n_after = normal_at(end.beside[j], p)?;
            let meet = n_before.cross(n_after);
            let dir = if meet.norm() > tol::ANGULAR {
                meet
            } else {
                n_after.cross(t_before.unit_or_zero() + t_after.unit_or_zero())
            };
            along_loft(dir, end.along)
        })
        .collect()
}

/// The homogeneous derivative at each control point of `rail` that is `end.length` long at every
/// Greville point, along `corners` at the rail's two ends and square to the rail in the tangent
/// plane of `surface` between them; and a point of each knot span over which it may leave the
/// tangent plane by more than the angular tolerance.
fn fit(
    rail: &Rail,
    surface: &Surface,
    end: &End,
    corners: [Vec3; 2],
) -> Result<(Vec<Hom>, Vec<f64>)> {
    let curve = nurbs_curve(rail)?;
    let (p, n) = (rail.degree, rail.pw.len());
    let greville: Vec<f64> = (0..n)
        .map(|m| rail.knots[m + 1..=m + p].iter().sum::<f64>() / p as f64)
        .collect();
    let weight = |b: &[f64]| b.iter().zip(&rail.pw).map(|(b, h)| b * h[3]).sum::<f64>();
    // The tangent plane at `u`: the direction square to the rail, then the rail's own.
    let plane = |u: f64| -> Result<(Vec3, Vec3)> {
        let (at, tangent) = curve.d1(u);
        let square = along_loft(normal_at(surface, at)?.cross(tangent), end.along)?;
        let along = tangent
            .unit()
            .ok_or_else(|| Error::Numerical("a loft section stops along its edge".into()))?;
        Ok((square, along))
    };
    let turn = |u: f64, corner: Vec3| -> Result<f64> {
        let (square, along) = plane(u)?;
        Ok(corner.dot(along).atan2(corner.dot(square)))
    };
    let turns = [turn(0.0, corners[0])?, turn(1.0, corners[1])?];
    let mut rows: Vec<SparseRow> = Vec::with_capacity(n);
    let mut x: Vec<Hom> = Vec::with_capacity(n);
    for (m, &u) in greville.iter().enumerate() {
        let dir = match m {
            0 => corners[0],
            _ if m == n - 1 => corners[1],
            _ => {
                // Turned from square in the tangent plane as far as the vertices are, by an angle
                // running from one's to the other's: a direction that jumped at a vertex could
                // not be followed to the angular tolerance.
                let (square, along) = plane(u)?;
                let angle = turns[0] + (turns[1] - turns[0]) * u;
                square * angle.cos() + along * angle.sin()
            }
        };
        let b = basis(p, &rail.knots, u);
        let first = b.iter().position(|&v| v != 0.0).unwrap_or(0);
        let last = b.iter().rposition(|&v| v != 0.0).unwrap_or(first);
        let d = dir * (end.length * weight(&b));
        x.push([d.x, d.y, d.z, 0.0]);
        rows.push((first, b[first..=last].to_vec()));
    }
    BandLu::factor(&rows)?.solve(&mut x);
    let derivative = Rail {
        degree: p,
        knots: rail.knots.clone(),
        pw: x.clone(),
    };
    let Some(normal) = Normal::of(surface) else {
        let wanting = sampled(&curve, &derivative, surface)?;
        return Ok((x, wanting));
    };
    let wanting = bezier_pieces(rail.clone())
        .into_iter()
        .zip(bezier_pieces(derivative))
        .filter(|((_, r), (_, d))| {
            let bound = out_of_plane(&normal, r, d);
            bound.is_nan() || bound > tol::ANGULAR
        })
        .map(|((span, _), _)| 0.5 * (span.0 + span.1))
        .collect();
    Ok((x, wanting))
}

/// The points, of [`SAMPLES`] evenly spaced inside each knot span of `derivative`, at which it
/// leaves the tangent plane of `surface` beside `curve` by more than the angular tolerance.
fn sampled(curve: &NurbsCurve, derivative: &Rail, surface: &Surface) -> Result<Vec<f64>> {
    let mut breaks = derivative.knots.clone();
    breaks.dedup();
    let mut wanting = Vec::new();
    for w in breaks.windows(2) {
        for i in 0..SAMPLES {
            let u = w[0] + (w[1] - w[0]) * (i as f64 + 0.5) / SAMPLES as f64;
            let b = basis(derivative.degree, &derivative.knots, u);
            let mut d = Vec3::ZERO;
            for (b, h) in b.iter().zip(&derivative.pw) {
                d += Vec3::new(h[0], h[1], h[2]) * *b;
            }
            let normal = normal_at(surface, curve.eval(u))?;
            if d.unit()
                .is_none_or(|dir| dir.dot(normal).abs() > tol::ANGULAR)
            {
                wanting.push(u);
            }
        }
    }
    Ok(wanting)
}

/// How the normal of a surface beside a tangent end runs with the point: in a form whose products
/// with a rail's Bézier pieces are polynomials, which their Bernstein coefficients bound (G. Farin,
/// "Curves and Surfaces for CAGD", 5th ed., Morgan Kaufmann, 2002, the convex hull property and
/// the product of Bernstein polynomials).
enum Normal {
    /// A plane's, the same everywhere.
    Fixed(Vec3),
    /// A sphere's, along the point less the centre.
    Center(Point3),
    /// A cylinder's or a cone's about the unit `axis` through `origin`: at a point whose part
    /// square to the axis is `ρ`, along `ρ cos a − axis·r sin a`, `r` the signed radius
    /// `radius + h tan a` at the point's height `h`, which on the surface is `±|ρ|`.
    Axis {
        origin: Point3,
        axis: Vec3,
        radius: f64,
        half_angle: f64,
    },
}

impl Normal {
    fn of(surface: &Surface) -> Option<Normal> {
        let axis = |frame: &Frame, radius, half_angle| Normal::Axis {
            origin: frame.origin,
            axis: frame.z,
            radius,
            half_angle,
        };
        match surface {
            Surface::Plane(p) => Some(Normal::Fixed(p.frame.z)),
            Surface::Sphere(s) => Some(Normal::Center(s.frame.origin)),
            Surface::Cylinder(c) => Some(axis(&c.frame, c.radius, 0.0)),
            Surface::Cone(c) => Some(axis(&c.frame, c.radius, c.half_angle)),
            _ => None,
        }
    }
}

/// The Bézier control points of `rail` on each of its knot spans, with the span, by inserting every
/// inner knot up to the degree.
fn bezier_pieces(mut rail: Rail) -> Vec<((f64, f64), Vec<Hom>)> {
    let p = rail.degree;
    let mut breaks = rail.knots.clone();
    breaks.dedup();
    for &t in &breaks[1..breaks.len() - 1] {
        while rail.knots.iter().filter(|&&k| k == t).count() < p {
            rail.insert(t);
        }
    }
    breaks
        .windows(2)
        .enumerate()
        .map(|(k, w)| ((w[0], w[1]), rail.pw[k * p..=k * p + p].to_vec()))
        .collect()
}

/// A bound on the sine of the angle by which the derivative leaves the tangent plane of the
/// surface beside the rail over one span, from the Bézier pieces of the rail and of the derivative
/// there; infinite where the derivative or the normal may vanish.
fn out_of_plane(normal: &Normal, rail: &[Hom], d: &[Hom]) -> f64 {
    let xyz = |h: &Hom| Vec3::new(h[0], h[1], h[2]);
    let d: Vec<Vec3> = d.iter().map(xyz).collect();
    let most = |c: Vec<f64>| c.into_iter().fold(0.0, |m: f64, c| m.max(c.abs()));
    let lowest = |c: Vec<f64>| c.into_iter().fold(f64::INFINITY, f64::min);
    let least = |c: Vec<f64>| lowest(c).max(0.0).sqrt();
    let dot = |a: &[Vec3], b: &[Vec3]| product(a, b, |a, b| a.dot(b));
    let (across, size) = match *normal {
        Normal::Fixed(n) => (most(d.iter().map(|d| d.dot(n)).collect()), 1.0),
        Normal::Center(c) => {
            let n: Vec<Vec3> = rail.iter().map(|h| xyz(h) - c * h[3]).collect();
            (most(dot(&n, &d)), least(dot(&n, &n)))
        }
        Normal::Axis {
            origin,
            axis,
            radius,
            half_angle,
        } => {
            let (sin, cos) = half_angle.sin_cos();
            let parts = |h: &Hom| {
                let q = xyz(h) - origin * h[3];
                let up = q.dot(axis);
                (q - axis * up, radius * h[3] + up * half_angle.tan())
            };
            let (radial, signed): (Vec<Vec3>, Vec<f64>) = rail.iter().map(parts).unzip();
            // Off the cone its normal is still along `ρ cos a − axis·(±|ρ|) sin a`, but `±|ρ|`
            // is no longer the signed radius. It is taken as the radius moved by their gap at
            // the span's middle, which leaves at most | |ρ|² − m² | / |ρ|, `m` the moved radius.
            let middle = middle(rail);
            let (rho, r) = parts(&middle);
            let side = r.signum();
            let gap = (side * rho.norm() - r) / middle[3];
            let moved: Vec<f64> = signed
                .iter()
                .zip(rail)
                .map(|(r, h)| r + gap * h[3])
                .collect();
            let squared = dot(&radial, &radial);
            let size = least(squared.clone());
            let rise = most(d.iter().map(|d| d.dot(axis)).collect());
            if sin != 0.0
                && (lowest(signed.iter().map(|r| r * side).collect()) <= 0.0
                    || lowest(moved.iter().map(|m| m * side).collect()) <= 0.0)
            {
                // Over a span that may reach past the apex, the point's foot can be on either
                // nappe, so the part of the normal along the axis is only known to be at most
                // |ρ| sin a in size.
                let across = cos * most(dot(&radial, &d)) + sin.abs() * rise * most(squared).sqrt();
                (across, size)
            } else {
                let n: Vec<Vec3> = radial
                    .iter()
                    .zip(&moved)
                    .map(|(&q, m)| q * cos - axis * (m * sin))
                    .collect();
                let rest = squared
                    .iter()
                    .zip(product(&moved, &moved, |a, b| a * b))
                    .map(|(a, b)| a - b)
                    .collect();
                let off = sin.abs() * most(rest) / size * rise;
                (most(dot(&n, &d)) + off, size)
            }
        }
    };
    let below = size * least(dot(&d, &d));
    if below > 0.0 {
        across / below
    } else {
        f64::INFINITY
    }
}

/// The point at the middle of the span of the Bézier piece `pw` (de Casteljau's algorithm).
fn middle(pw: &[Hom]) -> Hom {
    let mut pw = pw.to_vec();
    while pw.len() > 1 {
        pw = pw
            .windows(2)
            .map(|w| std::array::from_fn(|k| 0.5 * (w[0][k] + w[1][k])))
            .collect();
    }
    pw[0]
}

/// The Bernstein coefficients of the product of two polynomials given by theirs on one span,
/// multiplied term by term with `times`.
fn product<T: Copy>(a: &[T], b: &[T], times: impl Fn(T, T) -> f64) -> Vec<f64> {
    let (m, n) = (a.len() - 1, b.len() - 1);
    let mut c = vec![0.0; m + n + 1];
    for (i, &a) in a.iter().enumerate() {
        for (j, &b) in b.iter().enumerate() {
            c[i + j] += binomial(m, i) * binomial(n, j) * times(a, b);
        }
    }
    for (k, c) in c.iter_mut().enumerate() {
        *c /= binomial(m + n, k);
    }
    c
}

/// The unit normal of `surface` at `p`, which must lie on it.
fn normal_at(surface: &Surface, p: Point3) -> Result<Vec3> {
    let uv = surface.project(p);
    if surface.eval(uv.x, uv.y).dist(p) > tol::LINEAR {
        return invalid("a tangent loft end's section is off the surface beside it");
    }
    surface
        .normal(uv.x, uv.y)
        .unit()
        .ok_or_else(|| Error::Numerical("a surface beside a loft end has no normal".into()))
}

/// `dir` made a unit pointing along the loft, which it must not run square to.
fn along_loft(dir: Vec3, along: Vec3) -> Result<Vec3> {
    let Some(dir) = dir.unit() else {
        return Err(Error::Numerical(
            "a tangent loft end has no direction at its section".into(),
        ));
    };
    let lean = dir.dot(along);
    if lean.abs() <= tol::ANGULAR {
        return invalid("the surface beside a tangent loft end runs along its section's plane");
    }
    Ok(if lean < 0.0 { -dir } else { dir })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_derivative_that_may_vanish_is_not_bounded_into_the_tangent_plane() {
        let rail = [[0.0, 0.0, 0.0, 1.0], [1.0, 0.0, 0.0, 1.0]];
        let plane = Normal::Fixed(Vec3::Z);
        let bound = |a: [f64; 3], b: [f64; 3]| {
            out_of_plane(
                &plane,
                &rail,
                &[[a[0], a[1], a[2], 0.0], [b[0], b[1], b[2], 0.0]],
            )
        };
        assert_eq!(bound([0.0, 1.0, 0.0], [0.0, 1.0, 0.0]), 0.0);
        assert!(bound([0.0, 1.0, 1e-9], [0.0, 1.0, 1e-9]) > tol::ANGULAR);
        assert!(bound([0.0; 3], [0.0; 3]).is_infinite());
        assert!(bound([0.0, 1.0, 0.0], [0.0, -1.0, 0.0]).is_infinite());
    }
}
