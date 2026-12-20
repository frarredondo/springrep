//! Tangent loft ends: the sides leave an end section along the faces beside it. Each column's
//! derivative across the sections at its control points on the end row is set by collocation at
//! the Greville points of its rail there (C. de Boor, "A Practical Guide to Splines", Springer,
//! 1978). Where the derivative leaves the tangent planes between those points, the column is
//! raised to a cubic and its spans there halved by knot insertion until it lies in them.

use super::{
    ColumnEnds,
    rail::{Hom, Rail, basis},
    skin::nurbs_curve,
};
use crate::{
    Error, Result,
    error::invalid,
    geom::Surface,
    math::{Point3, Vec3},
    numeric::{BandLu, SparseRow},
    tol,
};

/// The most times a column's spans are halved for its derivative to lie in the tangent planes.
const MAX_HALVINGS: usize = 16;

/// The degree a column is raised to before its spans are halved.
const CUBIC: usize = 3;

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
            if halvings == MAX_HALVINGS {
                return Err(Error::Numerical(
                    "a tangent loft end does not settle into the faces beside its section".into(),
                ));
            }
            halvings += 1;
            let cuts = halved_spans(&columns[j][0].knots, &wanting);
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
/// plane of `surface` between them; and the parameters between Greville points where it leaves the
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
    let mut wanting = Vec::new();
    for w in greville.windows(2) {
        let u = 0.5 * (w[0] + w[1]);
        let b = basis(p, &rail.knots, u);
        let mut d = Vec3::ZERO;
        for (b, h) in b.iter().zip(&x) {
            d += Vec3::new(h[0], h[1], h[2]) * *b;
        }
        if leaves_plane(d, normal_at(surface, curve.eval(u))?) {
            wanting.push(u);
        }
    }
    Ok((x, wanting))
}

/// Whether the derivative `d` fails to lie in the tangent plane of unit `normal` within the angular
/// tolerance.
fn leaves_plane(d: Vec3, normal: Vec3) -> bool {
    d.unit()
        .is_none_or(|dir| dir.dot(normal).abs() > tol::ANGULAR)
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
    fn a_vanishing_derivative_does_not_lie_in_the_tangent_plane() {
        assert!(leaves_plane(Vec3::ZERO, Vec3::Z));
        assert!(!leaves_plane(Vec3::X, Vec3::Z));
        assert!(leaves_plane(Vec3::new(1.0, 0.0, 1e-9), Vec3::Z));
    }
}
