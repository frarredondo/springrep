//! Tangent parallels shared by a ring torus and a polynomial spline patch.

use super::{Curve, Frame, Point3, SsiCurve, Surface, Vec3, tol};
use crate::geom::{NurbsCurve, NurbsSurface, bernstein::Net, bezier_runs};

/// Group seeds by latitude to propose iso-curves. Only remove seeds
/// actually on a certified arc: the same pair can also cross elsewhere.
pub(super) fn take(
    a: &Surface,
    b: &Surface,
    seeds: &mut std::borrow::Cow<'_, [Point3]>,
) -> Vec<SsiCurve> {
    let (wall, patch, ring, torus) = match (a, b) {
        (Surface::Nurbs(n), Surface::Torus(t)) => (a, n, b, t),
        (Surface::Torus(t), Surface::Nurbs(n)) => (b, n, a, t),
        _ => return Vec::new(),
    };
    if seeds.len() < 2 || patch.weights().is_some() || torus.major <= torus.minor {
        return Vec::new();
    }
    let mut sites: Vec<_> = seeds
        .iter()
        .copied()
        .filter_map(|p| {
            let q = ring.project(p);
            (ring.eval(q.x, q.y).dist(p) <= tol::LINEAR).then_some((q.y, p))
        })
        .collect();
    sites.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut arcs = Vec::new();
    let mut rest = sites.as_slice();
    while let Some(&(latitude, _)) = rest.first() {
        let count = rest.partition_point(|&(v, _)| (v - latitude) * torus.minor <= tol::LINEAR);
        let (group, tail) = rest.split_at(count);
        rest = tail;
        if count < 2 {
            continue;
        }
        let (sin, cos) = latitude.sin_cos();
        let frame = torus.frame.translated(torus.frame.z * (torus.minor * sin));
        let radius = torus.major + torus.minor * cos;
        // Near the ends projection can pick the other sheet of a fold.
        // Start in the mean radial direction, even for just two ends.
        let sum = group
            .iter()
            .fold(Vec3::ZERO, |v, &(_, p)| v + (p - frame.origin));
        let Some(radial) = (sum - frame.z * sum.dot(frame.z)).unit() else {
            continue;
        };
        let uv = wall.project(frame.origin + radial * radius);
        for (along_v, fixed) in [(true, uv.x), (false, uv.y)] {
            let iso = patch.iso_curve(along_v, fixed);
            let (lo, hi) = iso.domain();
            if !certified(patch, &iso, along_v, fixed, frame, radius, latitude) {
                continue;
            }
            let curve = Curve::Nurbs(Box::new(iso));
            let before = seeds.len();
            seeds
                .to_mut()
                .retain(|&p| curve.eval(curve.project(p, lo, hi)).dist(p) > tol::LINEAR);
            if seeds.len() < before {
                arcs.push(SsiCurve {
                    closed: curve.eval(lo).dist(curve.eval(hi)) <= tol::LINEAR,
                    curve,
                    range: (lo, hi),
                    tangent: true,
                });
                break;
            }
        }
    }
    arcs
}

/// Restrict the net and its transverse derivative to the proposed
/// parameter. Both use the free direction's basis, so knot insertion
/// gives their Bernstein coefficients over exactly the same spans.
fn certified(
    patch: &NurbsSurface,
    iso: &NurbsCurve,
    along_v: bool,
    fixed: f64,
    frame: Frame,
    r: f64,
    latitude: f64,
) -> bool {
    use crate::geom::{MAX_NURBS_DEGREE, basis_derivatives};
    let (nu, nv) = patch.counts();
    let (pu, pv) = patch.degrees();
    let (ku, kv) = patch.knots();
    let (p, k, n, free) = if along_v {
        (pu, ku, nu, nv)
    } else {
        (pv, kv, nv, nu)
    };
    let Some(i) = k.partition_point(|&x| x <= fixed).checked_sub(1) else {
        return false;
    };
    // At an interior knot of multiplicity p a one-sided derivative
    // says nothing about the other side of the crease.
    if i < p || i >= n || (fixed == k[i] && fixed > k[p] && k[i + 1 - p] == fixed) {
        return false;
    }
    let basis = basis_derivatives::<{ MAX_NURBS_DEGREE + 1 }>(p, k, i, fixed, 1);
    let (lo, hi) = iso.domain();
    let mut cuts = vec![lo];
    cuts.extend(iso.breakpoints(lo, hi));
    cuts.push(hi);
    let runs = |order: usize| {
        let ctrl: Vec<_> = (0..free)
            .map(|j| {
                let mut sum = Vec3::ZERO;
                for (h, &weight) in basis[order][..=p].iter().enumerate() {
                    let index = if along_v {
                        (i - p + h) * nv + j
                    } else {
                        j * nv + i - p + h
                    };
                    sum += frame.to_local(patch.control_points()[index]) * weight;
                }
                [sum.x, sum.y, sum.z, 1.]
            })
            .collect();
        bezier_runs(iso.degree(), iso.knots(), &ctrl, &cuts)
    };
    let (Some((points, _)), Some((across, _))) = (runs(0), runs(1)) else {
        return false;
    };
    let nets = |row: &[[f64; 4]]| {
        [0, 1, 2].map(|j| Net {
            rows: 1,
            cols: row.len(),
            c: row.iter().map(|q| q[j]).collect(),
        })
    };
    points
        .iter()
        .zip(across.iter())
        .all(|(a, b)| span(nets(a), nets(b), r, latitude))
}

/// Bound the distance to the parallel and each partial's component
/// normal to the torus by the convex hulls of Bernstein products.
fn span([x, y, z]: [Net; 3], across: [Net; 3], r: f64, latitude: f64) -> bool {
    let (sin, cos) = latitude.sin_cos();
    let radial = x.times(&x).plus(&y.times(&y));
    // |ρ-r| = |ρ²-r²|/(ρ+r) ≤ |ρ²-r²|/r. Replacing ρ by r in
    // the radial unit vector costs at most |ρ-r|/r in the dot test.
    let err = radial
        .c
        .iter()
        .map(|v| (v - r * r).abs() / r)
        .fold(0., f64::max);
    if !z.c.iter().all(|v| v.hypot(err) <= tol::LINEAR) {
        return false;
    }
    let normal_z = Net {
        rows: 1,
        cols: x.cols,
        c: vec![sin; x.cols],
    };
    let tangent = |[dx, dy, dz]: [Net; 3]| {
        let dot = x
            .times(&dx)
            .plus(&y.times(&dy))
            .scaled(cos / r)
            .plus(&normal_z.times(&dz));
        let speed2 = dx.times(&dx).plus(&dy.times(&dy)).plus(&dz.times(&dz));
        let lower = speed2.range().0;
        lower > 0.
            && dot
                .c
                .iter()
                .all(|v| v.abs() <= (tol::TANGENT - err / r) * lower.sqrt())
    };
    tangent(across)
        && tangent([
            x.derivative(false),
            y.derivative(false),
            z.derivative(false),
        ])
}
