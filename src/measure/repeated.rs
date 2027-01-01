//! The moments of a whole wall a screw swept for many turns. The wall is one short piece repeated,
//! each the first carried along the screw ([`crate::geom::NurbsSurface::repeats`]), so the first
//! piece's integrals give every other's: the integrals of products of the point's coordinates and
//! the normal's turn and shift as tensors, with no quadrature.

use super::*;

/// The values integrated over the first piece. With `y` the point from the piece's own centre
/// and `n` its normal: `n`, `y ⊗ n`, `y ⊗ y ⊗ n` with the symmetric pairs of `y`s in
/// [`PAIRS`]' order, `y·n`, `y(y·n)`, `y ⊗ y(y·n)` and `|n|`.
const VALUES: usize = 41;
const PAIRS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (2, 0)];
/// Where each of them starts.
const N: usize = 0;
const YN: usize = 3;
const YYN: usize = 12;
const FLUX: usize = 30;
const Y_FLUX: usize = 31;
const YY_FLUX: usize = 34;
const SIZE: usize = 40;

fn values(o: Point3, p: Point3, n: Vec3) -> [f64; VALUES] {
    let y = p - o;
    let flux = y.dot(n);
    let mut out = [0.0; VALUES];
    for k in 0..3 {
        out[N + k] = n[k];
        out[Y_FLUX + k] = y[k] * flux;
        for i in 0..3 {
            out[YN + 3 * i + k] = y[i] * n[k];
        }
        for (at, (i, j)) in PAIRS.into_iter().enumerate() {
            out[YYN + 3 * at + k] = y[i] * y[j] * n[k];
        }
    }
    for (at, (i, j)) in PAIRS.into_iter().enumerate() {
        out[YY_FLUX + at] = y[i] * y[j] * flux;
    }
    out[FLUX] = flux;
    out[SIZE] = n.norm();
    out
}

/// Which way the face's one loop runs round the whole domain of its surface, `v` from `lo`:
/// 1 for `u` then `v`, −1 for the other way; `None` where the face is not the whole of it. The
/// sides are straight, and those along `u` at the far `v` cover it once, end to end: round such
/// a loop Green's theorem leaves the integral over the domain, by that sign.
fn whole(b: &Brep, f: FaceId, n: &NurbsSurface, lo: f64) -> Option<f64> {
    let ((u0, u1), (v0, v1)) = n.domain();
    let &[lp] = b.face(f).loops.as_slice() else {
        return None;
    };
    if lo != v0 {
        return None;
    }
    let mut far: Vec<(f64, f64)> = Vec::new();
    for &co in &b.lp(lp).coedges {
        let coedge = b.coedge(co);
        let PCurve::Affine { origin, dir } = &coedge.pcurve else {
            return None;
        };
        let (a, z) = b.edge(coedge.edge).range;
        let (a, z) = if coedge.reversed { (z, a) } else { (a, z) };
        if dir.x == 0.0 {
            continue;
        }
        if dir.y != 0.0 {
            return None;
        }
        if origin.y == v1 {
            far.push((origin.x + dir.x * a, origin.x + dir.x * z));
        } else if origin.y != v0 {
            return None;
        }
    }
    let sign = if far.first()?.1 < far[0].0 { 1.0 } else { -1.0 };
    for run in &mut far {
        *run = if sign > 0.0 { (run.1, run.0) } else { *run };
    }
    far.sort_by(|x, y| x.0.total_cmp(&y.0));
    let same = |x: f64, y: f64| (x - y).abs() <= 1e-12 * (u1 - u0);
    let covered = same(far[0].0, u0)
        && same(far[far.len() - 1].1, u1)
        && far.iter().all(|r| r.0 < r.1)
        && far.windows(2).all(|w| same(w[0].1, w[1].0));
    covered.then_some(sign)
}

/// [`face_moments_anew`]'s values for face `f`, where it is the whole of a wall that repeats:
/// the first piece's integrals, to the share of `tol` one piece has, carried to every piece.
pub(super) fn moments(
    b: &Brep,
    f: FaceId,
    c: Point3,
    scale: f64,
    rel: f64,
    (inner_v, lo): (bool, f64),
) -> Option<[f64; 11]> {
    let s = &b.face(f).surface;
    let Surface::Nurbs(n) = s else {
        return None;
    };
    if !inner_v {
        return None;
    }
    let wall = n.repeats()?;
    let sign = whole(b, f, n, lo)?;
    let m = &wall.motion;
    let ((u0, _), (v0, v1)) = n.domain();
    let u1 = u0 + wall.step;
    // About the point of the axis beside the piece, so that its coordinates stay small.
    let middle = n.eval(0.5 * (u0 + u1), 0.5 * (v0 + v1));
    let o = m.origin + m.axis * (middle - m.origin).dot(m.axis);
    // Carried to a piece, each value is multiplied by its centre's distance from `c`, at most
    // about `scale`, once for each length it lacks of the moments'.
    let share = rel / wall.pieces as f64;
    let degree = |k: usize| match k {
        0..YN | SIZE => 2,
        YN..YYN | FLUX => 3,
        YYN..FLUX | Y_FLUX..YY_FLUX => 4,
        _ => 5,
    };
    let tol: [f64; VALUES] = std::array::from_fn(|k| share * scale.powi(degree(k)));
    let tail = tail_weights(24);
    let settle = Settle {
        area: SIZE,
        tol: tol[SIZE] / wall.step,
        tail: &tail,
    };
    let strip = |u: f64| {
        let line = n.rule_line(true, u);
        inner_rule(
            s,
            Some(&line),
            true,
            24,
            (v0, u, v1),
            &|p, normal| values(o, p, normal),
            Some(settle),
        )
    };
    let g = integrate_pieces(&strip, &[u0, u1], tol, rel, &|| false);
    let at3 = |k: usize| Vec3::new(g[k], g[k + 1], g[k + 2]);
    let normal = at3(N);
    let yn: [Vec3; 3] = std::array::from_fn(|i| at3(YN + 3 * i));
    let yyn: [Vec3; 6] = std::array::from_fn(|i| at3(YYN + 3 * i));
    let y_flux = at3(Y_FLUX);
    let mut sum = [0.0; 11];
    for k in 0..wall.pieces {
        let pose = m.pose(wall.step * k as f64);
        // The centre from `c`, and it in the first piece's own directions: with `x = y + d`
        // there, `x·n = y·n + d·n`.
        let away = pose.point(o) - c;
        let axes = [Vec3::X, Vec3::Y, Vec3::Z].map(|e| pose.vector(e));
        let d = Vec3::new(axes[0].dot(away), axes[1].dot(away), axes[2].dot(away));
        // ∫ y(x·n) and ∫ x·n, then ∫ x(x·n) and ∫ xx(x·n).
        let flux = g[FLUX] + d.dot(normal);
        let y1 = y_flux + Vec3::new(yn[0].dot(d), yn[1].dot(d), yn[2].dot(d));
        let first = y1 + d * flux;
        let mut second = [[0.0; 3]; 3];
        for (at, (i, j)) in PAIRS.into_iter().enumerate() {
            let yy = g[YY_FLUX + at] + yyn[at].dot(d);
            let x = yy + y1[i] * d[j] + d[i] * y1[j] + d[i] * d[j] * flux;
            (second[i][j], second[j][i]) = (x, x);
        }
        // Back in the world's directions.
        let turned = axes[0] * first.x + axes[1] * first.y + axes[2] * first.z;
        sum[0] += flux / 3.0;
        for i in 0..3 {
            sum[1 + i] += turned[i] / 4.0;
        }
        for (at, (i, j)) in PAIRS.into_iter().enumerate() {
            let mut x = 0.0;
            for p in 0..3 {
                for q in 0..3 {
                    x += axes[p][i] * second[p][q] * axes[q][j];
                }
            }
            sum[4 + at] += x / 5.0;
        }
        sum[AREA] += g[SIZE];
    }
    Some(sum.map(|x| sign * x))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{geom::BSpline, math::Frame, profile::Profile, sweep::along_curve};

    /// A disc of radius ½, 1.5 off the axis, swept 10 up it over 16 turns.
    fn tube(at: &Frame) -> Brep {
        let ctrl = (0..4)
            .map(|k| at.to_world(Vec3::Z * (10.0 * k as f64 / 3.0)))
            .collect();
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let path = Curve::BSpline(BSpline::new(3, knots, ctrl).unwrap());
        let disc = Profile::circle(Vec2::new(1.5, 0.0), 1.0);
        along_curve(&disc, at, &path, (0.0, 1.0), 16.0 * TAU, "t").unwrap()
    }

    fn wall(b: &Brep) -> FaceId {
        let spline = |f: &FaceId| matches!(b.face(*f).surface, Surface::Nurbs(_));
        b.face_ids().find(spline).unwrap()
    }

    /// The same face on the same spline with no record of its sweep is integrated all along, and
    /// its eleven values are those one piece carried round gives: two sums of the same integrals,
    /// each settled to 1e-14 of the size's power, which rounding in a few thousand pieces, and
    /// pieces that are copies of the first only to 1e-11 of a length, keep to 1e-10 of it.
    #[test]
    fn a_wall_of_many_turns_measures_as_its_first_piece_carried_round() {
        let at = Frame::new(
            Vec3::new(3.0, -2.0, 1.0),
            Vec3::new(0.2, 0.5, 0.9),
            Vec3::new(1.0, -0.3, 0.0),
        )
        .unwrap();
        let mut b = tube(&at);
        for flip in [false, true] {
            if flip {
                b.transform(&crate::math::Transform::rotation(Vec3::X, Vec3::Y, 2.0));
            }
            let f = wall(&b);
            let Surface::Nurbs(n) = b.face(f).surface.clone() else {
                unreachable!()
            };
            let mut plain = b.clone();
            let bare = n.with_control_points(n.control_points().to_vec()).unwrap();
            assert!(n.repeats().is_some() && bare.repeats().is_none());
            plain.face_mut(f).surface = Surface::Nurbs(Box::new(bare));
            for (c, scale) in [(at.origin, 12.0), (Vec3::new(-8.0, 5.0, 2.0), 30.0)] {
                let (inner_v, lo, _) = inner_start(&b, f).unwrap();
                assert!(moments(&b, f, c, scale, EXACT, (inner_v, lo)).is_some());
                assert!(moments(&plain, f, c, scale, EXACT, (inner_v, lo)).is_none());
                let got = face_moments_anew(&b, f, c, scale, None);
                let want = face_moments_anew(&plain, f, c, scale, None);
                for (k, (x, y)) in got.iter().zip(want).enumerate() {
                    let size = scale.powi([3, 4, 4, 4, 5, 5, 5, 5, 5, 5, 2][k]);
                    assert!((x - y).abs() <= 1e-10 * size, "{k}: {x} {y}");
                }
            }
        }
    }

    /// Each section square to the axis is the disc, so the volume is `π·¼·10`. Over whole turns
    /// the discs' centres average to the axis, so the centre of mass is the axis's middle, and
    /// `∫x²` averages the disc's second moments about both axes, `V·(1.5²/2 + ¼·¼)`.
    #[test]
    fn a_tube_of_many_turns_has_the_moments_of_its_turning_disc() {
        let b = tube(&Frame::WORLD);
        let v = 0.5 * TAU * 2.5;
        assert!((volume(&b) - v).abs() < 1e-9 * v, "{}", volume(&b));
        let m = mass_properties(&b);
        assert!(m.centre.dist(Vec3::Z * 5.0) < 1e-9, "{:?}", m.centre);
    }
}
