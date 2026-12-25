//! Detecting rigid copies among a scene's bodies so identical parts share rays, meshes, and
//! face domains.

use crate::{
    geom::{BSpline, Curve, NurbsCurve, NurbsSurface, Surface},
    hash::HashMap,
    math::{Frame, Point3, Transform},
    measure::loose_bbox,
    tol,
    topo::{Brep, PCurve},
};

/// Upper bound on congruence tolerance so large bodies (`scale >= 1e5`) never merge parts that
/// differ by `tol::LINEAR` or more.
const MAX_DEDUP_EPS: f64 = 0.1 * tol::LINEAR;

/// One body in a scene mapped back to its prototype body by an exact rigid motion.
#[derive(Clone, Copy, Debug)]
pub(super) struct BodyInstance {
    /// Index into the deduplicated `protos` slice.
    pub(super) proto: usize,
    /// Rigid motion taking `protos[proto]` to this body.
    pub(super) to_world: Transform,
    /// Inverse of `to_world`, taking this body back to `protos[proto]`.
    pub(super) to_local: Transform,
    /// True when `to_world` is the identity motion.
    pub(super) is_identity: bool,
}

type BucketKey = (usize, usize, usize, usize, usize, u64);

/// Groups `bodies` into unique rigid prototypes `(protos, instances)`, where `protos[k]` is the
/// index in `bodies` of prototype `k`, and `instances[i]` maps `bodies[protos[inst.proto]]` to
/// `bodies[i]` by an exact proper rigid motion.
pub(super) fn dedup_bodies(bodies: &[&Brep]) -> (Vec<usize>, Vec<BodyInstance>) {
    if bodies.len() <= 1 {
        let protos: Vec<usize> = (0..bodies.len()).collect();
        let instances = (0..bodies.len())
            .map(|i| BodyInstance {
                proto: i,
                to_world: Transform::IDENTITY,
                to_local: Transform::IDENTITY,
                is_identity: true,
            })
            .collect();
        return (protos, instances);
    }

    let mut protos: Vec<usize> = Vec::new();
    let mut proto_scales: Vec<f64> = Vec::new();
    let mut buckets: HashMap<BucketKey, Vec<usize>> = HashMap::default();
    let mut instances = Vec::with_capacity(bodies.len());

    for (i, &b) in bodies.iter().enumerate() {
        if b.face_count() == 0 {
            let proto = protos.len();
            protos.push(i);
            proto_scales.push(1.0);
            instances.push(BodyInstance {
                proto,
                to_world: Transform::IDENTITY,
                to_local: Transform::IDENTITY,
                is_identity: true,
            });
            continue;
        }
        let key = bucket_key(b);
        let mut matched: Option<BodyInstance> = None;
        if let Some(cands) = buckets.get(&key) {
            for &p_idx in cands {
                let proto = bodies[protos[p_idx]];
                if std::ptr::eq(proto, b) {
                    matched = Some(BodyInstance {
                        proto: p_idx,
                        to_world: Transform::IDENTITY,
                        to_local: Transform::IDENTITY,
                        is_identity: true,
                    });
                    break;
                }
                let scale = proto_scales[p_idx];
                if let Some(t) = rigid_between(proto, b, scale) {
                    let is_id = is_identity_transform(&t, scale);
                    let (to_world, to_local) = if is_id {
                        (Transform::IDENTITY, Transform::IDENTITY)
                    } else {
                        (t, t.inverse())
                    };
                    matched = Some(BodyInstance {
                        proto: p_idx,
                        to_world,
                        to_local,
                        is_identity: is_id,
                    });
                    break;
                }
            }
        }
        if let Some(inst) = matched {
            instances.push(inst);
        } else {
            let p_idx = protos.len();
            protos.push(i);
            let diag = loose_bbox(b).diagonal();
            proto_scales.push(if diag.is_finite() { diag.max(1.0) } else { 1.0 });
            buckets.entry(key).or_default().push(p_idx);
            instances.push(BodyInstance {
                proto: p_idx,
                to_world: Transform::IDENTITY,
                to_local: Transform::IDENTITY,
                is_identity: true,
            });
        }
    }

    (protos, instances)
}

fn bucket_key(b: &Brep) -> BucketKey {
    let mut hash: u64 = 0xcbf2_9ce4_8422_2325;
    for f in b.face_ids() {
        let face = b.face(f);
        let kind: u64 = match &face.surface {
            Surface::Plane(_) => 1,
            Surface::Cylinder(_) => 2,
            Surface::Cone(_) => 3,
            Surface::Sphere(_) => 4,
            Surface::Torus(_) => 5,
            Surface::Extrusion(_) => 6,
            Surface::Revolution(_) => 7,
            Surface::Ruled(_) => 8,
            Surface::Nurbs(_) => 9,
        };
        let tag = (kind << 1) | u64::from(face.reversed);
        hash ^= tag;
        hash = hash.wrapping_mul(0x1000_0000_01b3);
    }
    (
        b.face_count(),
        b.edge_ids().count(),
        b.vertex_ids().count(),
        b.shell_ids().count(),
        b.solid_ids().count(),
        hash,
    )
}

fn is_identity_transform(t: &Transform, scale: f64) -> bool {
    let eps = (1e-12 * scale).min(0.01 * tol::LINEAR);
    t.t.norm() <= eps
        && (0..3).all(|i| {
            (0..3).all(|j| {
                let want = if i == j { 1.0 } else { 0.0 };
                (t.r[i][j] - want).abs() <= 1e-12
            })
        })
}

/// Finds and verifies a proper rigid motion taking `proto` to `other`, or `None` if they are not
/// congruent in the same entity order.
fn rigid_between(proto: &Brep, other: &Brep, scale: f64) -> Option<Transform> {
    let eps = (1e-10 * scale).min(MAX_DEDUP_EPS);
    // Fast path: pure translation (covers identical instances at parallel orientations).
    if let Some(v0) = proto.vertex_ids().next() {
        let shift = other.vertex(v0).point - proto.vertex(v0).point;
        let cand = Transform::translation(shift);
        let quick_ok = proto.vertex_ids().take(4).all(|v| {
            cand.point(proto.vertex(v).point)
                .dist(other.vertex(v).point)
                <= eps
        });
        if quick_ok && is_rigid_copy(proto, other, &cand, eps) {
            return Some(cand);
        }
    }
    let cand = candidate_rigid(proto, other, scale)?;
    is_rigid_copy(proto, other, &cand, eps).then_some(cand)
}

fn candidate_rigid(proto: &Brep, other: &Brep, scale: f64) -> Option<Transform> {
    let v_count = proto.vertex_ids().count();
    if v_count >= 3 {
        let v0 = proto.vertex_ids().next()?;
        let p0 = proto.vertex(v0).point;
        let mut i1 = None;
        let mut best_d = 0.0;
        for v in proto.vertex_ids().skip(1) {
            let d = proto.vertex(v).point.dist(p0);
            if d > best_d {
                best_d = d;
                i1 = Some(v);
            }
        }
        if let Some(v1) = i1
            && best_d > 1e-9 * scale
        {
            let e1 = proto.vertex(v1).point - p0;
            let mut i2 = None;
            let mut best_area = 0.0;
            for v in proto.vertex_ids().skip(1) {
                let area = e1.cross(proto.vertex(v).point - p0).norm();
                if area > best_area {
                    best_area = area;
                    i2 = Some(v);
                }
            }
            if let Some(v2) = i2
                && best_area > 1e-9 * best_d * best_d
            {
                let fp = frame_from_triangle(
                    proto.vertex(v0).point,
                    proto.vertex(v1).point,
                    proto.vertex(v2).point,
                )?;
                let fb = frame_from_triangle(
                    other.vertex(v0).point,
                    other.vertex(v1).point,
                    other.vertex(v2).point,
                )?;
                let raw = fp.to_transform().inverse().then(&fb.to_transform());
                return Transform::rigid(raw.r, raw.t).ok();
            }
        }
    }
    // Fallback for solids with <= 2 vertices or collinear vertices (cylinders, spheres, tori).
    for f in proto.face_ids() {
        if let (Some(fp), Some(fb)) = (
            surface_frame(&proto.face(f).surface),
            surface_frame(&other.face(f).surface),
        ) {
            let raw = fp.to_transform().inverse().then(&fb.to_transform());
            return Transform::rigid(raw.r, raw.t).ok();
        }
    }
    None
}

fn frame_from_triangle(a: Point3, b: Point3, c: Point3) -> Option<Frame> {
    let x = (b - a).unit()?;
    let z = x.cross(c - a).unit()?;
    Frame::new(a, z, x).ok()
}

fn surface_frame(s: &Surface) -> Option<Frame> {
    match s {
        Surface::Plane(p) => Some(p.frame),
        Surface::Cylinder(c) => Some(c.frame),
        Surface::Cone(c) => Some(c.frame),
        Surface::Sphere(s) => Some(s.frame),
        Surface::Torus(t) => Some(t.frame),
        _ => None,
    }
}

fn is_rigid_copy(proto: &Brep, other: &Brep, t: &Transform, eps: f64) -> bool {
    if proto.coedge_ids().count() != other.coedge_ids().count()
        || proto.loop_ids().count() != other.loop_ids().count()
    {
        return false;
    }
    for v in proto.vertex_ids() {
        if t.point(proto.vertex(v).point).dist(other.vertex(v).point) > eps {
            return false;
        }
    }
    if proto.tolerant() != other.tolerant() {
        return false;
    }
    for sh in proto.shell_ids() {
        let (a, b) = (proto.shell(sh), other.shell(sh));
        if a.solid != b.solid || a.faces != b.faces {
            return false;
        }
    }
    for so in proto.solid_ids() {
        let (a, b) = (proto.solid(so), other.solid(so));
        if a.outer != b.outer || a.shells != b.shells {
            return false;
        }
    }
    for lp in proto.loop_ids() {
        let (a, b) = (proto.lp(lp), other.lp(lp));
        if a.face != b.face || a.coedges != b.coedges {
            return false;
        }
    }
    for co in proto.coedge_ids() {
        let (a, b) = (proto.coedge(co), other.coedge(co));
        if a.edge != b.edge
            || a.reversed != b.reversed
            || a.lp != b.lp
            || !pcurve_matches(&a.pcurve, &b.pcurve)
        {
            return false;
        }
    }
    for e in proto.edge_ids() {
        let (a, b) = (proto.edge(e), other.edge(e));
        let range_tol = |r: f64| (1e-11 * (1.0 + r.abs())).min(MAX_DEDUP_EPS);
        if a.start != b.start
            || a.end != b.end
            || (a.range.0 - b.range.0).abs() > range_tol(a.range.0)
            || (a.range.1 - b.range.1).abs() > range_tol(a.range.1)
        {
            return false;
        }
        match (&a.curve, &b.curve) {
            (None, None) => {}
            (Some(ca), Some(cb)) if curve_matches(ca, cb, t, eps) => {}
            _ => return false,
        }
    }
    for f in proto.face_ids() {
        let (a, b) = (proto.face(f), other.face(f));
        if a.reversed != b.reversed
            || a.shell != b.shell
            || a.loops != b.loops
            || !surface_matches(&a.surface, &b.surface, t, eps)
        {
            return false;
        }
    }
    true
}

fn pcurve_tol(norm: f64) -> f64 {
    (1e-11 * (1.0 + norm)).min(MAX_DEDUP_EPS)
}

fn pcurve_matches(a: &PCurve, b: &PCurve) -> bool {
    match (a, b) {
        (
            PCurve::Affine {
                origin: oa,
                dir: da,
            },
            PCurve::Affine {
                origin: ob,
                dir: db,
            },
        ) => {
            oa.dist(*ob) <= pcurve_tol(oa.norm().max(ob.norm()))
                && da.dist(*db) <= pcurve_tol(da.norm().max(db.norm()))
        }
        (PCurve::Projected { seed: sa }, PCurve::Projected { seed: sb }) => {
            sa.dist(*sb) <= pcurve_tol(sa.norm().max(sb.norm()))
        }
        (PCurve::Spline { uv: sa }, PCurve::Spline { uv: sb }) => sa == sb,
        _ => false,
    }
}

fn frame_matches(a: &Frame, b: &Frame, t: &Transform, eps: f64) -> bool {
    t.point(a.origin).dist(b.origin) <= eps
        && t.vector(a.x).dist(b.x) <= 1e-10
        && t.vector(a.y).dist(b.y) <= 1e-10
        && t.vector(a.z).dist(b.z) <= 1e-10
}

fn slice_close(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len()
        && a.iter().zip(b).all(|(&x, &y)| {
            (x - y).abs() <= (1e-12 * (1.0 + x.abs().max(y.abs()))).min(MAX_DEDUP_EPS)
        })
}

fn bspline_matches(a: &BSpline, b: &BSpline, t: &Transform, eps: f64) -> bool {
    a.degree() == b.degree()
        && a.is_periodic() == b.is_periodic()
        && slice_close(a.knots(), b.knots())
        && a.control_points().len() == b.control_points().len()
        && a.control_points()
            .iter()
            .zip(b.control_points())
            .all(|(&pa, &pb)| t.point(pa).dist(pb) <= eps)
}

fn nurbs_curve_matches(a: &NurbsCurve, b: &NurbsCurve, t: &Transform, eps: f64) -> bool {
    let period_ok = match (a.period(), b.period()) {
        (None, None) => true,
        (Some(pa), Some(pb)) => (pa - pb).abs() <= 1e-12 * (1.0 + pa.abs()),
        _ => false,
    };
    let weights_ok = match (a.weights(), b.weights()) {
        (None, None) => true,
        (Some(wa), Some(wb)) => slice_close(wa, wb),
        _ => false,
    };
    a.degree() == b.degree()
        && period_ok
        && weights_ok
        && slice_close(a.knots(), b.knots())
        && a.control_points().len() == b.control_points().len()
        && a.control_points()
            .iter()
            .zip(b.control_points())
            .all(|(&pa, &pb)| t.point(pa).dist(pb) <= eps)
}

fn nurbs_surface_matches(a: &NurbsSurface, b: &NurbsSurface, t: &Transform, eps: f64) -> bool {
    let opt_close = |x: Option<f64>, y: Option<f64>| match (x, y) {
        (None, None) => true,
        (Some(xa), Some(xb)) => (xa - xb).abs() <= 1e-12 * (1.0 + xa.abs()),
        _ => false,
    };
    let weights_ok = match (a.weights(), b.weights()) {
        (None, None) => true,
        (Some(wa), Some(wb)) => slice_close(wa, wb),
        _ => false,
    };
    let (au, av) = a.knots();
    let (bu, bv) = b.knots();
    a.degrees() == b.degrees()
        && a.counts() == b.counts()
        && opt_close(a.u_period(), b.u_period())
        && opt_close(a.v_period(), b.v_period())
        && weights_ok
        && slice_close(au, bu)
        && slice_close(av, bv)
        && a.control_points().len() == b.control_points().len()
        && a.control_points()
            .iter()
            .zip(b.control_points())
            .all(|(&pa, &pb)| t.point(pa).dist(pb) <= eps)
}

fn curve_matches(a: &Curve, b: &Curve, t: &Transform, eps: f64) -> bool {
    match (a, b) {
        (Curve::Line(la), Curve::Line(lb)) => {
            t.point(la.origin).dist(lb.origin) <= eps && t.vector(la.dir).dist(lb.dir) <= 1e-10
        }
        (Curve::Circle(ca), Curve::Circle(cb)) => {
            (ca.radius - cb.radius).abs() <= eps && frame_matches(&ca.frame, &cb.frame, t, eps)
        }
        (Curve::Ellipse(ea), Curve::Ellipse(eb)) => {
            (ea.major - eb.major).abs() <= eps
                && (ea.minor - eb.minor).abs() <= eps
                && frame_matches(&ea.frame, &eb.frame, t, eps)
        }
        (Curve::BSpline(ba), Curve::BSpline(bb)) => bspline_matches(ba, bb, t, eps),
        (Curve::Nurbs(na), Curve::Nurbs(nb)) => nurbs_curve_matches(na, nb, t, eps),
        (Curve::Intersection(ia), Curve::Intersection(ib)) => {
            bspline_matches(&ia.approx, &ib.approx, t, eps)
                && surface_matches(&ia.surfaces[0], &ib.surfaces[0], t, eps)
                && surface_matches(&ia.surfaces[1], &ib.surfaces[1], t, eps)
        }
        _ => false,
    }
}

fn surface_matches(a: &Surface, b: &Surface, t: &Transform, eps: f64) -> bool {
    match (a, b) {
        (Surface::Plane(pa), Surface::Plane(pb)) => frame_matches(&pa.frame, &pb.frame, t, eps),
        (Surface::Cylinder(ca), Surface::Cylinder(cb)) => {
            (ca.radius - cb.radius).abs() <= eps && frame_matches(&ca.frame, &cb.frame, t, eps)
        }
        (Surface::Cone(ca), Surface::Cone(cb)) => {
            (ca.radius - cb.radius).abs() <= eps
                && (ca.half_angle - cb.half_angle).abs() <= 1e-10
                && frame_matches(&ca.frame, &cb.frame, t, eps)
        }
        (Surface::Sphere(sa), Surface::Sphere(sb)) => {
            (sa.radius - sb.radius).abs() <= eps && frame_matches(&sa.frame, &sb.frame, t, eps)
        }
        (Surface::Torus(ta), Surface::Torus(tb)) => {
            (ta.major - tb.major).abs() <= eps
                && (ta.minor - tb.minor).abs() <= eps
                && frame_matches(&ta.frame, &tb.frame, t, eps)
        }
        (Surface::Extrusion(ea), Surface::Extrusion(eb)) => {
            t.vector(ea.dir).dist(eb.dir) <= 1e-10 && curve_matches(&ea.curve, &eb.curve, t, eps)
        }
        (Surface::Revolution(ra), Surface::Revolution(rb)) => {
            t.point(ra.origin).dist(rb.origin) <= eps
                && t.vector(ra.axis).dist(rb.axis) <= 1e-10
                && curve_matches(&ra.curve, &rb.curve, t, eps)
        }
        (Surface::Ruled(ra), Surface::Ruled(rb)) => {
            (ra.a_range.0 - rb.a_range.0).abs() <= 1e-11
                && (ra.a_range.1 - rb.a_range.1).abs() <= 1e-11
                && (ra.b_range.0 - rb.b_range.0).abs() <= 1e-11
                && (ra.b_range.1 - rb.b_range.1).abs() <= 1e-11
                && curve_matches(&ra.a, &rb.a, t, eps)
                && curve_matches(&ra.b, &rb.b, t, eps)
        }
        (Surface::Nurbs(na), Surface::Nurbs(nb)) => nurbs_surface_matches(na, nb, t, eps),
        _ => false,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{math::Vec3, primitive};

    #[test]
    fn dedup_groups_translated_rotated_renamed_and_rejects_scaled_mirrored_or_tolerant() {
        let base = primitive::block(&Frame::WORLD, Vec3::new(4.0, 2.0, 1.0), "b").unwrap();
        let mut moved = base.clone();
        moved.transform(&Transform::translation(Vec3::new(10.0, -5.0, 3.0)));
        let mut rotated = base.clone();
        let rot = Transform::rotation(
            Point3::new(1.0, 2.0, 3.0),
            Vec3::new(1.0, 2.0, 3.0).unit().unwrap(),
            0.7,
        );
        rotated.transform(&rot);
        let mut renamed =
            primitive::block(&Frame::WORLD, Vec3::new(4.0, 2.0, 1.0), "other_name").unwrap();
        renamed.transform(&rot);
        let mut mirrored = base.clone();
        mirrored
            .transform_similar(
                [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
                Vec3::ZERO,
            )
            .unwrap();
        let different = primitive::block(&Frame::WORLD, Vec3::new(5.0, 2.0, 1.0), "d").unwrap();
        let mut widened = base.clone();
        let e0 = widened.edge_ids().next().unwrap();
        widened.set_edge_tolerance(e0, 1e-3);

        let cyl = primitive::cylinder(&Frame::WORLD, 2.0, 6.0, "c").unwrap();
        let mut cyl_rot = cyl.clone();
        cyl_rot.transform(&rot);

        let bodies = [
            &base, &moved, &rotated, &renamed, &mirrored, &different, &widened, &cyl, &cyl_rot,
        ];
        let (protos, insts) = dedup_bodies(&bodies);
        assert_eq!(protos.len(), 5);
        assert_eq!(insts[0].proto, insts[1].proto);
        assert_eq!(insts[0].proto, insts[2].proto);
        assert_eq!(insts[0].proto, insts[3].proto);
        assert_ne!(insts[0].proto, insts[4].proto);
        assert_ne!(insts[0].proto, insts[5].proto);
        assert_ne!(insts[0].proto, insts[6].proto);
        assert_eq!(insts[7].proto, insts[8].proto);
        for v in base.vertex_ids() {
            assert!(
                insts[2]
                    .to_world
                    .point(base.vertex(v).point)
                    .dist(rotated.vertex(v).point)
                    <= 1e-10
            );
        }
    }

    #[test]
    fn dedup_rejects_linear_tolerance_differences_on_large_bodies() {
        for &(sz, delta) in &[
            (1e5, 1e-7),
            (1e5, 1e-6),
            (1e6, 1e-7),
            (1e6, 1e-5),
            (1e8, 1e-7),
        ] {
            let a = primitive::block(&Frame::WORLD, Vec3::new(sz, sz, sz), "a").unwrap();
            let b = primitive::block(&Frame::WORLD, Vec3::new(sz + delta, sz, sz), "b").unwrap();
            let (protos, _) = dedup_bodies(&[&a, &b]);
            assert_eq!(
                protos.len(),
                2,
                "large block sz={sz} dx={delta} must not merge as congruent"
            );

            let ca = primitive::cylinder(&Frame::WORLD, sz, sz, "ca").unwrap();
            let cb = primitive::cylinder(&Frame::WORLD, sz + delta, sz, "cb").unwrap();
            let (cprotos, _) = dedup_bodies(&[&ca, &cb]);
            assert_eq!(
                cprotos.len(),
                2,
                "large cylinder r={sz} dr={delta} must not merge as congruent"
            );
        }

        // Identical large bodies translated rigidly still deduplicate safely.
        for sz in [1e5_f64, 1e6] {
            let a = primitive::block(&Frame::WORLD, Vec3::new(sz, sz, sz), "a").unwrap();
            let mut moved = a.clone();
            moved.transform(&Transform::translation(Vec3::new(2.0 * sz, -sz, 0.5 * sz)));
            let (protos, insts) = dedup_bodies(&[&a, &moved]);
            assert_eq!(protos.len(), 1, "translated identical sz={sz} should merge");
            assert_eq!(insts[0].proto, insts[1].proto);
        }

        // Normal bodies placed far from origin still deduplicate under translation and rotation,
        // while a `tol::LINEAR` size difference there is still rejected.
        let small = primitive::block(&Frame::WORLD, Vec3::new(10.0, 6.0, 4.0), "s").unwrap();
        let small_dx =
            primitive::block(&Frame::WORLD, Vec3::new(10.0 + 1e-7, 6.0, 4.0), "s2").unwrap();
        let rot = Transform::rotation(Point3::ZERO, Vec3::new(0.3, 0.5, 0.8).unit().unwrap(), 0.7);
        for dist in [1e5_f64, 1e6] {
            let far = Transform::translation(Vec3::new(dist, -dist, 0.5 * dist));
            let mut a = small.clone();
            a.transform(&far);
            let mut b = small.clone();
            b.transform(&rot.then(&far));
            let (protos, _) = dedup_bodies(&[&a, &b]);
            assert_eq!(protos.len(), 1, "far-from-origin rotated match at {dist}");

            let mut c = small_dx.clone();
            c.transform(&far);
            let (protos_dx, _) = dedup_bodies(&[&a, &c]);
            assert_eq!(
                protos_dx.len(),
                2,
                "far-from-origin dx=1e-7 must not merge at {dist}"
            );
        }
    }
}
