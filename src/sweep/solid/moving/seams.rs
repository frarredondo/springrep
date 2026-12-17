//! A band's seam turned off the curve its face grazes along where the motion starts or stops.
//!
//! A seam is no feature of the solid's shape: it is where a band's parameters close. Where it lies
//! along the curve its face grazes along at an instant a span starts or ends, as a cylinder's does
//! when the motion starts tangent to it along the ruling the seam was drawn on, the edge grazes
//! along its whole length then, and the grazing curves of the sweep leave it at a point the cut of
//! the body there has no vertex at. The band's seam is turned about its axis to where it grazes
//! least at every such instant, as booleans turn a seam to meet another band's.

use super::{Motion, held, stills};
use crate::{
    geom::{Curve, Surface},
    math::{Frame, Point3, Transform, Vec3},
    measure,
    topo::{Brep, EdgeId, FaceId},
};

/// Points read along a seam.
const ALONG: usize = 16;

/// Turns of a band its seam may be turned to: whole fractions of a turn.
const TURNS: usize = 64;

/// The body with each free band's seam that grazes along its whole length at an instant a span of
/// `motion` starts or ends turned off it, or `None` where no seam does.
pub(super) fn turned_off(body: &Brep, motion: &Motion) -> Option<Brep> {
    let mut stops = vec![0.0];
    stops.extend(stills(body, motion));
    stops.push(1.0);
    let size = measure::bbox(body).diagonal();
    let mut out: Option<Brep> = None;
    for f in body.face_ids() {
        let Some(frame) = band_frame(&body.face(f).surface) else {
            continue;
        };
        let Some(seam) = meridian(body, f, &frame) else {
            continue;
        };
        let pts = along(body, f, seam);
        if pts.is_empty() || !body.band_turns_freely(f, &frame) {
            continue;
        }
        // How far from grazing the seam turned by `angle` stays at the least, as a share of the
        // speed: the rate at each point read along it at each instant a span starts or ends,
        // where the face is not held in its own surface (there all of it grazes).
        let least = |angle: f64| -> f64 {
            let turn = Transform::rotation(frame.origin, frame.z, angle);
            let mut least = f64::INFINITY;
            for &tau in &stops {
                if held(body, motion, f, tau) {
                    continue;
                }
                let tw = motion.body_twist(tau);
                let speed = tw.omega.norm() * size + tw.v.norm();
                for &(p, n) in &pts {
                    let (p, n) = (turn.point(p), turn.vector(n));
                    least = least.min(n.dot(tw.at(p)).abs() / speed.max(1e-300));
                }
            }
            least
        };
        if least(0.0) > 1e-12 {
            continue;
        }
        let angle = (1..TURNS)
            .map(|k| std::f64::consts::TAU * k as f64 / TURNS as f64)
            .max_by(|a, b| least(*a).total_cmp(&least(*b)))
            .expect("a seam has turns to take");
        let b = out.get_or_insert_with(|| body.clone());
        b.turn_seam(f, &Transform::rotation(frame.origin, frame.z, angle), angle);
    }
    out
}

/// The frame of a band about an axis, whose seam a turn about the axis moves.
fn band_frame(s: &Surface) -> Option<Frame> {
    match s {
        Surface::Cylinder(c) => Some(c.frame),
        Surface::Cone(c) => Some(c.frame),
        Surface::Sphere(s) => Some(s.frame),
        Surface::Torus(t) => Some(t.frame),
        _ => None,
    }
}

/// The seam of face `f` that runs across the turns about the axis: an edge both of whose uses are
/// the face's, other than a whole circle about the axis (a torus's other seam).
fn meridian(body: &Brep, f: FaceId, frame: &Frame) -> Option<EdgeId> {
    let lp = *body.face(f).loops.first()?;
    body.lp(lp).coedges.iter().find_map(|&c| {
        let e = body.coedge(c).edge;
        let uses = body.edge_uses(e);
        let own = uses.len() == 2 && uses.iter().all(|&d| body.coedge_face(d) == f);
        let about_axis = matches!(
            &body.edge(e).curve,
            Some(Curve::Circle(c)) if c.frame.z.cross(frame.z).norm() <= 1e-9
        );
        (own && !about_axis).then_some(e)
    })
}

/// Points inside seam `e` of face `f`, each with the face's outward normal there.
fn along(body: &Brep, f: FaceId, e: EdgeId) -> Vec<(Point3, Vec3)> {
    let face = body.face(f);
    let out = if face.reversed { -1.0 } else { 1.0 };
    let Some(curve) = &body.edge(e).curve else {
        return Vec::new();
    };
    let (a, b) = body.edge(e).range;
    (1..ALONG)
        .map(|k| {
            let p = curve.eval(a + (b - a) * k as f64 / ALONG as f64);
            let uv = face.surface.project(p);
            (p, face.surface.normal(uv.x, uv.y) * out)
        })
        .collect()
}
