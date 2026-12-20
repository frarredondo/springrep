//! A band's seam turned off the curve its face grazes along where the motion starts or stops.
//!
//! A seam is no feature of the solid's shape: it is where a band's parameters close. Where it lies
//! along the curve its face grazes along at an instant a span starts or ends, as a cylinder's does
//! when the motion starts tangent to it along the ruling the seam was drawn on, the edge grazes
//! along its whole length then, and the grazing curves of the sweep leave it at a point the cut of
//! the body there has no vertex at. The band's seam is turned about its axis to where it grazes
//! least at every such instant, as booleans turn a seam to meet another band's.
//!
//! A whole sphere's axis is free too. Its rate is `n·W` for `W` its center's velocity, so it grazes
//! along the great circle across `W`; where `W` lies across the axis, that circle runs through both
//! poles, along the seam and the meridian half a turn from it, and the curve's place along the
//! meridians, `v = atan2(−e(u)·W, z·W)`, has no value there. A ball whose center moves across its
//! axis where a span starts or ends is turned about its center to the way its center moves on the
//! whole, which leaves it the same solid.

use super::{
    super::funnel::{
        iv::{D, Iv3},
        twist,
    },
    Motion, held, stills,
};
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
    if let Some(ball) = ball_turned(body, motion, &stops, size) {
        return Some(ball);
    }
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
                if held(body, motion, size, f, tau) {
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

/// Instants along the motion the way a ball's center moves on the whole is read at.
const WAYS: usize = 64;

/// `body`, where it is one whole sphere whose center moves across its axis at one of `stops`,
/// turned about its center so its axis runs the way the center moves on the whole: the mean of the
/// center's direction of motion over the motion. `None` where it is no such ball, or where the
/// center moves no way on the whole.
fn ball_turned(body: &Brep, motion: &Motion, stops: &[f64], size: f64) -> Option<Brep> {
    let mut faces = body.face_ids();
    let (Some(f), None) = (faces.next(), faces.next()) else {
        return None;
    };
    let Surface::Sphere(sphere) = &body.face(f).surface else {
        return None;
    };
    let (c, z) = (sphere.frame.origin, sphere.frame.z);
    let across = stops.iter().any(|&tau| {
        let tw = motion.body_twist(tau);
        let speed = tw.omega.norm() * size + tw.v.norm();
        z.dot(tw.at(c)).abs() <= 1e-12 * speed
    });
    if !across {
        return None;
    }
    let way = (0..=WAYS)
        .filter_map(|k| motion.body_twist(k as f64 / WAYS as f64).at(c).unit())
        .fold(Vec3::ZERO, |sum, w| sum + w)
        .unit()?;
    let axis = z.cross(way);
    let angle = axis.norm().atan2(z.dot(way));
    let turn = Transform::rotation(c, axis.unit()?, angle);
    let mut b = body.clone();
    b.transform(&turn);
    Some(b)
}

/// The least cosine between a ball's axis and the way its center moves, over a stretch of the
/// motion the ball is swept over with that axis: the grazing circle, across the way, then stays
/// at least a twelfth of a turn from both poles. A ball is the same solid about any axis, so the
/// stretches this cuts the motion into change how the sweep is built and not what it is.
const CONE: f64 = 0.5;

/// How many times a stretch of the motion is halved in looking for one whose ways all lie in the
/// cone, or in proving that they do: a stop for a center that comes to rest, whose way has no
/// bound clear of zero at any depth. Past it the ball is left to the sweep of any other body.
const HALVINGS: usize = 8;

/// Whether every way the point `c` of the body moves over the instants `lo` to `hi` lies within
/// the cone of [`CONE`] about `axis`, and is no rest: proved from bounds of the motion's twist
/// over the stretch, which is halved where the bounds over the whole of it are too wide.
fn in_cone(motion: &Motion, c: Point3, axis: Vec3, (lo, hi): (f64, f64), depth: usize) -> bool {
    // A way outside the cone at either end settles it without a bound.
    let out = |t: f64| {
        let w = motion.body_twist(t).at(c);
        axis.dot(w) < CONE * w.norm()
    };
    if out(lo) || out(hi) {
        return false;
    }
    let Some((omega, v)) = twist(motion, D::var(lo, hi)) else {
        return false;
    };
    let w = v
        .value()
        .add(omega.value().cross(Iv3::point(c - Point3::ZERO)));
    let along = Iv3::point(axis).dot(w);
    // `axis·w > 0` and `(axis·w)² ≥ CONE²·w·w` for every `w` the bounds hold.
    if along.lo > 0.0 && along.sqr().sub(w.dot(w).scale(CONE * CONE)).lo >= 0.0 {
        return true;
    }
    let mid = 0.5 * (lo + hi);
    depth > 0
        && lo < mid
        && mid < hi
        && in_cone(motion, c, axis, (lo, mid), depth - 1)
        && in_cone(motion, c, axis, (mid, hi), depth - 1)
}

/// Where `body` is one whole sphere whose center never rests and whose axis the center's way
/// leaves the cone of [`CONE`] about: stretches of the motion, each with the ball turned about
/// its center so its axis runs along the center's way at the middle of the stretch, every way in
/// the stretch proved within the cone about it ([`in_cone`]). Each stretch is the longest of the
/// motion's rest, its halves, their halves and so on that is proved. Each turned ball is the same
/// solid, and the sweep is the union of the stretches' sweeps. `None` for any other body, a ball
/// whose axis already serves, or a motion whose twist has no bounds or leaves a stretch
/// unproved.
pub(super) fn ball_spans(body: &Brep, motion: &Motion) -> Option<Vec<((f64, f64), Brep)>> {
    let mut faces = body.face_ids();
    let (Some(f), None) = (faces.next(), faces.next()) else {
        return None;
    };
    let Surface::Sphere(sphere) = &body.face(f).surface else {
        return None;
    };
    let (c, z) = (sphere.frame.origin, sphere.frame.z);
    let way = |t: f64| motion.body_twist(t).at(c).unit();
    let drawn = if z.dot(way(0.0)?) < 0.0 { -z } else { z };
    if in_cone(motion, c, drawn, (0.0, 1.0), HALVINGS) {
        return None;
    }
    let mut out = Vec::new();
    let mut lo = 0.0;
    while lo < 1.0 {
        let (mut hi, mut halved) = (1.0, 0);
        let axis = loop {
            let axis = way(0.5 * (lo + hi))?;
            if in_cone(motion, c, axis, (lo, hi), HALVINGS) {
                break axis;
            }
            if halved == HALVINGS {
                return None;
            }
            (hi, halved) = (0.5 * (lo + hi), halved + 1);
        };
        let cross = z.cross(axis);
        let about = cross.unit().or_else(|| sphere.frame.x.unit())?;
        let turn = Transform::rotation(c, about, cross.norm().atan2(z.dot(axis)));
        let mut ball = body.clone();
        ball.transform(&turn);
        out.push(((lo, hi), ball));
        lo = hi;
    }
    Some(out)
}
