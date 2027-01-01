//! Hidden-line drawings: a solid's edges and the outlines of its curved faces seen along a
//! direction, each cut into the stretches the viewer sees and those the solid hides.
//!
//! Visibility along a curve changes only where, seen from the viewer, it passes behind another
//! edge or outline, or meets one. So every stroke (an edge between faces that meet at an angle,
//! or an outline where the line of sight grazes a curved face, trimmed to the face) is cut where
//! its projection crosses another's: directly between lines, circles and ellipses, and by Newton's
//! method from the crossing chords for other curves. Where its projection crosses itself, the strand
//! farther from the viewer is cut the same way. It is also cut where
//! another stroke ends on it, each time it passes there. An outline ends where it crosses the edge
//! itself, not the edge's chord in the face's polygon, and the edge is cut there. Each piece between
//! cuts is then seen or hidden throughout, and the exact ray caster decides which at its middle, far
//! from where the line of sight grazes anything.

mod chords;
mod conics;
mod dedup;
mod near;
mod rational;
mod spline;

use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::OnceLock;

use chords::ChordTree;
use conics::Shape;
use near::NearStrokes;
use spline::SplineOutline;

use crate::{
    ctx::Ctx,
    error::{Error, Result},
    geom::{
        Circle, Curve, Extrusion, Line, Revolution, Ruled, Surface, Torus,
        bernstein::{bernstein_roots, binomial},
        spline_crossing::{Spline, Stretch, one_way, own_crossings},
    },
    math::{Aabb, Frame, Point3, Transform, Vec2, Vec3},
    measure::{
        face_params, in_face, in_face_in_bounds, loose_bbox, uv_bounds, uv_polygon_side,
        uv_polygons,
    },
    mesh::bvh::Bvh,
    numeric::{bisect, solve_dense},
    rays::Rays,
    threads, tol,
    topo::{Brep, EdgeId, FaceId},
};

/// A drawing's polylines, in space: the stretches seen and the stretches hidden.
#[derive(Clone, Debug, Default)]
#[non_exhaustive]
pub struct Drawing {
    pub visible: Vec<Vec<Point3>>,
    pub hidden: Vec<Vec<Point3>>,
}

/// What a piece of a scene's drawing comes from, in its body.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Source {
    Edge(EdgeId),
    /// The curved face whose outline it is.
    Outline(FaceId),
}

/// The role a stroke plays in the drawing.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Kind {
    /// An edge between faces that meet at an angle, or on a sheet's boundary.
    Sharp,
    /// An edge between faces that meet smoothly.
    Smooth,
    /// A face outline or a smooth edge grazed along its whole length.
    Outline,
}

/// A stretch of one stroke of [`scene`], seen or hidden throughout. Its points are always given,
/// and its curve wherever a kernel curve represents the stroke.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct Piece {
    /// The index of its body in the bodies passed in; `source` names an entity of that body.
    pub body: usize,
    pub source: Source,
    pub kind: Kind,
    pub visible: bool,
    pub points: Vec<Point3>,
    /// The kernel curve and the parameters the stroke runs between: every edge's, and every
    /// outline's but a torus's or a revolution's seen off its axis and off square to it, a ruled
    /// face's off its rulings, and a spline face's.
    pub curve: Option<(Curve, f64, f64)>,
}

/// One curve of the drawing over `[t0, t1]`, and the faces it lies on: an edge's two, or the one
/// an outline grazes.
struct Stroke {
    body: usize,
    curve: StrokeCurve,
    t0: f64,
    t1: f64,
    faces: Vec<FaceId>,
    source: Source,
    kind: Kind,
    projected_circle: Option<(Point3, f64)>,
    /// Where the outlines of an edge's faces end on it.
    met: Vec<f64>,
}

impl Stroke {
    // The visibility ray starts beside the helix. If it can start in a second
    // cylindrical wall, its end face can hide only part of a turn.
    fn near_cylinder(&self, b: &Brep, d: Vec3, advance: f64) -> bool {
        let (StrokeCurve::Kernel(Curve::Nurbs(_)), Some((center, radius))) =
            (&self.curve, self.projected_circle)
        else {
            return false;
        };
        b.face_ids().any(|f| {
            let wall = b.face(f);
            let Surface::Cylinder(c) = &wall.surface else {
                return false;
            };
            let distance = d.cross(center - c.frame.origin).norm();
            let reach = advance + tol::LINEAR;
            c.frame.z.cross(d).norm() <= tol::ANGULAR
                && (radius - c.radius).abs() <= distance + reach
                && distance <= radius + c.radius + reach
                // A transverse hole can divide the same wall into two faces.
                && !self.faces.iter().any(|&g| {
                    let own = b.face(g);
                    own.reversed == wall.reversed && own.surface == wall.surface
                })
        })
    }

    fn concentric_with(&self, other: &Stroke, d: Vec3) -> bool {
        let Some(((a, r), (b, s))) = self.projected_circle.zip(other.projected_circle) else {
            return false;
        };
        // At an intersection, the sine between the radii is at most the center
        // distance divided by the shorter radius. Each curve uses a quarter of each tolerance.
        let shortest = r.min(s) - tol::LINEAR * 0.25;
        d.cross(a - b).norm() <= 0.5 * tol::LINEAR.min(shortest * tol::TANGENT)
    }

    fn holds(&self, t: f64) -> bool {
        let (lo, hi) = (self.t0.min(self.t1), self.t0.max(self.t1));
        t >= lo - 1e-12 && t <= hi + 1e-12
    }
}

#[derive(Clone, Debug)]
enum StrokeCurve {
    Kernel(Curve),
    TorusOutline(TorusOutline),
    RevolutionOutline(RevolutionOutline),
    RuledOutline(RuledOutline),
    SplineOutline(SplineOutline),
}

impl StrokeCurve {
    fn eval(&self, t: f64) -> Point3 {
        match self {
            StrokeCurve::Kernel(c) => c.eval(t),
            StrokeCurve::TorusOutline(o) => o.d1(t).0,
            StrokeCurve::RevolutionOutline(o) => at(&o.revolution, o.uv(t)),
            StrokeCurve::RuledOutline(o) => at(&o.ruled, o.uv(t)),
            StrokeCurve::SplineOutline(o) => o.eval(t),
        }
    }

    fn d1(&self, t: f64) -> (Point3, Vec3) {
        let mut hint = None;
        self.d1_cached(t, &mut hint)
    }

    fn d1_cached<'a>(
        &'a self,
        t: f64,
        hint: &mut Option<crate::geom::NurbsSpanHint<'a>>,
    ) -> (Point3, Vec3) {
        match self {
            StrokeCurve::Kernel(c) => c.d1(t),
            StrokeCurve::TorusOutline(o) => o.d1(t),
            StrokeCurve::RevolutionOutline(o) => o.d1(t),
            StrokeCurve::RuledOutline(o) => o.d1(t),
            StrokeCurve::SplineOutline(o) => o.d1_cached(t, hint),
        }
    }

    /// Position, tangent, and (for parameter-traced outlines) surface UV in one evaluation.
    fn d1_uv(&self, t: f64) -> (Point3, Vec3, Option<Vec2>) {
        match self {
            StrokeCurve::SplineOutline(o) => {
                let (p, d, uv) = o.d1_uv(t);
                (p, d, Some(uv))
            }
            _ => {
                let (p, d) = self.d1(t);
                (p, d, self.uv(t))
            }
        }
    }

    /// The point of the face's surface the stroke is at, where it is traced in its parameters.
    fn uv(&self, t: f64) -> Option<Vec2> {
        match self {
            StrokeCurve::Kernel(_) | StrokeCurve::TorusOutline(_) => None,
            StrokeCurve::RevolutionOutline(o) => Some(o.uv(t)),
            StrokeCurve::RuledOutline(o) => Some(o.uv(t)),
            StrokeCurve::SplineOutline(o) => Some(o.uv(t)),
        }
    }
}

/// Where the line of sight grazes a ring torus seen off its axis and off square to it: the points
/// `(u, v)` of `torus` with `tan v = −slope·sin(u − u0)`, the radial at `u0` square to the view.
#[derive(Clone, Debug)]
struct TorusOutline {
    torus: Surface,
    u0: f64,
    slope: f64,
    parameter: OutlineParameter,
}

#[derive(Clone, Copy, Debug)]
enum OutlineParameter {
    /// The spine angle `u`, with `v` on the outer or the inner half of the tube.
    SpineAngle { inner: bool },
    /// The tube angle `v`, near `u0`, where the outline turns round the tube faster than `u` turns.
    TubeAngle,
}

impl TorusOutline {
    fn d1(&self, t: f64) -> (Point3, Vec3) {
        let ((u, du), (v, dv)) = match self.parameter {
            OutlineParameter::SpineAngle { inner } => {
                let (sin, cos) = (t - self.u0).sin_cos();
                let tan_v = -self.slope * sin;
                let half = if inner { PI } else { 0.0 };
                let dv = -self.slope * cos / (1.0 + tan_v * tan_v);
                ((t, 1.0), (tan_v.atan() + half, dv))
            }
            OutlineParameter::TubeAngle => {
                let sin = -t.tan() / self.slope;
                let du = -1.0 / (self.slope * t.cos().powi(2) * (1.0 - sin * sin).sqrt());
                ((self.u0 + sin.asin(), du), (t, 1.0))
            }
        };
        let (p, su, sv) = self.torus.d1(u, v);
        (p, su * du + sv * dv)
    }
}

/// Where the line of sight grazes a surface of revolution seen off its aligned views. In the frame
/// of the meridian, `radial` and `axis`, `S_u × S_v ∝ (z′ cos u, z′ sin u, −r′)`, so it grazes
/// where the meridian's tangent is square to `(−d_z, c(u))`, `d_z` the view's part along the axis
/// and `c(u) = amplitude·cos(u − phase)` its part along the radial at `u`.
#[derive(Clone, Debug)]
struct RevolutionOutline {
    revolution: Surface,
    meridian: Curve,
    radial: Vec3,
    axis: Vec3,
    axial: f64,
    amplitude: f64,
    phase: f64,
    parameter: RevolutionParameter,
}

#[derive(Clone, Copy, Debug)]
enum RevolutionParameter {
    /// The meridian's `v`, with `cos(u − phase) = d_z·r′ / (amplitude·z′)`, `u` on the side of
    /// `phase` that `sign` gives.
    Meridian { sign: f64 },
    /// The angle `u`, with `v` the one point between `from` and `to` where the meridian's tangent
    /// is square to `(−d_z, c(u))`.
    Angle { from: f64, to: f64 },
}

impl RevolutionOutline {
    fn across(&self, u: f64) -> Vec3 {
        self.radial * -self.axial + self.axis * (self.amplitude * (u - self.phase).cos())
    }

    /// `cos(u − phase)` along the outline at `v`.
    fn cosine(&self, v: f64) -> f64 {
        let tangent = self.meridian.d1(v).1;
        self.axial * tangent.dot(self.radial) / (self.amplitude * tangent.dot(self.axis))
    }

    fn uv(&self, t: f64) -> Vec2 {
        match self.parameter {
            RevolutionParameter::Meridian { sign } => Vec2::new(
                self.phase + sign * self.cosine(t).clamp(-1.0, 1.0).acos(),
                t,
            ),
            RevolutionParameter::Angle { from, to } => {
                let across = self.across(t);
                let mut slope = |v: f64| self.meridian.d1(v).1.dot(across);
                let (a, z) = (slope(from), slope(to));
                let v = if (a < 0.0) != (z < 0.0) && a != 0.0 && z != 0.0 {
                    bisect(&mut slope, from, to)
                } else if a.abs() <= z.abs() {
                    from
                } else {
                    to
                };
                Vec2::new(t, v)
            }
        }
    }

    fn d1(&self, t: f64) -> (Point3, Vec3) {
        let uv = self.uv(t);
        let (_, tangent, bend) = self.meridian.d2(uv.y);
        // The rates of `C′(v)·(−d_z, c(u))`, zero along the outline.
        let slope_u = -tangent.dot(self.axis) * self.amplitude * (uv.x - self.phase).sin();
        let slope_v = bend.dot(self.across(uv.x));
        let (p, su, sv) = self.revolution.d1(uv.x, uv.y);
        let along = match self.parameter {
            RevolutionParameter::Meridian { .. } => su * (-slope_v / slope_u) + sv,
            RevolutionParameter::Angle { .. } => su + sv * (-slope_u / slope_v),
        };
        (p, along)
    }
}

/// Where the line of sight grazes a ruled surface `(1 − v)·a(u) + v·b(u)` off its rulings.
/// `(S_u × S_v)·d` is linear in `v`, so with `g₀` and `g₁` its values on `a` and `b` at `u` it
/// vanishes at `v = g₀ / (g₀ − g₁)`.
#[derive(Clone, Debug)]
struct RuledOutline {
    ruled: Surface,
    view: Vec3,
}

impl RuledOutline {
    fn uv(&self, u: f64) -> Vec2 {
        let [g0, g1] = [0.0, 1.0].map(|v| grazing(&self.ruled, self.view, u, v).0);
        Vec2::new(u, g0 / (g0 - g1))
    }

    fn d1(&self, u: f64) -> (Point3, Vec3) {
        let uv = self.uv(u);
        let (_, g_u, g_v) = grazing(&self.ruled, self.view, uv.x, uv.y);
        let (p, su, sv) = self.ruled.d1(uv.x, uv.y);
        (p, su + sv * (-g_u / g_v))
    }
}

fn at(s: &Surface, uv: Vec2) -> Point3 {
    s.eval(uv.x, uv.y)
}

/// `(S_u × S_v)·d` at `(u, v)`, zero where the line of sight along `d` grazes `s`, and its rates
/// in `u` and in `v`, together with `(p, S_u, S_v)` from one cached derivative evaluation.
fn grazing_with_d1_cached<'a>(
    s: &'a Surface,
    d: Vec3,
    u: f64,
    v: f64,
    hint: &mut Option<crate::geom::NurbsSpanHint<'a>>,
) -> (Point3, Vec3, Vec3, f64, f64, f64) {
    let (p, su, sv, suu, suv, svv) = s.d1_d2_cached(u, v, hint);
    (
        p,
        su,
        sv,
        su.cross(sv).dot(d),
        (suu.cross(sv) + su.cross(suv)).dot(d),
        (suv.cross(sv) + su.cross(svv)).dot(d),
    )
}

/// `(S_u × S_v)·d` at `(u, v)`, zero where the line of sight along `d` grazes `s`, and its rates
/// in `u` and in `v`.
fn grazing(s: &Surface, d: Vec3, u: f64, v: f64) -> (f64, f64, f64) {
    let (_, su, sv, suu, suv, svv) = s.d1_d2(u, v);
    (
        su.cross(sv).dot(d),
        (suu.cross(sv) + su.cross(suv)).dot(d),
        (suv.cross(sv) + su.cross(svv)).dot(d),
    )
}

/// The drawing of `b` looking along `direction`, every chord within `tolerance` of its curve.
pub fn hidden_lines(b: &Brep, direction: Vec3, tolerance: f64) -> Result<Drawing> {
    let d = direction
        .unit()
        .ok_or_else(|| Error::InvalidInput("a view needs a direction".into()))?;
    let mut out = Drawing::default();
    if b.solid_ids().next().is_none() {
        return Ok(out);
    }
    draw_bodies(
        &Ctx::NONE,
        &[b],
        d,
        tolerance,
        false,
        false,
        |_, visible, _, _, points| {
            if visible {
                out.visible.push(points);
            } else {
                out.hidden.push(points);
            }
        },
    )?;
    Ok(out)
}

/// The drawing of `bodies` together looking along `direction`, each solid or sheet hiding what
/// lies behind it in any of them, as pieces that name the edge or face of their own body they
/// come from. With `smooth`, smooth edges that are not outlines are drawn too.
/// The bodies may touch but must not intersect: union intersecting bodies first.
pub fn scene(
    bodies: &[&Brep],
    direction: Vec3,
    tolerance: f64,
    smooth: bool,
) -> Result<Vec<Piece>> {
    scene_in(&Ctx::NONE, bodies, direction, tolerance, smooth)
}

pub(crate) fn scene_in(
    ctx: &Ctx,
    bodies: &[&Brep],
    direction: Vec3,
    tolerance: f64,
    smooth: bool,
) -> Result<Vec<Piece>> {
    scene_with_workers(ctx, bodies, direction, tolerance, smooth, usize::MAX)
}

fn default_workers() -> usize {
    std::thread::available_parallelism().map_or(1, |n| n.get())
}

fn scene_with_workers(
    ctx: &Ctx,
    bodies: &[&Brep],
    direction: Vec3,
    tolerance: f64,
    smooth: bool,
    worker_cap: usize,
) -> Result<Vec<Piece>> {
    let d = direction
        .unit()
        .ok_or_else(|| Error::InvalidInput("a view needs a direction".into()))?;
    if !(tolerance.is_finite() && tolerance > 0.0) {
        return Err(Error::InvalidInput(
            "a drawing's tolerance must be finite and above 0".into(),
        ));
    }
    let mut out = Vec::new();
    draw_bodies_with_workers(
        ctx,
        bodies,
        d,
        tolerance,
        smooth,
        true,
        worker_cap,
        |s, visible, a, z, points| {
            out.push(Piece {
                body: s.body,
                source: s.source,
                kind: s.kind,
                visible,
                points,
                curve: match &s.curve {
                    StrokeCurve::Kernel(c) => Some((c.clone(), a, z)),
                    _ => None,
                },
            });
        },
    )?;
    Ok(out)
}

struct BodyStrokes {
    body: usize,
    strokes: Vec<Stroke>,
    samples: Vec<Vec<f64>>,
    flats: Vec<Vec<Vec2>>,
    self_cuts: Vec<Vec<f64>>,
}

struct SceneContext<'a> {
    bodies: &'a [&'a Brep],
    protos: &'a [usize],
    instances: &'a [dedup::BodyInstance],
    proto_scales: &'a [f64],
    proto_has_sheets: &'a [bool],
    body_view_boxes: &'a [Aabb],
    scene_bvh: &'a Bvh,
    view: &'a Frame,
    d: Vec3,
    scale: f64,
    pad: f64,
    far: f64,
    is_scene: bool,
}

fn on_sheet(b: &Brep, f: FaceId) -> bool {
    b.face(f).shell.is_none_or(|sh| b.shell(sh).solid.is_none())
}

fn body_view_box(
    bb: &Aabb,
    to_world: &Transform,
    is_identity: bool,
    view: &Frame,
    pad: f64,
) -> Aabb {
    if bb.is_empty() {
        return Aabb::EMPTY;
    }
    let mut out = Aabb::EMPTY;
    for k in 0..8 {
        let corner = Point3::new(
            if k & 1 == 0 { bb.min.x } else { bb.max.x },
            if k & 2 == 0 { bb.min.y } else { bb.max.y },
            if k & 4 == 0 { bb.min.z } else { bb.max.z },
        );
        let world = if is_identity {
            corner
        } else {
            to_world.point(corner)
        };
        out.add(view.to_local(world));
    }
    Aabb {
        min: out.min - Vec3::new(pad, pad, pad),
        max: out.max + Vec3::new(pad, pad, pad),
    }
}

fn world_aabb(bb: &Aabb, to_world: &Transform, is_identity: bool) -> Aabb {
    if bb.is_empty() || is_identity {
        return *bb;
    }
    let mut out = Aabb::EMPTY;
    for k in 0..8 {
        let corner = Point3::new(
            if k & 1 == 0 { bb.min.x } else { bb.max.x },
            if k & 2 == 0 { bb.min.y } else { bb.max.y },
            if k & 4 == 0 { bb.min.z } else { bb.max.z },
        );
        out.add(to_world.point(corner));
    }
    out
}

#[allow(clippy::too_many_arguments)]
fn extract_body_strokes(
    ctx: &Ctx,
    body_idx: usize,
    body: &Brep,
    d: Vec3,
    tolerance: f64,
    all_smooth: bool,
    view: &Frame,
    face_workers: usize,
) -> Result<BodyStrokes> {
    let flat = |p: Point3| {
        let l = view.to_local(p);
        Vec2::new(l.x, l.y)
    };
    let mut raw = strokes(ctx, body, d, tolerance, all_smooth, face_workers)?;
    let mut body_samples = Vec::with_capacity(raw.len());
    let mut body_flats = Vec::with_capacity(raw.len());
    let mut body_self_cuts = Vec::with_capacity(raw.len());
    for s in &mut raw {
        ctx.poll()?;
        s.body = body_idx;
        let ts = sample_stroke(&s.curve, s.t0, s.t1, tolerance);
        let qs: Vec<Vec2> = ts.iter().map(|&t| flat(s.curve.eval(t))).collect();
        let spline = match &s.curve {
            StrokeCurve::Kernel(
                c @ (Curve::BSpline(_) | Curve::Intersection(_) | Curve::Nurbs(_)),
            ) => projected_spline(c, (s.t0, s.t1), view),
            _ => None,
        };
        let own = behind_itself(ctx, s, spline.as_ref(), &ts, &qs, view, &flat)?;
        body_samples.push(ts);
        body_flats.push(qs);
        body_self_cuts.push(own);
    }
    Ok(BodyStrokes {
        body: body_idx,
        strokes: raw,
        samples: body_samples,
        flats: body_flats,
        self_cuts: body_self_cuts,
    })
}

/// Per-stroke chord trees built on demand, only for strokes whose crossing check falls back from
/// closed-form conics to chords.
struct LazyChords<'a> {
    flats: &'a [Vec<Vec2>],
    trees: Vec<OnceLock<ChordTree>>,
}

impl<'a> LazyChords<'a> {
    fn new(strokes: &[Stroke], flats: &'a [Vec<Vec2>]) -> Self {
        let all_lines = strokes
            .iter()
            .all(|s| matches!(s.curve, StrokeCurve::Kernel(Curve::Line(_))));
        let trees = if all_lines {
            Vec::new()
        } else {
            (0..flats.len()).map(|_| OnceLock::new()).collect()
        };
        Self { flats, trees }
    }

    fn get(&self, k: usize) -> &ChordTree {
        self.trees[k].get_or_init(|| ChordTree::new(&self.flats[k]))
    }

    #[cfg(test)]
    fn built(&self) -> usize {
        self.trees.iter().filter(|c| c.get().is_some()).count()
    }
}

#[allow(clippy::too_many_arguments)]
fn collect_cuts(
    ctx: &Ctx,
    strokes: &[Stroke],
    samples: &[Vec<f64>],
    chords: &LazyChords,
    boxes: &[Option<Box2>],
    view: &Frame,
    near: f64,
    blur: f64,
    smallest: f64,
    tolerance: f64,
    threads_for: &dyn Fn(usize) -> usize,
    cuts: &mut [Vec<f64>],
) -> Result<()> {
    let flats = chords.flats;
    let flat = |p: Point3| {
        let l = view.to_local(p);
        Vec2::new(l.x, l.y)
    };
    let shapes: Vec<Option<Shape>> = strokes.iter().map(|s| Shape::of(s, view)).collect();
    let all_lines = shapes
        .iter()
        .all(|s| s.as_ref().is_some_and(Shape::is_line));

    let push_cut = |s: &Stroke, ends: &[Point3], t: f64, own: &mut Vec<f64>| {
        if ends.is_empty() || {
            let p = s.curve.eval(t);
            !ends.iter().any(|q| q.dist(p) <= blur)
        } {
            own.push(t);
        }
    };
    let add_end_passes = |crossed: &mut Vec<f64>,
                          target: usize,
                          other: usize,
                          parts_target: &[Part],
                          ends: &[Point3],
                          own: &mut Vec<f64>| {
        for &end in flats[other].first().into_iter().chain(flats[other].last()) {
            if boxes[target].is_some_and(|bb| !bb.contains(end)) {
                continue;
            }
            passes_into(&strokes[target], parts_target, end, near, &flat, crossed);
            for &t in crossed.iter() {
                push_cut(&strokes[target], ends, t, own);
            }
        }
    };
    let cuts_from_other = |crossed: &mut Vec<f64>,
                           near_chords: &mut Vec<(usize, usize)>,
                           i: usize,
                           j: usize,
                           parts_i: &[Part],
                           own: &mut Vec<f64>|
     -> Result<()> {
        ctx.poll()?;
        let (a, b) = (&strokes[i], &strokes[j]);
        let ends = outline_ends(a, b);
        let pair = shapes[i].as_ref().zip(shapes[j].as_ref());
        crossed.clear();
        if pair.is_some_and(|(sa, sb)| sa.crossings(sb, view, near, crossed)) {
            for &t in crossed.iter() {
                push_cut(a, &ends, t, own);
            }
        } else if !a.concentric_with(b, view.z) {
            chords.get(i).meeting(chords.get(j), near_chords);
            for &(k, l) in &*near_chords {
                ctx.poll()?;
                let (w, x) = (&flats[i][k..], &flats[j][l..]);
                if let Some((sa, _)) = chords_cross(w[0], w[1], x[0], x[1]) {
                    let ta = samples[i][k] + (samples[i][k + 1] - samples[i][k]) * sa;
                    let tb = samples[j][l] + (samples[j][l + 1] - samples[j][l]) * 0.5;
                    if let Some(t) = pin_crossing(&strokes[i], &strokes[j], ta, tb, &flat) {
                        push_cut(a, &ends, t, own);
                    }
                }
            }
        }
        add_end_passes(crossed, i, j, parts_i, &ends, own);
        Ok(())
    };

    let workers = threads_for(cut_work(&shapes, flats));
    if workers == 1 {
        let splines: Vec<Option<(Spline, f64)>> = if all_lines {
            Vec::new()
        } else {
            strokes
                .iter()
                .map(|s| match &s.curve {
                    StrokeCurve::Kernel(
                        c @ (Curve::BSpline(_) | Curve::Intersection(_) | Curve::Nurbs(_)),
                    ) => projected_spline(c, (s.t0, s.t1), view),
                    _ => None,
                })
                .collect()
        };
        let mut parts = Vec::with_capacity(strokes.len());
        for i in 0..strokes.len() {
            ctx.poll()?;
            let sp = splines.get(i).and_then(Option::as_ref);
            parts.push(one_way_parts(
                ctx,
                &strokes[i],
                sp,
                (&samples[i], &flats[i]),
                (smallest, tolerance),
                &flat,
            )?);
        }
        let mut crossed = Vec::new();
        let mut near_chords = Vec::new();
        near::for_each_pair(boxes, |i, j| {
            if let (Some(sa), Some(sb)) = (&shapes[i], &shapes[j])
                && sa.is_line()
                && sb.is_line()
            {
                ctx.poll()?;
                let ends = outline_ends(&strokes[i], &strokes[j]);
                if let Some((ta, tb)) = sa.lines_cross(sb, view, near) {
                    push_cut(&strokes[i], &ends, ta, &mut cuts[i]);
                    push_cut(&strokes[j], &ends, tb, &mut cuts[j]);
                }
                add_end_passes(&mut crossed, i, j, parts[i].as_slice(), &ends, &mut cuts[i]);
                add_end_passes(&mut crossed, j, i, parts[j].as_slice(), &ends, &mut cuts[j]);
                return Ok(());
            }
            cuts_from_other(
                &mut crossed,
                &mut near_chords,
                i,
                j,
                parts[i].as_slice(),
                &mut cuts[i],
            )?;
            cuts_from_other(
                &mut crossed,
                &mut near_chords,
                j,
                i,
                parts[j].as_slice(),
                &mut cuts[j],
            )
        })?;
        return Ok(());
    }
    let neighbors = NearStrokes::new(boxes);
    type Scratch = (Vec<f64>, Vec<(usize, usize)>, Vec<usize>);
    // The cuts others make on stroke `i`. It writes to no other stroke's, so any thread can do it.
    let cuts_on = |(crossed, near_chords, others): &mut Scratch,
                   i: usize,
                   own: &mut Vec<f64>|
     -> Result<()> {
        ctx.poll()?;
        let spline = match &strokes[i].curve {
            StrokeCurve::Kernel(
                c @ (Curve::BSpline(_) | Curve::Intersection(_) | Curve::Nurbs(_)),
            ) => projected_spline(c, (strokes[i].t0, strokes[i].t1), view),
            _ => None,
        };
        let parts = one_way_parts(
            ctx,
            &strokes[i],
            spline.as_ref(),
            (&samples[i], &flats[i]),
            (smallest, tolerance),
            &flat,
        )?;
        neighbors.of(i, others);
        for &j in &*others {
            cuts_from_other(crossed, near_chords, i, j, parts.as_slice(), own)?;
        }
        Ok(())
    };
    // One stroke at a time: strokes that take long often come in a row.
    let found = threads::spread_try_chunks(
        workers,
        strokes.len(),
        1,
        Scratch::default,
        |scratch, range| {
            let mut own = Vec::new();
            cuts_on(scratch, range.start, &mut own)?;
            Ok((range.start, own))
        },
    )?;
    for (i, own) in found {
        cuts[i].extend(own);
    }
    Ok(())
}

fn ray_advance(scale: f64) -> f64 {
    100.0 * (1e-9 * scale)
}

fn classify_stroke(
    ctx: &Ctx,
    sc: &SceneContext<'_>,
    proto_rays: &[Option<Rays<'_>>],
    cands: &mut Vec<usize>,
    s: &Stroke,
    ts: &[f64],
) -> Result<Vec<(bool, f64, f64)>> {
    let bi = s.body;
    let pi = sc.instances[bi];
    let proto_b = sc.bodies[sc.protos[pi.proto]];
    let body_scale = if sc.is_scene {
        sc.proto_scales[pi.proto]
    } else {
        sc.scale
    };
    let advance = ray_advance(body_scale);
    let d_local = if pi.is_identity {
        sc.d
    } else {
        pi.to_local.vector(sc.d)
    };
    let neg_d_local = -d_local;

    let mut hidden_at = |p: Point3| -> Option<bool> {
        let p_local = if pi.is_identity {
            p
        } else {
            pi.to_local.point(p)
        };
        // Seen from behind all its faces, an edge looks out through the solid they bound.
        let into_solid = s.kind != Kind::Outline
            && !s.faces.is_empty()
            && s.faces.iter().all(|&f| {
                !on_sheet(proto_b, f) && outward(proto_b, f, p_local).dot(d_local) > tol::TANGENT
            });
        if into_solid {
            return Some(true);
        }
        let off_local = s
            .faces
            .iter()
            .filter(|&&f| !sc.is_scene || !on_sheet(proto_b, f))
            .map(|&f| outward(proto_b, f, p_local))
            .fold(Vec3::ZERO, |a, n| a + n)
            .unit_or_zero();
        let origin_local = p_local + (off_local - d_local) * advance;
        if !sc.is_scene {
            let own_ray = proto_rays[pi.proto].as_ref()?;
            return Some(
                own_ray
                    .cast(origin_local, neg_d_local, (0.0, sc.far))
                    .is_ok_and(|hits| hits.iter().any(|h| h.normal.dot(neg_d_local) > 1e-9)),
            );
        }

        // Solid exits are found beside the stroke. Sheets and other bodies use its sightline.
        if let Some(own_ray) = &proto_rays[pi.proto] {
            let own_exit = own_ray.any_crossing(origin_local, neg_d_local, (0.0, sc.far), |h| {
                !on_sheet(proto_b, h.face) && h.normal.dot(neg_d_local) > 1e-9
            });
            if own_exit {
                return Some(true);
            }
        }

        let local_p = sc.view.to_local(p);
        sc.scene_bvh
            .along(local_p, -Vec3::Z, (0.0, sc.far), sc.pad, cands);
        // Visit frontmost bodies first so outer housings occlude immediately.
        cands.sort_unstable_by(|&a, &b| {
            sc.body_view_boxes[a]
                .min
                .z
                .total_cmp(&sc.body_view_boxes[b].min.z)
                .then_with(|| a.cmp(&b))
        });
        let mut grazes = false;
        for &bj in cands.iter() {
            let pj = sc.instances[bj];
            let Some(ray_j) = &proto_rays[pj.proto] else {
                continue;
            };
            if bj == bi {
                if !sc.proto_has_sheets[pj.proto] {
                    continue;
                }
                let blocked =
                    ray_j.any_crossing(p_local, neg_d_local, (tol::LINEAR, sc.far), |h| {
                        if !on_sheet(proto_b, h.face) || h.t < advance {
                            return false;
                        }
                        if h.normal.dot(d_local).abs() > tol::TANGENT {
                            return true;
                        }
                        grazes = true;
                        false
                    });
                if blocked {
                    return Some(true);
                }
            } else {
                let (o_j, dir_j) = if pj.is_identity {
                    (p, -sc.d)
                } else {
                    (pj.to_local.point(p), pj.to_local.vector(-sc.d))
                };
                let blocked = ray_j.any_crossing(o_j, dir_j, (tol::LINEAR, sc.far), |h| {
                    if h.normal.dot(dir_j).abs() > tol::TANGENT {
                        return true;
                    }
                    grazes = true;
                    false
                });
                if blocked {
                    return Some(true);
                }
            }
        }
        (!grazes).then_some(false)
    };

    let mut runs: Vec<(bool, f64, f64)> = Vec::new();
    for w in ts.windows(2) {
        ctx.poll()?;
        let t = 0.5 * (w[0] + w[1]);
        let mid = s.curve.eval(t);
        // A ray displaced along one normal can step clear of both
        // folds hiding a shallow crease. Check its two sides first.
        let inward = matches!((&s.curve, s.faces.as_slice()),
            (StrokeCurve::SplineOutline(o), &[f]) if !on_sheet(proto_b, f)
                && o.inward(t, proto_b.face(f).reversed));
        // A ray through an isolated projected touch does not hide the span around it.
        let h = inward
            || hidden_at(mid).unwrap_or_else(|| {
                [0.25, 0.75].into_iter().all(|u| {
                    let p = s.curve.eval(w[0] + u * (w[1] - w[0]));
                    hidden_at(p).unwrap_or(true)
                })
            });
        match runs.last_mut() {
            Some(last) if last.0 == h => last.2 = w[1],
            _ => runs.push((h, w[0], w[1])),
        }
    }
    Ok(runs)
}

struct SceneStrokes {
    strokes: Vec<Stroke>,
    samples: Vec<Vec<f64>>,
    flats: Vec<Vec<Vec2>>,
    cuts: Vec<Vec<f64>>,
}

fn merge_body_strokes(body_results: Vec<BodyStrokes>) -> SceneStrokes {
    let total: usize = body_results.iter().map(|bs| bs.strokes.len()).sum();
    let mut strokes = Vec::with_capacity(total);
    let mut samples = Vec::with_capacity(total);
    let mut flats = Vec::with_capacity(total);
    let mut cuts = Vec::with_capacity(total);
    for bs in body_results {
        debug_assert!(bs.strokes.iter().all(|s| s.body == bs.body));
        for (((s, ts), qs), own) in bs
            .strokes
            .into_iter()
            .zip(bs.samples)
            .zip(bs.flats)
            .zip(bs.self_cuts)
        {
            let mut stroke_cuts = Vec::with_capacity(s.met.len() + own.len());
            stroke_cuts.extend_from_slice(&s.met);
            stroke_cuts.extend(own);
            strokes.push(s);
            samples.push(ts);
            flats.push(qs);
            cuts.push(stroke_cuts);
        }
    }
    SceneStrokes {
        strokes,
        samples,
        flats,
        cuts,
    }
}

fn build_proto_rays<'a>(
    ctx: &Ctx,
    bodies: &'a [&Brep],
    protos: &[usize],
) -> Result<Vec<Option<Rays<'a>>>> {
    let mut proto_rays = Vec::with_capacity(protos.len());
    for &p in protos {
        ctx.poll()?;
        let b = bodies[p];
        proto_rays.push(if b.face_count() > 0 {
            Some(Rays::new(b)?)
        } else {
            None
        });
    }
    Ok(proto_rays)
}

fn emit_stroke_runs(
    ctx: &Ctx,
    strokes: &[Stroke],
    samples: &[Vec<f64>],
    all_runs: Vec<Vec<(bool, f64, f64)>>,
    mut emit: impl FnMut(&Stroke, bool, f64, f64, Vec<Point3>),
) -> Result<()> {
    for ((i, s), runs) in strokes.iter().enumerate().zip(all_runs) {
        let span = s.t1 - s.t0;
        for (h, a, z) in runs {
            ctx.poll()?;
            let mut pts: Vec<f64> = samples[i]
                .iter()
                .copied()
                .filter(|&t| ((t - a) / span) > 1e-12 && ((z - t) / span) > 1e-12)
                .collect();
            pts.insert(0, a);
            pts.push(z);
            emit(s, !h, a, z, pts.iter().map(|&t| s.curve.eval(t)).collect());
        }
    }
    Ok(())
}

const SPLINE_FACE_WORK: usize = 2_000;

/// Rough microseconds a face adds to a drawing.
fn face_work(s: &Surface) -> usize {
    match s {
        Surface::Plane(_) => 1,
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_) => 50,
        Surface::Nurbs(n) => SPLINE_FACE_WORK + n.control_points().len(),
        _ => SPLINE_FACE_WORK,
    }
}

fn body_work(b: &Brep) -> usize {
    b.face_ids().map(|f| face_work(&b.face(f).surface)).sum()
}

/// Threads worth using for tasks of these rough microseconds: one more for each millisecond of
/// work beside the longest task, as starting a thread takes up to 60 µs.
fn workers_for(work: impl Iterator<Item = usize>) -> usize {
    let (tasks, total, longest) = work.fold((0usize, 0usize, 0usize), |(n, total, longest), w| {
        (n + 1, total.saturating_add(w), longest.max(w))
    });
    (1 + total.saturating_sub(longest) / 1_000).min(tasks.max(1))
}

fn visibility_workers_for(
    bodies: &[&Brep],
    protos: &[usize],
    total_intervals: usize,
    worker_cap: usize,
) -> usize {
    let has_splines = protos.iter().any(|&p| {
        let b = bodies[p];
        b.face_ids()
            .any(|f| face_work(&b.face(f).surface) >= SPLINE_FACE_WORK)
    });
    // A ray meets a spline face some ten times slower than any other.
    let ray_work = if has_splines {
        total_intervals
    } else {
        total_intervals / 8
    };
    visibility_workers(ray_work, worker_cap)
}

/// Splits `worker_cap` across body workers and per-body face workers so nested
/// `spread_try_chunks` calls never exceed `worker_cap` concurrent threads.
fn stroke_worker_budget(active_bodies: usize, worker_cap: usize) -> (usize, usize) {
    let cap = worker_cap.max(1);
    if active_bodies <= 1 || cap <= 1 {
        return (1, cap);
    }
    let body_workers = active_bodies.min(cap);
    let face_workers = (cap / body_workers).max(1);
    (body_workers, face_workers)
}

/// The work of looking for cuts on strokes of these samples: a point each, but no more than 8 for
/// a line, a circle or an ellipse, whose crossings are mostly found in closed form.
fn cut_work(shapes: &[Option<Shape>], flats: &[Vec<Vec2>]) -> usize {
    let most = |shape: &Option<Shape>| if shape.is_some() { 8 } else { usize::MAX };
    let points = |(shape, qs): (_, &Vec<Vec2>)| qs.len().min(most(shape));
    shapes.iter().zip(flats).map(points).sum()
}

/// The threads that look for cuts, by their [`cut_work`]: one for every 800, which take some
/// 0.4 ms on plain blocks side by side, as a second thread can cost 0.2 ms.
fn cut_workers(work: usize, worker_cap: usize) -> usize {
    (work / 800).clamp(1, worker_cap.max(1))
}

fn visibility_workers(total_intervals: usize, worker_cap: usize) -> usize {
    if total_intervals <= 128 || worker_cap <= 1 {
        1
    } else {
        (total_intervals / 64).clamp(1, worker_cap)
    }
}

#[allow(clippy::too_many_arguments)]
fn extract_all_body_strokes(
    ctx: &Ctx,
    bodies: &[&Brep],
    active_bodies: &[usize],
    d: Vec3,
    tolerance: f64,
    all_smooth: bool,
    view: &Frame,
    worker_cap: usize,
) -> Result<Vec<BodyStrokes>> {
    let wanted = workers_for(active_bodies.iter().map(|&i| body_work(bodies[i])));
    let cap = if wanted > 1 {
        worker_cap.min(default_workers())
    } else {
        worker_cap
    };
    let (body_workers, face_workers) = stroke_worker_budget(wanted, cap);
    if body_workers <= 1 {
        return active_bodies
            .iter()
            .map(|&i| {
                extract_body_strokes(
                    ctx,
                    i,
                    bodies[i],
                    d,
                    tolerance,
                    all_smooth,
                    view,
                    face_workers,
                )
            })
            .collect();
    }
    let mut indexed: Vec<(usize, BodyStrokes)> = threads::spread_try_chunks(
        body_workers,
        active_bodies.len(),
        1,
        || (),
        |_, range| {
            let pos = range.start;
            let i = active_bodies[pos];
            Ok((
                pos,
                extract_body_strokes(
                    ctx,
                    i,
                    bodies[i],
                    d,
                    tolerance,
                    all_smooth,
                    view,
                    face_workers,
                )?,
            ))
        },
    )?;
    indexed.sort_unstable_by_key(|(pos, _)| *pos);
    Ok(indexed.into_iter().map(|(_, bs)| bs).collect())
}

fn prepare_proto_rays<'a>(
    ctx: &Ctx,
    bodies: &'a [&Brep],
    protos: &[usize],
    worker_cap: usize,
) -> Result<Option<Vec<Option<Rays<'a>>>>> {
    let workers = workers_for(protos.iter().map(|&p| body_work(bodies[p]))).min(worker_cap);
    if workers > 1 {
        threads::spread_try_chunks(
            workers,
            protos.len(),
            1,
            || (),
            |_, range| {
                ctx.poll()?;
                let b = bodies[protos[range.start]];
                if b.face_count() > 0 {
                    let _ = Rays::new(b)?;
                }
                Ok(())
            },
        )?;
        Ok(None)
    } else {
        Ok(Some(build_proto_rays(ctx, bodies, protos)?))
    }
}

type StrokeRuns = Vec<(bool, f64, f64)>;

fn classify_all_strokes<'a>(
    ctx: &Ctx,
    sc: &SceneContext<'a>,
    strokes: &[Stroke],
    sorted_cuts: &[Vec<f64>],
    single_worker_rays: Option<Vec<Option<Rays<'a>>>>,
    worker_cap: usize,
) -> Result<Vec<StrokeRuns>> {
    let total_intervals: usize = sorted_cuts
        .iter()
        .map(|ts| ts.len().saturating_sub(1))
        .sum();
    let vis_workers = visibility_workers_for(sc.bodies, sc.protos, total_intervals, worker_cap);
    if vis_workers <= 1 {
        let proto_rays = match single_worker_rays {
            Some(rays) => rays,
            None => build_proto_rays(ctx, sc.bodies, sc.protos)?,
        };
        let mut cands = Vec::new();
        return strokes
            .iter()
            .zip(sorted_cuts)
            .map(|(s, ts)| {
                ctx.poll()?;
                classify_stroke(ctx, sc, &proto_rays, &mut cands, s, ts)
            })
            .collect();
    }
    let mut batches: Vec<(usize, Vec<StrokeRuns>)> = threads::spread_try_chunks(
        vis_workers,
        strokes.len(),
        16,
        || (None::<Vec<Option<Rays<'a>>>>, Vec::new()),
        |(proto_rays, cands), range| {
            if proto_rays.is_none() {
                *proto_rays = Some(build_proto_rays(ctx, sc.bodies, sc.protos)?);
            }
            let proto_rays = proto_rays.as_ref().unwrap();
            let start = range.start;
            let mut part = Vec::with_capacity(range.len());
            for idx in range {
                part.push(classify_stroke(
                    ctx,
                    sc,
                    proto_rays,
                    cands,
                    &strokes[idx],
                    &sorted_cuts[idx],
                )?);
            }
            Ok((start, part))
        },
    )?;
    batches.sort_unstable_by_key(|(start, _)| *start);
    let mut out = Vec::with_capacity(strokes.len());
    for (_, part) in batches {
        out.extend(part);
    }
    Ok(out)
}

fn draw_bodies(
    ctx: &Ctx,
    bodies: &[&Brep],
    d: Vec3,
    tolerance: f64,
    all_smooth: bool,
    is_scene: bool,
    emit: impl FnMut(&Stroke, bool, f64, f64, Vec<Point3>),
) -> Result<()> {
    draw_bodies_with_workers(
        ctx,
        bodies,
        d,
        tolerance,
        all_smooth,
        is_scene,
        usize::MAX,
        emit,
    )
}

#[allow(clippy::too_many_arguments)]
fn draw_bodies_with_workers(
    ctx: &Ctx,
    bodies: &[&Brep],
    d: Vec3,
    tolerance: f64,
    all_smooth: bool,
    is_scene: bool,
    worker_cap: usize,
    emit: impl FnMut(&Stroke, bool, f64, f64, Vec<Point3>),
) -> Result<()> {
    ctx.poll()?;
    if bodies.iter().all(|b| b.face_count() == 0) {
        return Ok(());
    }

    let (protos, instances) = dedup::dedup_bodies(bodies);
    let view = Frame::new(Point3::ZERO, d, d.any_perpendicular())?;
    let flat = |p: Point3| {
        let l = view.to_local(p);
        Vec2::new(l.x, l.y)
    };

    let proto_loose: Vec<Aabb> = protos.iter().map(|&p| loose_bbox(bodies[p])).collect();
    let proto_scales: Vec<f64> = proto_loose
        .iter()
        .map(|bb| {
            let diag = bb.diagonal();
            if diag.is_finite() { diag.max(1.0) } else { 1.0 }
        })
        .collect();
    let proto_has_sheets: Vec<bool> = protos
        .iter()
        .map(|&p| {
            let b = bodies[p];
            b.face_ids().any(|f| on_sheet(b, f))
        })
        .collect();

    let mut scene_bounds = Aabb::EMPTY;
    for inst in &instances {
        let wb = world_aabb(&proto_loose[inst.proto], &inst.to_world, inst.is_identity);
        scene_bounds.union(&wb);
    }
    let scale = if scene_bounds.is_empty() {
        1.0
    } else {
        scene_bounds.diagonal().max(1.0)
    };
    let scene_reach = if scene_bounds.is_empty() {
        1.0
    } else {
        scene_bounds
            .min
            .max_abs()
            .max(scene_bounds.max.max_abs())
            .max(1.0)
    };
    let near = 1e-9 * scale;
    let pad = near + tol::LINEAR;
    // An outline and the edge it ends on are tangent there in projection. Two curves that touch
    // and bend no more gently than the scene is wide stay within `near` of each other this far
    // from the touch, so a crossing found that close is the end again, found less exactly.
    let blur = (2.0 * near * scale).sqrt().min(tolerance);

    // Extract each non-empty body's strokes directly in its own world coordinates so rigid-motion
    // rounding never perturbs seam-aligned outlines or mating edges, running in parallel across
    // bodies (and across faces within the worker budget when there are few bodies).
    let active_bodies: Vec<usize> = bodies
        .iter()
        .enumerate()
        .filter_map(|(i, b)| (b.face_count() > 0).then_some(i))
        .collect();
    let body_results = extract_all_body_strokes(
        ctx,
        bodies,
        &active_bodies,
        d,
        tolerance,
        all_smooth,
        &view,
        worker_cap,
    )?;
    let mut ss = merge_body_strokes(body_results);

    let mut boxes: Vec<Option<Box2>> = Vec::with_capacity(ss.strokes.len());
    // A second shell can hide part of a turn. Keep the cuts between coincident
    // strokes for visibility. One Brep can contain two solids.
    let single_shell = matches!(bodies, [b] if b.shell_ids().count() == 1 && !proto_has_sheets[0]);
    for (s, projected) in ss.strokes.iter_mut().zip(&ss.flats) {
        ctx.poll()?;
        if !single_shell || s.near_cylinder(bodies[s.body], d, ray_advance(scale)) {
            s.projected_circle = None;
        }
        boxes.push(stroke_box(
            s,
            projected,
            &view,
            &flat,
            pad,
            scene_reach,
            tolerance,
        ));
    }

    let smallest = near.max(16.0 * f64::EPSILON * scene_reach);
    collect_cuts(
        ctx,
        &ss.strokes,
        &ss.samples,
        &LazyChords::new(&ss.strokes, &ss.flats),
        &boxes,
        &view,
        near,
        blur,
        smallest,
        tolerance,
        &|work| cut_workers(work, worker_cap),
        &mut ss.cuts,
    )?;

    // Prepare Rays seeds once per unique rigid prototype (in parallel across prototypes).
    let single_worker_rays = prepare_proto_rays(ctx, bodies, &protos, worker_cap)?;
    let body_view_boxes: Vec<Aabb> = instances
        .iter()
        .map(|inst| {
            let b_pad = pad + 1e-3 * proto_scales[inst.proto];
            body_view_box(
                &proto_loose[inst.proto],
                &inst.to_world,
                inst.is_identity,
                &view,
                b_pad,
            )
        })
        .collect();
    let scene_bvh = Bvh::of_boxes(body_view_boxes.clone());
    let far = 1e3 * scale;
    let sc = SceneContext {
        bodies,
        protos: &protos,
        instances: &instances,
        proto_scales: &proto_scales,
        proto_has_sheets: &proto_has_sheets,
        body_view_boxes: &body_view_boxes,
        scene_bvh: &scene_bvh,
        view: &view,
        d,
        scale,
        pad,
        far,
        is_scene,
    };

    let sorted_cuts: Vec<Vec<f64>> = ss
        .strokes
        .iter()
        .zip(ss.cuts)
        .map(|(s, stroke_cuts)| canonical_cuts(s.t0, s.t1, stroke_cuts))
        .collect();

    let all_runs = classify_all_strokes(
        ctx,
        &sc,
        &ss.strokes,
        &sorted_cuts,
        single_worker_rays,
        worker_cap,
    )?;

    emit_stroke_runs(ctx, &ss.strokes, &ss.samples, all_runs, emit)
}

/// Where outlines of a face end on an edge of it, one of `a` and `b` the edge and the other an
/// outline of that face on the same body.
fn outline_ends(a: &Stroke, b: &Stroke) -> Vec<Point3> {
    if a.body != b.body {
        return Vec::new();
    }
    let (edge, face) = match (a.source, b.source) {
        (Source::Edge(_), Source::Outline(f)) => (a, f),
        (Source::Outline(f), Source::Edge(_)) => (b, f),
        _ => return Vec::new(),
    };
    if !edge.faces.contains(&face) {
        return Vec::new();
    }
    edge.met.iter().map(|&t| edge.curve.eval(t)).collect()
}

/// Whether face `f` may produce any outlines when viewed along `d`, before building `uv_polygons`.
fn face_may_have_outlines(s: &Surface, d: Vec3) -> bool {
    match s {
        Surface::Plane(_) => false,
        Surface::Cylinder(c) => grazing_angles(c.frame.dir_to_local(d), 0.0).is_some(),
        Surface::Cone(c) => grazing_angles(c.frame.dir_to_local(d), c.half_angle).is_some(),
        _ => true,
    }
}

type FaceOutlines = (Vec<Stroke>, Vec<(EdgeId, f64)>);

fn face_outlines(
    ctx: &Ctx,
    b: &Brep,
    f: FaceId,
    d: Vec3,
    tolerance: f64,
    edges: &[Stroke],
    face_edge_ids: &[usize],
) -> Result<FaceOutlines> {
    ctx.poll()?;
    let s = &b.face(f).surface;
    let polys = uv_polygons(b, f);
    let curves = outlines(ctx, b, f, &polys, d)?;
    if curves.is_empty() {
        return Ok((Vec::new(), Vec::new()));
    }
    let face_edges: Vec<&Stroke> = face_edge_ids.iter().map(|&idx| &edges[idx]).collect();
    let bounds = uv_bounds(&polys);
    let mut out = Vec::new();
    let mut met = Vec::new();
    for (curve, t0, t1) in curves {
        let first = out.len();
        let on = |t: f64| {
            let (p, along, maybe_uv) = curve.d1_uv(t);
            let on_face = match (maybe_uv, s) {
                (None, Surface::Revolution(_)) => true,
                // A face's seam or edge lies on its loops, where the winding is moot.
                _ => {
                    let uv = maybe_uv.unwrap_or_else(|| s.project(p));
                    [(0.0, 0.0), (1.0, 0.0), (-1.0, 0.0), (0.0, 1.0), (0.0, -1.0)]
                        .into_iter()
                        .any(|(x, y)| {
                            let nudge = Vec2::new(x, y) * tol::ANGULAR;
                            in_face_in_bounds(s, &polys, bounds, uv + nudge).is_some()
                        })
                }
            };
            on_face && !runs_along(p, along, &face_edges)
        };
        let mut ts = Vec::new();
        sample(&|t| curve.eval(t), t0, t1, tolerance, 0, &mut ts);
        ts.push(t1);
        let inside: Vec<bool> = ts.iter().map(|&t| on(t)).collect();
        // Each change of membership pinned by bisection.
        let pin = |mut a: f64, mut z: f64, la: bool| {
            for _ in 0..80 {
                let m = 0.5 * (a + z);
                if on(m) == la {
                    a = m;
                } else {
                    z = m;
                }
            }
            0.5 * (a + z)
        };
        let mut start = inside[0].then_some(ts[0]);
        for k in 0..ts.len() - 1 {
            if inside[k] != inside[k + 1] {
                let t = pin(ts[k], ts[k + 1], inside[k]);
                match start.take() {
                    Some(a) => out.push(Stroke {
                        body: 0,
                        curve: curve.clone(),
                        t0: a,
                        t1: t,
                        faces: vec![f],
                        source: Source::Outline(f),
                        kind: Kind::Outline,
                        projected_circle: None,
                        met: Vec::new(),
                    }),
                    None => start = Some(t),
                }
            }
        }
        if let Some(a) = start {
            out.push(Stroke {
                body: 0,
                curve: curve.clone(),
                t0: a,
                t1: ts[ts.len() - 1],
                faces: vec![f],
                source: Source::Outline(f),
                kind: Kind::Outline,
                projected_circle: None,
                met: Vec::new(),
            });
        }
        // A traced outline is not followed past its range, where another takes over.
        let (lo, hi) = match &curve {
            StrokeCurve::Kernel(_) => (f64::NEG_INFINITY, f64::INFINITY),
            _ => (t0.min(t1), t0.max(t1)),
        };
        for stroke in &mut out[first..] {
            for end in [&mut stroke.t0, &mut stroke.t1] {
                if let Some((t, e, on_edge)) = end_on_edge(b, f, &polys, &curve, *end) {
                    *end = t.clamp(lo, hi);
                    met.push((e, on_edge));
                }
            }
        }
    }
    Ok((out, met))
}

/// Edges other than seams and unrequested smooth edges, and the outlines that lie on each face
/// between the edges already drawn there.
fn strokes(
    ctx: &Ctx,
    b: &Brep,
    d: Vec3,
    tolerance: f64,
    all_smooth: bool,
    face_workers: usize,
) -> Result<Vec<Stroke>> {
    let mut edges = Vec::new();
    let mut edge_index: Vec<Option<usize>> = vec![None; b.edge_ids().count()];
    let mut face_edge_ids: Vec<Vec<usize>> = vec![Vec::new(); b.face_count()];
    for e in b.edge_ids() {
        ctx.poll()?;
        let edge = b.edge(e);
        let Some(c) = &edge.curve else { continue };
        let faces: Vec<FaceId> = b.edge_uses(e).iter().map(|&co| b.coedge_face(co)).collect();
        if faces.len() == 2 && faces[0] == faces[1] {
            continue;
        }
        let (t0, t1) = edge.range;
        let mid = c.eval(0.5 * (t0 + t1));
        let is_smooth = faces.len() == 2 && smooth(b, faces[0], faces[1], mid);
        let grazed =
            is_smooth && grazed_all_along(b, [faces[0], faces[1]], c, t0, t1, d, tolerance);
        if is_smooth && !grazed && !all_smooth {
            continue;
        }
        let idx = edges.len();
        edge_index[e.index()] = Some(idx);
        for &f in &faces {
            face_edge_ids[f.index()].push(idx);
        }
        edges.push(Stroke {
            body: 0,
            curve: StrokeCurve::Kernel(c.clone()),
            t0,
            t1,
            projected_circle: projected_circle(b, &faces, c, d),
            faces,
            source: Source::Edge(e),
            kind: match (is_smooth, grazed) {
                (false, _) => Kind::Sharp,
                (true, true) => Kind::Outline,
                (true, false) => Kind::Smooth,
            },
            met: Vec::new(),
        });
    }
    let candidate_faces: Vec<FaceId> = b
        .face_ids()
        .filter(|&f| face_may_have_outlines(&b.face(f).surface, d))
        .collect();
    let mut out: Vec<Stroke> = Vec::new();
    let mut met: Vec<(EdgeId, f64)> = Vec::new();
    let face_workers = workers_for(
        candidate_faces
            .iter()
            .map(|&f| face_work(&b.face(f).surface)),
    )
    .min(face_workers);
    if face_workers <= 1 {
        for f in candidate_faces {
            let (fo, fm) =
                face_outlines(ctx, b, f, d, tolerance, &edges, &face_edge_ids[f.index()])?;
            out.extend(fo);
            met.extend(fm);
        }
    } else {
        let mut ordered: Vec<(usize, FaceOutlines)> = threads::spread_try_chunks(
            face_workers,
            candidate_faces.len(),
            1,
            || (),
            |_, range| {
                let pos = range.start;
                let f = candidate_faces[pos];
                Ok((
                    pos,
                    face_outlines(ctx, b, f, d, tolerance, &edges, &face_edge_ids[f.index()])?,
                ))
            },
        )?;
        ordered.sort_unstable_by_key(|(pos, _)| *pos);
        for (_, (fo, fm)) in ordered {
            out.extend(fo);
            met.extend(fm);
        }
    }
    for (e, t) in met {
        if let Some(idx) = edge_index[e.index()] {
            edges[idx].met.push(t);
        }
    }
    edges.extend(out);
    edges.retain(|s| (s.t1 - s.t0).abs() > 0.0);
    Ok(edges)
}

/// Where an outline of face `f`, ending at `t` on a side of the face's `polys`, crosses the edge
/// that side is a chord of: the outline's parameter, the edge and the edge's parameter. Near a
/// side's end the crossing may lie on the stretch of edge before or after. `None` where the end is
/// on no side, or the outline touches or follows the edge without crossing it.
fn end_on_edge(
    b: &Brep,
    f: FaceId,
    polys: &[Vec<Vec2>],
    outline: &StrokeCurve,
    t: f64,
) -> Option<(f64, EdgeId, f64)> {
    let s = &b.face(f).surface;
    let (p, along, maybe_uv) = outline.d1_uv(t);
    let uv = maybe_uv.unwrap_or_else(|| face_params(b, f, p));
    let wrap = |d: f64, period: Option<f64>| period.map_or(d, |turn| d - (d / turn).round() * turn);
    let on_side = |a: Vec2, z: Vec2| {
        let to = uv - a;
        let to = Vec2::new(wrap(to.x, s.u_period()), wrap(to.y, s.v_period()));
        let side = z - a;
        let k = (to.dot(side) / side.dot(side).max(f64::MIN_POSITIVE)).clamp(0.0, 1.0);
        to.dist(side * k) <= tol::LINEAR
    };
    let (l, n, k) = polys.iter().enumerate().find_map(|(l, poly)| {
        let mut ends = poly.iter().zip(poly.iter().cycle().skip(1));
        Some((l, poly.len(), ends.position(|(&a, &z)| on_side(a, z))?))
    })?;
    // Seen along the face's normal, the two cross where they meet, though the edge may lie off
    // the surface by its tolerance.
    let tangent = Frame::new(p, s.normal(uv.x, uv.y), along).ok()?;
    let flat = |q: Point3| {
        let l = tangent.to_local(q);
        Vec2::new(l.x, l.y)
    };
    [k, (k + n - 1) % n, (k + 1) % n].into_iter().find_map(|k| {
        let (e, a, z) = uv_polygon_side(b, f, l, k);
        let (lo, hi) = (a.min(z), a.max(z));
        let curve = b.edge(e).curve.as_ref()?;
        let nearest = curve.project(p, lo, hi);
        let edge = StrokeCurve::Kernel(curve.clone());
        let (on_edge, on_outline) = settle(&edge, outline, nearest, t, &flat)?;
        if on_edge < lo - 1e-12 || on_edge > hi + 1e-12 {
            return None;
        }
        let ((q, along_edge), (r, along)) = (edge.d1(on_edge), outline.d1(on_outline));
        let sine = along_edge.unit()?.cross(along.unit()?).norm();
        let crosses = sine > tol::TANGENT && flat(q).dist(flat(r)) <= tol::LINEAR * sine;
        crosses.then_some((on_outline, e, on_edge))
    })
}

/// Whether the line of sight along `d` grazes both faces at every sample of `c` over `[t0, t1]`.
/// An edge seen end on would draw a point, and one between two planes would lie along their other
/// edges, so neither counts.
fn grazed_all_along(
    b: &Brep,
    faces: [FaceId; 2],
    c: &Curve,
    t0: f64,
    t1: f64,
    d: Vec3,
    tolerance: f64,
) -> bool {
    let seen_end_on = matches!(c, Curve::Line(l) if l.dir.cross(d).norm() <= tol::TANGENT);
    let between_planes = faces
        .iter()
        .all(|&f| matches!(b.face(f).surface, Surface::Plane(_)));
    if seen_end_on || between_planes {
        return false;
    }
    let mut ts = Vec::new();
    sample(&|t| c.eval(t), t0, t1, tolerance, 0, &mut ts);
    ts.push(t1);
    ts.into_iter().all(|t| {
        let p = c.eval(t);
        faces
            .iter()
            .all(|&f| outward(b, f, p).dot(d).abs() <= tol::TANGENT)
    })
}

fn runs_along(p: Point3, along: Vec3, edges: &[&Stroke]) -> bool {
    let Some(along) = along.unit() else {
        return false;
    };
    edges.iter().any(|e| {
        let StrokeCurve::Kernel(curve) = &e.curve else {
            return false;
        };
        let t = curve.project(p, e.t0.min(e.t1), e.t0.max(e.t1));
        let (q, tangent) = curve.d1(t);
        q.dist(p) <= tol::LINEAR
            && tangent
                .unit()
                .is_some_and(|u| u.cross(along).norm() <= tol::TANGENT)
    })
}

/// Face `f`'s outward unit normal at its point nearest `p`.
fn outward(b: &Brep, f: FaceId, p: Point3) -> Vec3 {
    let s = &b.face(f).surface;
    let uv = face_params(b, f, p);
    let n = s.normal(uv.x, uv.y);
    if b.face(f).reversed { -n } else { n }
}

/// Whether faces `f` and `g` meet smoothly at `p`: their outward normals agree there.
fn smooth(b: &Brep, f: FaceId, g: FaceId, p: Point3) -> bool {
    let (n, m) = (outward(b, f, p), outward(b, g, p));
    n.cross(m).norm() <= 1e-7 && n.dot(m) > 0.0
}

fn grazing_angles(view: Vec3, half_angle: f64) -> Option<[f64; 2]> {
    // In the surface frame, n(u)·view vanishes where x cos(u) + y sin(u) = axial.
    let (sin, cos) = half_angle.sin_cos();
    let (x, y, axial) = (view.x * cos, view.y * cos, view.z * sin);
    let amplitude = x.hypot(y);
    if amplitude <= axial.abs() + tol::ANGULAR {
        return None;
    }
    let phase = y.atan2(x);
    let spread = (axial / amplitude).acos();
    Some([phase - spread, phase + spread])
}

/// The curves on face `f`'s surface where the line of sight along `d` grazes it, each over a
/// parameter range that covers the face: generators of a cylinder, cone or extrusion cut where
/// the face's loops cross them, the great circle of a ball, circles of a torus seen along or
/// square to its axis within `tol::ANGULAR` and its two branches from any other view, parallels
/// and meridians of a revolution seen along or square to its axis within `tol::ANGULAR` and its
/// branches from any other view, the rulings and branches of a ruled face, and the branches, loops
/// and creases of a spline face. Planes have none.
fn outlines(
    ctx: &Ctx,
    b: &Brep,
    f: FaceId,
    polys: &[Vec<Vec2>],
    d: Vec3,
) -> Result<Vec<(StrokeCurve, f64, f64)>> {
    let s = &b.face(f).surface;
    let us = match s {
        Surface::Cylinder(c) => grazing_angles(c.frame.dir_to_local(d), 0.0).map(Vec::from),
        Surface::Cone(c) => grazing_angles(c.frame.dir_to_local(d), c.half_angle).map(Vec::from),
        Surface::Extrusion(e) => {
            let (lo, hi) = uv_bounds(polys);
            Some(extrusion_grazing(e, d, lo.x, hi.x))
        }
        Surface::Sphere(sp) => {
            let Ok(frame) = Frame::new(sp.frame.origin, d, d.any_perpendicular()) else {
                return Ok(Vec::new());
            };
            let circle = Circle {
                frame,
                radius: sp.radius,
            };
            return Ok(vec![(StrokeCurve::Kernel(Curve::Circle(circle)), 0.0, TAU)]);
        }
        Surface::Torus(t) => return Ok(torus_outlines(t, d)),
        Surface::Revolution(r) => return revolution_outlines(s, r, polys, d),
        Surface::Ruled(r) => return ruled_outlines(s, r, polys, d),
        Surface::Nurbs(n) => return spline::outlines(ctx, s, n, polys, d),
        _ => return Ok(Vec::new()),
    };
    Ok(us
        .into_iter()
        .flatten()
        .flat_map(|u| generator_on_face(s, polys, u))
        .collect())
}

/// The stretches of the generator at `u` that lie on the face bounded by `polys`, cut where the
/// loops cross it so a hole shorter than a sampling step is not bridged.
fn generator_on_face(s: &Surface, polys: &[Vec<Vec2>], u: f64) -> Vec<(StrokeCurve, f64, f64)> {
    parameter_line_on_face(s, polys, u, true)
        .into_iter()
        .filter_map(|(v0, v1)| {
            let (line, len) = Line::through(s.eval(u, v0), s.eval(u, v1))?;
            Some((StrokeCurve::Kernel(Curve::Line(line)), 0.0, len))
        })
        .collect()
}

/// The ranges on a face where `fixed` is its constant u or v parameter.
fn parameter_line_on_face(
    s: &Surface,
    polys: &[Vec<Vec2>],
    fixed: f64,
    fixed_u: bool,
) -> Vec<(f64, f64)> {
    let coordinates = |uv: Vec2| if fixed_u { uv } else { Vec2::new(uv.y, uv.x) };
    let (lo, hi) = uv_bounds(polys);
    let (lo, hi) = (coordinates(lo), coordinates(hi));
    let period = if fixed_u { s.u_period() } else { s.v_period() };
    let positions: Vec<f64> = match period {
        Some(period) => {
            let k0 = ((lo.x - fixed) / period).floor() as i64;
            let k1 = ((hi.x - fixed) / period).ceil() as i64;
            (k0..=k1).map(|k| fixed + k as f64 * period).collect()
        }
        None => vec![fixed],
    };
    let mut cuts = vec![lo.y, hi.y];
    for poly in polys {
        for (&a, &b) in poly.iter().zip(poly.iter().cycle().skip(1)) {
            let (a, b) = (coordinates(a), coordinates(b));
            for &x in &positions {
                if (a.x <= x) != (b.x <= x) {
                    cuts.push(a.y + (b.y - a.y) * (x - a.x) / (b.x - a.x));
                }
            }
        }
    }
    cuts.sort_by(f64::total_cmp);
    let on_face_or_boundary = |t: f64| {
        [fixed, fixed - tol::ANGULAR, fixed + tol::ANGULAR]
            .iter()
            .any(|&x| in_face(s, polys, coordinates(Vec2::new(x, t))).is_some())
    };
    let mut runs: Vec<(f64, f64)> = Vec::new();
    for w in cuts
        .windows(2)
        .filter(|w| w[1] > w[0] && on_face_or_boundary(0.5 * (w[0] + w[1])))
    {
        match runs.last_mut() {
            Some(run) if run.1 == w[0] => run.1 = w[1],
            _ => runs.push((w[0], w[1])),
        }
    }
    runs
}

fn extrusion_grazing(e: &Extrusion, d: Vec3, u0: f64, u1: f64) -> Vec<f64> {
    // (c′ × dir) · d = c′ · (dir × d).
    let across = e.dir.cross(d);
    let magnitude = across.norm();
    if magnitude <= tol::ANGULAR || u1 <= u0 {
        return Vec::new();
    }
    turning_points(&e.curve, across / magnitude, u0, u1)
}

/// The parameters of `c` in `[u0, u1]` where its slope along the unit vector `across` changes
/// sign, a closed curve searched over one period from `u0`.
fn turning_points(c: &Curve, across: Vec3, u0: f64, u1: f64) -> Vec<f64> {
    let full_period = c.period().filter(|&p| u1 - u0 >= p * (1.0 - tol::ANGULAR));
    let u1 = full_period.map_or(u1, |p| u0 + p);

    let mut ends = vec![u0];
    ends.extend(c.breakpoints(u0, u1));
    ends.push(u1);
    let mut cuts = vec![u0];
    for span in ends.windows(2) {
        cuts.extend(slope_roots(c, across, span[0], span[1]));
        cuts.push(span[1]);
    }
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let side = |u| {
        let tangent = c.d1(u).1;
        let slope = tangent.dot(across) / tangent.norm();
        if slope.abs() > tol::ANGULAR {
            slope.signum()
        } else {
            0.0
        }
    };
    let sides: Vec<_> = cuts
        .windows(2)
        .map(|w| {
            let mid = w[0].midpoint(w[1]);
            // The middle can itself be a stationary inflection.
            match side(mid) {
                0.0 => match side(w[0].midpoint(mid)) {
                    0.0 => side(mid.midpoint(w[1])),
                    sign => sign,
                },
                sign => sign,
            }
        })
        .collect();
    // A root rounded beside a knot leaves a stretch too short to have a side between them.
    let signed: Vec<_> = sides
        .iter()
        .zip(&cuts)
        .filter(|(s, _)| **s != 0.0)
        .collect();
    let mut roots: Vec<_> = signed
        .windows(2)
        .filter_map(|w| (w[0].0 * w[1].0 < 0.0).then_some(*w[1].1))
        .collect();
    if full_period.is_some()
        && signed
            .first()
            .zip(signed.last())
            .is_some_and(|((a, _), (b, _))| *a * *b < 0.0)
    {
        roots.push(u0);
    }
    roots
}

fn slope_roots(curve: &Curve, across: Vec3, a: f64, b: f64) -> Vec<f64> {
    let (degree, rational) = match curve {
        Curve::BSpline(s) => (s.degree() - 1, None),
        Curve::Nurbs(r) if r.weights().is_some() => (2 * r.degree() - 2, Some(r)),
        Curve::Nurbs(r) => (r.degree() - 1, None),
        _ => return curve.extremes(across, a, b),
    };
    // The slope times the squared denominator has degree at most 2p − 2. Sampling inside
    // the span avoids taking the derivative of the adjoining span at a knot.
    let count = degree + 1;
    let nodes: Vec<_> = (0..count)
        .map(|j| (j as f64 + 0.5) / count as f64)
        .collect();
    let parameters: Vec<_> = nodes.iter().map(|&s| a + (b - a) * s).collect();
    let weights: Vec<_> = parameters
        .iter()
        .map(|&t| rational.map_or(1.0, |r| r.weight(t)))
        .collect();
    // The common scale keeps the squares finite without changing the roots.
    let scale = weights.iter().copied().fold(0.0_f64, f64::max);
    let values: Vec<_> = parameters
        .iter()
        .zip(&weights)
        .map(|(&t, &w)| curve.d1(t).1.dot(across) * (w / scale).powi(2))
        .collect();
    let basis = nodes
        .iter()
        .flat_map(|&s| {
            (0..count).map(move |k| {
                binomial(degree, k) * s.powi(k as i32) * (1.0 - s).powi((degree - k) as i32)
            })
        })
        .collect();
    let mut roots = Vec::new();
    if let Ok(coefficients) = solve_dense(basis, values, count, 1) {
        bernstein_roots(&coefficients, a, b, 32, &mut roots);
    }
    roots
}

fn revolution_outlines(
    s: &Surface,
    r: &Revolution,
    polys: &[Vec<Vec2>],
    d: Vec3,
) -> Result<Vec<(StrokeCurve, f64, f64)>> {
    let a = r.axis;
    let axial = a.cross(d).norm() <= tol::ANGULAR;
    let square = a.dot(d).abs() <= tol::ANGULAR;
    let (lo, hi) = uv_bounds(polys);
    if lo.y >= hi.y {
        return Ok(Vec::new());
    }
    let Some(mut radial) = r.meridian_radial() else {
        return Ok(Vec::new());
    };
    let off_axis = |p: Point3| {
        let q = p - r.origin;
        q - a * q.dot(a)
    };
    let signed_radius = |p| off_axis(p).dot(radial);
    match &r.curve {
        Curve::BSpline(b)
            if b.control_points()
                .iter()
                .any(|&p| signed_radius(p) < -tol::LINEAR) =>
        {
            return Ok(Vec::new());
        }
        Curve::Nurbs(n)
            if n.control_points()
                .iter()
                .any(|&p| signed_radius(p) < -tol::LINEAR) =>
        {
            return Ok(Vec::new());
        }
        Curve::BSpline(_) | Curve::Nurbs(_) => (),
        _ => {
            let (min, max) = [lo.y, hi.y]
                .into_iter()
                .chain(r.curve.extremes(radial, lo.y, hi.y))
                .map(|v| signed_radius(r.curve.eval(v)))
                .fold((0.0_f64, 0.0_f64), |(min, max), x| (min.min(x), max.max(x)));
            if min < -tol::LINEAR {
                if max > tol::LINEAR {
                    return Ok(Vec::new());
                }
                radial = -radial;
            }
        }
    }
    if !axial && !square {
        return oblique_revolution_outlines(s, r, radial, lo.y, hi.y, d);
    }
    let azimuth = a.cross(radial);
    let levels = turning_points(&r.curve, if axial { radial } else { a }, lo.y, hi.y);
    let mut out = Vec::new();
    for &v in &levels {
        let p = r.curve.eval(v);
        let off = off_axis(p);
        let radius = off.norm();
        if radius > tol::LINEAR {
            let x = off / radius;
            let frame = Frame {
                origin: p - off,
                x,
                y: a.cross(x),
                z: a,
            };
            let circle = StrokeCurve::Kernel(Curve::Circle(Circle { frame, radius }));
            for (start, end) in parameter_line_on_face(s, polys, v, false) {
                out.push((circle.clone(), start, end));
            }
        }
    }
    if !axial {
        let facing = (-radial.dot(d)).atan2(azimuth.dot(d));
        for u in [facing, facing + PI] {
            let turned =
                StrokeCurve::Kernel(r.curve.transformed(&Transform::rotation(r.origin, a, u)));
            for (start, end) in parameter_line_on_face(s, polys, u, true) {
                let mut from = start;
                // The parallels touch the meridians in projection without crossing.
                for cut in levels.iter().copied().filter(|&v| v > start && v < end) {
                    out.push((turned.clone(), from, cut));
                    from = cut;
                }
                out.push((turned.clone(), from, end));
            }
        }
    }
    Ok(out)
}

/// The outline of a revolution over its meridian from `v0` to `v1`, seen along `d` off its axis
/// and off square to it, the meridian on the side of the axis toward `radial`. Each stretch of the
/// meridian between the turns, where the outline meets `u = phase` or `phase + π`, has a branch
/// on either side of `phase`. A stroke takes `v` where the outline turns round the axis no faster
/// than it runs along the meridian, in lengths, and `u` elsewhere, cut where it switches. A stroke
/// by `u` runs through a turn from one branch to the other. Where it switches is found exactly,
/// so a meridian that cannot be cut into rational Bézier pieces, as past a spline's end, is
/// refused.
fn oblique_revolution_outlines(
    s: &Surface,
    r: &Revolution,
    radial: Vec3,
    v0: f64,
    v1: f64,
    d: Vec3,
) -> Result<Vec<(StrokeCurve, f64, f64)>> {
    let axis = r.axis;
    let azimuth = axis.cross(radial);
    let outline = |parameter| RevolutionOutline {
        revolution: s.clone(),
        meridian: r.curve.clone(),
        radial,
        axis,
        axial: d.dot(axis),
        amplitude: d.dot(radial).hypot(d.dot(azimuth)),
        phase: d.dot(azimuth).atan2(d.dot(radial)),
        parameter,
    };
    let probe = outline(RevolutionParameter::Meridian { sign: 1.0 });
    let phase = probe.phase;
    // Each end of a stretch, and the `u − phase` of a turn there.
    let mut cuts: Vec<(f64, Option<f64>)> = vec![(v0, None), (v1, None)];
    for (c, turn) in [(probe.amplitude, 0.0), (-probe.amplitude, PI)] {
        let across = (radial * -probe.axial + axis * c).unit_or_zero();
        let turns = turning_points(&r.curve, across, v0, v1);
        cuts.extend(turns.into_iter().map(|v| (v, Some(turn))));
    }
    cuts.sort_by(|a, b| a.0.total_cmp(&b.0).then(b.1.is_some().cmp(&a.1.is_some())));
    cuts.dedup_by(|b, a| a.0 == b.0);
    // Positive where the outline turns round the axis faster than it runs along the meridian.
    let faster = |v: f64| {
        let (q, tangent, bend) = r.curve.d2(v);
        let cos = probe.cosine(v).clamp(-1.0, 1.0);
        let slope_u = tangent.dot(axis) * probe.amplitude * (1.0 - cos * cos).sqrt();
        let slope_v = bend.dot(radial * -probe.axial + axis * (probe.amplitude * cos));
        let radius = (q - r.origin).cross(axis).norm();
        (radius * slope_v).powi(2) - tangent.norm2() * slope_u.powi(2)
    };
    let mut out = Vec::new();
    for w in cuts.windows(2) {
        let ((a, turn_a), (b, turn_b)) = (w[0], w[1]);
        if !(b > a && probe.cosine(a.midpoint(b)).abs() < 1.0) {
            continue;
        }
        let mut ends = vec![a];
        let Some(switches) = revolution_switches(r, &probe, a, b) else {
            return Err(Error::Numerical(
                "a revolution's meridian is not cut into pieces to find its outline over".into(),
            ));
        };
        ends.extend(switches.into_iter().filter(|&v| v > a && v < b));
        // Between two turns on one side the cosine turns back, where the outline takes `v`.
        if turn_a.is_some() && turn_a == turn_b {
            let mut bend = |v: f64| {
                let (_, tangent, bend) = r.curve.d2(v);
                bend.dot(radial) * tangent.dot(axis) - tangent.dot(radial) * bend.dot(axis)
            };
            ends.push(bisect(&mut bend, a, b));
        }
        ends.push(b);
        ends.sort_by(f64::total_cmp);
        ends.dedup();
        let reach = |v: f64| probe.cosine(v).clamp(-1.0, 1.0).acos();
        for piece in ends.windows(2) {
            let (from, to) = (piece[0], piece[1]);
            if faster(from.midpoint(to)) <= 0.0 {
                for sign in [-1.0, 1.0] {
                    out.push((outline(RevolutionParameter::Meridian { sign }), from, to));
                }
                continue;
            }
            let angle = outline(RevolutionParameter::Angle { from, to });
            let turns = (turn_a.filter(|_| from == a), turn_b.filter(|_| to == b));
            let (start, other) = match turns {
                (Some(start), Some(end)) if start != end => {
                    out.push((angle, phase, phase + TAU));
                    continue;
                }
                (Some(turn), _) => (turn, to),
                (None, Some(turn)) => (turn, from),
                (None, None) => {
                    for sign in [-1.0, 1.0] {
                        let (t0, t1) = (phase + sign * reach(from), phase + sign * reach(to));
                        out.push((angle.clone(), t0, t1));
                    }
                    continue;
                }
            };
            let (t0, t1) = if start == 0.0 {
                (-reach(other), reach(other))
            } else {
                (reach(other), TAU - reach(other))
            };
            out.push((angle, phase + t0, phase + t1));
        }
    }
    Ok(out
        .into_iter()
        .map(|(o, t0, t1)| (StrokeCurve::RevolutionOutline(o), t0, t1))
        .collect())
}

/// Where, from `v0` to `v1`, the outline `o` of the revolution `r` switches between turning round
/// the axis faster than it runs along the meridian and slower, found exactly, or `None` where the
/// meridian cannot be cut into rational Bézier pieces.
fn revolution_switches(
    r: &Revolution,
    o: &RevolutionOutline,
    v0: f64,
    v1: f64,
) -> Option<Vec<f64>> {
    let arcs = rational::quarters(v1 - v0);
    let pieces = rational::pieces(&r.curve, v0, v1, arcs)?;
    let nets: Vec<_> = pieces
        .iter()
        .map(|m| rational::revolution_faster(m, r.origin, o.radial, o.axis, o.axial, o.amplitude))
        .collect();
    let changes = rational::sign_changes(&nets);
    Some(changes.into_iter().map(|(i, s)| pieces[i].at(s)).collect())
}

/// The outline of a ruled face over the parameter box of `polys`: lines along the rulings on which
/// the line of sight grazes the surface from end to end, and between them and the `u` where it
/// leaves `v` in `[0, 1]`, the branch where `(S_u × S_v)·d` changes sign along the ruling. Where
/// that sign changes along an end is found exactly, so the ends must be polynomial or rational in
/// one parameter (see [`rational::ruled_pieces`]): a face whose ends are not is refused.
fn ruled_outlines(
    s: &Surface,
    r: &Ruled,
    polys: &[Vec<Vec2>],
    d: Vec3,
) -> Result<Vec<(StrokeCurve, f64, f64)>> {
    let (lo, hi) = uv_bounds(polys);
    if lo.x >= hi.x {
        return Ok(Vec::new());
    }
    // `n·d` at either end of the ruling at `u`, zero where an end has no normal, as at an apex.
    let cosines = |u: f64| {
        [0.0, 1.0].map(|v| {
            let (_, su, sv) = s.d1(u, v);
            let n = su.cross(sv);
            match n.norm() {
                0.0 => 0.0,
                norm => n.dot(d) / norm,
            }
        })
    };
    let mut ends = vec![lo.x];
    ends.extend(s.u_breakpoints(lo.x, hi.x));
    ends.push(hi.x);
    let mut cuts = vec![lo.x, hi.x];
    let mut steepest: f64 = 0.0;
    for span in ends.windows(2) {
        for k in 0..=32 {
            let [c0, c1] = cosines(span[0] + (span[1] - span[0]) * f64::from(k) / 32.0);
            steepest = steepest.max(c0.abs()).max(c1.abs());
        }
    }
    let Some(roots) = ruled_end_roots(r, d, &ends) else {
        return Err(Error::Numerical(
            "a ruled face's ends share no one parameter to find its outline over".into(),
        ));
    };
    cuts.extend(roots);
    // A face that grazes the line of sight throughout, as a plane seen edge on, has its edges.
    if steepest <= tol::ANGULAR {
        return Ok(Vec::new());
    }
    cuts.sort_by(f64::total_cmp);
    let near = 1e-9 * (hi.x - lo.x);
    cuts.dedup_by(|b, a| *b - *a <= near);
    let rulings: Vec<f64> = cuts
        .iter()
        .copied()
        .filter(|&u| cosines(u).iter().all(|c| c.abs() <= tol::ANGULAR))
        .collect();
    let mut out: Vec<_> = rulings
        .iter()
        .flat_map(|&u| generator_on_face(s, polys, u))
        .collect();
    let branch = StrokeCurve::RuledOutline(RuledOutline {
        ruled: s.clone(),
        view: d,
    });
    for w in cuts.windows(2) {
        let [c0, c1] = cosines(w[0].midpoint(w[1]));
        if c0 * c1 >= 0.0 {
            continue;
        }
        // On a ruling `v` is 0 / 0, so a branch there stops just short of it.
        let ruling = |u: f64| rulings.contains(&u);
        let t0 = if ruling(w[0]) { w[0] + near } else { w[0] };
        let t1 = if ruling(w[1]) { w[1] - near } else { w[1] };
        if t1 > t0 {
            out.push((branch.clone(), t0, t1));
        }
    }
    Ok(out)
}

/// The `u` over `stretches` where `(S_u × S_v)·d` changes sign along either end of `r`, or `None`
/// where its ends are not polynomial or rational in one parameter.
fn ruled_end_roots(r: &Ruled, d: Vec3, stretches: &[f64]) -> Option<Vec<f64>> {
    let x = d.any_perpendicular();
    let y = d.cross(x);
    let pairs = rational::ruled_pieces(r, stretches)?;
    let ends: Vec<_> = pairs
        .iter()
        .map(|(a, b, _)| rational::ruled_ends(a, b, x, y))
        .collect();
    let mut out = Vec::new();
    for end in [0, 1] {
        let nets: Vec<_> = ends.iter().map(|pair| pair[end].clone()).collect();
        let changes = rational::sign_changes(&nets);
        out.extend(changes.into_iter().map(|(i, s)| pairs[i].2.u(s)));
    }
    Some(out)
}

/// A tube wider than its centre circle passes its axis, and turns over there. The curves are those
/// of the whole tube, its far sheet's too, and the face's loops hold what is on the face.
fn torus_outlines(t: &Torus, d: Vec3) -> Vec<(StrokeCurve, f64, f64)> {
    let axis = t.frame.z;
    let whole = |frame, radius| {
        let circle = Curve::Circle(Circle { frame, radius });
        (StrokeCurve::Kernel(circle), 0.0, TAU)
    };
    if axis.cross(d).norm() <= tol::ANGULAR {
        // A tube as wide as its centre circle meets the axis at a point.
        return [t.major + t.minor, (t.major - t.minor).abs()]
            .into_iter()
            .filter(|&radius| radius > tol::LINEAR)
            .map(|radius| whole(t.frame, radius))
            .collect();
    }
    if axis.dot(d).abs() > tol::ANGULAR {
        return oblique_torus_outlines(t, d);
    }
    let across = axis.cross(d).unit_or_zero();
    let mut out = Vec::new();
    for side in [-1.0, 1.0] {
        out.push(whole(t.frame.translated(axis * (side * t.minor)), t.major));
        let tube = Curve::Circle(Circle {
            frame: Frame {
                origin: t.frame.origin + across * (side * t.major),
                x: axis,
                y: across,
                z: axis.cross(across),
            },
            radius: t.minor,
        });
        // Split where the tube touches the offset circles, which in projection is tangential, so
        // no crossing would cut it there.
        out.push((StrokeCurve::Kernel(tube.clone()), 0.0, PI));
        out.push((StrokeCurve::Kernel(tube), PI, TAU));
    }
    out
}

fn oblique_torus_outlines(t: &Torus, d: Vec3) -> Vec<(StrokeCurve, f64, f64)> {
    let view = t.frame.dir_to_local(d);
    let slope = view.x.hypot(view.y) / view.z;
    let u0 = view.y.atan2(view.x) - FRAC_PI_2;
    // `ψ = u − u0`. Along the outline `dv/dψ = −slope·cos ψ / (1 + slope²·sin²ψ)`, which is ±1
    // where `sin²ψ = (√(5 + 4·slope²) − 3) / (2·slope²)`, and steeper nearer `ψ = 0` and `π`.
    let turning_reach = (slope.abs() > 1.0).then(|| {
        let slope2 = slope * slope;
        (((5.0 + 4.0 * slope2).sqrt() - 3.0) / (2.0 * slope2))
            .sqrt()
            .asin()
    });
    // Seen along `d`, the spine is an ellipse of semi-axes `a` and `b`, and the inner branch its
    // inward offset by `minor`. That has a cusp where the ellipse's radius of curvature
    // `(a²·sin²ψ + b²·cos²ψ)^(3/2) / (a·b)` equals `minor`.
    let (a, b) = (t.major, t.major * view.z.abs());
    let cusp_sin2 = ((a * b * t.minor).cbrt().powi(2) - b * b) / (a * a - b * b);
    let cusp = (cusp_sin2 > 0.0 && cusp_sin2 < 1.0).then(|| cusp_sin2.sqrt().asin());
    let torus = Surface::Torus(t.clone());
    let piece = |u0, slope, parameter, t0, t1| {
        let outline = TorusOutline {
            torus: torus.clone(),
            u0,
            slope,
            parameter,
        };
        (StrokeCurve::TorusOutline(outline), t0, t1)
    };
    let mut out = Vec::new();
    for inner in [false, true] {
        let spine_angle = OutlineParameter::SpineAngle { inner };
        let tube_angle = |psi: f64| (-slope * psi.sin()).atan() + if inner { PI } else { 0.0 };
        let mut cuts: Vec<f64> = turning_reach
            .into_iter()
            .chain(cusp.filter(|_| inner))
            .flat_map(|psi| [-psi, psi, PI - psi, PI + psi])
            .collect();
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let Some(&first) = cuts.first() else {
            out.push(piece(u0, slope, spine_angle, u0, u0 + TAU));
            continue;
        };
        cuts.push(first + TAU);
        for w in cuts.windows(2) {
            let middle = 0.5 * (w[0] + w[1]);
            let turn = PI * (middle / PI).round();
            if turning_reach.is_some_and(|reach| (middle - turn).abs() < reach) {
                // The same curve, written about the nearer of `u0` and `u0 + π`.
                let slope = if turn == 0.0 { slope } else { -slope };
                let (t0, t1) = (tube_angle(w[0]), tube_angle(w[1]));
                out.push(piece(u0 + turn, slope, OutlineParameter::TubeAngle, t0, t1));
            } else {
                out.push(piece(u0, slope, spine_angle, u0 + w[0], u0 + w[1]));
            }
        }
    }
    out
}

/// A point on the axis and the radius of a circle in the view plane.
fn projected_circle(
    body: &Brep,
    faces: &[FaceId],
    curve: &Curve,
    d: Vec3,
) -> Option<(Point3, f64)> {
    match curve {
        Curve::Circle(c) if c.frame.z.cross(d) == Vec3::ZERO => Some((c.frame.origin, c.radius)),
        Curve::Nurbs(n) if n.weights().is_none() => faces.iter().find_map(|&f| {
            let (center, axis) = match &body.face(f).surface {
                Surface::Cylinder(c) => (c.frame.origin, c.frame.z),
                Surface::Nurbs(s) => {
                    let m = s.swept()?.motion;
                    (m.origin, m.axis)
                }
                _ => return None,
            };
            let radius = d.cross(n.control_points()[0] - center).norm();
            (axis.cross(d).norm() <= tol::ANGULAR && follows_circle(n, center, radius, d))
                .then_some((center, radius))
        }),
        _ => None,
    }
}

/// The parameter must give one radian of turn for each unit, in either direction.
/// Other parameterizations keep the general search.
fn follows_circle(n: &crate::geom::NurbsCurve, center: Point3, radius: f64, d: Vec3) -> bool {
    let (p, knots, points) = (n.degree(), n.knots(), n.control_points());
    let radial = |q: Point3| d.cross(q - center);
    if radius <= tol::LINEAR {
        return false;
    }
    let sign = radial(points[0]).dot(points[1] - points[0]).signum();
    (p..points.len()).all(|i| {
        let h = knots[i + 1] - knots[i];
        if h == 0.0 {
            return true;
        }
        if knots[i + 1 - p] != knots[i] || knots[i + p] != knots[i + 1] {
            return false;
        }
        let span = &points[i - p..=i];
        // On the unit interval, circular motion gives P′ = ±h(d × P) in projection.
        // The control points of the difference bound the radial drift and the error in velocity.
        let start = (radial(span[0]).norm() - radius).abs();
        let min_speed = h * (radius - tol::LINEAR * 0.25);
        let limit = (tol::LINEAR * 0.25 - start).min(min_speed * tol::TANGENT * 0.25);
        span.iter().enumerate().all(|(j, &q)| {
            // Degree elevation of P′ gives weights j and p − j for the two steps.
            let velocity = (q - span[j.saturating_sub(1)]) * j as f64
                + (span[(j + 1).min(p)] - q) * (p - j) as f64;
            let error = velocity - radial(q) * (sign * h);
            d.cross(error).norm() <= limit
        })
    })
}

/// The parameters where the projection of `s` crosses itself, on the strand farther from the viewer
/// there: only that one can pass behind the other.
///
/// Seen from anywhere, a line and a conic never cross themselves. Nor does a torus's outline, which
/// turns by less than half a turn between two cusps and is an oval without any. [`own_crossings`]
/// finds a spline's. An outline traced on its face has them found from its chords, as two strokes'.
fn behind_itself(
    ctx: &Ctx,
    s: &Stroke,
    spline: Option<&(Spline, f64)>,
    ts: &[f64],
    qs: &[Vec2],
    view: &Frame,
    flat: &dyn Fn(Point3) -> Vec2,
) -> Result<Vec<f64>> {
    let near = match (&s.curve, spline) {
        (
            StrokeCurve::Kernel(Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_))
            | StrokeCurve::TorusOutline(_),
            _,
        ) => return Ok(Vec::new()),
        _ if s.projected_circle.is_some() => return Ok(Vec::new()),
        (_, Some((spline, shift))) => own_crossings(ctx, spline)?
            .into_iter()
            .map(|(a, b)| (a + shift, b + shift))
            .collect(),
        (_, None) => own_chords_cross(ctx, ts, qs)?,
    };
    let mut out: Vec<(f64, Point3)> = Vec::new();
    for (ta, tb) in near {
        ctx.poll()?;
        let Some((ta, tb)) = settle(&s.curve, &s.curve, ta, tb, flat) else {
            continue;
        };
        let ((p, along_p), (q, along_q)) = (s.curve.d1(ta), s.curve.d1(tb));
        let [u, v] = [along_p, along_q].map(|d| flat(d + Point3::ZERO));
        // Beside a cusp, and where a closed stroke starts and ends, both settle on one point.
        let crosses = p.dist(q) > tol::LINEAR
            && u.cross(v).abs() > tol::TANGENT * u.norm() * v.norm()
            && s.holds(ta)
            && s.holds(tb);
        let farther = if (p - q).dot(view.z) > 0.0 {
            (ta, p)
        } else {
            (tb, q)
        };
        if crosses && out.iter().all(|o| o.1.dist(farther.1) > tol::LINEAR) {
            out.push(farther);
        }
    }
    Ok(out.into_iter().map(|(t, _)| t).collect())
}

/// The spline `c` runs along over `range`, projected along `view`, and what to add to its
/// parameters to have `c`'s; `None` where `range` runs past an open spline's ends, or past the two
/// turns a closed one is unrolled over.
fn projected_spline(c: &Curve, range: (f64, f64), view: &Frame) -> Option<(Spline, f64)> {
    let to_view = || view.to_transform().inverse();
    let mut spline = match c {
        Curve::Nurbs(n) => Spline::nurbs(&n.transformed(&to_view()), false),
        _ => Spline::bspline(&c.spline()?.transformed(&to_view()), false),
    };
    let (lo, hi) = (range.0.min(range.1), range.0.max(range.1));
    let (first, last) = c.domain();
    let start = match c.period() {
        Some(period) => first + (lo - first).rem_euclid(period),
        None if lo >= first && hi <= last => lo,
        None => return None,
    };
    let (end, unrolled) = (start + (hi - lo), spline.knots[spline.homogeneous.len()]);
    if end > unrolled + 1e-12 * (last - first) {
        return None;
    }
    spline.domain = (start, end.min(unrolled));
    (start < end).then_some((spline, lo - start))
}

/// The parameters where the chords between the samples `ts`, projected to `qs`, cross each other.
fn own_chords_cross(ctx: &Ctx, ts: &[f64], qs: &[Vec2]) -> Result<Vec<(f64, f64)>> {
    let mut out = Vec::new();
    let (chords, mut near) = (ChordTree::new(qs), Vec::new());
    chords.meeting(&chords, &mut near);
    for (k, l) in near.into_iter().filter(|&(k, l)| l >= k + 2) {
        ctx.poll()?;
        if let Some((sa, sb)) = chords_cross(qs[k], qs[k + 1], qs[l], qs[l + 1]) {
            out.push((
                ts[k] + (ts[k + 1] - ts[k]) * sa,
                ts[l] + (ts[l + 1] - ts[l]) * sb,
            ));
        }
    }
    Ok(out)
}

/// Where chords `ab` and `cd` cross, as fractions along each, if they do.
fn chords_cross(a: Vec2, b: Vec2, c: Vec2, d: Vec2) -> Option<(f64, f64)> {
    let (r, s) = (b - a, d - c);
    let den = r.cross(s);
    if den.abs() <= 1e-300 {
        return None;
    }
    let q = c - a;
    let (t, u) = (q.cross(s) / den, q.cross(r) / den);
    ((0.0..=1.0).contains(&t) && (0.0..=1.0).contains(&u)).then_some((t, u))
}

/// The parameter on `a` where its projection crosses `b`'s, by Newton's method from `(ta, tb)`;
/// `None` where it does not settle within both strokes.
fn pin_crossing(
    a: &Stroke,
    b: &Stroke,
    ta: f64,
    tb: f64,
    flat: &dyn Fn(Point3) -> Vec2,
) -> Option<f64> {
    let (ta, tb) = settle(&a.curve, &b.curve, ta, tb, flat)?;
    (a.holds(ta) && b.holds(tb)).then_some(ta)
}

/// The parameters where the projections of `a` and `b` cross, by Newton's method on the two from
/// `(ta, tb)`; `None` where it does not settle.
fn settle(
    a: &StrokeCurve,
    b: &StrokeCurve,
    mut ta: f64,
    mut tb: f64,
    flat: &dyn Fn(Point3) -> Vec2,
) -> Option<(f64, f64)> {
    let flat_d = |v: Vec3| flat(v + Point3::ZERO) - flat(Point3::ZERO);
    let mut hint_a = None;
    let mut hint_b = None;
    for _ in 0..50 {
        let (pa, da) = a.d1_cached(ta, &mut hint_a);
        let (pb, db) = b.d1_cached(tb, &mut hint_b);
        let qa = flat(pa);
        let qb = flat(pb);
        let r = qa - qb;
        let gap = r.norm();
        let scale = 1.0 + qa.norm();
        let (ja, jb) = (flat_d(da), -flat_d(db));
        let det = ja.cross(jb);
        if det.abs() <= 1e-300 {
            return None;
        }
        // Solve ja·x + jb·y = −r.
        let (x, y) = ((-r).cross(jb) / det, ja.cross(-r) / det);
        ta += x;
        tb += y;
        if !ta.is_finite() || !tb.is_finite() {
            return None;
        }
        if x.abs() <= 1e-15 * (1.0 + ta.abs()) && y.abs() <= 1e-15 * (1.0 + tb.abs()) {
            if gap <= 1e-12 * scale {
                return Some((ta, tb));
            }
            break;
        }
    }
    let qa = flat(a.eval(ta));
    let gap = qa.dist(flat(b.eval(tb)));
    (gap <= 1e-9 * (1.0 + qa.norm())).then_some((ta, tb))
}

#[derive(Clone, Copy)]
struct Box2 {
    min: Vec2,
    max: Vec2,
}

impl Box2 {
    const EMPTY: Self = Self {
        min: Vec2::new(f64::INFINITY, f64::INFINITY),
        max: Vec2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
    };

    fn add(&mut self, p: Vec2) {
        self.min.x = self.min.x.min(p.x);
        self.min.y = self.min.y.min(p.y);
        self.max.x = self.max.x.max(p.x);
        self.max.y = self.max.y.max(p.y);
    }

    fn padded(self, pad: f64) -> Self {
        Self {
            min: Vec2::new(self.min.x - pad, self.min.y - pad),
            max: Vec2::new(self.max.x + pad, self.max.y + pad),
        }
    }

    fn meets(self, other: Self) -> bool {
        self.min.x <= other.max.x
            && other.min.x <= self.max.x
            && self.min.y <= other.max.y
            && other.min.y <= self.max.y
    }

    fn contains(self, p: Vec2) -> bool {
        p.x >= self.min.x && p.x <= self.max.x && p.y >= self.min.y && p.y <= self.max.y
    }
}

/// A conservative 2D box for `s` in the view plane, padded by `pad` and a rounding margin scaled
/// from world coordinates and analytic evaluation inputs: endpoints, extrema, and projected
/// samples for lines, circles, and ellipses, the control-point hull and projected samples for
/// splines within their knot domain, the projected samples padded by the `tolerance` their chords
/// keep for an outline traced on a revolution, ruled or spline face, and `None` for extended open
/// splines or curves without a cheap enclosure (which are never pruned).
fn stroke_box(
    s: &Stroke,
    projected: &[Vec2],
    view: &Frame,
    flat: &dyn Fn(Point3) -> Vec2,
    pad: f64,
    scene_reach: f64,
    tolerance: f64,
) -> Option<Box2> {
    let curve = match &s.curve {
        StrokeCurve::Kernel(curve) => curve,
        StrokeCurve::TorusOutline(_)
        | StrokeCurve::RevolutionOutline(_)
        | StrokeCurve::RuledOutline(_)
        | StrokeCurve::SplineOutline(_) => {
            let mut bb = Box2::EMPTY;
            for &q in projected {
                bb.add(q);
            }
            let reach = scene_reach.max(bb.min.x.abs().max(bb.min.y.abs()));
            let reach = reach.max(bb.max.x.abs().max(bb.max.y.abs()));
            return Some(bb.padded(pad + tolerance + 16.0 * f64::EPSILON * reach));
        }
    };
    let (lo, hi) = (s.t0.min(s.t1), s.t0.max(s.t1));
    let mut bb = Box2::EMPTY;
    for &q in projected {
        bb.add(q);
    }
    let mut reach = scene_reach.max(match curve {
        Curve::Line(l) => l.origin.max_abs() + lo.abs().max(hi.abs()) * l.dir.max_abs(),
        Curve::Circle(c) => c.frame.origin.max_abs() + c.radius.abs(),
        Curve::Ellipse(e) => e.frame.origin.max_abs() + e.major.abs() + e.minor.abs(),
        Curve::BSpline(_) | Curve::Intersection(_) | Curve::Nurbs(_) => 0.0,
    });
    let mut add = |p: Point3| {
        bb.add(flat(p));
        reach = reach.max(p.max_abs());
    };
    match curve {
        Curve::Line(_) => {
            add(curve.eval(lo));
            add(curve.eval(hi));
        }
        Curve::Circle(_) | Curve::Ellipse(_) => {
            add(curve.eval(lo));
            add(curve.eval(hi));
            for axis in [view.x, view.y] {
                for t in curve.extremes(axis, lo, hi) {
                    add(curve.eval(t));
                }
            }
        }
        Curve::BSpline(_) | Curve::Intersection(_) | Curve::Nurbs(_) => {
            if curve.period().is_none() {
                let (d0, d1) = curve.domain();
                if !(lo >= d0 && hi <= d1) {
                    return None;
                }
            }
            let ctrl = match curve {
                Curve::BSpline(b) => b.control_points(),
                Curve::Intersection(c) => c.approx.control_points(),
                Curve::Nurbs(c) => c.control_points(),
                _ => return None,
            };
            for &p in ctrl {
                add(p);
            }
        }
    }
    (bb.min.x <= bb.max.x).then(|| bb.padded(pad + 16.0 * f64::EPSILON * reach))
}

/// A part of a stroke that keeps, seen along the view, within 60° of `along`, and so passes any
/// point of the drawing at most once.
struct Part<'a> {
    range: (f64, f64),
    along: Vec2,
    course: Course<'a>,
}

enum Parts<'a> {
    None,
    One(Part<'a>),
    Many(Vec<Part<'a>>),
}

impl<'a> Parts<'a> {
    fn as_slice(&self) -> &[Part<'a>] {
        match self {
            Parts::None => &[],
            Parts::One(part) => std::slice::from_ref(part),
            Parts::Many(parts) => parts,
        }
    }
}

enum Course<'a> {
    Line {
        start: Vec2,
        end: Vec2,
        margin: f64,
    },
    /// Farthest along at the angle `farthest`, by `reach` from `center`.
    Conic {
        center: Vec2,
        farthest: f64,
        reach: f64,
    },
    Spline(Stretch<'a>),
    /// Known only by its ends, `start` one of them, and to stay within `tolerance` of the chord
    /// between them. It may pass a point twice within that.
    Chord {
        start: Vec2,
        length: f64,
        tolerance: f64,
    },
}

impl Part<'_> {
    /// The parameter where the part is as far along its way as `q`, held to its ends, if it may
    /// come within `near` of `q`.
    fn abreast(
        &self,
        s: &Stroke,
        q: Vec2,
        near: f64,
        flat: &dyn Fn(Point3) -> Vec2,
    ) -> Option<f64> {
        let (lo, hi) = self.range;
        let mut ahead = |t: f64| (flat(s.curve.eval(t)) - q).dot(self.along);
        let t = match &self.course {
            Course::Line { start, end, .. } => {
                let (from, to) = ((*start - q).dot(self.along), (*end - q).dot(self.along));
                lo + (hi - lo) * (from / (from - to))
            }
            Course::Conic {
                center,
                farthest,
                reach,
            } => {
                // The conic is as far along as `q` at two angles, one as long before `farthest` as
                // the other is after it. The part is still on its way there.
                let on = (q - *center).dot(self.along) / reach;
                let t = farthest - on.clamp(-1.0, 1.0).acos();
                t + ((lo.midpoint(hi) - t) / TAU).round() * TAU
            }
            Course::Spline(stretch) => {
                if !stretch.may_reach(q, near + tol::LINEAR) {
                    return None;
                } else if ahead(lo) >= 0.0 {
                    lo
                } else if ahead(hi) <= 0.0 {
                    hi
                } else {
                    bisect(&mut ahead, lo, hi)
                }
            }
            &Course::Chord {
                start,
                length,
                tolerance,
            } => {
                let on = (q - start).dot(self.along).clamp(0.0, length);
                let near_chord = (start + self.along * on).dist(q) <= tolerance + near;
                return near_chord.then(|| lo + (hi - lo) * (on / length));
            }
        };
        let t = t.clamp(lo, hi);
        // A point of the part within `near` of `q` is no farther than that along its way from this
        // one, and at 60° or less to it, no farther than twice that away.
        (flat(s.curve.eval(t)).dist(q) <= 4.0 * near).then_some(t)
    }
}

/// `s` cut into [`Part`]s, in order: a line whole, a conic at the ends of its projection's axes, a
/// spline by [`one_way`], and any other curve at its samples `ts`, projected to `qs`.
fn one_way_parts<'a>(
    ctx: &Ctx,
    s: &Stroke,
    spline: Option<&'a (Spline, f64)>,
    (ts, qs): (&[f64], &[Vec2]),
    (smallest, tolerance): (f64, f64),
    flat: &dyn Fn(Point3) -> Vec2,
) -> Result<Parts<'a>> {
    let flat_d = |v: Vec3| flat(v + Point3::ZERO);
    let range = (s.t0.min(s.t1), s.t0.max(s.t1));
    let conic = match &s.curve {
        StrokeCurve::Kernel(Curve::Line(l)) => {
            let along = flat_d(l.dir);
            // Seen end on, all of it is one point of the drawing.
            let seen = along.norm() * (range.1 - range.0) > smallest;
            if !seen {
                return Ok(Parts::None);
            }
            debug_assert_eq!(qs.len(), 2);
            let (start, end) = if s.t0 <= s.t1 {
                (qs[0], qs[1])
            } else {
                (qs[1], qs[0])
            };
            let reach = l.origin.max_abs() + range.0.abs().max(range.1.abs()) * l.dir.max_abs();
            let margin = 128.0 * f64::EPSILON * reach.max(1.0);
            return Ok(Parts::One(Part {
                range,
                along,
                course: Course::Line { start, end, margin },
            }));
        }
        StrokeCurve::Kernel(Curve::Circle(c)) => Some((&c.frame, c.radius, c.radius)),
        StrokeCurve::Kernel(Curve::Ellipse(e)) => Some((&e.frame, e.major, e.minor)),
        _ => None,
    };
    if let Some((frame, major, minor)) = conic {
        let [x, y] = [frame.x * major, frame.y * minor].map(flat_d);
        let center = flat(frame.origin);
        // Between the ends of its axes it keeps to one direction along either.
        let first = 0.5 * (2.0 * x.dot(y)).atan2(x.dot(x) - y.dot(y));
        let axis = x * first.cos() + y * first.sin();
        let quarter = |t: f64| (t - first) / FRAC_PI_2;
        let ends = (quarter(range.0).floor() as i64 + 1..quarter(range.1).ceil() as i64)
            .map(|k| first + k as f64 * FRAC_PI_2)
            // Rounding may put one on or past the range's ends.
            .filter(|&t| t > range.0 && t < range.1);
        let cuts: Vec<f64> = [range.0].into_iter().chain(ends).chain([range.1]).collect();
        let part = |w: &[f64]| {
            let middle = w[0].midpoint(w[1]);
            let heading = y * middle.cos() - x * middle.sin();
            let along =
                axis * heading.dot(axis).signum() + axis.perp() * heading.dot(axis.perp()).signum();
            let (a, b) = (x.dot(along), y.dot(along));
            Part {
                range: (w[0], w[1]),
                along,
                course: Course::Conic {
                    center,
                    farthest: b.atan2(a),
                    reach: a.hypot(b),
                },
            }
        };
        return Ok(Parts::Many(cuts.windows(2).map(part).collect()));
    }
    if let Some((spline, shift)) = spline {
        let part = |stretch: Stretch<'a>| Part {
            range: (stretch.range().0 + shift, stretch.range().1 + shift),
            along: stretch.chord(),
            course: Course::Spline(stretch),
        };
        let stretches = one_way(ctx, spline, smallest)?;
        return Ok(Parts::Many(stretches.into_iter().map(part).collect()));
    }
    let chords = ts.windows(2).zip(qs.windows(2)).map(|(t, q)| {
        let k = usize::from(t[0] > t[1]);
        let (start, end) = (q[k], q[1 - k]);
        let length = start.dist(end).max(f64::MIN_POSITIVE);
        Part {
            range: (t[k], t[1 - k]),
            along: (end - start) / length,
            course: Course::Chord {
                start,
                length,
                tolerance,
            },
        }
    });
    let mut out: Vec<_> = chords.collect();
    if s.t0 > s.t1 {
        out.reverse();
    }
    Ok(Parts::Many(out))
}

/// The parameters where `s`, cut into `parts`, passes within `near` of `q` seen along the view, one
/// for each pass: parts whose common end is that near share theirs. Where the stroke starts or ends
/// there, it is not cut.
// Inlined, so that it calls `flat` directly: it runs twice for each pair of strokes.
#[inline(always)]
fn passes_into(
    s: &Stroke,
    parts: &[Part],
    q: Vec2,
    near: f64,
    flat: &dyn Fn(Point3) -> Vec2,
    out: &mut Vec<f64>,
) {
    out.clear();
    if let [part] = parts
        && let Course::Line { start, end, margin } = part.course
    {
        // A single-part stroke is never cut at either of its ends.
        if start.dist(q) <= near || end.dist(q) <= near {
            return;
        }
        // Reject points farther from the supporting line than `abreast` can accept.
        let seg = end - start;
        let len2 = seg.dot(seg);
        let cross = (q - start).cross(seg);
        let bound = 4.0 * near + margin;
        if cross * cross > bound * bound * len2 {
            return;
        }
        let Some(t) = part.abreast(s, q, near, flat) else {
            return;
        };
        let t = foot(s, t, part.range, q, flat);
        if flat(s.curve.eval(t)).dist(q) <= near {
            out.push(t);
        }
        return;
    }
    let off = |t: f64| flat(s.curve.eval(t)).dist(q);
    let mut at_an_end = true;
    let mut pass: Option<(f64, f64)> = None;
    for part in parts {
        let Some(t) = part.abreast(s, q, near, flat) else {
            continue;
        };
        if off(part.range.0) > near {
            if let Some((t, _)) = pass.take().filter(|_| !at_an_end) {
                out.push(t);
            }
            at_an_end = false;
        }
        let t = foot(s, t, part.range, q, flat);
        let here = off(t);
        if here <= near && pass.is_none_or(|(_, before)| here < before) {
            pass = Some((t, here));
        }
    }
    if parts.last().is_some_and(|part| off(part.range.1) > near)
        && let Some((t, _)) = pass.filter(|_| !at_an_end)
    {
        out.push(t);
    }
}

#[cfg(test)]
fn passes(
    s: &Stroke,
    parts: &[Part],
    q: Vec2,
    near: f64,
    flat: &dyn Fn(Point3) -> Vec2,
) -> Vec<f64> {
    let mut out = Vec::new();
    passes_into(s, parts, q, near, flat, &mut out);
    out
}

/// The parameter in `range` of the point of stroke `s` nearest `q` seen along the view, by Newton's
/// method on the projected distance from `t`.
fn foot(
    s: &Stroke,
    mut t: f64,
    (lo, hi): (f64, f64),
    q: Vec2,
    flat: &dyn Fn(Point3) -> Vec2,
) -> f64 {
    let flat_d = |v: Vec3| flat(v + Point3::ZERO) - flat(Point3::ZERO);
    for _ in 0..30 {
        let (c, d1) = s.curve.d1(t);
        let h = 1e-6 * (1.0 + t.abs());
        let d2 = (flat_d(s.curve.d1(t + h).1) - flat_d(s.curve.d1(t - h).1)) * (0.5 / h);
        let (r, g) = (flat(c) - q, flat_d(d1));
        let df = g.dot(g) + r.dot(d2);
        if df <= 0.0 {
            break;
        }
        let step = r.dot(g) / df;
        t = (t - step).clamp(lo, hi);
        if step.abs() <= 1e-15 * (1.0 + t.abs()) {
            break;
        }
    }
    t
}

/// Samples `curve` over `[t0, t1]` to within half `tolerance`, using exact closed-form step
/// counts for lines, circles, and ellipses.
fn sample_stroke(curve: &StrokeCurve, t0: f64, t1: f64, tolerance: f64) -> Vec<f64> {
    match curve {
        StrokeCurve::Kernel(Curve::Line(_)) => vec![t0, t1],
        StrokeCurve::Kernel(Curve::Circle(c)) => conic_samples(t0, t1, c.radius, tolerance),
        StrokeCurve::Kernel(Curve::Ellipse(e)) => {
            conic_samples(t0, t1, e.major.max(e.minor), tolerance)
        }
        _ => {
            let mut ts = Vec::new();
            sample(&|t| curve.eval(t), t0, t1, tolerance, 0, &mut ts);
            ts.push(t1);
            ts
        }
    }
}

/// Orders and deduplicates raw cut parameters along `[t0, t1]` deterministically regardless of
/// input order. Comparing `t` directly (reversed when `t1 < t0`) avoids lossy `(t - t0) / span`
/// rounding collisions that would otherwise preserve arrival order across `dedup_by`.
fn canonical_cuts(t0: f64, t1: f64, stroke_cuts: Vec<f64>) -> Vec<f64> {
    let span = t1 - t0;
    let mut ts: Vec<f64> = stroke_cuts
        .into_iter()
        .filter(|&t| (t - t0) * span.signum() > 1e-9 * span.abs())
        .filter(|&t| (t1 - t) * span.signum() > 1e-9 * span.abs())
        .collect();
    ts.push(t0);
    ts.push(t1);
    if span >= 0.0 {
        ts.sort_by(f64::total_cmp);
    } else {
        ts.sort_by(|x, y| y.total_cmp(x));
    }
    ts.dedup_by(|x, y| (*x - *y).abs() <= 1e-12 * span.abs().max(1.0));
    ts
}

fn conic_samples(t0: f64, t1: f64, radius: f64, tolerance: f64) -> Vec<f64> {
    let span = (t1 - t0).abs();
    let max_step = if tolerance > 0.0 && radius > 0.5 * tolerance {
        // Exact half-angle sagitta bound `r * (1 - cos(dtheta / 2)) <= 0.5 * tolerance` via
        // `sin(dtheta / 4) = sqrt(0.25 * tolerance / r)` to avoid cancellation at large radii.
        let sin_q = (0.25 * tolerance / radius).sqrt().min(1.0);
        4.0 * sin_q.asin()
    } else {
        FRAC_PI_2
    };
    let cap = 1usize << 24;
    let raw = ((span / max_step).ceil().min(cap as f64) as usize).max(16);
    let n = raw.next_power_of_two().min(cap);
    (0..=n)
        .map(|i| t0 + (t1 - t0) * i as f64 / n as f64)
        .collect()
}

/// Parameters from `t0` toward `t1`, `t1` left out, close enough that each chord's middle and
/// quarter points lie within half the tolerance of it; at least sixteen.
fn sample(
    at: &dyn Fn(f64) -> Point3,
    t0: f64,
    t1: f64,
    tolerance: f64,
    depth: u32,
    out: &mut Vec<f64>,
) {
    let (a, b) = (at(t0), at(t1));
    let off = |t: f64| {
        let p = at(t);
        match (b - a).unit() {
            Some(u) => (p - a).cross(u).norm(),
            None => p.dist(a),
        }
    };
    let worst = [0.25, 0.5, 0.75]
        .iter()
        .map(|&f| off(t0 + (t1 - t0) * f))
        .fold(0.0, f64::max);
    if depth >= 4 && (worst <= 0.5 * tolerance || depth >= 24) {
        out.push(t0);
        return;
    }
    let m = 0.5 * (t0 + t1);
    sample(at, t0, m, tolerance, depth + 1, out);
    sample(at, m, t1, tolerance, depth + 1, out);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        geom::{BSpline, NurbsSurface},
        numeric::roots,
        primitive,
    };

    #[test]
    fn each_closed_extrusion_outline_is_drawn_once_from_the_face_start() {
        let curve = crate::geom::NurbsCurve::new(
            1,
            vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0],
            vec![Vec3::X, Vec3::Y, -Vec3::X, -Vec3::Y, Vec3::X],
            None,
        )
        .unwrap();
        let mut body = Brep::default();
        let face = body.add_face(
            Surface::Extrusion(Box::new(crate::geom::Extrusion {
                curve: Curve::Nurbs(Box::new(curve)),
                dir: Vec3::Z,
            })),
            false,
            [],
        );
        // The diamond's y extrema are its two tips. Start the face at the positive tip.
        for end in [5.0, 7.0] {
            let polys = [vec![
                Vec2::new(1.0, 0.0),
                Vec2::new(end, 0.0),
                Vec2::new(end, 2.0),
                Vec2::new(1.0, 2.0),
            ]];
            let strokes = outlines(&Ctx::NONE, &body, face, &polys, Vec3::X).unwrap();
            assert_generators(&strokes, [FRAC_PI_2, -FRAC_PI_2], 1.0, 1.0);
        }
    }

    #[test]
    fn a_meridian_across_the_axis_or_off_its_plane_draws_no_outline() {
        let ellipse = crate::geom::Ellipse {
            frame: Frame::new(Point3::new(2.0, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap(),
            major: 4.0,
            minor: 1.0,
        };
        // Every sample at a multiple of 1/8 is in the XZ plane, the middle control point is not.
        let ctrl = [
            (3.0, 0.0, 0.0),
            (3.0, 0.0, 0.25),
            (3.0, 0.5, 0.3125),
            (3.0, 0.0, 0.375),
            (3.0, 0.0, 1.0),
        ]
        .map(|(x, y, z)| Point3::new(x, y, z));
        let knots = vec![0.0, 0.0, 0.25, 0.3125, 0.375, 1.0, 1.0];
        let spline = crate::geom::BSpline::new(1, knots, ctrl.to_vec()).unwrap();
        for (curve, top, d) in [
            (Curve::Ellipse(ellipse), TAU, -Vec3::Z),
            (Curve::BSpline(spline), 1.0, Vec3::Y),
        ] {
            let mut body = Brep::default();
            let surface = crate::geom::Revolution {
                curve,
                origin: Point3::ZERO,
                axis: Vec3::Z,
            };
            let face = body.add_face(Surface::Revolution(Box::new(surface)), false, []);
            let polys = [vec![
                Vec2::new(0.0, 0.0),
                Vec2::new(TAU, 0.0),
                Vec2::new(TAU, top),
                Vec2::new(0.0, top),
            ]];
            assert!(
                outlines(&Ctx::NONE, &body, face, &polys, d)
                    .unwrap()
                    .is_empty()
            );
        }
    }

    #[test]
    fn an_angled_revolution_past_the_end_of_its_meridian_is_refused() {
        // The face runs past the spline's domain, where it has no knots to be cut at, and its
        // outline seen along `d` runs the whole way, the wall's slope staying under 1.
        let ctrl = [(3.0, 0.0, 0.0), (4.0, 0.0, 3.0), (3.0, 0.0, 6.0)]
            .map(|(x, y, z)| Point3::new(x, y, z));
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let wall = crate::geom::BSpline::new(2, knots, ctrl.to_vec()).unwrap();
        let mut body = Brep::default();
        let surface = Revolution {
            curve: Curve::BSpline(wall),
            origin: Point3::ZERO,
            axis: Vec3::Z,
        };
        let face = body.add_face(Surface::Revolution(Box::new(surface)), false, []);
        let polys = [vec![
            Vec2::new(0.0, 0.0),
            Vec2::new(TAU, 0.0),
            Vec2::new(TAU, 1.1),
            Vec2::new(0.0, 1.1),
        ]];
        let d = Vec3::new(1.0, 0.0, -1.0).unit().unwrap();
        let result = outlines(&Ctx::NONE, &body, face, &polys, d);
        assert!(matches!(result, Err(Error::Numerical(_))), "{result:?}");
    }

    fn lateral_face(body: &Brep) -> FaceId {
        body.face_ids()
            .find(|&f| {
                matches!(
                    body.face(f).surface,
                    Surface::Cylinder(_) | Surface::Cone(_)
                )
            })
            .unwrap()
    }

    fn lateral_outlines(body: &Brep, direction: Vec3) -> Vec<(StrokeCurve, f64, f64)> {
        let face = lateral_face(body);
        outlines(&Ctx::NONE, body, face, &uv_polygons(body, face), direction).unwrap()
    }

    fn assert_generators(
        outlines: &[(StrokeCurve, f64, f64)],
        angles: [f64; 2],
        bottom: f64,
        top: f64,
    ) {
        assert_eq!(outlines.len(), angles.len(), "{outlines:?}");
        for angle in angles {
            let radial = Frame::WORLD.radial(angle);
            let foot = radial * bottom;
            let tip = radial * top + Vec3::Z * 2.0;
            assert!(
                outlines.iter().any(|(curve, lo, hi)| {
                    let (a, b) = (curve.eval(*lo), curve.eval(*hi));
                    (a.dist(foot) <= tol::LINEAR && b.dist(tip) <= tol::LINEAR)
                        || (b.dist(foot) <= tol::LINEAR && a.dist(tip) <= tol::LINEAR)
                }),
                "missing generator at {angle}: {outlines:?}"
            );
        }
    }

    #[test]
    fn a_cylinder_draws_a_generator_at_an_interior_sample() {
        let body = primitive::cylinder(&Frame::WORLD, 5.0, 2.0, "post").unwrap();
        let angle = TAU * 120.0 / 720.0;
        let direction = Frame::WORLD.radial(angle).cross(Vec3::Z);
        assert_generators(
            &lateral_outlines(&body, direction),
            [angle, angle + TAU / 2.0],
            5.0,
            5.0,
        );
    }

    #[test]
    fn a_cone_draws_both_generators_at_adjacent_samples() {
        let body = primitive::cone(&Frame::WORLD, 2.0, 4.0, 2.0, "cone").unwrap();
        let step = TAU / 720.0;
        // Along this view the slope-one cone grazes at 0 and at step.
        let direction = Vec3::new(1.0, (step / 2.0).tan(), 1.0).unit().unwrap();
        assert_generators(&lateral_outlines(&body, direction), [0.0, step], 2.0, 4.0);
    }

    #[test]
    fn an_oblique_view_of_a_cone_draws_its_two_grazing_generators() {
        let body = primitive::cone(&Frame::WORLD, 2.0, 4.0, 2.0, "cone").unwrap();
        let angle = TAU / 6.0;
        assert_generators(
            &lateral_outlines(&body, Vec3::new(1.0, 0.0, 0.5).unit().unwrap()),
            [-angle, angle],
            2.0,
            4.0,
        );
    }

    #[test]
    fn a_view_along_a_cone_generator_draws_no_lateral_outline() {
        let body = primitive::cone(&Frame::WORLD, 2.0, 4.0, 2.0, "cone").unwrap();
        let direction = body.face(lateral_face(&body)).surface.d1(0.0, 0.0).2;
        assert!(lateral_outlines(&body, direction).is_empty());
    }

    #[test]
    fn stacked_blocks_visibility_matches_closed_form() {
        // Five 6x6x2 blocks stacked along Z behind a 10x10x2 front block, viewed obliquely along
        // (0.05, 0.05, -1). Every rear block lies completely behind the front block (0 visible
        // length), while the front block exposes 9 of its 12 edges (6 edges of length 10 and 3
        // edges of length 2 = 66 mm total visible length).
        let mut bodies = Vec::new();
        for i in 0..5 {
            bodies.push(
                primitive::block(
                    &Frame::WORLD.translated(Vec3::new(2.0, 2.0, i as f64 * 5.0)),
                    Vec3::new(6.0, 6.0, 2.0),
                    &format!("b{i}"),
                )
                .unwrap(),
            );
        }
        bodies.push(
            primitive::block(
                &Frame::WORLD.translated(Vec3::new(0.0, 0.0, 25.0)),
                Vec3::new(10.0, 10.0, 2.0),
                "front",
            )
            .unwrap(),
        );
        let refs: Vec<&Brep> = bodies.iter().collect();
        let dir = Vec3::new(0.05, 0.05, -1.0).unit().unwrap();
        let pieces = scene(&refs, dir, 0.05, false).unwrap();
        let vis_len = |body_idx: usize| -> f64 {
            pieces
                .iter()
                .filter(|p| p.body == body_idx && p.visible)
                .map(|p| p.points.windows(2).map(|w| w[0].dist(w[1])).sum::<f64>())
                .sum()
        };
        for i in 0..5 {
            assert!(
                vis_len(i) < 1e-6,
                "rear body {i} should be fully hidden, got visible length {}",
                vis_len(i)
            );
        }
        assert!(
            (vis_len(5) - 66.0).abs() < 1e-6,
            "front body visible={}",
            vis_len(5)
        );
    }

    #[test]
    fn a_scene_canceled_at_its_second_poll_is_canceled() {
        let cube = primitive::block(&Frame::WORLD, Vec3::new(10.0, 10.0, 10.0), "cube").unwrap();
        let drawn = crate::ctx::draw::scene(
            &crate::ctx::Ctx::canceling_at(2),
            &[&cube],
            -Vec3::Z,
            0.01,
            false,
        );
        assert!(matches!(drawn, Err(Error::Canceled)));
    }

    #[test]
    fn a_range_past_the_turns_of_a_closed_spline_searched_is_left_to_its_chords() {
        let corners = [Vec3::X, Vec3::Y, -Vec3::X, -Vec3::Y];
        let closed = Curve::BSpline(BSpline::periodic_uniform(3, &corners).unwrap());
        let period = closed.period().unwrap();
        let turns = |start: f64, n: f64| {
            let range = (start * period, (start + n) * period);
            projected_spline(&closed, range, &Frame::WORLD).map(|(spline, shift)| {
                let (from, to) = spline.domain;
                assert!((from + shift - range.0).abs() <= 1e-12 * period);
                (to - from) / period
            })
        };
        for start in [0.0, 0.4, -1e-18, 3.7] {
            assert!(turns(start, 1.0).is_some_and(|n| (n - 1.0).abs() <= 1e-12));
        }
        assert_eq!(turns(0.4, 2.0), None);
    }

    fn threaded_bar() -> Brep {
        use crate::sweep::{Helix, helix};

        let profile = crate::profile::Profile::rect(Vec2::new(2.7, 0.0), 0.64, 0.4);
        let frame = Frame::new(Vec3::Z * 0.5, -Vec3::Y, Vec3::X).unwrap();
        let screw = Helix {
            origin: Vec3::ZERO,
            axis: Vec3::Z,
            rise: 1.0 / TAU,
            sign: 1.0,
        };
        let groove = helix(&profile, &frame, &screw, 2.0 * TAU, "groove").unwrap();
        let bar = primitive::cylinder(&Frame::WORLD, 3.0, 3.0, "bar").unwrap();
        crate::boolean::difference(&bar, &groove).unwrap()
    }

    #[test]
    fn a_thread_is_visible_past_a_sleeve_in_the_same_brep() {
        let mut bar = threaded_bar();
        let frame = Frame::WORLD.translated(Vec3::Z);
        let outer = primitive::cylinder(&frame, 5.0, 1.3, "outer").unwrap();
        let bore = primitive::cylinder(&Frame::WORLD, 3.0 + 1e-6, 3.0, "bore").unwrap();
        let sleeve = crate::boolean::difference(&outer, &bore).unwrap();
        bar.append(&sleeve);
        let pieces = scene(&[&bar], -Vec3::Z, 0.01, false).unwrap();

        let t = 1.75 * TAU;
        let crest = Vec3::new(0.0, -3.0, 0.5 + 0.2 + 1.75);
        assert!(pieces.iter().any(|p| {
            p.body == 0
                && p.visible
                && p.curve.as_ref().is_some_and(|(c, a, b)| {
                    *a <= t && t <= *b && c.eval(t).dist(crest) <= tol::LINEAR
                })
        }));
    }

    #[test]
    fn an_axial_view_does_not_search_between_turns_of_a_thread() {
        let mut body = threaded_bar();
        let axis = Vec3::new(1.0, 2.0, 0.0).unit().unwrap();
        let pose = Transform::rotation(Vec3::ZERO, axis, 0.73)
            .then(&Transform::translation(Vec3::new(7.1, -3.3, 1.9)));
        body.transform(&pose);
        let ctx = Ctx::canceling_at(u64::MAX);
        let pieces = scene_in(&ctx, &[&body], pose.vector(Vec3::Z), 0.01, false).unwrap();
        assert_eq!(pieces.len(), 14);
        assert_eq!(pieces.iter().filter(|p| p.visible).count(), 6);
        assert!(ctx.polls() < 2_000, "{} polls", ctx.polls());
    }

    #[test]
    fn a_strokes_search_for_its_own_crossings_can_be_canceled() {
        // Seen from the side, the post's rim lies on itself.
        let post = primitive::cylinder(&Frame::WORLD, 17.5, 60.0, "post").unwrap();
        let across = Frame::new(Vec3::new(-40.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
        let cope = primitive::cylinder(&across, 20.0, 80.0, "cope").unwrap();
        let coped = crate::boolean::difference(&post, &cope).unwrap();
        // The rest of the drawing polls about 90 times.
        let ctx = Ctx::canceling_at(2000);
        let drawn = crate::ctx::draw::scene(&ctx, &[&coped], Vec3::Y, 0.01, false);
        assert!(matches!(drawn, Err(Error::Canceled)));
    }

    /// Asserts that `curve` over `range`, seen along `d`, passes the point drawn at each of `at`
    /// just at the parameters `expected` gives for it, to within `within`.
    fn assert_passes(
        curve: &Curve,
        range: (f64, f64),
        d: Vec3,
        at: &[f64],
        within: f64,
        expected: impl Fn(f64) -> Vec<f64>,
    ) {
        let near = 2e-8;
        let view = Frame::from_axis(Point3::ZERO, d).unwrap();
        let flat = |p: Point3| {
            let l = view.to_local(p);
            Vec2::new(l.x, l.y)
        };
        let block = primitive::block(&Frame::WORLD, Vec3::new(1.0, 1.0, 1.0), "block").unwrap();
        let edge = block.edge_ids().next().unwrap();
        // One way round and the other.
        for (t0, t1) in [range, (range.1, range.0)] {
            let s = Stroke {
                body: 0,
                curve: StrokeCurve::Kernel(curve.clone()),
                t0,
                t1,
                faces: Vec::new(),
                source: Source::Edge(edge),
                kind: Kind::Sharp,
                projected_circle: None,
                met: Vec::new(),
            };
            let spline = projected_spline(curve, range, &view);
            let parts = one_way_parts(
                &Ctx::NONE,
                &s,
                spline.as_ref(),
                (&[], &[]),
                (near, 0.01),
                &flat,
            )
            .unwrap();
            for &t in at {
                let found = passes(&s, parts.as_slice(), flat(curve.eval(t)), near, &flat);
                let mut expected = expected(t);
                expected.sort_by(f64::total_cmp);
                let agree = found.len() == expected.len()
                    && found
                        .iter()
                        .zip(&expected)
                        .all(|(a, b)| (a - b).abs() <= within);
                assert!(agree, "{d:?} at {t}: {found:?}, not {expected:?}");
            }
        }
    }

    #[test]
    fn a_finer_tolerance_does_not_add_work_to_where_circles_and_ellipses_cross() {
        let disc = |x: f64, z: f64, tilt: f64| {
            let axis = Vec3::new(tilt, 0.0, 1.0);
            let frame = Frame::new(Point3::new(x, 0.0, z), axis, Vec3::Y).unwrap();
            primitive::cylinder(&frame, 100.0, 1.0, "disc").unwrap()
        };
        // Seen from above, the first two rims are concentric, and the others cross both.
        let discs = [
            disc(0.0, 0.0, 0.0),
            disc(0.0, 200.0, 0.7),
            disc(60.0, 400.0, 0.0),
            disc(90.0, 600.0, -0.4),
        ];
        let work = |tolerance: f64| {
            let ctx = Ctx::canceling_at(u64::MAX);
            let seen = Vec::from_iter(&discs);
            let pieces = scene_in(&ctx, &seen, -Vec3::Z, tolerance, false).unwrap();
            (pieces.len(), ctx.polls())
        };
        let [coarse, fine] = [0.1, 1e-4].map(work);
        assert_eq!(coarse, fine, "pieces and polls");
    }

    #[test]
    fn a_conic_passes_a_point_of_the_drawing_once_on_each_half_that_is_there() {
        let frame = Frame::new(Point3::new(3.0, -2.0, 5.0), Vec3::Y, Vec3::X).unwrap();
        let circle = Curve::Circle(Circle { frame, radius: 4.0 });
        let ellipse = Curve::Ellipse(crate::geom::Ellipse {
            frame,
            major: 4.0,
            minor: 1.5,
        });
        let at: Vec<f64> = (1..=40).map(|k| 0.15 * f64::from(k)).chain([PI]).collect();
        for (curve, other) in [(circle, 4.0), (ellipse, 1.5)] {
            for tilt in [0.0, 1e-12, -1e-11, 1e-6, 1e-5, 1e-4, 1e-2, 0.5, 1.5] {
                let d = Vec3::new(0.0, f64::sin(tilt), -f64::cos(tilt));
                // Seen along z the halves t and −t lie on each other, and the tilt parts them.
                assert_passes(&curve, (0.0, TAU), d, &at, 1e-7, |t| {
                    let apart = 2.0 * (other * t.sin() * tilt.sin()).abs();
                    let both = apart <= 2e-8 && t != PI;
                    [t].into_iter().chain(both.then_some(TAU - t)).collect()
                });
                // The seam, and one end of an arc past which the other half still runs.
                assert_passes(&curve, (0.0, TAU), d, &[0.0], 0.0, |_| Vec::new());
                assert_passes(&curve, (-1.0, 2.0), d, &[-1.0], 1e-7, |t| {
                    let apart = 2.0 * (other * t.sin() * tilt.sin()).abs();
                    Vec::from_iter((apart <= 2e-8).then_some(-t))
                });
            }
        }
    }

    #[test]
    fn a_spline_passes_a_point_of_the_drawing_once_on_each_of_its_strands() {
        // Seen along z, x = u² and y = 0, or y = 0.1·u³ where it is `parted`: a cusp at u = 0,
        // inside a span or, where it is `cut`, at a knot.
        for (parted, cut) in [(false, false), (false, true), (true, false), (true, true)] {
            let lift = if parted { 0.1 } else { 0.0 };
            let point = |[r, s, t]: [f64; 3]| {
                Point3::new((r * s + s * t + t * r) / 3.0, lift * r * s * t, r + s + t)
            };
            let (knots, polar) = if cut {
                let ends: [f64; 7] = [-2.0, -2.0, -2.0, 0.0, 2.0, 2.0, 2.0];
                let polar = (0..5)
                    .map(|k| [ends[k], ends[k + 1], ends[k + 2]])
                    .collect();
                ([vec![-2.0; 4], vec![0.0], vec![2.0; 4]].concat(), polar)
            } else {
                let polar = [
                    [-2.0, -2.0, -2.0],
                    [-2.0, -2.0, 2.0],
                    [-2.0, 2.0, 2.0],
                    [2.0; 3],
                ];
                ([[-2.0; 4], [2.0; 4]].concat(), Vec::from(polar))
            };
            let ctrl = polar.into_iter().map(point).collect();
            let curve = Curve::BSpline(BSpline::new(3, knots, ctrl).unwrap());
            let at = [-1.7, -1.0, -0.3, -0.01, 0.01, 0.4, 1.0, 1.9];
            assert_passes(&curve, (-2.0, 2.0), Vec3::Z, &at, 1e-9, |u| {
                let both = !parted || u.abs() < 1e-3;
                [u].into_iter().chain(both.then_some(-u)).collect()
            });
            assert_passes(&curve, (-2.0, 2.0), Vec3::Z, &[0.0], 2e-4, |_| vec![0.0]);
        }
    }

    #[test]
    fn a_stroke_known_by_its_chords_passes_a_point_nearer_than_a_finer_tolerance() {
        // Out along x to 5 and back to end beside x = 2.5. In a scene 800 km wide `near` is 0.8.
        let ctrl = vec![
            Point3::ZERO,
            Point3::new(5.0, 0.0, 0.0),
            Point3::new(2.5, 0.5, 0.0),
        ];
        let curve = BSpline::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0], ctrl).unwrap();
        let block = primitive::block(&Frame::WORLD, Vec3::new(1.0, 1.0, 1.0), "block").unwrap();
        let s = Stroke {
            body: 0,
            curve: StrokeCurve::Kernel(Curve::BSpline(curve)),
            t0: 0.0,
            t1: 2.0,
            faces: Vec::new(),
            source: Source::Edge(block.edge_ids().next().unwrap()),
            kind: Kind::Sharp,
            projected_circle: None,
            met: Vec::new(),
        };
        let flat = |p: Point3| Vec2::new(p.x, p.y);
        let ts = [0.0, 1.0, 2.0];
        let qs = ts.map(|t| flat(s.curve.eval(t)));
        let (near, tolerance) = (0.8, 0.1);
        let chords = (&ts[..], &qs[..]);
        let parts = one_way_parts(&Ctx::NONE, &s, None, chords, (near, tolerance), &flat).unwrap();
        for beside in [0.0, -0.5] {
            let found = passes(&s, parts.as_slice(), Vec2::new(2.5, beside), near, &flat);
            let once = found.len() == 1 && (found[0] - 0.5).abs() <= 1e-9;
            assert!(once, "{beside}: {found:?}");
        }
    }

    #[test]
    fn a_line_rejects_ends_and_off_line_points_without_evaluating_the_curve() {
        use std::cell::Cell;

        let view = Frame::from_axis(Point3::ZERO, Vec3::new(0.3, 0.2, -1.0)).unwrap();
        let flat_raw = |p: Point3| {
            let l = view.to_local(p);
            Vec2::new(l.x, l.y)
        };
        let block = primitive::block(&Frame::WORLD, Vec3::new(1.0, 1.0, 1.0), "block").unwrap();
        let edge = block.edge_ids().next().unwrap();
        let dir = Vec3::new(3.0, 4.0, 1.0).unit().unwrap();
        let near = 1e-6;
        for (origin, range) in [
            (Point3::new(2.0, -1.0, 0.5), (0.0, 10.0)),
            // Far origin cancelled back by the parameter range.
            (Point3::ZERO - dir * 1e6, (1e6, 1e6 + 10.0)),
        ] {
            let curve = Curve::Line(Line { origin, dir });
            for (t0, t1) in [range, (range.1, range.0)] {
                let s = Stroke {
                    body: 0,
                    curve: StrokeCurve::Kernel(curve.clone()),
                    t0,
                    t1,
                    faces: Vec::new(),
                    source: Source::Edge(edge),
                    kind: Kind::Sharp,
                    projected_circle: None,
                    met: Vec::new(),
                };
                let qs = [flat_raw(curve.eval(t0)), flat_raw(curve.eval(t1))];
                let parts = one_way_parts(
                    &Ctx::NONE,
                    &s,
                    None,
                    (&[t0, t1], &qs),
                    (near, 0.01),
                    &flat_raw,
                )
                .unwrap();
                let calls = Cell::new(0usize);
                let counting_flat = |p: Point3| {
                    calls.set(calls.get() + 1);
                    flat_raw(p)
                };
                let delta = flat_raw(curve.eval(range.1)) - flat_raw(curve.eval(range.0));
                let along = delta / delta.norm();
                let across = along.perp();
                let mid_t = range.0.midpoint(range.1);
                let mid = flat_raw(curve.eval(mid_t));

                // Ends and points within `near` of them reject without calling `flat`.
                for q in [
                    qs[0],
                    qs[1],
                    qs[0] + across * (0.5 * near),
                    qs[1] - across * (0.5 * near),
                ] {
                    calls.set(0);
                    assert!(passes(&s, parts.as_slice(), q, near, &counting_flat).is_empty());
                    assert_eq!(calls.get(), 0, "end point {q:?} evaluated curve");
                }
                // Off-line points inside the stroke's box reject without calling `flat`.
                for off in [10.0 * near, 0.1, 1.0] {
                    calls.set(0);
                    assert!(
                        passes(
                            &s,
                            parts.as_slice(),
                            mid + across * off,
                            near,
                            &counting_flat
                        )
                        .is_empty()
                    );
                    assert_eq!(calls.get(), 0, "off-line {off} evaluated curve");
                }
                // Interior points within `near` match the closed form; just past `near` or past an
                // end do not.
                for off in [0.0, 0.5 * near, -0.95 * near] {
                    let found = passes(
                        &s,
                        parts.as_slice(),
                        mid + across * off,
                        near,
                        &counting_flat,
                    );
                    assert_eq!(found.len(), 1, "off={off}: {found:?}");
                    assert!((found[0] - mid_t).abs() <= 1e-11, "{found:?} vs {mid_t}");
                }
                assert!(
                    passes(
                        &s,
                        parts.as_slice(),
                        mid + across * (1.05 * near),
                        near,
                        &counting_flat
                    )
                    .is_empty()
                );
                let past_end = flat_raw(curve.eval(range.1)) + along * (2.0 * near);
                assert!(passes(&s, parts.as_slice(), past_end, near, &counting_flat).is_empty());
            }
        }

        // Far from the origin (and cancelled back by the parameter range), chord evaluation rounds
        // farther than `4 * near` from the supporting line; `margin` keeps those interior passes.
        let far_near = 1e-8;
        let far_dir = Vec3::new(3.0, 7.0, 0.0).unit().unwrap();
        let flat_world = |p: Point3| Vec2::new(p.x, p.y);
        for (origin, range, flat_fn) in [
            (
                Point3::ZERO - far_dir * 1e11,
                (1e11, 1e11 + 10.0),
                &flat_world as &dyn Fn(Point3) -> Vec2,
            ),
            (
                Point3::new(1e11, 1e11, 0.0),
                (0.0, 10.0),
                &flat_raw as &dyn Fn(Point3) -> Vec2,
            ),
        ] {
            let curve = Curve::Line(Line {
                origin,
                dir: far_dir,
            });
            let s = Stroke {
                body: 0,
                curve: StrokeCurve::Kernel(curve.clone()),
                t0: range.0,
                t1: range.1,
                faces: Vec::new(),
                source: Source::Edge(edge),
                kind: Kind::Sharp,
                projected_circle: None,
                met: Vec::new(),
            };
            let qs = [flat_fn(curve.eval(range.0)), flat_fn(curve.eval(range.1))];
            let parts = one_way_parts(
                &Ctx::NONE,
                &s,
                None,
                (&[range.0, range.1], &qs),
                (far_near, 0.01),
                flat_fn,
            )
            .unwrap();
            let seg = qs[1] - qs[0];
            let seg_len = seg.norm();
            let mut guarded = 0usize;
            for k in 1..20 {
                let t = range.0 + 0.31 * k as f64;
                let q = flat_fn(curve.eval(t));
                let perp = (q - qs[0]).cross(seg).abs() / seg_len;
                if perp > 4.0 * far_near
                    && parts.as_slice()[0]
                        .abreast(&s, q, far_near, flat_fn)
                        .is_some()
                {
                    guarded += 1;
                    let found = passes(&s, parts.as_slice(), q, far_near, flat_fn);
                    assert_eq!(found.len(), 1, "far pass dropped at k={k} (perp={perp:e})");
                    assert!(
                        flat_fn(curve.eval(found[0])).dist(q) <= far_near,
                        "far pass missed at k={k}"
                    );
                }
            }
            assert!(
                guarded > 0,
                "expected rounding > 4*near to exercise the margin guard"
            );
        }
    }

    #[test]
    fn an_axial_view_of_a_tilted_cylinder_draws_no_generators() {
        let frame = Frame::new(Vec3::ZERO, Vec3::new(1.0, 2.0, 3.0), Vec3::X).unwrap();
        let body = primitive::cylinder(&frame, 5.0, 2.0, "post").unwrap();
        assert!(lateral_outlines(&body, frame.z).is_empty());
    }

    #[test]
    fn a_rolling_ball_round_draws_its_outline_without_a_runaway_search() {
        let post = primitive::cylinder(&Frame::WORLD, 5.0, 20.0, "post").unwrap();
        let across = Frame::new(Point3::new(-10.0, 0.0, 10.0), Vec3::X, Vec3::Y).unwrap();
        let bar = primitive::cylinder(&across, 3.0, 20.0, "bar").unwrap();
        let joined = crate::boolean::union(&post, &bar).unwrap();
        let round = crate::blend::fillet(&joined, &[("post.side", "bar.side")], 1.0, "round");
        let round = round.unwrap();
        // Along the axis of the post the round is tangent to it all along their edge, where the
        // view grazes the spline face within rounding.
        for direction in [
            -Vec3::Z,
            Vec3::Y,
            Vec3::new(-1.0, 1.0, -1.0),
            Vec3::new(1.0, 2.0, -0.5),
        ] {
            let d = direction.unit().unwrap();
            let ctx = Ctx::canceling_at(100_000);
            let pieces = scene_in(&ctx, &[&round], d, 0.01, false).unwrap();
            for piece in pieces {
                let Source::Outline(f) = piece.source else {
                    continue;
                };
                if matches!(round.face(f).surface, Surface::Nurbs(_)) {
                    for p in piece.points {
                        assert!(outward(&round, f, p).dot(d).abs() <= 1e-6, "{p:?}");
                    }
                }
            }
        }
    }

    /// The patch `(u, v, u³ + uv² − cu)` over `[−1, 1]²` as a bicubic by biquadratic spline.
    fn flat_point_patch(c: f64) -> NurbsSurface {
        let ctrl = (0..4)
            .flat_map(|i| {
                (0..3).map(move |j| {
                    let x = -1.0 + 2.0 * f64::from(i) / 3.0;
                    let y = -1.0 + f64::from(j);
                    let z = (-1.0_f64).powi(3 - i) + x * ((-1.0_f64).powi(2 - j) - c);
                    Point3::new(x, y, z)
                })
            })
            .collect();
        let knots = |n: usize| [vec![0.0; n], vec![1.0; n]].concat();
        NurbsSurface::new((3, 2), (knots(4), knots(3)), (4, 3), ctrl, None).unwrap()
    }

    #[test]
    fn a_spline_outline_search_takes_a_piece_one_side_of_zero_at_its_depth_as_clear() {
        // Along x, (S_u × S_v)·x = c − 3u² − v², zero only on the ellipse 3u² + v² = c. At its
        // peak, inside the ellipse, its gradient vanishes, and its value lies just past the margin
        // for zero, so the piece there is halved to the search's depth all one side of zero.
        let n = flat_point_patch(1e-6);
        let s = Surface::Nurbs(Box::new(n.clone()));
        let polys = vec![vec![
            Vec2::new(0.0, 0.0),
            Vec2::new(1.0, 0.0),
            Vec2::new(1.0, 1.0),
            Vec2::new(0.0, 1.0),
        ]];
        let strokes = spline::outlines(&Ctx::NONE, &s, &n, &polys, Vec3::X).unwrap();
        for (curve, t0, t1) in strokes {
            for k in 0..=16 {
                let p = curve.eval(t0 + (t1 - t0) * f64::from(k) / 16.0);
                assert!((1e-6 - 3.0 * p.x * p.x - p.y * p.y).abs() <= 1e-12, "{p:?}");
            }
        }
    }

    #[test]
    fn a_spline_outline_search_stops_when_its_context_is_canceled() {
        let hypar = |u: f64, v: f64| Point3::new(10.0 * u, 10.0 * v, 10.0 * u * v);
        let spans = 140;
        let at = |i: usize| i as f64 / spans as f64;
        let ctrl = (0..=spans)
            .flat_map(|i| (0..=spans).map(move |j| hypar(at(i), at(j))))
            .collect();
        let knots = [vec![0.0], (0..=spans).map(at).collect(), vec![1.0]].concat();
        let counts = (spans + 1, spans + 1);
        let n = NurbsSurface::new((1, 1), (knots.clone(), knots), counts, ctrl, None).unwrap();
        let s = Surface::Nurbs(Box::new(n.clone()));
        let polys = vec![vec![
            Vec2::new(0.0, 0.0),
            Vec2::new(1.0, 0.0),
            Vec2::new(1.0, 1.0),
            Vec2::new(0.0, 1.0),
        ]];
        let d = Vec3::new(1.0, -1.0, 0.0).unit().unwrap();
        let ctx = Ctx::canceling_at(500);
        let result = spline::outlines(&ctx, &s, &n, &polys, d);
        assert!(matches!(result, Err(Error::Canceled)), "{result:?}");
        assert!(spline::outlines(&Ctx::NONE, &s, &n, &polys, d).is_ok_and(|o| !o.is_empty()));
    }

    #[test]
    fn a_ruled_face_to_a_point_given_by_a_curves_one_parameter_finds_its_roots_exactly() {
        // A quadratic ruled to the point at angle 0.3 of a circle, and a quarter circle ruled to
        // the point at 0.4 of that quadratic: each end over one parameter is a point.
        let bend = crate::geom::BSpline::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(5.0, 0.0, 6.0),
                Point3::new(10.0, 0.0, 0.0),
            ],
        )
        .unwrap();
        let circle = Curve::Circle(Circle {
            frame: Frame::WORLD.translated(Vec3::new(5.0, 8.0, 3.0)),
            radius: 4.0,
        });
        let faces = [
            Ruled {
                a: Curve::BSpline(bend.clone()),
                a_range: (0.0, 1.0),
                b: circle.clone(),
                b_range: (0.3, 0.3),
            },
            Ruled {
                a: circle,
                a_range: (0.0, FRAC_PI_2),
                b: Curve::BSpline(bend),
                b_range: (0.4, 0.4),
            },
        ];
        for r in faces {
            let s = Surface::Ruled(Box::new(r.clone()));
            for d in [
                Vec3::X,
                Vec3::new(1.0, 2.0, -0.5),
                Vec3::new(-0.3, 1.0, 0.7),
            ] {
                let d = d.unit().unwrap();
                let exact = ruled_end_roots(&r, d, &[0.0, 1.0]);
                let Some(exact) = exact else {
                    panic!("{r:?} has no exact roots");
                };
                let mut sampled = Vec::new();
                for v in [0.0, 1.0] {
                    let mut g = |u: f64| {
                        let (_, su, sv) = s.d1(u, v);
                        su.cross(sv).dot(d)
                    };
                    // Along the end that is a point, g is zero throughout.
                    let found = roots(&mut g, 0.0, 1.0, 20_000);
                    if found.len() < 100 {
                        sampled.extend(found.into_iter().filter(|&u| u > 1e-9 && u < 1.0 - 1e-9));
                    }
                }
                for u in &sampled {
                    assert!(
                        exact.iter().any(|e| (e - u).abs() <= 1e-9),
                        "{u} in {exact:?}"
                    );
                }
                for e in exact.iter().filter(|&&e| e > 1e-9 && e < 1.0 - 1e-9) {
                    assert!(
                        sampled.iter().any(|u| (e - u).abs() <= 1e-9),
                        "{e} in {sampled:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn distant_blocks_do_not_add_cross_body_chord_work() {
        let size = Vec3::new(20.0, 20.0, 20.0);
        let a = primitive::block(&Frame::WORLD, size, "a").unwrap();
        let b = primitive::block(&Frame::WORLD.translated(100.0 * Vec3::X), size, "b").unwrap();
        let work = |bodies: &[&Brep]| {
            let ctx = Ctx::canceling_at(u64::MAX);
            let pieces = scene_in(&ctx, bodies, -Vec3::Z, 0.05, false).unwrap();
            assert_eq!(pieces.len(), 12 * bodies.len());
            ctx.polls()
        };
        let single = work(&[&a]);
        let both = work(&[&a, &b]);
        assert!(
            both <= 3 * single,
            "expected cross-body pruning: single={single} polls, both={both} polls"
        );
    }

    /// `n` discs on each other from 300 mm in radius down by 1 mm each, so that seen from above
    /// their rims are concentric circles.
    fn terrace(n: usize) -> Vec<Brep> {
        let disc = |i: usize| {
            let frame = Frame::WORLD.translated(Vec3::Z * i as f64);
            primitive::cylinder(&frame, 300.0 - i as f64, 1.0, "disc").unwrap()
        };
        (0..n).map(disc).collect()
    }

    #[test]
    fn concentric_rims_do_not_compare_all_their_chords() {
        let work = |n: usize| {
            let discs = terrace(n);
            let ctx = Ctx::canceling_at(u64::MAX);
            let seen = Vec::from_iter(&discs);
            let pieces = scene_in(&ctx, &seen, -Vec3::Z, 0.01, false).unwrap();
            // Of each disc the lower rim lies just behind the upper one, and nothing covers them.
            assert_eq!(pieces.len(), 2 * n);
            for piece in &pieces {
                let around: f64 = piece.points.windows(2).map(|w| w[0].dist(w[1])).sum();
                let circle = TAU * (300.0 - piece.body as f64);
                assert!((around - circle).abs() <= 0.1, "{around} of {circle} mm");
                assert!(piece.visible);
            }
            // Without the one for each rim against each other.
            ctx.polls() - (2 * n * (2 * n - 1)) as u64
        };
        let [few, many] = [8, 16].map(work);
        assert!(
            2 * many <= 5 * few,
            "8 discs take {few} more polls than pairs and 16 take {many}"
        );
    }

    #[test]
    fn congruent_mirrored_and_renamed_bodies_match_closed_form_visibility() {
        use crate::profile::Profile;

        let make_l = |name: &str| {
            let pts = [
                Vec2::new(0.0, 0.0),
                Vec2::new(8.0, 0.0),
                Vec2::new(8.0, 2.0),
                Vec2::new(3.0, 2.0),
                Vec2::new(3.0, 5.0),
                Vec2::new(0.0, 5.0),
            ];
            let prof = Profile::polygon(&pts, &["e0", "e1", "e2", "e3", "e4", "e5"]);
            crate::sweep::extrude(&prof, &Frame::WORLD, 4.0, name).unwrap()
        };

        let base = make_l("orig");
        let mut translated = base.clone();
        translated.transform(&Transform::translation(Vec3::new(25.0, 0.0, 0.0)));

        let rot = Transform::rotation(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.3, -0.5, 0.8).unit().unwrap(),
            0.7,
        )
        .then(&Transform::translation(Vec3::new(50.0, 0.0, 0.0)));
        let mut rotated = base.clone();
        rotated.transform(&rot);

        let mut mirrored = base.clone();
        mirrored
            .transform_similar(
                [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
                Vec3::new(-15.0, 0.0, 0.0),
            )
            .unwrap();

        let mut renamed = make_l("other_name");
        renamed.transform(&Transform::translation(Vec3::new(0.0, 25.0, 0.0)));

        // Small block tucked completely behind body 0's 8x2x4 base flange along (0.1, 0.1, -1).
        let hidden_rear = primitive::block(
            &Frame::WORLD.translated(Vec3::new(2.0, 0.5, -5.0)),
            Vec3::new(2.0, 1.0, 2.0),
            "rear",
        )
        .unwrap();

        let bodies = [
            &base,
            &translated,
            &rotated,
            &mirrored,
            &renamed,
            &hidden_rear,
        ];
        let dir = Vec3::new(0.1, 0.1, -1.0).unit().unwrap();
        let pieces = scene(&bodies, dir, 0.05, false).unwrap();

        let len_of = |body_idx: usize, vis: Option<bool>| -> f64 {
            pieces
                .iter()
                .filter(|p| p.body == body_idx && vis.is_none_or(|v| p.visible == v))
                .map(|p| p.points.windows(2).map(|w| w[0].dist(w[1])).sum::<f64>())
                .sum()
        };

        // Every L-prism has closed-form total edge length 26 + 26 + 24 = 76.
        for i in 0..5 {
            let total = len_of(i, None);
            assert!(
                (total - 76.0).abs() < 1e-6,
                "body {i} total edge length {total} != 76"
            );
        }
        // Unrotated L-prisms (base, translated, renamed) expose 51 visible and 25 hidden.
        for i in [0usize, 1, 4] {
            assert!(
                (len_of(i, Some(true)) - 51.0).abs() < 1e-6,
                "body {i} visible={} != 51",
                len_of(i, Some(true))
            );
            assert!(
                (len_of(i, Some(false)) - 25.0).abs() < 1e-6,
                "body {i} hidden={} != 25",
                len_of(i, Some(false))
            );
        }
        // Mirrored L-prism lies in x in [-23, -15], y in [0, 5], z in [0, 4]: its +X outer faces
        // now face -X (towards the viewer at (-0.1, -0.1, +1)), exposing the stepped side instead
        // of the flat back wall; every point must stay inside its mirrored x-range.
        for p in pieces.iter().filter(|p| p.body == 3) {
            for pt in &p.points {
                assert!(
                    pt.x >= -23.0 - 1e-6 && pt.x <= -15.0 + 1e-6,
                    "mirrored body point out of mirrored x range: {pt:?}"
                );
            }
        }
        // Rear block behind body 0 is completely occluded.
        assert!(
            len_of(5, Some(true)) < 1e-6,
            "rear block should be completely hidden, visible={}",
            len_of(5, Some(true))
        );
        assert!(
            (len_of(5, Some(false)) - 20.0).abs() < 1e-6,
            "rear block hidden edge length={} != 20",
            len_of(5, Some(false))
        );
    }

    #[test]
    fn congruent_copies_share_one_ray_structure_without_initializing_copies() {
        let base = primitive::cylinder(&Frame::WORLD, 3.0, 8.0, "cyl_a").unwrap();
        let mut copies = Vec::new();
        for i in 1..=4 {
            let mut c = base.clone();
            let rot = Transform::rotation(
                Point3::ZERO,
                Vec3::new(0.2, 0.7, 0.5).unit().unwrap(),
                0.4 * i as f64,
            )
            .then(&Transform::translation(Vec3::new(
                15.0 * i as f64,
                0.0,
                0.0,
            )));
            c.transform(&rot);
            copies.push(c);
        }
        let mut renamed = primitive::cylinder(&Frame::WORLD, 3.0, 8.0, "cyl_other_name").unwrap();
        renamed.transform(&Transform::translation(Vec3::new(0.0, 20.0, 0.0)));

        let mut mirrored = base.clone();
        mirrored
            .transform_similar(
                [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
                Vec3::new(-20.0, 0.0, 0.0),
            )
            .unwrap();

        let mut refs: Vec<&Brep> = vec![&base];
        refs.extend(copies.iter());
        refs.push(&renamed);
        refs.push(&mirrored);

        let dir = Vec3::new(0.3, -0.4, -0.85).unit().unwrap();
        let pieces = scene(&refs, dir, 0.05, false).unwrap();
        assert!(!pieces.is_empty());

        let has_rays = |b: &Brep| b.arena_if_init().and_then(|a| a.rays.get()).is_some();
        assert!(has_rays(&base), "prototype body must initialize its Rays");
        for (i, c) in copies.iter().enumerate() {
            assert!(
                !has_rays(c),
                "congruent copy {i} should reuse prototype Rays without building its own"
            );
        }
        assert!(
            !has_rays(&renamed),
            "renamed body with identical shape should reuse prototype Rays"
        );
        assert!(
            has_rays(&mirrored),
            "mirrored body is not congruent by proper rigid motion and needs its own Rays"
        );
    }

    #[test]
    fn canonical_cuts_is_invariant_to_input_order_for_colliding_ulps() {
        // Two 1-ULP-apart cuts whose `(t - t0) / span` values collide in f64.
        let a = 0.7227342478134264_f64;
        let b = f64::from_bits(a.to_bits() + 1);
        let span_neg = (PI, 0.0);
        assert_eq!(
            (a - span_neg.0) / (span_neg.1 - span_neg.0),
            (b - span_neg.0) / (span_neg.1 - span_neg.0)
        );
        let fwd = canonical_cuts(span_neg.0, span_neg.1, vec![a, b]);
        let rev = canonical_cuts(span_neg.0, span_neg.1, vec![b, a]);
        assert_eq!(fwd.len(), 3);
        assert_eq!(
            fwd.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
            rev.iter().map(|x| x.to_bits()).collect::<Vec<_>>()
        );

        let c = 13.52081528017132_f64;
        let d = 13.520815280171348_f64;
        let fwd_wide = canonical_cuts(-190.0, 190.0, vec![c, d]);
        let rev_wide = canonical_cuts(-190.0, 190.0, vec![d, c]);
        assert_eq!(fwd_wide.len(), 3);
        assert_eq!(
            fwd_wide.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
            rev_wide.iter().map(|x| x.to_bits()).collect::<Vec<_>>()
        );
    }

    #[test]
    fn conic_samples_honors_tolerance_at_large_radius() {
        let r = 1e7_f64;
        let tol = 0.01_f64;
        let ts = conic_samples(0.0, TAU, r, tol);
        let dtheta = ts[1] - ts[0];
        let chord_err = 2.0 * r * (0.25 * dtheta).sin().powi(2);
        assert!(
            chord_err <= 0.5 * tol,
            "chord error {chord_err} exceeded half tolerance {} (n={})",
            0.5 * tol,
            ts.len() - 1
        );
    }

    #[test]
    fn scene_cancellation_stops_multi_body_and_multi_face_drawings_early() {
        let b0 = primitive::block(&Frame::WORLD, Vec3::new(12.0, 8.0, 6.0), "b").unwrap();
        let edges: Vec<_> = b0.edge_ids().collect();
        let filleted = crate::blend::fillet_edges(&b0, &edges, 1.5, "f").unwrap();
        let mut bodies = vec![filleted.clone()];
        for i in 1..6 {
            let mut c = filleted.clone();
            let rot = Transform::rotation(
                Point3::ZERO,
                Vec3::new(0.3, 0.5, 0.8).unit().unwrap(),
                0.4 * i as f64,
            )
            .then(&Transform::translation(Vec3::new(
                18.0 * (i % 3) as f64,
                14.0 * (i / 3) as f64,
                -3.0 * i as f64,
            )));
            c.transform(&rot);
            bodies.push(c);
        }
        let dir = Vec3::new(0.25, -0.35, -0.9).unit().unwrap();

        // Single multi-face curved body.
        let single_full = {
            let ctx = Ctx::canceling_at(u64::MAX);
            assert!(
                !scene_in(&ctx, &[&filleted], dir, 0.05, false)
                    .unwrap()
                    .is_empty()
            );
            ctx.polls()
        };
        assert!(single_full > 20, "expected >20 polls, got {single_full}");
        let ctx = Ctx::canceling_at((single_full / 4).max(1));
        assert!(matches!(
            scene_in(&ctx, &[&filleted], dir, 0.05, false),
            Err(Error::Canceled)
        ));
        assert!(ctx.polls() < single_full);

        // Multi-body scene.
        let refs: Vec<&Brep> = bodies.iter().collect();
        let multi_full = {
            let ctx = Ctx::canceling_at(u64::MAX);
            assert!(!scene_in(&ctx, &refs, dir, 0.05, false).unwrap().is_empty());
            ctx.polls()
        };
        assert!(multi_full > 100, "expected >100 polls, got {multi_full}");
        let ctx = Ctx::canceling_at((multi_full / 4).max(1));
        assert!(matches!(
            scene_in(&ctx, &refs, dir, 0.05, false),
            Err(Error::Canceled)
        ));
        assert!(ctx.polls() < multi_full);
    }

    #[test]
    fn scene_output_is_deterministic_across_repeated_calls_on_mixed_bodies() {
        let b0 = primitive::block(&Frame::WORLD, Vec3::new(10.0, 6.0, 4.0), "b0").unwrap();
        let edges: Vec<_> = b0.edge_ids().collect();
        let filleted = crate::blend::fillet_edges(&b0, &edges, 1.0, "f").unwrap();
        let mut moved = filleted.clone();
        moved.transform(&Transform::translation(Vec3::new(14.0, 2.0, -2.0)));
        let mut rotated = filleted.clone();
        rotated.transform(
            &Transform::rotation(
                Point3::ZERO,
                Vec3::new(0.4, -0.3, 0.85).unit().unwrap(),
                0.9,
            )
            .then(&Transform::translation(Vec3::new(-14.0, 4.0, 1.0))),
        );
        let mut mirrored = filleted.clone();
        mirrored
            .transform_similar(
                [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
                Vec3::new(0.0, -14.0, 0.0),
            )
            .unwrap();
        let cyl = primitive::cylinder(
            &Frame::WORLD.translated(Vec3::new(5.0, 12.0, -3.0)),
            2.5,
            7.0,
            "c",
        )
        .unwrap();
        let bodies = [&filleted, &moved, &rotated, &mirrored, &cyl];
        let dir = Vec3::new(0.3, -0.4, -0.86).unit().unwrap();
        let first = scene(&bodies, dir, 0.05, true).unwrap();
        let second = scene(&bodies, dir, 0.05, true).unwrap();
        assert_eq!(first.len(), second.len());
        for (a, b) in first.iter().zip(&second) {
            assert_eq!(a.body, b.body);
            assert_eq!(a.source, b.source);
            assert_eq!(a.kind, b.kind);
            assert_eq!(a.visible, b.visible);
            assert_eq!(a.points.len(), b.points.len());
            for (pa, pb) in a.points.iter().zip(&b.points) {
                assert_eq!(pa.x.to_bits(), pb.x.to_bits());
                assert_eq!(pa.y.to_bits(), pb.y.to_bits());
                assert_eq!(pa.z.to_bits(), pb.z.to_bits());
            }
            assert_eq!(
                a.curve.as_ref().map(|(_, s, e)| (s.to_bits(), e.to_bits())),
                b.curve.as_ref().map(|(_, s, e)| (s.to_bits(), e.to_bits()))
            );
        }
    }

    fn assert_same_pieces(left: &[Piece], right: &[Piece], label: &str) {
        assert_eq!(left.len(), right.len(), "{label}: piece count");
        for (idx, (a, b)) in left.iter().zip(right).enumerate() {
            assert_eq!(a.body, b.body, "{label} piece {idx}: body");
            assert_eq!(a.source, b.source, "{label} piece {idx}: source");
            assert_eq!(a.kind, b.kind, "{label} piece {idx}: kind");
            assert_eq!(a.visible, b.visible, "{label} piece {idx}: visible");
            assert_eq!(a.points.len(), b.points.len(), "{label} piece {idx}: pts");
            for (pa, pb) in a.points.iter().zip(&b.points) {
                assert_eq!(pa.x.to_bits(), pb.x.to_bits(), "{label} piece {idx}: x");
                assert_eq!(pa.y.to_bits(), pb.y.to_bits(), "{label} piece {idx}: y");
                assert_eq!(pa.z.to_bits(), pb.z.to_bits(), "{label} piece {idx}: z");
            }
            assert_eq!(
                a.curve.as_ref().map(|(_, s, e)| (s.to_bits(), e.to_bits())),
                b.curve.as_ref().map(|(_, s, e)| (s.to_bits(), e.to_bits())),
                "{label} piece {idx}: curve"
            );
        }
    }

    #[test]
    fn scene_output_is_invariant_across_1_2_and_many_threads() {
        let b0 = primitive::block(&Frame::WORLD, Vec3::new(10.0, 6.0, 4.0), "b0").unwrap();
        let edges: Vec<_> = b0.edge_ids().collect();
        let filleted = crate::blend::fillet_edges(&b0, &edges, 1.0, "f").unwrap();
        let dir = Vec3::new(0.3, -0.4, -0.86).unit().unwrap();

        // Single filleted block (stays on one thread; confirms invariance against multi-worker caps).
        let single_1 = scene_with_workers(&Ctx::NONE, &[&filleted], dir, 0.05, true, 1).unwrap();
        for workers in [2usize, 8] {
            let got =
                scene_with_workers(&Ctx::NONE, &[&filleted], dir, 0.05, true, workers).unwrap();
            assert_same_pieces(&single_1, &got, &format!("single workers={workers}"));
        }

        // Multi-body scene with congruent copies, a mirrored copy, a renamed copy, and a spring.
        let wire = crate::profile::Profile::circle(Vec2::new(6.0, 0.0), 2.0);
        let screw = crate::sweep::Helix {
            origin: Point3::ZERO,
            axis: Vec3::Z,
            rise: 5.0 / TAU,
            sign: 1.0,
        };
        let spring_frame = Frame::new(Point3::ZERO, Vec3::Y, Vec3::X).unwrap();
        let spring =
            crate::sweep::helix(&wire, &spring_frame, &screw, 2.0 * TAU, "spring").unwrap();
        let mut spring_moved = spring.clone();
        spring_moved.transform(&Transform::translation(Vec3::new(22.0, 0.0, -4.0)));
        let mut spring_far = spring.clone();
        spring_far.transform(&Transform::translation(Vec3::new(-22.0, 12.0, 2.0)));
        let mut moved = filleted.clone();
        moved.transform(&Transform::translation(Vec3::new(12.0, 4.0, -3.0)));
        let mut moved_2 = filleted.clone();
        moved_2.transform(&Transform::translation(Vec3::new(24.0, -10.0, 3.0)));
        let mut moved_3 = filleted.clone();
        moved_3.transform(&Transform::translation(Vec3::new(-24.0, -12.0, -5.0)));
        let mut rotated = filleted.clone();
        rotated.transform(
            &Transform::rotation(
                Point3::ZERO,
                Vec3::new(0.4, -0.3, 0.85).unit().unwrap(),
                0.8,
            )
            .then(&Transform::translation(Vec3::new(-14.0, 3.0, 2.0))),
        );
        let mut mirrored = filleted.clone();
        mirrored
            .transform_similar(
                [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
                Vec3::new(0.0, -14.0, 0.0),
            )
            .unwrap();
        let b_other = primitive::block(&Frame::WORLD, Vec3::new(10.0, 6.0, 4.0), "other").unwrap();
        let other_edges: Vec<_> = b_other.edge_ids().collect();
        let mut renamed = crate::blend::fillet_edges(&b_other, &other_edges, 1.0, "f2").unwrap();
        renamed.transform(&Transform::translation(Vec3::new(0.0, 14.0, -2.0)));

        let bodies = [
            &filleted,
            &moved,
            &moved_2,
            &moved_3,
            &rotated,
            &mirrored,
            &renamed,
            &spring,
            &spring_moved,
            &spring_far,
        ];
        let multi_1 = scene_with_workers(&Ctx::NONE, &bodies, dir, 0.05, true, 1).unwrap();
        // The scene includes spline springs, so visibility uses raw interval counts; >=512 pieces
        // guarantees `total_intervals >= 512` and exercises all 8 visibility workers.
        assert!(
            multi_1.len() >= 512 && visibility_workers(multi_1.len(), 8) == 8,
            "expected >=512 pieces so all 8 visibility workers run, got {}",
            multi_1.len()
        );
        for workers in [2usize, 8] {
            let got = scene_with_workers(&Ctx::NONE, &bodies, dir, 0.05, true, workers).unwrap();
            assert_same_pieces(&multi_1, &got, &format!("multi workers={workers}"));
        }

        // Two layers of 24 bars across each other, a third that all but repeats the first, and
        // discs over and under them: thousands of crossings, many of them equal or nearly so.
        let bar = |k: usize, z: f64, along_x: bool, off: f64| {
            let at = 3.0 * k as f64 + off;
            let (origin, size) = if along_x {
                (Vec3::new(-2.0, at, z), Vec3::new(74.0, 1.5, 1.0))
            } else {
                (Vec3::new(at, -2.0, z), Vec3::new(1.5, 74.0, 1.0))
            };
            primitive::block(&Frame::WORLD.translated(origin), size, "bar").unwrap()
        };
        let mut net: Vec<Brep> = (0..24)
            .flat_map(|k| {
                let off = 1e-11 * k as f64;
                [
                    bar(k, 0.0, true, 0.0),
                    bar(k, 2.0, false, 0.0),
                    bar(k, 4.0, true, off),
                ]
            })
            .collect();
        for (x, y, z, r) in [
            (12.0, 14.0, 6.0, 9.0),
            (22.0, 20.0, -3.0, 11.0),
            (17.0, 17.0, 8.0, 9.0),
        ] {
            let frame = Frame::WORLD.translated(Vec3::new(x, y, z));
            net.push(primitive::cylinder(&frame, r, 1.0, "disc").unwrap());
        }
        // The 24 ends of each bar's edges alone are enough for a second thread.
        assert_eq!(cut_workers(72 * 24, 8), 2);
        let refs: Vec<&Brep> = net.iter().collect();
        for d in [-Vec3::Z, dir] {
            let one = scene_with_workers(&Ctx::NONE, &refs, d, 0.05, true, 1).unwrap();
            for workers in [2usize, 3, 8] {
                let got = scene_with_workers(&Ctx::NONE, &refs, d, 0.05, true, workers).unwrap();
                assert_same_pieces(&one, &got, &format!("net along {d:?} workers={workers}"));
            }
        }
    }

    #[test]
    fn bars_between_two_discs_are_hidden_by_one_and_hide_the_rim_of_the_other() {
        // Seen from above, 25 bars 0.5 wide run along x between a disc over them and one under.
        let (over, under, half) = (20.0, 19.0, 0.25);
        let rows: Vec<f64> = (-12..=12).map(|k| 1.5 * k as f64).collect();
        let mut bodies: Vec<Brep> = rows
            .iter()
            .map(|y| {
                let corner = Frame::WORLD.translated(Vec3::new(-50.0, y - half, 0.0));
                primitive::block(&corner, Vec3::new(100.0, 2.0 * half, 1.0), "bar").unwrap()
            })
            .collect();
        for (x, z, r) in [(-25.0, 2.0, over), (25.0, -2.0, under)] {
            let frame = Frame::WORLD.translated(Vec3::new(x, 0.0, z));
            bodies.push(primitive::cylinder(&frame, r, 1.0, "disc").unwrap());
        }
        let refs: Vec<&Brep> = bodies.iter().collect();
        let pieces = scene(&refs, -Vec3::Z, 0.05, false).unwrap();
        // The length seen of the curves of `body` that run at height `z` and at `y`, if given.
        let seen = |body: usize, z: f64, y: Option<f64>| -> f64 {
            let on =
                |q: &Point3| (q.z - z).abs() < 1e-9 && y.is_none_or(|y| (q.y - y).abs() < 1e-9);
            pieces
                .iter()
                .filter(|p| p.body == body && p.visible && p.points.iter().all(on))
                .map(|p| match &p.curve {
                    Some((Curve::Circle(c), a, b)) => c.radius * (b - a).abs(),
                    _ => p.points.windows(2).map(|w| w[0].dist(w[1])).sum(),
                })
                .sum()
        };
        for (i, y) in rows.iter().enumerate() {
            for side in [y - half, y + half] {
                let expected = 100.0 - 2.0 * (over * over - side * side).sqrt();
                let got = seen(i, 1.0, Some(side));
                assert!(
                    (got - expected).abs() < 1e-9,
                    "bar {i}: {got}, not {expected}"
                );
            }
        }
        // Each bar hides the rim under it twice.
        let hidden: f64 = rows
            .iter()
            .map(|y| 2.0 * under * (((y + half) / under).asin() - ((y - half) / under).asin()))
            .sum();
        let (got, expected) = (seen(rows.len() + 1, -1.0, None), TAU * under - hidden);
        assert!((got - expected).abs() < 1e-9, "rim: {got}, not {expected}");
    }

    #[test]
    fn stroke_worker_budget_never_oversubscribes_threads() {
        for worker_cap in [1usize, 2, 4, 8, 10, 32] {
            assert_eq!(stroke_worker_budget(1, worker_cap), (1, worker_cap));
            for active_bodies in 1..=32 {
                let (body_w, face_w) = stroke_worker_budget(active_bodies, worker_cap);
                assert!(body_w >= 1 && face_w >= 1);
                assert!(
                    body_w * face_w <= worker_cap,
                    "active_bodies={active_bodies}, worker_cap={worker_cap}: {body_w} * {face_w} > {worker_cap}"
                );
            }
        }
    }

    #[test]
    fn few_strokes_are_cut_on_one_thread_and_many_on_no_more_than_the_cap() {
        // Up to 50 blocks, by the two ends of each one's 12 edges, and the two rims and two
        // outlines of one disc and of five; then the most that gets no second thread.
        for work in (0..=50).map(|blocks| 24 * blocks).chain([20, 100, 1_599]) {
            assert_eq!(cut_workers(work, 8), 1, "work of {work}");
        }
        // The work of 6 plates with 36 holes each is 8,784.
        for (work, worker_cap, expected) in [
            (1_600, 8, 2),
            (8_784, 4, 4),
            (8_784, 10, 10),
            (8_784, 1, 1),
            (8_784, 0, 1),
        ] {
            assert_eq!(cut_workers(work, worker_cap), expected);
        }
    }

    /// The lines of [`lattice_cuts`] each way.
    const LINES: usize = 192;

    /// The cuts on [`LINES`] lines along x and as many along y, 1 apart, on a circle across them,
    /// and on two lines beside them that cross each other, found on at most `workers` threads. The
    /// last stroke lacks its samples if `broken`.
    fn lattice_cuts(ctx: &Ctx, workers: usize, broken: bool) -> Result<Vec<Vec<f64>>> {
        let block = primitive::block(&Frame::WORLD, Vec3::X + Vec3::Y + Vec3::Z, "b").unwrap();
        let edge = block.edge_ids().next().unwrap();
        let line = |origin, dir| (Curve::Line(Line { origin, dir }), LINES as f64 + 1.0);
        let mut curves: Vec<(Curve, f64)> = (0..LINES)
            .flat_map(|k| {
                let at = k as f64;
                [
                    line(Vec3::new(-1.0, at, 0.0), Vec3::X),
                    line(Vec3::new(at, -1.0, 5.0), Vec3::Y),
                ]
            })
            .collect();
        let middle = (LINES - 1) as f64 / 2.0;
        let circle = Circle {
            frame: Frame::WORLD.translated(Vec3::new(middle, middle, 9.0)),
            radius: 10.0,
        };
        curves.push((Curve::Circle(circle), TAU));
        curves.push(line(Vec3::new(300.0, 300.0, 0.0), Vec3::X));
        curves.push(line(Vec3::new(310.0, 290.0, 5.0), Vec3::Y));
        let strokes: Vec<Stroke> = curves
            .into_iter()
            .map(|(curve, t1)| Stroke {
                body: 0,
                curve: StrokeCurve::Kernel(curve),
                t0: 0.0,
                t1,
                faces: Vec::new(),
                source: Source::Edge(edge),
                kind: Kind::Sharp,
                projected_circle: None,
                met: Vec::new(),
            })
            .collect();
        let mut samples: Vec<Vec<f64>> = strokes
            .iter()
            .map(|s| sample_stroke(&s.curve, s.t0, s.t1, 1e-4))
            .collect();
        let view = Frame::WORLD;
        let flat = |t: f64, s: &Stroke| {
            let p = s.curve.eval(t);
            Vec2::new(p.x, p.y)
        };
        let flats: Vec<Vec<Vec2>> = strokes
            .iter()
            .zip(&samples)
            .map(|(s, ts)| ts.iter().map(|&t| flat(t, s)).collect())
            .collect();
        if broken {
            samples.pop();
        }
        let threads_for = |work| {
            // Two points of each line, and 8 for the circle's many.
            assert_eq!(work, 2 * (2 * LINES + 2) + 8);
            workers
        };
        let boxes = vec![None; strokes.len()];
        let mut cuts = vec![Vec::new(); strokes.len()];
        let chords = LazyChords::new(&strokes, &flats);
        collect_cuts(
            ctx,
            &strokes,
            &samples,
            &chords,
            &boxes,
            &view,
            1e-8,
            1e-6,
            1e-8,
            1e-4,
            &threads_for,
            &mut cuts,
        )?;
        Ok(cuts)
    }

    #[test]
    fn crossing_lines_and_a_circle_are_cut_alike_on_any_number_of_threads() {
        let cuts = lattice_cuts(&Ctx::NONE, 1, false).unwrap();
        for (i, own) in cuts[..2 * LINES].iter().enumerate() {
            // The lines across lie at 1, 2, … along each, and the circle's center at its middle.
            let middle = (LINES + 1) as f64 / 2.0;
            let off = (i / 2) as f64 - (middle - 1.0);
            let mut expected: Vec<f64> = (0..=LINES + 1).map(|k| k as f64).collect();
            if off.abs() < 10.0 {
                let half = (100.0 - off * off).sqrt();
                expected.extend([middle - half, middle + half]);
                expected.sort_by(f64::total_cmp);
            }
            let found = canonical_cuts(0.0, 2.0 * middle, own.clone());
            assert!(
                found.len() == expected.len()
                    && found
                        .iter()
                        .zip(&expected)
                        .all(|(a, b)| (a - b).abs() < 1e-9),
                "line {i}: {found:?}, not {expected:?}"
            );
        }
        // 20 lines each way cross the circle, each twice.
        assert_eq!(
            canonical_cuts(0.0, TAU, cuts[2 * LINES].clone()).len(),
            2 + 80
        );
        assert_eq!(cuts[2 * LINES + 1..], [[10.0], [10.0]]);
        let bits = |cuts: &[Vec<f64>]| -> Vec<Vec<u64>> {
            let of = |own: &Vec<f64>| own.iter().map(|t| t.to_bits()).collect();
            cuts.iter().map(of).collect()
        };
        for workers in [2, 3, 8] {
            let got = lattice_cuts(&Ctx::NONE, workers, false).unwrap();
            assert!(bits(&got) == bits(&cuts), "{workers} workers");
        }
    }

    #[test]
    fn a_cancel_stops_every_thread_that_looks_for_cuts_at_its_next_poll() {
        let ctx = Ctx::canceling_at(u64::MAX);
        lattice_cuts(&ctx, 8, false).unwrap();
        let all = ctx.polls();
        for at in [all / 4, all / 2] {
            let ctx = Ctx::canceling_at(at);
            let cuts = lattice_cuts(&ctx, 8, false);
            assert!(matches!(cuts, Err(Error::Canceled)));
            assert!(ctx.polls() < at + 8, "{} polls, not {at}", ctx.polls());
        }
    }

    #[cfg(panic = "unwind")]
    #[test]
    fn a_panic_on_a_thread_that_looks_for_cuts_reaches_the_caller() {
        // At most the last two strokes panic: in 20 runs a spawned thread takes one at least once.
        for workers in [1].into_iter().chain([8; 20]) {
            let caught = std::panic::catch_unwind(|| lattice_cuts(&Ctx::NONE, workers, true));
            let panic = caught.expect_err("a stroke without samples");
            let message = panic.downcast_ref::<String>().map_or("", |m| m);
            assert!(message.starts_with("index out of bounds"), "{message}");
        }
    }

    #[test]
    fn scene_with_workers_stops_all_workers_when_ctx_is_canceled() {
        let b0 = primitive::block(&Frame::WORLD, Vec3::new(10.0, 6.0, 4.0), "b0").unwrap();
        let edges: Vec<_> = b0.edge_ids().collect();
        let filleted = crate::blend::fillet_edges(&b0, &edges, 1.0, "f").unwrap();
        let mut bodies = vec![filleted.clone()];
        for i in 1..16 {
            let mut c = filleted.clone();
            c.transform(&Transform::translation(Vec3::new(
                14.0 * (i % 4) as f64,
                10.0 * (i / 4) as f64,
                -2.0 * i as f64,
            )));
            bodies.push(c);
        }
        let refs: Vec<&Brep> = bodies.iter().collect();
        let dir = Vec3::new(0.25, -0.35, -0.9).unit().unwrap();
        let (full_polls, piece_count) = {
            let ctx = Ctx::canceling_at(u64::MAX);
            let pieces = scene_with_workers(&ctx, &refs, dir, 0.05, true, 8).unwrap();
            assert!(!pieces.is_empty());
            (ctx.polls(), pieces.len())
        };
        assert!(
            visibility_workers_for(&refs, &[0], piece_count, 8) > 1,
            "cancel scene must exercise parallel visibility (pieces={piece_count})"
        );
        for cut in [
            5,
            (full_polls / 4).max(1),
            (full_polls / 2).max(1),
            (full_polls * 7 / 8).max(1),
        ] {
            let ctx = Ctx::canceling_at(cut);
            let res = scene_with_workers(&ctx, &refs, dir, 0.05, true, 8);
            assert!(matches!(res, Err(Error::Canceled)), "cut={cut}: {res:?}");
            assert!(
                ctx.polls() < full_polls,
                "cut={cut}: expected early stop, polls={} vs full={full_polls}",
                ctx.polls()
            );
        }
    }

    fn test_wavy_loft(scale_x: f64) -> Brep {
        use crate::{
            loft::{Section, loft},
            profile::{NamedSegment as S, Profile, ProfileLoop, Segment},
        };
        let section_at = |z: f64, phase: f64, amp: f64| {
            let mut pts = Vec::new();
            for i in 0..=16 {
                let t = i as f64 / 16.0;
                let x = (-12.0 + 24.0 * t) * scale_x;
                let y = 5.0 + amp * (t * TAU * 1.5 + phase).sin();
                pts.push(Vec3::new(x, y, 0.0));
            }
            let top = BSpline::interpolate(&pts).unwrap();
            let prof = Profile {
                loops: vec![ProfileLoop {
                    segments: vec![
                        S::line(
                            Vec2::new(-12.0 * scale_x, -5.0),
                            Vec2::new(12.0 * scale_x, -5.0),
                            "bot",
                        ),
                        S::line(
                            Vec2::new(12.0 * scale_x, -5.0),
                            Vec2::new(12.0 * scale_x, pts[16].y),
                            "r",
                        ),
                        S::new(
                            Segment::Spline {
                                curve: top,
                                reversed: true,
                            },
                            "wave",
                        ),
                        S::line(
                            Vec2::new(-12.0 * scale_x, pts[0].y),
                            Vec2::new(-12.0 * scale_x, -5.0),
                            "l",
                        ),
                    ],
                }],
            };
            Section::new(prof, Frame::WORLD.translated(Vec3::Z * z))
        };
        let sections = vec![
            section_at(0.0, 0.0, 1.6),
            section_at(4.0, 0.8, 2.2),
            section_at(8.0, 1.6, 1.4),
            section_at(12.0, 2.4, 2.0),
        ];
        loft(&sections, false, "loft").unwrap()
    }

    #[test]
    fn threads_are_asked_for_by_work_not_by_count() {
        let bodies = |bs: &[&Brep]| workers_for(bs.iter().map(|b| body_work(b)));
        let faces = |b: &Brep| workers_for(b.face_ids().map(|f| face_work(&b.face(f).surface)));
        let block = primitive::block(&Frame::WORLD, Vec3::new(10.0, 6.0, 4.0), "b").unwrap();
        let cyl = primitive::cylinder(&Frame::WORLD, 4.0, 10.0, "c").unwrap();
        let cone = primitive::cone(&Frame::WORLD, 4.0, 2.0, 8.0, "k").unwrap();
        let edges: Vec<_> = block.edge_ids().collect();
        let filleted = crate::blend::fillet_edges(&block, &edges, 1.0, "f").unwrap();
        let loft = test_wavy_loft(1.0);

        assert_eq!(bodies(&[&block; 2]), 1);
        assert_eq!(bodies(&[&block, &cyl, &cone]), 1);
        assert_eq!(bodies(&[&block; 30]), 1);
        assert_eq!(bodies(&[&block, &filleted]), 1);
        assert_eq!(bodies(&[&block, &loft]), 1);
        assert_eq!(faces(&filleted), 1);
        assert_eq!(visibility_workers_for(&[&block], &[0], 1_000, 8), 1);

        assert_eq!(bodies(&[&filleted; 4]), 4);
        assert_eq!(bodies(&[&loft; 2]), 2);
        assert!(faces(&loft) > 1);
        assert_eq!(visibility_workers_for(&[&loft], &[0], 512, 8), 8);
        assert!(visibility_workers_for(&[&filleted], &[0], 2_000, 8) > 1);
    }

    #[test]
    fn two_lofts_are_drawn_the_same_on_1_2_and_8_workers() {
        let dir = Vec3::new(0.35, 0.5, 0.8);
        let a = test_wavy_loft(1.0);
        let mut b = test_wavy_loft(1.08);
        b.transform(&Transform::translation(Vec3::new(30.0, 0.0, 0.0)));
        for (label, bodies) in [("loft_single", &[&a][..]), ("loft_pair", &[&a, &b])] {
            let one = scene_with_workers(&Ctx::NONE, bodies, dir, 0.05, true, 1).unwrap();
            for workers in [2usize, 8] {
                let got = scene_with_workers(&Ctx::NONE, bodies, dir, 0.05, true, workers).unwrap();
                assert_same_pieces(&one, &got, &format!("{label} workers={workers}"));
            }
        }
    }

    #[test]
    fn chord_trees_are_built_only_for_pairs_that_fall_back_to_chords() {
        use crate::geom::BSpline;

        let block = primitive::block(&Frame::WORLD, Vec3::X + Vec3::Y + Vec3::Z, "b").unwrap();
        let edge = block.edge_ids().next().unwrap();
        let make = |curve: Curve, t0: f64, t1: f64| Stroke {
            body: 0,
            curve: StrokeCurve::Kernel(curve),
            t0,
            t1,
            faces: Vec::new(),
            source: Source::Edge(edge),
            kind: Kind::Sharp,
            projected_circle: None,
            met: Vec::new(),
        };
        let circle = make(
            Curve::Circle(Circle {
                frame: Frame::WORLD,
                radius: 4.0,
            }),
            0.0,
            TAU,
        );
        let line_over_circle = make(
            Curve::Line(Line {
                origin: Point3::new(-6.0, 0.0, 1.0),
                dir: Vec3::X,
            }),
            0.0,
            12.0,
        );
        let view = Frame::WORLD;
        let flat = |p: Point3| Vec2::new(p.x, p.y);
        let run = |strokes: &[Stroke], workers: usize| -> (Vec<Vec<f64>>, usize) {
            let samples: Vec<Vec<f64>> = strokes
                .iter()
                .map(|s| sample_stroke(&s.curve, s.t0, s.t1, 0.01))
                .collect();
            let flats: Vec<Vec<Vec2>> = strokes
                .iter()
                .zip(&samples)
                .map(|(s, ts)| ts.iter().map(|&t| flat(s.curve.eval(t))).collect())
                .collect();
            let boxes: Vec<Option<Box2>> = strokes
                .iter()
                .zip(&flats)
                .map(|(s, qs)| stroke_box(s, qs, &view, &flat, 1e-6, 100.0, 0.01))
                .collect();
            let chords = LazyChords::new(strokes, &flats);
            let mut cuts = vec![Vec::new(); strokes.len()];
            collect_cuts(
                &Ctx::NONE,
                strokes,
                &samples,
                &chords,
                &boxes,
                &view,
                1e-8,
                1e-6,
                1e-8,
                0.01,
                &|_| workers,
                &mut cuts,
            )
            .unwrap();
            (cuts, chords.built())
        };

        let spline_curve = BSpline::interpolate(&[
            Vec3::new(20.0, -3.0, 0.0),
            Vec3::new(21.0, 0.0, 0.0),
            Vec3::new(20.0, 3.0, 0.0),
        ])
        .unwrap();
        let (sp_lo, sp_hi) = spline_curve.domain();
        let spline = make(Curve::BSpline(spline_curve), sp_lo, sp_hi);
        let line_over_spline = make(
            Curve::Line(Line {
                origin: Point3::new(18.0, 0.0, 1.0),
                dir: Vec3::X,
            }),
            0.0,
            6.0,
        );
        let all = [circle, line_over_circle, spline, line_over_spline];

        // Lines and circles cross in closed form, so no chord tree is built even though `all_lines`
        // is false.
        for workers in [1usize, 2] {
            let (cuts, built) = run(&all[..2], workers);
            assert_eq!(built, 0, "workers={workers}");
            let line_cuts = canonical_cuts(0.0, 12.0, cuts[1].clone());
            assert_eq!(line_cuts.len(), 4, "expected 2 crossings plus ends");
            assert!((line_cuts[1] - 2.0).abs() <= 1e-9);
            assert!((line_cuts[2] - 10.0).abs() <= 1e-9);
        }

        // Adding a spline that crosses a separate line builds chord trees only for that pair, not
        // for the unrelated circle and line.
        for workers in [1usize, 2] {
            let (cuts, built) = run(&all, workers);
            assert_eq!(built, 2, "workers={workers}");
            let line_cuts = canonical_cuts(0.0, 6.0, cuts[3].clone());
            assert_eq!(line_cuts.len(), 3, "expected 1 spline crossing plus ends");
            assert!((line_cuts[1] - 3.0).abs() <= 1e-9);
        }
    }

    #[test]
    fn straight_strokes_on_one_thread_test_each_overlapping_pair_once() {
        let block = primitive::block(&Frame::WORLD, Vec3::X + Vec3::Y + Vec3::Z, "b").unwrap();
        let edge = block.edge_ids().next().unwrap();
        let n = 16usize;
        let mut strokes = Vec::with_capacity(2 * n);
        for k in 0..n {
            let at = k as f64;
            for (origin, dir) in [
                (Point3::new(-1.0, at, 0.0), Vec3::X),
                (Point3::new(at, -1.0, 1.0), Vec3::Y),
            ] {
                strokes.push(Stroke {
                    body: 0,
                    curve: StrokeCurve::Kernel(Curve::Line(Line { origin, dir })),
                    t0: 0.0,
                    t1: n as f64 + 1.0,
                    faces: Vec::new(),
                    source: Source::Edge(edge),
                    kind: Kind::Sharp,
                    projected_circle: None,
                    met: Vec::new(),
                });
            }
        }
        let view = Frame::WORLD;
        let flat = |p: Point3| Vec2::new(p.x, p.y);
        let samples: Vec<Vec<f64>> = strokes.iter().map(|s| vec![s.t0, s.t1]).collect();
        let flats: Vec<Vec<Vec2>> = strokes
            .iter()
            .zip(&samples)
            .map(|(s, ts)| ts.iter().map(|&t| flat(s.curve.eval(t))).collect())
            .collect();
        let boxes: Vec<Option<Box2>> = strokes
            .iter()
            .zip(&flats)
            .map(|(s, qs)| stroke_box(s, qs, &view, &flat, 1e-6, n as f64, 0.01))
            .collect();
        let chords = LazyChords::new(&strokes, &flats);

        let ctx1 = Ctx::canceling_at(u64::MAX);
        let mut cuts1 = vec![Vec::new(); strokes.len()];
        collect_cuts(
            &ctx1,
            &strokes,
            &samples,
            &chords,
            &boxes,
            &view,
            1e-8,
            1e-6,
            1e-8,
            0.01,
            &|_| 1,
            &mut cuts1,
        )
        .unwrap();
        let ctx2 = Ctx::canceling_at(u64::MAX);
        let mut cuts2 = vec![Vec::new(); strokes.len()];
        collect_cuts(
            &ctx2,
            &strokes,
            &samples,
            &chords,
            &boxes,
            &view,
            1e-8,
            1e-6,
            1e-8,
            0.01,
            &|_| 2,
            &mut cuts2,
        )
        .unwrap();

        // Each of the n*n crossing pairs is visited once on 1 thread, vs twice on 2 threads.
        assert_eq!(ctx1.polls(), (2 * n + n * n) as u64);
        assert_eq!(ctx2.polls(), (2 * n + 2 * n * n) as u64);
        for (i, (a, b)) in cuts1.into_iter().zip(cuts2).enumerate() {
            let ca = canonical_cuts(0.0, n as f64 + 1.0, a);
            let cb = canonical_cuts(0.0, n as f64 + 1.0, b);
            assert_eq!(
                ca.iter().map(|t| t.to_bits()).collect::<Vec<_>>(),
                cb.iter().map(|t| t.to_bits()).collect::<Vec<_>>(),
                "stroke {i}"
            );
            assert_eq!(ca.len(), n + 2, "stroke {i}");
        }
    }

    #[test]
    fn straight_edge_end_passes_are_symmetric_on_one_and_two_threads() {
        let block = primitive::block(&Frame::WORLD, Vec3::X + Vec3::Y + Vec3::Z, "b").unwrap();
        let edge = block.edge_ids().next().unwrap();
        let make = |origin: Point3, t1: f64| Stroke {
            body: 0,
            curve: StrokeCurve::Kernel(Curve::Line(Line {
                origin,
                dir: Vec3::X,
            })),
            t0: 0.0,
            t1,
            faces: Vec::new(),
            source: Source::Edge(edge),
            kind: Kind::Sharp,
            projected_circle: None,
            met: Vec::new(),
        };
        let view = Frame::WORLD;
        let flat = |p: Point3| Vec2::new(p.x, p.y);
        // Collinear overlapping edges have no `lines_cross` intersection, so only `add_end_passes`
        // cuts the longer edge at the shorter edge's ends. Checking both stroke orders holds both
        // halves of the one-thread pair loop.
        for (long_idx, strokes) in [
            (
                0usize,
                [
                    make(Point3::new(0.0, 0.0, 0.0), 4.0),
                    make(Point3::new(1.0, 0.0, 1.0), 2.0),
                ],
            ),
            (
                1usize,
                [
                    make(Point3::new(1.0, 0.0, 1.0), 2.0),
                    make(Point3::new(0.0, 0.0, 0.0), 4.0),
                ],
            ),
        ] {
            let samples: Vec<Vec<f64>> = strokes.iter().map(|s| vec![s.t0, s.t1]).collect();
            let flats: Vec<Vec<Vec2>> = strokes
                .iter()
                .zip(&samples)
                .map(|(s, ts)| ts.iter().map(|&t| flat(s.curve.eval(t))).collect())
                .collect();
            let boxes: Vec<Option<Box2>> = strokes
                .iter()
                .zip(&flats)
                .map(|(s, qs)| stroke_box(s, qs, &view, &flat, 1e-6, 10.0, 0.01))
                .collect();
            let chords = LazyChords::new(&strokes, &flats);
            let mut cuts1 = vec![Vec::new(); 2];
            let mut cuts2 = vec![Vec::new(); 2];
            collect_cuts(
                &Ctx::NONE,
                &strokes,
                &samples,
                &chords,
                &boxes,
                &view,
                1e-8,
                1e-6,
                1e-8,
                0.01,
                &|_| 1,
                &mut cuts1,
            )
            .unwrap();
            collect_cuts(
                &Ctx::NONE,
                &strokes,
                &samples,
                &chords,
                &boxes,
                &view,
                1e-8,
                1e-6,
                1e-8,
                0.01,
                &|_| 2,
                &mut cuts2,
            )
            .unwrap();
            for (k, (a, b)) in cuts1.into_iter().zip(cuts2).enumerate() {
                let ca = canonical_cuts(strokes[k].t0, strokes[k].t1, a);
                let cb = canonical_cuts(strokes[k].t0, strokes[k].t1, b);
                assert_eq!(
                    ca.iter().map(|t| t.to_bits()).collect::<Vec<_>>(),
                    cb.iter().map(|t| t.to_bits()).collect::<Vec<_>>(),
                    "long_idx={long_idx} stroke={k}"
                );
                if k == long_idx {
                    assert_eq!(ca, vec![0.0, 1.0, 3.0, 4.0], "long_idx={long_idx}");
                }
            }
        }
    }

    #[test]
    fn boolean_blocks_about_origin_match_on_one_and_two_threads_to_the_last_bit() {
        let bl = |o: Vec3, s: Vec3| primitive::block(&Frame::WORLD.translated(o), s, "b").unwrap();
        // A bar resting on z = 0 crosses the boolean intersection's edge at exact parameter 0 in
        // 3D while hiding one side of it; distant blocks push cut work past the 2-thread threshold
        // without occluding the boolean bodies.
        let mut bodies = vec![
            bl(Vec3::new(-5.0, 0.0, 0.0), Vec3::new(10.0, 1.0, 1.0)),
            bl(Vec3::new(1.0, -5.0, 3.0), Vec3::new(1.0, 10.0, 1.0)),
            crate::boolean::intersection(
                &bl(Vec3::new(-4.0, -4.0, -1.0), Vec3::new(8.0, 8.0, 1.0)),
                &bl(Vec3::new(-3.0, -6.0, -2.0), Vec3::new(6.0, 12.0, 3.0)),
            )
            .unwrap(),
            crate::boolean::union(
                &bl(Vec3::new(-4.0, -1.0, -8.0), Vec3::new(8.0, 2.0, 2.0)),
                &bl(Vec3::new(-1.0, -4.0, -8.0), Vec3::new(2.0, 8.0, 2.0)),
            )
            .unwrap(),
        ];
        for k in 0..66 {
            bodies.push(bl(
                Vec3::new(100.0 + 3.0 * k as f64, 0.0, 0.0),
                Vec3::new(1.0, 1.0, 1.0),
            ));
        }
        let refs: Vec<&Brep> = bodies.iter().collect();
        for dir in [-Vec3::Z, Vec3::new(-0.95, 0.41, -0.59)] {
            let one = scene_with_workers(&Ctx::NONE, &refs, dir, 0.05, true, 1).unwrap();
            let two = scene_with_workers(&Ctx::NONE, &refs, dir, 0.05, true, 2).unwrap();
            assert_same_pieces(&one, &two, &format!("boolean blocks along {dir:?}"));
        }
    }
}
