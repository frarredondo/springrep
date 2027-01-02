//! Where a ray crosses a solid's faces, from the exact geometry.
//!
//! [`Rays`] prepares the arena once. A face on a plane, cylinder, cone, sphere or torus is a ray's
//! candidate where the ray passes its box, and is searched over that whole stretch, in closed form.
//! A face on a spline surface is searched over the stretches that pass the boxes of its surface's
//! Bézier patches, which hold the surface. Any other face is meshed, and is a candidate where it
//! has a mesh triangle within twice the mesh deflection of the ray: its exact surface lies within
//! the deflection of its mesh, so no crossing is missed. A crossing counts where it lies inside the
//! face and its `t` in the ray's range. One crossing on an edge between two faces counts once, as
//! does a ray that touches a surface without crossing it.
//!
//! Whether a solid holds a point is the parity of a ray's crossings, except where the point lies
//! on a face within the tolerance, which is on the boundary, and in a solid proved convex (see
//! [`convex`]), where its faces' surfaces decide. An affine image of a solid answers for a point
//! clear of its boundary by mapping it back to that solid (see [`mapped`]).

use std::cell::OnceCell;
use std::marker::PhantomData;
use std::rc::Rc;
use std::sync::{Arc, OnceLock};

use crate::{
    boolean::{
        classify::DIRECTIONS,
        csi::{line_extrusion_uv, numeric_line_hits, ray_meetings},
        domain::{Domain, Frozen, Where},
        face_domain,
    },
    error::{Error, Result},
    geom::{Curve, Steady, Surface},
    math::{Aabb, Point3, Vec3},
    mesh::{
        self,
        bvh::{Bvh, box_gap, on_triangle, segment_triangle},
    },
    tol,
    topo::{Brep, FaceId},
};

mod convex;
mod mapped;

pub(crate) use convex::{Region, Ring};
pub(crate) use mapped::Preimage;

/// The regions of the faces of a convex solid, where the arena is one proved convex (see
/// [`convex`]), its faces' domains worked out here for the proof alone; `None` otherwise.
pub(crate) fn convex_regions(b: &Brep) -> Option<Vec<Region>> {
    let domains: Vec<OnceCell<Domain>> = b.face_ids().map(|_| OnceCell::new()).collect();
    convex::regions(b, |f| domains[f.index()].get_or_init(|| face_domain(b, f)))
}

/// The solid torus the arena is, where it is one (see [`convex::ring`]).
pub(crate) fn ring(b: &Brep) -> Option<Ring> {
    convex::ring(b)
}

/// Where a ray crosses a face: `t` along its unit direction, the point, the face and the face's
/// outward normal there. `on_edge` where the point lies on the face's boundary: the ray passes
/// through an edge there, and the face next to it has a crossing at the same point.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct Hit {
    pub t: f64,
    pub point: Point3,
    pub face: FaceId,
    pub normal: Vec3,
    pub on_edge: bool,
}

/// How far past the ends of its range a crossing may lie and still count, and how near the
/// surface a ray stays over a stretch it only grazes.
const ON: f64 = 0.01 * tol::LINEAR;

/// Where a point lies against an arena's solids.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Side {
    Inside,
    /// On the boundary, within the linear tolerance.
    On,
    Outside,
}

/// An arena prepared for casting rays at its faces: its mesh, a box tree over it, and each face's
/// trimmed domain on its surface.
pub struct Rays<'a> {
    b: &'a Brep,
    /// The arena's seeds, set by [`Rays::new`], but for an image that puts them off (see
    /// [`Rays::puts_off_seeds`]), which builds them when a point or a ray first needs them.
    seeds: OnceCell<Arc<Seeds>>,
    /// For a convex solid, the region each face's surface bounds: the solid is where every one
    /// holds the point. `None` for any other arena. Set with the seeds, which keep the proof.
    convex: OnceCell<Option<Arc<Convex>>>,
    /// Where the arena is an affine image of another solid (see [`mapped`]), that solid's rays,
    /// which settle a point mapped back to it wherever that answers as the arena's would.
    mapped: Option<Box<mapped::Mapped<'a>>>,
    /// Rays stay on the thread that made them, as they did while they held their faces' domains
    /// themselves: the domains are now the arena's, which cross threads, and this keeps the
    /// type's auto traits as they were.
    _local: PhantomData<Rc<()>>,
}

// The seeds, the domains and the convex proof are cells filled once: one whose making panics is
// left empty, and the next ask makes it afresh, so nothing a panic interrupts is seen half made.
// `Rays` stays as unwind safe as it was when it held them outright.
impl std::panic::UnwindSafe for Rays<'_> {}

/// A convex solid's faces' regions (see [`convex`]), and what they settle.
///
/// Let `outside(p)` be the greatest signed distance of `p` outside a region. The proof puts every
/// face and edge within [`tol::LINEAR`] of every region, so the solid, which lies in the convex
/// hull of its boundary, lies where `outside` is at most that. A point where `outside` exceeds
/// [`CLEAR`] is then more than twice the tolerance from every face and edge, so no face holds it
/// within the tolerance, and every ray from it that decides, decides it is outside: rays alone
/// give that answer or none.
///
/// Each face lies on its own region's surface, and each edge within the tolerance of its faces'
/// surfaces, so the boundary lies where `outside` is at least minus the tolerance. The set where
/// `outside` is below minus [`CLEAR`] is convex, so connected, and a point of it is more than
/// twice the tolerance from every face and edge: it meets no point of the boundary, and lies
/// wholly in the solid or wholly out of it. The first point of it that rays decide says which
/// for all of it, and any ray from a point of it that decides agrees. Between the two, rays and
/// the faces decide as for any solid.
#[derive(Debug)]
pub(crate) struct Convex {
    regions: Vec<Region>,
    /// Whether the solid holds the points deeper than [`CLEAR`] inside every region, once rays
    /// have said.
    deep: OnceLock<bool>,
}

/// How far outside every region, or inside, a convex solid's regions settle a point: three times
/// the tolerance, which leaves a point that far more than the tolerance from the boundary even
/// where an edge strays the tolerance from its faces' surfaces.
const CLEAR: f64 = 3.0 * tol::LINEAR;

impl Convex {
    fn outside(&self, p: Point3) -> f64 {
        self.regions
            .iter()
            .map(|r| r.outside(p))
            .fold(f64::NEG_INFINITY, f64::max)
    }
}

/// Where a ray's search starts: for each face, the cells it lies in or near, which a box tree
/// holds. A cell is the face's box, where its surface meets a line in closed form, so that the face
/// is searched along the whole stretch of a ray through it at no more cost; the box of a Bézier
/// patch of a spline face's surface; or, for any other face, a triangle of the arena's seed mesh,
/// which the face lies within the mesh's deflection of.
/// Boxes also stand in for the mesh of an image that put off its seeds and then cannot be meshed
/// (see [`Rays::puts_off_seeds`]).
#[derive(Debug)]
pub(crate) struct Seeds {
    /// Each cell and its face, at the index the tree names it by.
    cells: Vec<(FaceId, Cell)>,
    tree: Bvh,
    /// How far a face may lie from its cells: the mesh's deflection, or none for boxes.
    deflection: f64,
    /// How far from its cells a ray may meet a face: twice the mesh's deflection, or twice the
    /// widest tolerance for boxes.
    pad: f64,
    /// The widest tolerance of any edge or vertex: the linear one but on imported geometry.
    widest: f64,
    /// The cells' box: the arena lies within the deflection of it.
    reach: Aabb,
    /// The regions of a convex solid's faces, proved once for the arena.
    convex: OnceLock<Option<Arc<Convex>>>,
    /// The screw of the arena's wall of the most turns, where it has one (see [`screw_wall`]).
    screw: Option<Steady>,
}

/// The screw that swept the wall of `b` of the most turns, among the walls of several whole turns
/// ([`crate::geom::NurbsSurface::repeats`]).
fn screw_wall(b: &Brep) -> Option<Steady> {
    b.face_ids()
        .filter_map(|f| {
            let Surface::Nurbs(n) = &b.face(f).surface else {
                return None;
            };
            let wall = n.repeats()?;
            Some((
                wall.step * wall.pieces as f64 * wall.motion.turn.abs(),
                wall.motion,
            ))
        })
        .max_by(|a, b| a.0.total_cmp(&b.0))
        .map(|(_, motion)| motion)
}

/// How far along the axis [`Rays::sideways`] leans a ray, as a share of its run away from it.
const LEAN: f64 = 0.01;

/// A place a face lies in or near.
#[derive(Clone, Copy, Debug)]
enum Cell {
    /// A triangle of the face's mesh.
    Tri([Point3; 3]),
    /// The face's box, or that of a patch of its spline surface.
    Box(Aabb),
}

/// One candidate face's merged ray-parameter span slice inside a flat spans buffer.
#[derive(Clone, Copy)]
struct FaceSpanGroup {
    face: FaceId,
    min_lo: f64,
    start: usize,
    end: usize,
}

/// The widest tolerance of any edge or vertex of `b`: the linear one but on imported geometry.
fn widest(b: &Brep) -> f64 {
    let (vertices, edges) = b.tolerant();
    vertices
        .iter()
        .map(|v| v.1)
        .chain(edges.iter().map(|e| e.1))
        .fold(tol::LINEAR, f64::max)
}

impl Seeds {
    fn new(b: &Brep) -> Result<Arc<Seeds>> {
        let widest = widest(b);
        let mut box_faces = Vec::new();
        let mut mesh_faces = Vec::new();
        for f in b.face_ids() {
            match &b.face(f).surface {
                // Its patches' boxes hold the whole surface (see `add_patch_boxes`): a mesh of it
                // would only name again stretches of a ray that they name.
                Surface::Nurbs(_) => {}
                _ if face_is_boxable(b, f) => box_faces.push(f),
                _ => mesh_faces.push(f),
            }
        }
        if mesh_faces.is_empty() {
            let mut cells = Vec::with_capacity(box_faces.len());
            let mut boxes = Vec::with_capacity(box_faces.len());
            let mut reach = Aabb::EMPTY;
            for f in box_faces {
                let bb = face_box_exact(b, f);
                reach.union(&bb);
                cells.push((f, Cell::Box(bb)));
                boxes.push(bb);
            }
            Self::add_patch_boxes(b, &mut cells, &mut boxes, &mut reach);
            return Ok(Arc::new(Seeds {
                screw: screw_wall(b),
                ..Seeds::of_boxes(cells, boxes, reach, widest)
            }));
        }
        if mesh_faces.len() == b.face_count() {
            return Seeds::meshed(b, widest);
        }
        Seeds::hybrid(b, &box_faces, &mesh_faces, widest)
    }

    /// The seeds whose cells are the faces' boxes.
    fn boxed(boxes: Vec<(FaceId, Aabb)>, widest: f64) -> Arc<Seeds> {
        let mut reach = Aabb::EMPTY;
        boxes.iter().for_each(|(_, bb)| reach.union(bb));
        let cells = boxes.iter().map(|&(f, bb)| (f, Cell::Box(bb))).collect();
        let boxes = boxes.into_iter().map(|(_, bb)| bb).collect();
        Arc::new(Seeds::of_boxes(cells, boxes, reach, widest))
    }

    /// The seeds of `cells` that are all boxes, `boxes` in their order, `reach` round them.
    fn of_boxes(cells: Vec<(FaceId, Cell)>, boxes: Vec<Aabb>, reach: Aabb, widest: f64) -> Seeds {
        Seeds {
            tree: Bvh::of_boxes(boxes),
            cells,
            deflection: 0.0,
            pad: 2.0 * widest,
            widest,
            reach,
            convex: OnceLock::new(),
            screw: None,
        }
    }

    /// Hybrid seeds: exact boxes for analytic faces, patch boxes for spline faces, and seed-mesh
    /// triangles for the rest.
    fn hybrid(
        b: &Brep,
        box_faces: &[FaceId],
        mesh_faces: &[FaceId],
        widest: f64,
    ) -> Result<Arc<Seeds>> {
        let (m, options) = mesh::seed_mesh_faces(b, mesh_faces)?;
        let mut face_of = vec![None; m.triangles.len()];
        for (f, range) in &m.faces {
            for k in range.clone() {
                face_of[k] = Some(*f);
            }
        }
        let mut cells = Vec::with_capacity(box_faces.len() + m.triangles.len());
        let mut boxes = Vec::with_capacity(box_faces.len() + m.triangles.len());
        let mut reach = Aabb::EMPTY;
        for &f in box_faces {
            let bb = face_box_exact(b, f);
            reach.union(&bb);
            boxes.push(bb);
            cells.push((f, Cell::Box(bb)));
        }
        for (t, f) in m.triangles.iter().zip(face_of) {
            let f = f.expect("every mesh triangle lies in its face's range");
            let tri = t.map(|i| m.positions[i as usize]);
            let mut bb = Aabb::EMPTY;
            for p in tri {
                bb.add(p);
            }
            reach.union(&bb);
            boxes.push(bb);
            cells.push((f, Cell::Tri(tri)));
        }
        Self::add_patch_boxes(b, &mut cells, &mut boxes, &mut reach);
        let deflection = options.linear;
        Ok(Arc::new(Seeds {
            cells,
            tree: Bvh::of_boxes(boxes),
            deflection,
            pad: (2.0 * deflection).max(2.0 * widest),
            widest,
            reach,
            convex: OnceLock::new(),
            screw: screw_wall(b),
        }))
    }

    /// The seeds from the arena's seed mesh, its triangles the cells.
    fn meshed(b: &Brep, widest: f64) -> Result<Arc<Seeds>> {
        let seed = mesh::seed_mesh(b)?;
        let m = &seed.mesh;
        let tree = Bvh::new(m);
        let mut face_of = vec![None; m.triangles.len()];
        for (f, range) in &m.faces {
            for k in range.clone() {
                face_of[k] = Some(*f);
            }
        }
        let mut cells: Vec<_> = m
            .triangles
            .iter()
            .zip(face_of)
            // The tree names triangles by index, so each keeps its place.
            .map(|(t, f)| {
                let f = f.expect("every mesh triangle lies in its face's range");
                (f, Cell::Tri(t.map(|i| m.positions[i as usize])))
            })
            .collect();
        let mut reach = Aabb::EMPTY;
        for &q in &m.positions {
            reach.add(q);
        }
        let mut boxes = tree.boxes().to_vec();
        Self::add_patch_boxes(b, &mut cells, &mut boxes, &mut reach);
        let tree = if boxes.len() == tree.boxes().len() {
            tree
        } else {
            Bvh::of_boxes(boxes)
        };
        Ok(Arc::new(Seeds {
            cells,
            tree,
            deflection: seed.options.linear,
            pad: (2.0 * seed.options.linear).max(2.0 * widest),
            widest,
            reach,
            convex: OnceLock::new(),
            screw: screw_wall(b),
        }))
    }

    // A folded patch can leave the mesh's deflection band. Its Bézier
    // hull still bounds every crossing, including on a solid where
    // other faces have exact boxes and only some faces were meshed.
    fn add_patch_boxes(
        b: &Brep,
        cells: &mut Vec<(FaceId, Cell)>,
        boxes: &mut Vec<Aabb>,
        reach: &mut Aabb,
    ) {
        for f in b.face_ids() {
            if let Surface::Nurbs(ns) = &b.face(f).surface {
                for piece in ns.beziers().iter() {
                    let bb = piece.bbox();
                    reach.union(&bb);
                    boxes.push(bb);
                    cells.push((f, Cell::Box(bb)));
                }
            }
        }
    }
}

/// Each face's trimmed domain, made when a ray or a point first asks about the face and kept in the
/// arena's memo, which every copy of the arena shares, on any thread, until the arena changes and
/// drops it: a face's domain is a function of the arena alone.
fn domains(b: &Brep) -> &[OnceLock<Frozen>] {
    b.arena()
        .domains
        .get_or_init(|| b.face_ids().map(|_| OnceLock::new()).collect())
}

/// Face `f`'s trimmed domain, as [`domains`] keeps it.
pub(crate) fn domain(b: &Brep, f: FaceId) -> &Frozen {
    domains(b)[f.index()].get_or_init(|| face_domain(b, f).frozen())
}

/// Whether [`face_box_exact`] bounds face `f`: where `f` lies on a plane, cylinder, cone or
/// sphere, a torus or a spline surface. A line meets all but the last in closed form, so a box
/// seeds a ray's search of them as well as a mesh would.
fn face_is_boxable(b: &Brep, f: FaceId) -> bool {
    match &b.face(f).surface {
        Surface::Plane(_)
        | Surface::Cylinder(_)
        | Surface::Sphere(_)
        | Surface::Torus(_)
        | Surface::Nurbs(_) => true,
        Surface::Cone(c) => c.half_angle.cos().abs() > 1e-9,
        _ => false,
    }
}

/// One face's exact bounding box, for a face [`face_is_boxable`] bounds. The box holds the face's
/// edges, at their ends and coordinate extremes or, for a spline or a rational spline, its control
/// points, and for a sphere, a torus or a spline surface the whole surface: a plane face lies in
/// the convex hull of its edges, a cylinder or cone face is ruled by lines along which each
/// coordinate peaks at the face's boundary, and a spline surface or curve lies in the convex hull
/// of its control points, its weights being positive (Piegl and Tiller, *The NURBS Book*, 2nd ed.,
/// 1997, §4.2, §4.4).
fn face_box_exact(b: &Brep, f: FaceId) -> Aabb {
    let axes = [Vec3::X, Vec3::Y, Vec3::Z];
    let face = b.face(f);
    let mut bb = Aabb::EMPTY;
    match &face.surface {
        Surface::Nurbs(ns) => ns.control_points().iter().for_each(|&q| bb.add(q)),
        Surface::Sphere(s) => {
            let r = Vec3::new(s.radius, s.radius, s.radius);
            bb.add(s.frame.origin - r);
            bb.add(s.frame.origin + r);
        }
        Surface::Torus(t) => {
            // Across its axis as far as the outer equator, along it the tube's radius.
            let z = t.frame.z;
            let k = [z.x, z.y, z.z]
                .map(|a| (t.major + t.minor) * (1.0 - a * a).max(0.0).sqrt() + t.minor * a.abs());
            let r = Vec3::new(k[0], k[1], k[2]);
            bb.add(t.frame.origin - r);
            bb.add(t.frame.origin + r);
        }
        // A plane, cylinder or cone face: its edges bound it.
        _ => {}
    }
    for &lp in &face.loops {
        for &co in &b.lp(lp).coedges {
            let edge = b.edge(b.coedge(co).edge);
            bb.add(b.vertex(edge.start).point);
            bb.add(b.vertex(edge.end).point);
            let Some(c) = &edge.curve else { continue };
            // A spline lies in the convex hull of its control points.
            if let Curve::Nurbs(n) = c {
                n.control_points().iter().for_each(|&q| bb.add(q));
                continue;
            }
            if let Some(s) = c.spline() {
                s.control_points().iter().for_each(|&q| bb.add(q));
                continue;
            }
            let (t0, t1) = edge.range;
            bb.add(c.eval(t0));
            bb.add(c.eval(t1));
            for ax in axes {
                for t in c.extremes(ax, t0, t1) {
                    bb.add(c.eval(t));
                }
            }
        }
    }
    bb
}

/// Each face's box, for an arena whose faces [`face_is_boxable`] bounds.
fn face_boxes(b: &Brep) -> Vec<(FaceId, Aabb)> {
    b.face_ids().map(|f| (f, face_box_exact(b, f))).collect()
}

impl<'a> Rays<'a> {
    /// The arena prepared for rays: the cells a ray's search starts from, its faces' boxes or the
    /// triangles of its seed mesh, built once for the arena and shared by all its rays.
    ///
    /// Fails where the arena's seed mesh, which seeds rays unless every face lies on a plane,
    /// cylinder, cone, sphere, torus or spline surface, cannot be built. An affine image that
    /// keeps the solid it was mapped from, where that solid's own rays can be prepared, does not
    /// build its seeds here: they are built when a point the source does not settle, or a ray,
    /// first needs them, and where the image's mesh then cannot be built its faces' boxes stand in
    /// for it. So
    /// `new` does not fail for such an image for want of a mesh, and no method fails later for
    /// it either.
    pub fn new(b: &'a Brep) -> Result<Rays<'a>> {
        let mapped = b
            .arena_if_init()
            .and_then(|a| a.preimage.get())
            .and_then(|pre| mapped::Mapped::new(pre, widest(b)))
            .map(Box::new);
        let rays = Rays {
            b,
            seeds: OnceCell::new(),
            convex: OnceCell::new(),
            mapped,
            _local: PhantomData,
        };
        if !rays.puts_off_seeds() {
            rays.build_seeds()?;
        }
        Ok(rays)
    }

    /// Builds the arena's seeds now, with the convex proof they keep, as [`Rays::new`] does for
    /// rays that do not put them off; the arena's error where its seeds cannot be built.
    fn build_seeds(&self) -> Result<()> {
        let seeds = self
            .b
            .arena()
            .rays
            .get_or_init(|| Seeds::new(self.b))
            .clone()?;
        let _ = self.seeds.set(seeds);
        self.convex();
        Ok(())
    }

    /// Whether these rays put off building the arena's seeds until a point or a ray needs them:
    /// where the arena is an affine image whose source settles points (see [`mapped`]), and its
    /// faces' boxes can stand in for its mesh should that fail, which the planes and spline
    /// surfaces an image's faces lie on always can ([`face_is_boxable`]). A point the source settles
    /// then needs no mesh of the image, and every other answer is the one the seeds give as if
    /// built at once: they are the same seeds, the arena's, built by the same call.
    fn puts_off_seeds(&self) -> bool {
        self.mapped.is_some() && self.b.face_ids().all(|f| face_is_boxable(self.b, f))
    }

    /// The arena's seeds, built now if put off: those every ray of the arena shares, or, where an
    /// image that put them off cannot be meshed, its faces' boxes, which hold its faces (see
    /// [`face_boxes`]).
    fn seeds(&self) -> &Seeds {
        self.seeds.get_or_init(|| {
            match self.b.arena().rays.get_or_init(|| Seeds::new(self.b)) {
                Ok(seeds) => seeds.clone(),
                // Only rays that put their seeds off come here, `new` having failed for any
                // other, and those [`face_is_boxable`] has bounded.
                Err(_) => Seeds::boxed(face_boxes(self.b), widest(self.b)),
            }
        })
    }

    /// The regions of a convex solid's faces, proved once for the arena's seeds.
    fn convex(&self) -> Option<&Convex> {
        self.convex
            .get_or_init(|| {
                self.seeds()
                    .convex
                    .get_or_init(|| self.convex_regions())
                    .clone()
            })
            .as_deref()
    }

    /// Face `f`'s trimmed domain.
    pub(crate) fn domain(&self, f: FaceId) -> &'a Frozen {
        domain(self.b, f)
    }

    /// The regions of the solid's faces, where it is proved convex.
    fn convex_regions(&self) -> Option<Arc<Convex>> {
        let regions = convex::regions(self.b, |f| self.domain(f))?;
        Some(Arc::new(Convex {
            regions,
            deep: OnceLock::new(),
        }))
    }

    /// Whether the convex solid holds the points deeper than [`CLEAR`] inside its faces' regions,
    /// `p` being one of them: rays decide it once, from the first such point they decide. `None`
    /// until then.
    fn deep_inside(&self, convex: &Convex, p: Point3) -> Option<bool> {
        if let Some(&held) = convex.deep.get() {
            return Some(held);
        }
        let held = self.by_rays(p)?;
        Some(*convex.deep.get_or_init(|| held))
    }

    /// Whether a solid of the arena holds `p`, by the parity of a ray's crossings of its faces: a
    /// point in a void, or between solids, is held by none. A point within the tolerance of a
    /// face is on its boundary, and so is one from which no ray says: a ray that passes through
    /// an edge, grazes a face or starts on one does not say, and the next direction is tried.
    /// `None` on the boundary.
    ///
    /// A convex solid answers from its faces' regions, away from its boundary, as rays would (see
    /// [`Convex`]). An affine image that put off its seeds builds them for the first point its
    /// source does not settle (see [`Rays::new`]).
    pub fn holds(&self, p: Point3) -> Option<bool> {
        self.decide(p, true)
    }

    /// Whether the arena's solids hold `p`, by the parity of rays alone where the regions of a
    /// convex solid do not settle it: [`Rays::holds`], without its answer for a point within the
    /// tolerance of a face, which rays decide where they can, as the booleans' classifier does.
    pub(crate) fn parity(&self, p: Point3) -> Option<bool> {
        self.decide(p, false)
    }

    fn decide(&self, p: Point3, faces_hold: bool) -> Option<bool> {
        // A point the solid this arena is an image of settles, as the rest would (see [`mapped`]).
        if let Some(held) = self.mapped.as_ref().and_then(|m| m.settles(p)) {
            return Some(held);
        }
        let seeds = self.seeds();
        if seeds.cells.is_empty() {
            return Some(false);
        }
        let reach = &seeds.reach;
        // The arena lies within the deflection of its cells' box.
        let pad = seeds.deflection + seeds.widest;
        if (0..3).any(|k| p[k] < reach.min[k] - pad || p[k] > reach.max[k] + pad) {
            return Some(false);
        }
        if let Some(convex) = self.convex() {
            let out = convex.outside(p);
            if out > CLEAR {
                return Some(false);
            }
            if out < -CLEAR {
                // Rays decide the deep set's side from `p` itself, or have from another point.
                if let Some(held) = self.deep_inside(convex, p) {
                    return Some(held);
                }
            }
        }
        self.cast_from(p, faces_hold)
    }

    /// Whether `p` lies on a face, within the tolerance: on its surface and inside its loops, or
    /// on its boundary, by the face's exact domain. Every ray from such a point starts on the
    /// face, and none would say. A face lies within the deflection of its cells, so only a face
    /// with a cell that near `p`, and the tolerance more, can hold it; `near` holds every such
    /// cell, among others.
    fn on_a_face(&self, p: Point3, near: &[usize]) -> bool {
        let pad = self.on_face_reach();
        let seeds = self.seeds();
        let boxes = seeds.tree.boxes();
        let point = Aabb { min: p, max: p };
        // Each face once, at its first cell that near, until one holds the point.
        let mut asked: Vec<FaceId> = Vec::new();
        for &k in near {
            let (f, cell) = &seeds.cells[k];
            if asked.contains(f) || box_gap(&boxes[k], &point) > pad {
                continue;
            }
            if let Cell::Tri(tri) = cell
                && p.dist(on_triangle(p, tri)) > pad
            {
                continue;
            }
            asked.push(*f);
            if !matches!(self.domain(*f).locate(p), Where::Outside) {
                return true;
            }
        }
        false
    }

    /// How near its cells a point a face holds within the tolerance can lie.
    fn on_face_reach(&self) -> f64 {
        let seeds = self.seeds();
        seeds.deflection + seeds.widest
    }

    /// [`Rays::holds`] by rays alone.
    fn by_rays(&self, p: Point3) -> Option<bool> {
        self.cast_from(p, false)
    }

    /// Whether the arena's solids hold `p`, by the parity of a ray's crossings, the first
    /// direction that says; with `faces_hold`, `None` first where a face holds `p` within the
    /// tolerance. The first ray's cells are those its search finds along the segment from `p`,
    /// within the search's pad of it, and so hold every cell as near `p` as a face holding it can
    /// be, wherever that reach is no wider than the pad: the faces are asked among them, with no
    /// search of their own.
    fn cast_from(&self, p: Point3, faces_hold: bool) -> Option<bool> {
        let seeds = self.seeds();
        let reach = &seeds.reach;
        let far = reach.min.dist(p).max(reach.max.dist(p)) + reach.diagonal() + 1.0;
        let mut ask_faces = faces_hold;
        if ask_faces && self.on_face_reach() > seeds.pad {
            let mut near = Vec::new();
            let pad = self.on_face_reach();
            seeds.tree.within(&Aabb { min: p, max: p }, pad, &mut near);
            if self.on_a_face(p, &near) {
                return None;
            }
            ask_faces = false;
        }
        let range = (0.0, far);
        if let Some(d) = self.sideways(p) {
            let near = self.cells_along(p, d, range);
            if ask_faces {
                if self.on_a_face(p, &near) {
                    return None;
                }
                ask_faces = false;
            }
            // Leaning so little, the ray meets a face square to the axis far along itself however
            // near the face is, so it decides only where every crossing is clear of `p` measured
            // across the face crossed, as well as along the ray.
            let hits = self.crossings_among(p, d, range, &near);
            let clear = |h: &Hit| {
                let across = h.normal.dot(d).abs();
                !h.on_edge && across >= 0.1 * LEAN && h.t * across > 10.0 * tol::LINEAR
            };
            if hits.iter().all(clear) {
                return Some(hits.len() % 2 == 1);
            }
        }
        for d in &DIRECTIONS {
            let Some(d) = Vec3::from_array(*d).unit() else {
                continue;
            };
            let near = self.cells_along(p, d, range);
            if ask_faces {
                if self.on_a_face(p, &near) {
                    return None;
                }
                ask_faces = false;
            }
            let hits = self.crossings_among(p, d, range, &near);
            let unclear =
                |h: &Hit| h.on_edge || h.t <= tol::LINEAR || h.normal.dot(d).abs() < tol::TANGENT;
            if !hits.iter().any(unclear) {
                return Some(hits.len() % 2 == 1);
            }
        }
        None
    }

    /// Where the arena has a wall a screw swept for several turns, the direction from `p` straight
    /// away from the screw's axis, leaning a little along it. It leaves the wall within a few
    /// turns, where a ray of a fixed direction crosses every turn it passes, twice each. The lean
    /// keeps it off the planes square to the axis, where such a sweep's ends lie.
    fn sideways(&self, p: Point3) -> Option<Vec3> {
        let m = self.seeds().screw.as_ref()?;
        let q = p - m.origin;
        let out = q - m.axis * q.dot(m.axis);
        // On the axis what is left of `q` is rounding, in any direction.
        let out = if out.norm() > tol::LINEAR {
            out.unit()?
        } else {
            m.axis.any_perpendicular()
        };
        (out + m.axis * LEAN).unit()
    }

    /// Where `p` lies against the arena's solids. A point no ray decides is one every ray leaves
    /// through a face, an edge or a touch at its start: a point of the boundary. As
    /// [`Rays::holds`], an affine image that put off its seeds builds them for the first point
    /// its source does not settle.
    pub fn side(&self, p: Point3) -> Side {
        match self.holds(p) {
            Some(true) => Side::Inside,
            Some(false) => Side::Outside,
            None => Side::On,
        }
    }

    /// Every crossing of the ray `o + t·d` with the arena's faces for `t` in `[t0, t1]`, nearest
    /// first, `t` measured along `d` made a unit. An affine image that put off its seeds builds
    /// them for its first ray (see [`Rays::new`]).
    pub fn cast(&self, o: Point3, d: Vec3, range: (f64, f64)) -> Result<Vec<Hit>> {
        let Some(d) = d.unit() else {
            return Err(Error::InvalidInput("a ray needs a direction".into()));
        };
        // Seeds from neighbouring triangles land on one crossing, and a crossing on an edge is on
        // both its faces.
        let mut hits = self.crossings(o, d, range);
        hits.dedup_by(|later, kept| later.t - kept.t <= tol::LINEAR);
        Ok(hits)
    }

    /// Every crossing along the unit ray, nearest first, once for each face it crosses.
    ///
    /// The cells say where to look, and no more: each face is searched over the stretches of the
    /// ray that pass one of its cells, and what is found there is every meeting of the line with
    /// the face's exact surface, found by [`ray_meetings`]. A chord across a curved
    /// face shallower than the mesh resolves is two crossings, as any other chord is.
    pub(crate) fn crossings(&self, o: Point3, d: Vec3, range: (f64, f64)) -> Vec<Hit> {
        let near = self.cells_along(o, d, range);
        self.crossings_among(o, d, range, &near)
    }

    /// The cells whose boxes, widened by the search's pad, the ray's range, as widened, passes.
    fn cells_along(&self, o: Point3, d: Vec3, (t0, t1): (f64, f64)) -> Vec<usize> {
        let seeds = self.seeds();
        let pad = seeds.pad;
        let mut near = Vec::new();
        seeds.tree.along(o, d, (t0 - pad, t1 + pad), pad, &mut near);
        near
    }

    /// Whether any crossing along the unit ray `o + t·d` in `range` satisfies `stop`, testing
    /// candidate faces front-to-back and stopping as soon as one triggers `stop`.
    pub(crate) fn any_crossing(
        &self,
        o: Point3,
        d: Vec3,
        range: (f64, f64),
        mut stop: impl FnMut(&Hit) -> bool,
    ) -> bool {
        let near = self.cells_along(o, d, range);
        if near.is_empty() {
            return false;
        }
        let (mut faces, spans) = self.face_spans(o, d, range, &near);
        if faces.is_empty() {
            return false;
        }
        // Visit faces nearest to the ray origin first so frontmost occluders exit early.
        faces.sort_unstable_by(|a, b| a.min_lo.total_cmp(&b.min_lo).then(a.face.cmp(&b.face)));
        let mut face_hits: Vec<Hit> = Vec::new();
        for group in &faces {
            let group_spans = &spans[group.start..group.end];
            // Process disjoint ray-parameter span clusters front-to-back so a multi-lobe
            // surface (such as a helical spline) exits on its frontmost crossing without
            // intersecting deeper spans.
            let mut c_start = 0;
            while c_start < group_spans.len() {
                let mut c_end = c_start + 1;
                while c_end < group_spans.len()
                    && group_spans[c_end].0 - group_spans[c_end - 1].1 <= 2.0 * ON
                {
                    c_end += 1;
                }
                face_hits.clear();
                self.face_hits(
                    group.face,
                    &group_spans[c_start..c_end],
                    o,
                    d,
                    range,
                    &mut face_hits,
                );
                // If a grazing hit may merge across a gap into the next span cluster on the same
                // face, pull in that cluster before checking `touches`.
                while c_end < group_spans.len()
                    && !face_hits.is_empty()
                    && (face_hits.iter().any(|h| h.normal.dot(d).abs() <= 0.25)
                        || group_spans[c_end].0
                            - face_hits
                                .iter()
                                .map(|h| h.t)
                                .fold(f64::NEG_INFINITY, f64::max)
                            <= 0.1)
                {
                    let next_start = c_end;
                    c_end += 1;
                    while c_end < group_spans.len()
                        && group_spans[c_end].0 - group_spans[c_end - 1].1 <= 2.0 * ON
                    {
                        c_end += 1;
                    }
                    self.face_hits(
                        group.face,
                        &group_spans[next_start..c_end],
                        o,
                        d,
                        range,
                        &mut face_hits,
                    );
                }
                if !face_hits.is_empty() {
                    if face_hits.len() >= 2 {
                        face_hits.sort_by(|x, y| x.t.total_cmp(&y.t));
                        let mut needs_touches = false;
                        for w in face_hits.windows(2) {
                            if self.stays_on(group.face, w[0].t, w[1].t, o, d) {
                                // Global `touches` only merges consecutive hits on the same face;
                                // if another candidate face's span overlaps this grazing pair,
                                // defer to `crossings_among` so an intervening hit breaks the run.
                                let (lo_t, hi_t) = (w[0].t - ON, w[1].t + ON);
                                let other_overlaps = faces.iter().any(|other| {
                                    other.face != group.face
                                        && spans[other.start..other.end]
                                            .iter()
                                            .any(|&(s_lo, s_hi)| s_hi >= lo_t && s_lo <= hi_t)
                                });
                                if other_overlaps {
                                    return self
                                        .crossings_among(o, d, range, &near)
                                        .iter()
                                        .any(stop);
                                }
                                needs_touches = true;
                            }
                        }
                        if needs_touches {
                            face_hits = self.touches(face_hits, o, d);
                        }
                    }
                    if face_hits.iter().any(&mut stop) {
                        return true;
                    }
                }
                c_start = c_end;
            }
        }
        false
    }

    /// Groups candidate cells by face into merged ray-parameter spans in two flat vectors.
    fn face_spans(
        &self,
        o: Point3,
        d: Vec3,
        (t0, t1): (f64, f64),
        near: &[usize],
    ) -> (Vec<FaceSpanGroup>, Vec<(f64, f64)>) {
        let seeds = self.seeds();
        let tri_pad = (2.0 * seeds.deflection).max(2.0 * seeds.widest);
        let box_pad = 2.0 * seeds.widest;
        let (s0_tri, s1_tri) = (t0 - tri_pad, t1 + tri_pad);
        let (s0_box, s1_box) = (t0 - box_pad, t1 + box_pad);
        let (a_tri, z_tri) = (o + d * s0_tri, o + d * s1_tri);
        let ortho = (seeds.deflection > 0.0).then(|| {
            let e1 = d.any_perpendicular();
            (e1, d.cross(e1))
        });
        let mut raw: Vec<(FaceId, f64, f64)> = Vec::with_capacity(near.len());
        for &k in near {
            let (f, cell) = &seeds.cells[k];
            let (lo, hi) = match cell {
                Cell::Tri(tri) => {
                    let r0 = tri[0] - o;
                    let r1 = tri[1] - o;
                    let r2 = tri[2] - o;
                    let t_a = r0.dot(d);
                    let t_b = r1.dot(d);
                    let t_c = r2.dot(d);
                    let along_lo = t_a.min(t_b).min(t_c);
                    let along_hi = t_a.max(t_b).max(t_c);
                    if along_hi < s0_tri - tri_pad || along_lo > s1_tri + tri_pad {
                        continue;
                    }
                    let mut hit_inside = false;
                    if let Some((e1, e2)) = ortho {
                        let u0 = r0.dot(e1);
                        let u1 = r1.dot(e1);
                        let u2 = r2.dot(e1);
                        if u0.max(u1).max(u2) < -tri_pad || u0.min(u1).min(u2) > tri_pad {
                            continue;
                        }
                        let v0 = r0.dot(e2);
                        let v1 = r1.dot(e2);
                        let v2 = r2.dot(e2);
                        if v0.max(v1).max(v2) < -tri_pad || v0.min(v1).min(v2) > tri_pad {
                            continue;
                        }
                        if along_lo >= s0_tri && along_hi <= s1_tri {
                            let c0 = u1 * v0 - v1 * u0;
                            let c1 = u2 * v1 - v2 * u1;
                            let c2 = u0 * v2 - v0 * u2;
                            if (c0 >= 0.0 && c1 >= 0.0 && c2 >= 0.0)
                                || (c0 <= 0.0 && c1 <= 0.0 && c2 <= 0.0)
                            {
                                hit_inside = true;
                            }
                        }
                    }
                    if !hit_inside && segment_triangle(a_tri, z_tri, tri).0 > tri_pad {
                        continue;
                    }
                    // The surface over this triangle lies within the deflection of it, so the ray
                    // can meet it only this far past the triangle's own reach along the ray.
                    (
                        (along_lo - tri_pad).max(s0_tri),
                        (along_hi + tri_pad).min(s1_tri),
                    )
                }
                Cell::Box(bb) => match through_box(o, d, bb, box_pad) {
                    Some((lo, hi)) => (lo.max(s0_box), hi.min(s1_box)),
                    None => continue,
                },
            };
            if lo <= hi {
                raw.push((*f, lo, hi));
            }
        }
        if raw.is_empty() {
            return (Vec::new(), Vec::new());
        }
        raw.sort_unstable_by(|x, y| x.0.cmp(&y.0).then_with(|| x.1.total_cmp(&y.1)));
        let mut faces: Vec<FaceSpanGroup> = Vec::new();
        let mut merged: Vec<(f64, f64)> = Vec::with_capacity(raw.len());
        let mut i = 0;
        while i < raw.len() {
            let f = raw[i].0;
            let start = merged.len();
            let min_lo = raw[i].1;
            let mut cur = (raw[i].1, raw[i].2);
            i += 1;
            while i < raw.len() && raw[i].0 == f {
                let (lo, hi) = (raw[i].1, raw[i].2);
                if lo <= cur.1 {
                    cur.1 = cur.1.max(hi);
                } else {
                    merged.push(cur);
                    cur = (lo, hi);
                }
                i += 1;
            }
            merged.push(cur);
            faces.push(FaceSpanGroup {
                face: f,
                min_lo,
                start,
                end: merged.len(),
            });
        }
        (faces, merged)
    }

    #[allow(clippy::too_many_arguments)]
    fn face_hits(
        &self,
        f: FaceId,
        spans: &[(f64, f64)],
        o: Point3,
        d: Vec3,
        (t0, t1): (f64, f64),
        hits: &mut Vec<Hit>,
    ) {
        let face = self.b.face(f);
        let s = &face.surface;
        for &span in spans {
            // A ray that runs in the surface crosses it nowhere.
            let mut record = |t: f64, uv_hint: Option<crate::math::Vec2>| {
                if t < t0 - ON || t > t1 + ON {
                    return;
                }
                let q = o + d * t;
                let dom = self.domain(f);
                let Some((uv, on_edge)) = dom.locate_uv(q, uv_hint) else {
                    return;
                };
                hits.push(Hit {
                    t: t.clamp(t0, t1),
                    point: q,
                    face: f,
                    normal: dom.outward(uv),
                    on_edge,
                });
            };
            if let Surface::Nurbs(ns) = s {
                if let Some(roots) = crate::boolean::csi::spline_parameters(o, d, s, ns, span) {
                    let dom = self.domain(f);
                    let mut previous: Option<f64> = None;
                    for (t, uv) in roots {
                        if t < t0 - ON || t > t1 + ON {
                            continue;
                        }
                        let q = o + d * t;
                        // A height root beside a pole may have projected
                        // to the pole itself. Keep the patch's own foot
                        // when it fits, otherwise search within tolerance
                        // before testing the face's finite domain.
                        let at = ns.eval(uv.x, uv.y);
                        let (mut uv, mut off) = (uv, at.dist(q));
                        if off > tol::LINEAR
                            && (ns.line_is_point(false, uv.y) || ns.line_is_point(true, uv.x))
                            && let Some(on) = ns.onto(q, uv, at)
                        {
                            uv = on;
                            off = ns.eval(on.x, on.y).dist(q);
                        }
                        let edge = dom.on_boundary(q);
                        let inside = dom.inside_point(q, uv);

                        if off > dom.widest() || (!edge && (inside.is_none() || off > tol::LINEAR))
                        {
                            continue;
                        }
                        if previous.is_some_and(|x| (x - t).abs() <= 1e-3 * tol::LINEAR) {
                            continue;
                        }
                        previous = Some(t);
                        hits.push(Hit {
                            t: t.clamp(t0, t1),
                            point: q,
                            face: f,
                            normal: dom.outward(inside.unwrap_or(uv)),
                            on_edge: edge,
                        });
                    }
                    continue;
                }
                for t in numeric_line_hits(o, d, s, span) {
                    record(t, None);
                }
            } else if let Surface::Extrusion(ext) = s {
                for (t, uv_hint) in line_extrusion_uv(o, d, ext, span) {
                    record(t, uv_hint);
                }
            } else {
                let found = ray_meetings(o, d, span, s);
                for t in found.ts {
                    record(t, None);
                }
            }
        }
    }

    /// [`Rays::crossings`], given the cells the ray's search finds.
    fn crossings_among(&self, o: Point3, d: Vec3, range: (f64, f64), near: &[usize]) -> Vec<Hit> {
        let (faces, merged) = self.face_spans(o, d, range, near);
        if faces.is_empty() {
            return Vec::new();
        }
        let mut hits: Vec<Hit> = Vec::new();
        for group in faces {
            self.face_hits(
                group.face,
                &merged[group.start..group.end],
                o,
                d,
                range,
                &mut hits,
            );
        }
        hits.sort_by(|x, y| x.t.total_cmp(&y.t).then(x.face.cmp(&y.face)));
        self.touches(hits, o, d)
    }

    /// Whether the midpoint between `t0` and `t1` along `o + t·d` stays within [`ON`] of `face`.
    fn stays_on(&self, face: FaceId, t0: f64, t1: f64, o: Point3, d: Vec3) -> bool {
        let s = &self.b.face(face).surface;
        let p = o + d * (0.5 * (t0 + t1));
        if clear_of(s, p, ON) {
            return false;
        }
        let uv = s.project(p);
        s.eval(uv.x, uv.y).dist(p) <= ON
    }

    /// `hits` with each run on one face that the ray stays on between, a ray grazing the surface,
    /// as one touch. A grazing ray stays within [`ON`] of the surface over a stretch as long as
    /// the square root of that over the curvature, so its seeds settle anywhere along it; the touch
    /// is where the surface's normal turns square to the ray, which bisection finds exactly.
    fn touches(&self, hits: Vec<Hit>, o: Point3, d: Vec3) -> Vec<Hit> {
        let mut out: Vec<Hit> = Vec::with_capacity(hits.len());
        let mut i = 0;
        while i < hits.len() {
            let h = hits[i];
            let s = &self.b.face(h.face).surface;
            let foot = |t: f64| {
                let p = o + d * t;
                let uv = s.project(p);
                (uv, s.eval(uv.x, uv.y).dist(p))
            };
            let mut j = i;
            while j + 1 < hits.len() && hits[j + 1].face == h.face && {
                let t = 0.5 * (hits[j].t + hits[j + 1].t);
                !clear_of(s, o + d * t, ON) && foot(t).1 <= ON
            } {
                j += 1;
            }
            if j == i {
                out.push(h);
                i += 1;
                continue;
            }
            let square = |t: f64| {
                let (uv, _) = foot(t);
                s.normal(uv.x, uv.y).dot(d)
            };
            let (mut lo, mut hi) = (hits[i].t, hits[j].t);
            if square(lo).signum() != square(hi).signum() {
                for _ in 0..100 {
                    let mid = 0.5 * (lo + hi);
                    if square(mid).signum() == square(lo).signum() {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
            }
            let t = 0.5 * (lo + hi);
            let (uv, _) = foot(t);
            let n = s.normal(uv.x, uv.y);
            out.push(Hit {
                t,
                point: o + d * t,
                face: h.face,
                normal: if self.b.face(h.face).reversed { -n } else { n },
                on_edge: hits[i..=j].iter().any(|x| x.on_edge),
            });
            i = j + 1;
        }
        out
    }
}

/// Whether `p` lies farther than `r` from every point of spline surface `s`, by the boxes of its
/// Bézier pieces, each the box of its own control points, which hold the piece since its weights
/// are positive (Piegl and Tiller, *The NURBS Book*, 2nd ed., 1997, §4.2): `p` farther than `r`
/// from each box is farther than that from the surface, so from its foot, which
/// [`Surface::project`] finds on the surface. A piece whose box comes that near is halved (de
/// Casteljau), each half in the box of its own control points, at most [`CLEAR_HALVINGS`] times
/// in all. False for any other surface, and where the halvings do not settle it.
///
/// [`Rays::touches`] asks it before projecting the middle between two crossings of one face onto
/// a spline surface, the costliest step of a ray through a stretched face: the middle of a chord
/// through such a face lies well inside it, and the answer is the one the projection would give.
fn clear_of(s: &Surface, p: Point3, r: f64) -> bool {
    let Surface::Nurbs(ns) = s else {
        return false;
    };
    let at = Aabb { min: p, max: p };
    let mut near = Vec::new();
    ns.patch_tree().within(&at, r, &mut near);
    // The tree's boxes are the pieces' own, in their order.
    let pieces = ns.beziers();
    let mut open: Vec<_> = near.iter().map(|&k| pieces[k].clone()).collect();
    let mut halvings = 0;
    while let Some(piece) = open.pop() {
        if box_gap(&piece.bbox(), &at) > r {
            continue;
        }
        if halvings == CLEAR_HALVINGS {
            return false;
        }
        halvings += 1;
        open.extend(piece.halves(piece.longer_in_u()));
    }
    true
}

/// The most pieces [`clear_of`] halves for one point.
const CLEAR_HALVINGS: usize = 64;

/// The stretch of the line `o + t·d` inside box `bb` widened by `pad` on every side, from the
/// slabs between each pair of its faces; `None` where it misses.
fn through_box(o: Point3, d: Vec3, bb: &Aabb, pad: f64) -> Option<(f64, f64)> {
    let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
    for k in 0..3 {
        let (a, z) = (bb.min[k] - pad - o[k], bb.max[k] + pad - o[k]);
        if d[k] == 0.0 {
            if a > 0.0 || z < 0.0 {
                return None;
            }
            continue;
        }
        let (u, v) = (a / d[k], z / d[k]);
        lo = lo.max(u.min(v));
        hi = hi.min(u.max(v));
    }
    (lo <= hi).then_some((lo, hi))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        boolean,
        math::{Frame, Vec2},
        profile::{NamedSegment, Profile, ProfileLoop, Segment},
        sweep::extrude,
        sweep::{Helix, helix},
    };
    use crate::{measure, primitive};
    use std::f64::consts::{PI, TAU};

    /// `Rays` is unwind safe and `Unpin`, and neither `Send`, `Sync` nor ref unwind safe: its
    /// domains are shared on one thread, in cells. A trait that `T` has makes two impls of
    /// `Ambiguous` apply, and the call below fails to compile, so each `lacks` holds only while
    /// `Rays` lacks the trait.
    #[test]
    fn rays_keep_their_auto_traits() {
        use std::panic::{RefUnwindSafe, UnwindSafe};
        fn has<T: UnwindSafe + Unpin>() {}
        has::<Rays<'static>>();
        macro_rules! lacks {
            ($t:ty, $tr:path) => {{
                trait Ambiguous<A> {
                    fn lacks() {}
                }
                impl<T: ?Sized> Ambiguous<()> for T {}
                struct Has;
                impl<T: ?Sized + $tr> Ambiguous<Has> for T {}
                <$t as Ambiguous<_>>::lacks();
            }};
        }
        lacks!(Rays<'static>, Send);
        lacks!(Rays<'static>, Sync);
        lacks!(Rays<'static>, RefUnwindSafe);
    }

    #[test]
    fn a_point_clear_of_a_spline_surfaces_pieces_is_farther_than_its_foot() {
        // An ellipsoid and a sheared cylinder, their faces rational splines, and points drawn by a
        // fixed generator through their boxes and near their surfaces, against several reaches.
        let ellipsoid = primitive::ellipsoid(
            &frame([0.5, -0.25, 1.0], [0.3, 0.2, 0.9], [1.0, 0.0, 0.0]),
            Vec3::new(3.0, 1.0, 1.5),
            "e",
        )
        .unwrap();
        let rod = primitive::cylinder(&Frame::WORLD, 1.0, 4.0, "c").unwrap();
        let shear = crate::edit::Affine {
            m: [[1.0, 0.0, 0.6], [0.0, 2.0, 0.0], [0.0, 0.3, 1.0]],
            t: Vec3::new(0.25, 0.0, -1.0),
        };
        let sheared = crate::edit::affine(&rod, &shear).unwrap();
        let mut seed: u64 = 0x5eed_0005;
        let mut next = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        let (mut cleared, mut asked) = (0, 0);
        for b in [&ellipsoid, &sheared] {
            let bb = measure::bbox(b);
            for f in b.face_ids() {
                let s = &b.face(f).surface;
                if !matches!(s, Surface::Nurbs(_)) {
                    continue;
                }
                for k in 0..200 {
                    let d = bb.max - bb.min;
                    let mut p = Vec3::new(
                        bb.min.x + d.x * next(),
                        bb.min.y + d.y * next(),
                        bb.min.z + d.z * next(),
                    );
                    if k % 4 == 0 {
                        // A point a hair off the surface.
                        let uv = s.project(p);
                        p = s.eval(uv.x, uv.y) + s.normal(uv.x, uv.y) * (1e-3 * next());
                    }
                    let uv = s.project(p);
                    let foot = s.eval(uv.x, uv.y).dist(p);
                    for r in [ON, 1e-3, 0.1] {
                        asked += 1;
                        if clear_of(s, p, r) {
                            cleared += 1;
                            assert!(foot > r, "{p:?} {foot} within {r}");
                        }
                    }
                }
            }
        }
        // Points well inside are cleared, so the test sees both answers.
        assert!(
            cleared > asked / 3 && cleared < asked,
            "{cleared} of {asked}"
        );
        // Not a spline surface: never clear.
        let plane = Surface::Plane(crate::geom::Plane {
            frame: Frame::WORLD,
        });
        assert!(!clear_of(&plane, Vec3::new(0.0, 0.0, 5.0), ON));
    }

    fn frame(origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
        Frame::new(
            Vec3::from_array(origin),
            Vec3::from_array(z),
            Vec3::from_array(x),
        )
        .unwrap()
    }

    /// Points spread through `b`'s box grown by a tenth each way, by the Halton sequence in
    /// bases 2, 3 and 5.
    fn spread(b: &Brep, n: usize) -> Vec<Point3> {
        let bb = measure::bbox(b);
        let grow = (bb.max - bb.min) * 0.1;
        let (lo, hi) = (bb.min - grow, bb.max + grow);
        let radical = |mut i: usize, base: usize| {
            let (mut f, mut r) = (1.0, 0.0);
            while i > 0 {
                f /= base as f64;
                r += f * (i % base) as f64;
                i /= base;
            }
            r
        };
        (1..=n)
            .map(|i| {
                let u = Vec3::new(radical(i, 2), radical(i, 3), radical(i, 5));
                Vec3::new(
                    lo.x + (hi.x - lo.x) * u.x,
                    lo.y + (hi.y - lo.y) * u.y,
                    lo.z + (hi.z - lo.z) * u.z,
                )
            })
            .collect()
    }

    /// Points of the boundary, the seed mesh's corners on edges and inside faces, each with
    /// points stepped off it along its face's outward normal by each of `steps`.
    fn about_the_boundary(rays: &Rays, most: usize, steps: &[f64]) -> Vec<Point3> {
        let seed = mesh::seed_mesh(rays.b).unwrap();
        let m = &seed.mesh;
        let tris: Vec<(FaceId, [Point3; 3])> = m
            .faces
            .iter()
            .flat_map(|(f, range)| {
                m.triangles[range.clone()]
                    .iter()
                    .map(|t| (*f, t.map(|i| m.positions[i as usize])))
            })
            .collect();
        let every = (tris.len() / most).max(1);
        let mut out = Vec::new();
        for (f, tri) in tris.iter().step_by(every) {
            let dom = rays.domain(*f);
            for &q in tri {
                let n = dom.outward(dom.surface.project(q));
                out.extend(steps.iter().map(|&s| q + n * s));
            }
        }
        out
    }

    /// Whether the convex solid `b` takes the regions' way and answers as rays alone do, at
    /// points through its box and at and about its boundary, near its edges and corners too, on
    /// both sides of where the regions stop settling points.
    fn agrees_with_rays(b: &Brep, name: &str) {
        let fast = Rays::new(b).unwrap();
        assert!(fast.convex().is_some(), "{name} is proved convex");
        let mut slow = Rays::new(b).unwrap();
        slow.convex = OnceCell::from(None);
        let steps = [
            0.0, 5e-8, -5e-8, 2e-7, -2e-7, 4e-7, -4e-7, 1e-5, -1e-5, 1e-2, -1e-2,
        ];
        let mut points = spread(b, 600);
        points.extend(about_the_boundary(&fast, 60, &steps));
        for p in points {
            assert_eq!(fast.holds(p), slow.holds(p), "{name} at {p:?}");
            assert_eq!(fast.parity(p), slow.parity(p), "{name} at {p:?}");
        }
    }

    #[test]
    fn convex_solids_answer_from_their_faces_regions_as_rays_do() {
        let tilted = frame([1.0, -2.0, 0.5], [0.3, -0.4, 0.87], [1.0, 0.2, 0.0]);
        let block = primitive::block(&tilted, Vec3::new(3.0, 2.0, 1.5), "b").unwrap();
        agrees_with_rays(&block, "a turned block");
        let rod = primitive::cylinder(&tilted, 1.25, 4.0, "c").unwrap();
        agrees_with_rays(&rod, "a turned cylinder");
        let ball = primitive::sphere(
            &frame([2.0, 1.0, -1.0], [0.0, 0.6, 0.8], [1.0, 0.0, 0.0]),
            1.5,
            "s",
        )
        .unwrap();
        agrees_with_rays(&ball, "a ball");
        let frustum = primitive::cone(&tilted, 2.0, 0.75, 3.0, "k").unwrap();
        agrees_with_rays(&frustum, "a frustum");
        let tip = primitive::cone(&tilted, 1.5, 0.0, 2.5, "k").unwrap();
        agrees_with_rays(&tip, "a cone to an apex");

        // A rod through a block at a slant: elliptic arcs where it leaves the block's sides.
        let base = primitive::block(&Frame::WORLD, Vec3::new(4.0, 4.0, 3.0), "b").unwrap();
        let slant = frame([1.6, 2.2, -3.0], [0.25, 0.2, 1.0], [1.0, 0.0, 0.0]);
        let through = primitive::cylinder(&slant, 1.7, 6.0, "c").unwrap();
        let cut = boolean::intersection(&base, &through).unwrap();
        agrees_with_rays(&cut, "a block and a slanted rod in common");

        // Two balls' lens.
        let a = primitive::sphere(&Frame::WORLD, 2.0, "a").unwrap();
        let b = primitive::sphere(
            &frame([2.5, 0.3, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            1.6,
            "b",
        )
        .unwrap();
        let lens = boolean::intersection(&a, &b).unwrap();
        agrees_with_rays(&lens, "a lens");

        // Two rods crossing, their sides meeting along spline curves.
        let x = primitive::cylinder(
            &frame([-3.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
            1.0,
            6.0,
            "x",
        )
        .unwrap();
        let y = primitive::cylinder(
            &frame([0.2, -3.0, 0.1], [0.1, 1.0, 0.0], [0.0, 0.0, 1.0]),
            1.2,
            6.0,
            "y",
        )
        .unwrap();
        let crossed = boolean::intersection(&x, &y).unwrap();
        agrees_with_rays(&crossed, "two crossing rods in common");

        // A block mirrored, whose frames turn left-handed if the mirror keeps their axes.
        let mut mirrored = block.clone();
        mirrored
            .transform_similar(
                [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
                Vec3::new(0.5, 0.0, 0.0),
            )
            .unwrap();
        agrees_with_rays(&mirrored, "a mirrored block");
        let mut mirrored = frustum.clone();
        mirrored
            .transform_similar(
                [[0.0, 2.0, 0.0], [2.0, 0.0, 0.0], [0.0, 0.0, 2.0]],
                Vec3::new(0.0, 1.0, 0.0),
            )
            .unwrap();
        agrees_with_rays(&mirrored, "a frustum mirrored and doubled");
    }

    #[test]
    fn faces_found_by_their_boxes_are_crossed_where_their_mesh_finds_them() {
        let ring = primitive::torus(
            &frame([0.5, 0.0, 0.2], [0.2, 0.1, 1.0], [1.0, 0.0, 0.0]),
            3.0,
            1.0,
            "t",
        )
        .unwrap();
        let block = primitive::block(&Frame::WORLD, Vec3::new(4.0, 4.0, 2.0), "b").unwrap();
        let bore = primitive::cylinder(
            &frame([2.3, 2.0, -2.0], [0.1, 0.0, 1.0], [1.0, 0.0, 0.0]),
            0.8,
            6.0,
            "c",
        )
        .unwrap();
        let bored = boolean::difference(&block, &bore).unwrap();
        let tilted = frame([1.0, -2.0, 0.5], [0.3, -0.4, 0.87], [1.0, 0.2, 0.0]);
        let a = primitive::sphere(&Frame::WORLD, 2.0, "a").unwrap();
        let b = primitive::sphere(
            &frame([2.5, 0.3, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            1.6,
            "b",
        )
        .unwrap();
        let x = primitive::cylinder(
            &frame([-3.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
            1.0,
            6.0,
            "x",
        )
        .unwrap();
        let y = primitive::cylinder(
            &frame([0.2, -3.0, 0.1], [0.1, 1.0, 0.0], [0.0, 0.0, 1.0]),
            1.2,
            6.0,
            "y",
        )
        .unwrap();
        let shapes = [
            (ring, "a torus"),
            (bored, "a bored block"),
            (
                primitive::cone(&tilted, 2.0, 0.75, 3.0, "k").unwrap(),
                "a frustum",
            ),
            (
                primitive::cone(&tilted, 1.5, 0.0, 2.5, "k").unwrap(),
                "a cone",
            ),
            (boolean::intersection(&a, &b).unwrap(), "a lens"),
            (boolean::union(&a, &b).unwrap(), "two balls joined"),
            (boolean::union(&x, &y).unwrap(), "two rods crossed"),
        ];
        for (b, name) in shapes {
            let mut boxed = Rays::new(&b).unwrap();
            boxed.convex = OnceCell::from(None);
            assert!(
                matches!(boxed.seeds().cells[0].1, Cell::Box(_)),
                "{name} is searched by boxes"
            );
            let mut meshed = Rays::new(&b).unwrap();
            meshed.seeds = OnceCell::from(Seeds::meshed(&b, tol::LINEAR).unwrap());
            meshed.convex = OnceCell::from(None);
            let bb = measure::bbox(&b);
            let middle = (bb.min + bb.max) * 0.5;
            for (k, o) in spread(&b, 200).into_iter().enumerate() {
                let d = DIRECTIONS[k % DIRECTIONS.len()];
                let d = (middle - o + Vec3::from_array(d)).unit().unwrap();
                let (x, y) = (
                    boxed.cast(o, d, (0.0, 100.0)),
                    meshed.cast(o, d, (0.0, 100.0)),
                );
                let ts = |h: &[Hit]| h.iter().map(|h| h.t).collect::<Vec<f64>>();
                let (x, y) = (ts(&x.unwrap()), ts(&y.unwrap()));
                assert_eq!(x.len(), y.len(), "{name} from {o:?}: {x:?} {y:?}");
                assert!(
                    x.iter().zip(&y).all(|(a, b)| (a - b).abs() <= 1e-9),
                    "{name}: {x:?} {y:?}"
                );
                assert_eq!(boxed.holds(o), meshed.holds(o), "{name} at {o:?}");
            }
        }
    }

    #[test]
    fn a_point_within_the_tolerance_of_a_face_is_on_the_boundary() {
        // A torus about z, tube 1 about the circle of radius 3: the point at angles `u` round
        // the axis and `v` round the tube, and the tube's outward normal there.
        let ring = primitive::torus(&Frame::WORLD, 3.0, 1.0, "t").unwrap();
        let rays = Rays::new(&ring).unwrap();
        for k in 0..40 {
            let (u, v) = (0.37 + 0.71 * k as f64, 0.13 + 1.31 * k as f64);
            let radial = Vec3::new(u.cos(), u.sin(), 0.0);
            let n = radial * v.cos() + Vec3::Z * v.sin();
            let q = radial * 3.0 + n;
            for (step, side) in [
                (0.0, Side::On),
                (0.5 * tol::LINEAR, Side::On),
                (-0.5 * tol::LINEAR, Side::On),
                (1e-4, Side::Outside),
                (-1e-4, Side::Inside),
            ] {
                assert_eq!(
                    rays.side(q + n * step),
                    side,
                    "{step} off the torus at ({u}, {v})"
                );
            }
        }
    }

    #[test]
    fn solids_that_are_not_convex_are_left_to_rays() {
        let ell = Profile::polygon(
            &[
                Vec2::new(0.0, 0.0),
                Vec2::new(3.0, 0.0),
                Vec2::new(3.0, 1.0),
                Vec2::new(1.0, 1.0),
                Vec2::new(1.0, 2.0),
                Vec2::new(0.0, 2.0),
            ],
            &["a", "b", "c", "d", "e", "f"],
        );
        let prism = extrude(&ell, &Frame::WORLD, 1.0, "l").unwrap();
        let block = primitive::block(&Frame::WORLD, Vec3::new(4.0, 4.0, 2.0), "b").unwrap();
        let bore = primitive::cylinder(
            &frame([2.3, 2.0, -2.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            0.8,
            4.0,
            "c",
        )
        .unwrap();
        let bored = boolean::difference(&block, &bore).unwrap();
        let ring = primitive::torus(&Frame::WORLD, 3.0, 1.0, "t").unwrap();
        // Two blocks that touch along an edge alone are one solid, not a convex one.
        let pair = boolean::union(
            &primitive::block(&Frame::WORLD, Vec3::new(2.0, 2.0, 2.0), "a").unwrap(),
            &primitive::block(
                &frame([2.0, 2.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                Vec3::new(2.0, 2.0, 2.0),
                "b",
            )
            .unwrap(),
        );
        let mut shapes = vec![
            (prism, "an L prism"),
            (bored, "a bored block"),
            (ring, "a torus"),
        ];
        if let Ok(pair) = pair {
            shapes.push((pair, "two blocks along an edge"));
        }
        for (b, name) in shapes {
            assert!(
                Rays::new(&b).unwrap().convex().is_none(),
                "{name} is not convex"
            );
        }
    }

    #[test]
    fn a_ray_up_a_threaded_bore_meets_its_wall() {
        // A hex nut 7.6 tall, bored 4 in radius, a 60° thread ridge of pitch 1.2 joined inside it
        // for three turns from z = 2: the bore's wall left between the turns is a strip that winds
        // three times round, and a ray from inside the bore must cross it or a flank to leave.
        let seg = |segment, name: &str| NamedSegment::new(segment, name);
        let d: f64 = 6.8;
        let rc = 2.0 * d / 3f64.sqrt();
        let hex: Vec<Vec2> = (0..6)
            .map(|i| {
                let a = PI / 3.0 * i as f64;
                Vec2::new(rc * a.cos(), rc * a.sin())
            })
            .collect();
        let mut nut_profile = Profile::polygon(&hex, &["a", "b", "c", "d", "e", "f"]);
        nut_profile.loops.push(ProfileLoop {
            segments: vec![seg(
                Segment::Circle {
                    center: Vec2::ZERO,
                    radius: 4.0,
                    ccw: false,
                },
                "bore",
            )],
        });
        let nut = extrude(&nut_profile, &Frame::WORLD, 7.6, "nut").unwrap();
        let (pitch, major) = (1.2, 4.0);
        let minor = major - 0.6134 * pitch;
        let root = major + 0.1 * pitch;
        let half = |x: f64| (x - minor) * (PI / 6.0).tan();
        let tri = [
            Vec2::new(root, 2.0 - half(root)),
            Vec2::new(root, 2.0 + half(root)),
            Vec2::new(minor, 2.0),
        ];
        let ridge_profile = Profile {
            loops: vec![ProfileLoop {
                segments: (0..3)
                    .map(|i| {
                        seg(
                            Segment::Line {
                                a: tri[i],
                                b: tri[(i + 1) % 3],
                            },
                            "s",
                        )
                    })
                    .collect(),
            }],
        };
        let motion = Helix {
            origin: Point3::ZERO,
            axis: Vec3::Z,
            rise: pitch / TAU,
            sign: 1.0,
        };
        let meridian = Frame::new(Point3::ZERO, -Vec3::Y, Vec3::X).unwrap();
        let ridge = helix(&ridge_profile, &meridian, &motion, 3.0 * TAU, "hel").unwrap();
        let threaded = boolean::union(&nut, &ridge).unwrap();
        let rays = Rays::new(&threaded).unwrap();
        let a = 72.7f64.to_radians();
        let p = Point3::new(2.031 * a.cos(), 2.031 * a.sin(), 4.655);
        let dir = Vec3::new(0.3713, 0.5347, 0.7591);
        let hits = rays.cast(p, dir, (0.0, 1e6)).unwrap();
        let first = hits
            .first()
            .expect("the ray leaves the bore through something");
        assert!(
            first.normal.dot(dir) < 0.0,
            "the bore's first crossing enters the nut"
        );
    }

    #[test]
    fn crossings_keeps_grazing_spline_hits_separate_across_intervening_face() {
        // Lofted quadratic NURBS wall y(x) = -1e-4 * x^2 + 5e-10 on x in [-5, 5], z in [0, 10]:
        // a ray along +X at y = 0 crosses the NURBS wall at x = +/-sqrt(5e-6) ~= +/-0.002236 with
        // |normal.dot(X)| ~= 4.47e-7, while at x = 0 the wall lies 5e-10 (< ON = 1e-9) from the
        // ray. Alone, `touches` collapses the hits into one tangent touch with
        // |normal.dot(X)| < 1e-10; with an intervening thin block spanning x in [-0.0005, 0.0005],
        // global `touches` sees the intervening faces and keeps both outer grazing hits separate.
        use crate::geom::BSpline;
        use crate::loft::{Section, loft};
        use crate::profile::{NamedSegment, Profile, ProfileLoop, Segment};

        let y_end = -1e-4 * 25.0 + 5e-10;
        let wall = BSpline::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(-5.0, y_end, 0.0),
                Point3::new(0.0, 0.0025 + 5e-10, 0.0),
                Point3::new(5.0, y_end, 0.0),
            ],
        )
        .unwrap();
        let profile = Profile {
            loops: vec![ProfileLoop {
                segments: vec![
                    NamedSegment::line(Vec2::new(-5.0, -4.0), Vec2::new(5.0, -4.0), "bot"),
                    NamedSegment::line(Vec2::new(5.0, -4.0), Vec2::new(5.0, y_end), "r"),
                    NamedSegment::new(
                        Segment::Spline {
                            curve: wall,
                            reversed: true,
                        },
                        "wall",
                    ),
                    NamedSegment::line(Vec2::new(-5.0, y_end), Vec2::new(-5.0, -4.0), "l"),
                ],
            }],
        };
        let slab = loft(
            &[
                Section::new(profile.clone(), Frame::WORLD),
                Section::new(profile, Frame::WORLD.translated(Vec3::Z * 10.0)),
            ],
            false,
            "slab",
        )
        .unwrap();
        let wall_face = slab
            .face_ids()
            .find(|&f| matches!(slab.face(f).surface, Surface::Nurbs(_)))
            .unwrap();
        let o = Point3::new(-10.0, 0.0, 5.0);
        let d = Vec3::X;
        // Sanity check: alone, `touches` merges the grazing NURBS wall hits into 1 tangent hit.
        let alone = Rays::new(&slab).unwrap();
        let merged = alone.crossings(o, d, (0.0, 20.0));
        let merged_wall: Vec<_> = merged.iter().filter(|h| h.face == wall_face).collect();
        assert_eq!(
            merged_wall.len(),
            1,
            "uninterrupted grazing should merge to 1 touch: {merged:?}"
        );
        assert!(merged_wall[0].normal.dot(d).abs() < 1e-10);

        // Add an intervening block crossing the ray at x = +/-0.0005, strictly between +/-0.002236.
        let fin = primitive::block(
            &Frame::WORLD.translated(Vec3::new(-0.0005, -0.5, 2.0)),
            Vec3::new(0.001, 1.0, 6.0),
            "fin",
        )
        .unwrap();
        let mut combined = slab.clone();
        combined.append(&fin);
        let rays = Rays::new(&combined).unwrap();
        let cross = rays.crossings(o, d, (0.0, 20.0));
        let outer_wall_hits: Vec<_> = cross
            .iter()
            .filter(|h| h.face == wall_face && h.normal.dot(d).abs() > 1e-7)
            .collect();
        assert_eq!(
            outer_wall_hits.len(),
            2,
            "intervening faces must keep both grazing wall hits separate: {cross:?}"
        );
    }

    #[test]
    fn any_crossing_agrees_with_crossings_across_solids() {
        let block = primitive::block(&Frame::WORLD, Vec3::new(10.0, 8.0, 6.0), "b").unwrap();
        let edges: Vec<_> = block.edge_ids().collect();
        let filleted = crate::blend::fillet_edges(&block, &edges, 1.5, "f").unwrap();
        let ellipsoid = primitive::ellipsoid(&Frame::WORLD, Vec3::new(3.0, 2.0, 1.5), "e").unwrap();
        for body in [&block, &filleted, &ellipsoid] {
            let rays = Rays::new(body).unwrap();
            let pts = spread(body, 60);
            for d in [
                Vec3::X,
                Vec3::Y,
                Vec3::Z,
                Vec3::new(1.0, 1.0, 1.0).unit().unwrap(),
            ] {
                for &p in &pts {
                    let all = rays.crossings(p, d, (0.0, 100.0));
                    let want_any = !all.is_empty();
                    let want_exit = all.iter().any(|h| h.normal.dot(d) > 1e-9);
                    let want_nongrazing = all.iter().any(|h| h.normal.dot(d).abs() > tol::TANGENT);
                    assert_eq!(rays.any_crossing(p, d, (0.0, 100.0), |_| true), want_any);
                    assert_eq!(
                        rays.any_crossing(p, d, (0.0, 100.0), |h| h.normal.dot(d) > 1e-9),
                        want_exit
                    );
                    assert_eq!(
                        rays.any_crossing(p, d, (0.0, 100.0), |h| {
                            h.normal.dot(d).abs() > tol::TANGENT
                        }),
                        want_nongrazing
                    );
                }
            }
        }
    }

    #[test]
    fn any_crossing_matches_crossings_with_intervening_face_between_grazing_hits() {
        use crate::geom::BSpline;
        use crate::loft::{Section, loft};
        use crate::profile::{NamedSegment, Profile, ProfileLoop, Segment};

        // 1) Grazing NURBS wall split by an intervening thin block: alone, `touches` merges the
        // grazing wall hits so `normal.dot(X) == 0`; with the intervening block, global `touches`
        // keeps both outer grazing hits with |normal.dot(X)| > 1e-7. Asking only about `wall_face`
        // (ignoring the fin faces in `stop`) must still match `crossings`.
        let y_end = -1e-4 * 25.0 + 5e-10;
        let wall = BSpline::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(-5.0, y_end, 0.0),
                Point3::new(0.0, 0.0025 + 5e-10, 0.0),
                Point3::new(5.0, y_end, 0.0),
            ],
        )
        .unwrap();
        let profile = Profile {
            loops: vec![ProfileLoop {
                segments: vec![
                    NamedSegment::line(Vec2::new(-5.0, -4.0), Vec2::new(5.0, -4.0), "bot"),
                    NamedSegment::line(Vec2::new(5.0, -4.0), Vec2::new(5.0, y_end), "r"),
                    NamedSegment::new(
                        Segment::Spline {
                            curve: wall,
                            reversed: true,
                        },
                        "wall",
                    ),
                    NamedSegment::line(Vec2::new(-5.0, y_end), Vec2::new(-5.0, -4.0), "l"),
                ],
            }],
        };
        let slab = loft(
            &[
                Section::new(profile.clone(), Frame::WORLD),
                Section::new(profile, Frame::WORLD.translated(Vec3::Z * 10.0)),
            ],
            false,
            "slab",
        )
        .unwrap();
        let wall_face = slab
            .face_ids()
            .find(|&f| matches!(slab.face(f).surface, Surface::Nurbs(_)))
            .unwrap();
        let fin = primitive::block(
            &Frame::WORLD.translated(Vec3::new(-0.0005, -0.5, 2.0)),
            Vec3::new(0.001, 1.0, 6.0),
            "fin",
        )
        .unwrap();
        let mut combined = slab.clone();
        combined.append(&fin);

        let o = Point3::new(-10.0, 0.0, 5.0);
        let d = Vec3::X;
        let pred = |h: &Hit| h.face == wall_face && h.normal.dot(d).abs() > 1e-7;
        let alone_rays = Rays::new(&slab).unwrap();
        assert!(!alone_rays.crossings(o, d, (0.0, 20.0)).iter().any(pred));
        assert!(!alone_rays.any_crossing(o, d, (0.0, 20.0), pred));

        let comb_rays = Rays::new(&combined).unwrap();
        assert!(comb_rays.crossings(o, d, (0.0, 20.0)).iter().any(pred));
        assert!(comb_rays.any_crossing(o, d, (0.0, 20.0), pred));

        // 2) Notched cylinder grazing rays also agree between `any_crossing` and `crossings`.
        let cyl = primitive::cylinder(&Frame::WORLD, 10.0, 10.0, "c").unwrap();
        let notch = primitive::block(
            &Frame::WORLD.translated(Vec3::new(-0.005, 9.9, 2.0)),
            Vec3::new(0.01, 0.2, 6.0),
            "n",
        )
        .unwrap();
        let notched = boolean::difference(&cyl, &notch).unwrap();
        let notched_rays = Rays::new(&notched).unwrap();
        for dy in [1e-7, 5e-7, 9e-7, 2e-6] {
            let o = Point3::new(-20.0, 10.0 - dy, 5.0);
            let want = notched_rays
                .crossings(o, d, (0.0, 40.0))
                .iter()
                .any(|h| h.normal.dot(d).abs() > tol::TANGENT);
            let got = notched_rays
                .any_crossing(o, d, (0.0, 40.0), |h| h.normal.dot(d).abs() > tol::TANGENT);
            assert_eq!(got, want, "notched cylinder mismatch at dy={dy}");
        }
    }

    #[test]
    fn any_crossing_stops_at_frontmost_occluder_without_building_rear_domains() {
        let mut stack_early = Brep::new();
        let mut stack_full = Brep::new();
        for i in 0..20 {
            let b = primitive::block(
                &Frame::WORLD.translated(Vec3::new(0.0, 0.0, i as f64 * 5.0)),
                Vec3::new(10.0, 10.0, 2.0),
                &format!("b{i}"),
            )
            .unwrap();
            stack_early.append(&b);
            stack_full.append(&b);
        }
        let rays_early = Rays::new(&stack_early).unwrap();
        assert!(rays_early.any_crossing(
            Point3::new(5.0, 5.0, -5.0),
            Vec3::Z,
            (0.0, 200.0),
            |_| true,
        ));
        let built_early = domains(&stack_early)
            .iter()
            .filter(|d| d.get().is_some())
            .count();

        let rays_full = Rays::new(&stack_full).unwrap();
        let hits = rays_full.crossings(Point3::new(5.0, 5.0, -5.0), Vec3::Z, (0.0, 200.0));
        assert_eq!(hits.len(), 40);
        let built_full = domains(&stack_full)
            .iter()
            .filter(|d| d.get().is_some())
            .count();

        assert_eq!(built_early, 1, "expected early exit after 1 front face");
        assert_eq!(
            built_full, 40,
            "expected full crossings to touch all 40 Z faces"
        );
    }

    #[test]
    fn spline_ray_crossings_match_closed_form_ellipsoid() {
        let f = frame([0.5, -0.25, 1.0], [0.3, 0.2, 0.9], [1.0, 0.0, 0.0]);
        let radii = Vec3::new(3.0, 1.0, 1.5);
        let ellipsoid = primitive::ellipsoid(&f, radii, "e").unwrap();
        let rays = Rays::new(&ellipsoid).unwrap();
        let scaled = |v: Vec3| Vec3::new(v.x / radii.x, v.y / radii.y, v.z / radii.z);
        for (o, dir) in [
            (Point3::new(-5.0, -0.25, 1.0), Vec3::X),
            (Point3::new(0.5, -5.0, 1.0), Vec3::Y),
            (Point3::new(0.5, -0.25, -5.0), Vec3::Z),
            (Point3::new(-3.0, -3.0, -2.0), Vec3::new(1.0, 0.8, 0.7)),
        ] {
            let d = dir.unit().unwrap();
            let lo = scaled(f.to_local(o));
            let ld = scaled(f.dir_to_local(d));
            let qa = ld.norm2();
            let qb = 2.0 * lo.dot(ld);
            let qc = lo.norm2() - 1.0;
            let disc = (qb * qb - 4.0 * qa * qc).sqrt();
            let want = [(-qb - disc) / (2.0 * qa), (-qb + disc) / (2.0 * qa)];
            let hits = rays.cast(o, d, (0.0, 20.0)).unwrap();
            assert_eq!(hits.len(), 2, "from {o:?}: {hits:?}");
            for (h, &t) in hits.iter().zip(&want) {
                assert!((h.t - t).abs() <= tol::LINEAR, "{} vs {t}", h.t);
                let lp = f.to_local(h.point);
                let g = Vec3::new(
                    lp.x / (radii.x * radii.x),
                    lp.y / (radii.y * radii.y),
                    lp.z / (radii.z * radii.z),
                );
                let want_n = f.dir_to_world(g).unit().unwrap();
                assert!(h.normal.dot(want_n) > 1.0 - 1e-9);
            }
        }
    }

    #[test]
    fn line_spline_uv_hits_match_surface_and_ray_crossings() {
        let ellipsoid = primitive::ellipsoid(
            &frame([0.5, -0.25, 1.0], [0.3, 0.2, 0.9], [1.0, 0.0, 0.0]),
            Vec3::new(3.0, 1.0, 1.5),
            "e",
        )
        .unwrap();
        let rays = Rays::new(&ellipsoid).unwrap();
        let f = ellipsoid
            .face_ids()
            .find(|&f| matches!(ellipsoid.face(f).surface, Surface::Nurbs(_)))
            .unwrap();
        let s = &ellipsoid.face(f).surface;
        let Surface::Nurbs(ns) = s else {
            unreachable!()
        };
        let mut tested = 0;
        for (o, dir) in [
            (Point3::new(-5.0, -0.25, 1.0), Vec3::X),
            (Point3::new(0.5, -5.0, 1.0), Vec3::Y),
            (Point3::new(0.5, -0.25, -5.0), Vec3::Z),
            (Point3::new(-3.0, -3.0, -2.0), Vec3::new(1.0, 0.8, 0.7)),
        ] {
            let d = dir.unit().unwrap();
            let uv_hits = crate::boolean::csi::line_spline_uv(o, d, s, ns, (0.0, 20.0)).unwrap();
            assert_eq!(uv_hits.len(), 2);
            for (t, uv) in &uv_hits {
                let uv = uv.expect("ellipsoid crossing gives uv");
                assert!(s.eval(uv.x, uv.y).dist(o + d * *t) <= tol::LINEAR);
                tested += 1;
            }
            let cast = rays.cast(o, d, (0.0, 20.0)).unwrap();
            assert_eq!(cast.len(), 2);
            for (h, (t, _)) in cast.iter().zip(&uv_hits) {
                assert!((h.t - *t).abs() <= tol::LINEAR);
            }
        }
        assert_eq!(tested, 8);
    }

    #[test]
    fn hybrid_seeds_box_analytic_faces_and_match_meshed_on_mixed_solid() {
        let block = primitive::block(&Frame::WORLD, Vec3::new(10.0, 8.0, 6.0), "b").unwrap();
        let ellipsoid = primitive::ellipsoid(
            &Frame::WORLD.translated(Vec3::new(8.0, 4.0, 3.0)),
            Vec3::new(3.5, 2.5, 2.0),
            "e",
        )
        .unwrap();
        // An elliptic boss on the block, whose side is the one face that is meshed.
        let boss = Profile {
            loops: vec![ProfileLoop {
                segments: vec![NamedSegment::new(
                    Segment::Ellipse {
                        center: Vec2::new(2.5, 4.0),
                        rotation: 0.0,
                        major: 1.5,
                        minor: 1.0,
                        start: 0.0,
                        sweep: std::f64::consts::TAU,
                    },
                    "side",
                )],
            }],
        };
        let at = Frame::WORLD.translated(Vec3::new(0.0, 0.0, 5.0));
        let boss = extrude(&boss, &at, 3.0, "o").unwrap();
        let mixed = boolean::union(&boolean::union(&block, &boss).unwrap(), &ellipsoid).unwrap();
        let mut hybrid = Rays::new(&mixed).unwrap();
        hybrid.convex = OnceCell::from(None);

        let mut meshed = Rays::new(&mixed).unwrap();
        meshed.seeds = OnceCell::from(Seeds::meshed(&mixed, widest(&mixed)).unwrap());
        meshed.convex = OnceCell::from(None);

        // Pin exact closed-form axis hits through the block face (x = 0) and ellipsoid tip (x = 11.5).
        let axis_hits = hybrid
            .cast(Point3::new(-5.0, 4.0, 3.0), Vec3::X, (0.0, 30.0))
            .unwrap();
        assert_eq!(axis_hits.len(), 2, "expected entry + exit: {axis_hits:?}");
        assert!((axis_hits[0].t - 5.0).abs() <= tol::LINEAR);
        assert!((axis_hits[1].t - 16.5).abs() <= tol::LINEAR);

        // Pin exact closed-form Z hits through the protruding ellipsoid cap at x = 10.5.
        let half_z = 2.0 * (1.0 - (2.5_f64 / 3.5).powi(2)).sqrt();
        let cap_hits = hybrid
            .cast(Point3::new(10.5, 4.0, -5.0), Vec3::Z, (0.0, 20.0))
            .unwrap();
        assert_eq!(cap_hits.len(), 2, "expected cap entry + exit: {cap_hits:?}");
        assert!((cap_hits[0].t - (8.0 - half_z)).abs() <= tol::LINEAR);
        assert!((cap_hits[1].t - (8.0 + half_z)).abs() <= tol::LINEAR);

        // Hybrid seeds box analytic faces and the patches of spline faces, and mesh only the rest.
        let hybrid_cells = &hybrid.seeds().cells;
        let has_box = hybrid_cells.iter().any(|(_, c)| matches!(c, Cell::Box(_)));
        let has_tri = hybrid_cells.iter().any(|(_, c)| matches!(c, Cell::Tri(_)));
        assert!(has_box && has_tri, "expected hybrid box+tri seeds");
        for f in mixed.face_ids() {
            if let Surface::Nurbs(s) = &mixed.face(f).surface {
                let boxes = hybrid_cells
                    .iter()
                    .filter(|(id, c)| *id == f && matches!(c, Cell::Box(_)));
                assert_eq!(boxes.count(), s.beziers().len());
            }
            let meshed = hybrid_cells
                .iter()
                .any(|(id, c)| *id == f && matches!(c, Cell::Tri(_)));
            let extruded = matches!(mixed.face(f).surface, Surface::Extrusion(_));
            assert_eq!(meshed, extruded, "{:?}", mixed.face(f).surface);
        }
        assert!(
            hybrid_cells.len() < meshed.seeds().cells.len(),
            "expected fewer hybrid cells ({}) than meshed ({})",
            hybrid_cells.len(),
            meshed.seeds().cells.len()
        );

        let bb = measure::bbox(&mixed);
        let middle = (bb.min + bb.max) * 0.5;
        let size = bb.diagonal();
        for (k, o) in spread(&mixed, 150).into_iter().enumerate() {
            let d = DIRECTIONS[k % DIRECTIONS.len()];
            let d = (middle - o + Vec3::from_array(d)).unit().unwrap();
            let x = hybrid.cast(o, d, (0.0, 100.0)).unwrap();
            let y = meshed.cast(o, d, (0.0, 100.0)).unwrap();
            assert_eq!(x.len(), y.len(), "from {o:?}: {x:?} vs {y:?}");
            assert!(
                x.iter()
                    .zip(&y)
                    .all(|(a, b)| (a.t - b.t).abs() <= 1e-9 * size),
                "from {o:?}: {x:?} vs {y:?}"
            );
            assert_eq!(
                hybrid.any_crossing(o, d, (0.0, 100.0), |_| true),
                !y.is_empty()
            );
        }
    }

    #[test]
    fn curved_tolerant_solid_pads_triangles_by_widest_and_matches_closed_form() {
        // Curved NURBS solid with edge tolerances raised above mesh deflection: both `pad` and
        // `tri_pad` must keep `2 * widest` so boundary-tolerant rays agree with closed forms.
        let mut ell = primitive::ellipsoid(&Frame::WORLD, Vec3::new(3.0, 2.0, 2.0), "ell").unwrap();
        for e in ell.edge_ids().collect::<Vec<_>>() {
            ell.set_edge_tolerance(e, 0.25);
        }
        let rays = Rays::new(&ell).unwrap();
        let seeds = rays.seeds();
        assert!(
            seeds.widest > seeds.deflection,
            "expected widest ({}) > deflection ({})",
            seeds.widest,
            seeds.deflection
        );
        assert!(
            seeds.pad >= 2.0 * seeds.widest,
            "expected pad ({}) >= 2 * widest ({})",
            seeds.pad,
            2.0 * seeds.widest
        );
        // A ray passing 0.1 outside the ellipsoid equator lies past `2 * deflection` but well
        // inside `2 * widest`; `face_spans` must keep the curved face's triangles rather than
        // pruning them with deflection alone.
        let mut near = Vec::new();
        let graze_o = Point3::new(-10.0, 2.1, 0.0);
        seeds
            .tree
            .along(graze_o, Vec3::X, (0.0, 20.0), seeds.pad, &mut near);
        let (graze_faces, _) = rays.face_spans(graze_o, Vec3::X, (0.0, 20.0), &near);
        assert!(
            !graze_faces.is_empty(),
            "expected curved triangles within 2 * widest to survive face_spans"
        );
        for k in -10i32..=10 {
            let y = 0.2 * k as f64;
            let o = Point3::new(-10.0, y, 0.0);
            let d = Vec3::X;
            let hits = rays.crossings(o, d, (0.0, 20.0));
            if k.abs() < 10 {
                let dx = 3.0 * (1.0 - (y / 2.0).powi(2)).sqrt();
                assert_eq!(hits.len(), 2, "at y={y}: {hits:?}");
                assert!((hits[0].t - (10.0 - dx)).abs() <= tol::LINEAR);
                assert!((hits[1].t - (10.0 + dx)).abs() <= tol::LINEAR);
            }
            let got = rays.any_crossing(o, d, (0.0, 20.0), |_| true);
            assert_eq!(got, !hits.is_empty(), "mismatch at y={y}");
        }

        // Also check a hybrid solid (analytic block + curved ellipsoid) with widened tolerances.
        let block = primitive::block(&Frame::WORLD, Vec3::new(10.0, 8.0, 6.0), "b").unwrap();
        let bulge = primitive::ellipsoid(
            &Frame::WORLD.translated(Vec3::new(8.0, 4.0, 3.0)),
            Vec3::new(3.5, 2.5, 2.0),
            "e",
        )
        .unwrap();
        let mut mixed = boolean::union(&block, &bulge).unwrap();
        for e in mixed.edge_ids().collect::<Vec<_>>() {
            mixed.set_edge_tolerance(e, 0.25);
        }
        let mixed_rays = Rays::new(&mixed).unwrap();
        assert!(mixed_rays.seeds().pad >= 2.0 * mixed_rays.seeds().widest);
        for dy in [-2.6, -2.4, -1.5, 0.0, 1.5, 2.4, 2.6] {
            let o = Point3::new(-5.0, 4.0 + dy, 3.0);
            let d = Vec3::X;
            let hits = mixed_rays.crossings(o, d, (0.0, 30.0));
            let any = mixed_rays.any_crossing(o, d, (0.0, 30.0), |_| true);
            assert_eq!(any, !hits.is_empty(), "mixed tolerant mismatch at dy={dy}");
        }
    }

    #[test]
    fn line_extrusion_uv_matches_ray_crossings_on_spline_extrusion() {
        use crate::boolean::csi::curve_surface;
        use crate::geom::{BSpline, Extrusion, Line};
        let pts = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 2.0, 0.0),
            Point3::new(2.0, -1.5, 0.0),
            Point3::new(3.0, 2.5, 0.0),
            Point3::new(4.0, -1.0, 0.0),
            Point3::new(5.0, 1.5, 0.0),
        ];
        let curve = Curve::BSpline(BSpline::interpolate(&pts).unwrap());
        let ext = Extrusion {
            curve,
            dir: Vec3::Z,
        };
        let s = Surface::Extrusion(Box::new(ext.clone()));
        let o = Point3::new(-1.0, 0.4, 2.5);
        let d = Vec3::new(1.0, 0.1, 0.2).unit().unwrap();
        let all_ts = curve_surface(&Curve::Line(Line { origin: o, dir: d }), (0.0, 10.0), &s).ts;
        let uv_hits = line_extrusion_uv(o, d, &ext, (0.0, 10.0));
        let in_range: Vec<f64> = all_ts
            .into_iter()
            .filter(|&t| (0.0..=10.0).contains(&t))
            .collect();
        assert_eq!(uv_hits.len(), in_range.len());
        for ((t, uv), expected) in uv_hits.iter().zip(&in_range) {
            assert!((t - expected).abs() <= tol::LINEAR);
            let uv = uv.expect("extrusion crossing gives uv");
            assert!(s.eval(uv.x, uv.y).dist(o + d * *t) <= tol::LINEAR);
        }
    }

    /// A disc of radius `r`, `off` from the axis, swept `len` up it while it turns `turns` times.
    fn twisted(turns: f64, (off, r, len): (f64, f64, f64), at: &Frame) -> Brep {
        use crate::geom::BSpline;
        let ctrl = (0..4)
            .map(|k| at.to_world(Vec3::Z * (len * k as f64 / 3.0)))
            .collect();
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let path = Curve::BSpline(BSpline::new(3, knots, ctrl).unwrap());
        let disc = Profile::circle(Vec2::new(off, 0.0), 2.0 * r);
        let twist = std::f64::consts::TAU * turns;
        crate::sweep::along_curve(&disc, at, &path, (0.0, 1.0), twist, "t").unwrap()
    }

    /// A point at height `z` of a disc swept up an axis while it turns is inside where `0 < z < ℓ`
    /// and it lies within the disc as turned by then, of centre `off·(cos ωz, sin ωz)`: the disc
    /// stays square to the axis. A point is asked about only where it is clear of the boundary.
    /// The ray that decides leaves the wall within a turn, so it crosses it the same few times
    /// whatever the turns, and the points near the ends and on the axis are decided as well.
    #[test]
    fn points_about_a_wall_of_many_turns_are_placed_by_a_ray_out_of_it() {
        let size @ (off, r, len) = (1.5, 0.5, 10.0);
        let tilted = Frame::new(
            Vec3::new(1.0, -2.0, 0.5),
            Vec3::new(0.3, -0.5, 0.8),
            Vec3::new(0.9, 0.5, -0.1),
        )
        .unwrap();
        for turns in [16.0, -48.0] {
            let b = twisted(turns, size, &tilted);
            let rays = Rays::new(&b).unwrap();
            let omega = std::f64::consts::TAU * turns / len;
            let (mut inside, mut asked) = (0, 0);
            let mut place = |q: Vec3| {
                let (s, c) = (omega * q.z).sin_cos();
                let out = Vec2::new(q.x, q.y).dist(Vec2::new(c, s) * off) - r;
                // The wall's nearest point is at least this far: it climbs 1/ω·(off + r) at most
                // for each unit round the axis.
                let steep = 1.0 / (omega * (off + r)).abs();
                let clear = (out.abs() * steep / (1.0 + steep))
                    .min(q.z.abs())
                    .min((q.z - len).abs());
                if clear < 1e-5 {
                    return;
                }
                let want = out < 0.0 && q.z > 0.0 && q.z < len;
                let p = tilted.to_world(q);
                assert_eq!(rays.holds(p), Some(want), "{turns} turns, {q:?}");
                let d = rays.sideways(p).expect("a wall of many turns");
                assert!(rays.crossings(p, d, (0.0, 100.0)).len() <= 6);
                inside += usize::from(want);
                asked += 1;
            };
            for k in 0..2000 {
                let h = |base: f64| (k as f64 * base).fract();
                let z = match k % 8 {
                    0 => [1e-4, -1e-4, len - 1e-4, len + 1e-4][k / 8 % 4],
                    _ => len * (1.1 * h(0.618_033_988_75) - 0.05),
                };
                let (rho, a) = (
                    if k % 8 == 1 {
                        0.0
                    } else {
                        2.2 * h(0.414_213_562_37)
                    },
                    std::f64::consts::TAU * h(0.732_050_807_57),
                );
                place(Vec3::new(rho * a.cos(), rho * a.sin(), z));
            }
            assert!(inside > 50 && asked > 1500, "{inside} of {asked}");
        }
        // A wall of a few turns is left to the fixed directions.
        let few = twisted(1.0, size, &tilted);
        assert!(Rays::new(&few).unwrap().sideways(Vec3::ZERO).is_none());
    }
}
