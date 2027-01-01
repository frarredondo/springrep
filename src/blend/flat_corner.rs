//! Three or more chamfers meeting at a convex corner of planes, three beside an outer cylindrical
//! wall, or three at a concave corner of planes. Every edge there is picked. The contacts of
//! the two chamfers on each face cross. The plane through those points closes the corner flat.
//! The chamfers miter as they do one after another ([`super::corner_trims`]). The plane takes off what
//! lies past it, or at a concave corner fills what lies short of it. The plane may run past the end
//! of an edge, so long as each point lies on its own face: the corner's face goes no further than
//! they do. Beside other round walls, or where a bevel run on past the corner there runs past the
//! end of another's edge or takes the point where the other two's contacts cross, the corner is
//! closed by what the bevels leave ([`beside_round`]).

mod beside_round;

use std::{
    collections::{BTreeMap, BTreeSet},
    f64::consts::TAU,
};

use super::{
    Clip, End, Outline, Path, Picked, SIDE_MARK, Section, end_index, faces_at, leaving, outward,
    run,
};
use crate::{
    Error, Result,
    boolean::{self, domain::Where},
    geom::Surface,
    math::{Frame, Point3, Vec2, Vec3},
    profile::Profile,
    sweep, tol,
    topo::{Brep, FaceId, FaceName, VertexId},
};

/// The plane that closes a chamfered corner: a point on it, and its normal pointing to the corner.
#[derive(Debug)]
pub(super) struct Flat {
    centre: Point3,
    normal: Vec3,
    /// How far the cutting plane must reach from `centre` to cover the corner.
    reach: f64,
    /// How far the corner stands off the plane.
    height: f64,
    finish: Finish,
    /// Whether the plane runs past the end of an edge.
    pub(super) past_end: bool,
    /// The straight bevels' planes and, on a rim, the corner plane. The normal points into
    /// the part of the tool to keep.
    bounds: Vec<(Point3, Vec3)>,
    /// The planes each bevel stops at beside those whose edges end before it runs out: through the
    /// corner and the line where the two cross, past which the other takes all that it would.
    pub(super) miters: Vec<Vec<Clip>>,
    /// Where each bevel stops, at a corner [`beside_round`]; none where they miter.
    pub(super) stops: Vec<End>,
}

#[derive(Debug)]
enum Finish {
    Cut,
    Rim {
        circle: Frame,
        section: Vec<Vec2>,
    },
    Fill {
        corner: Point3,
        walls: Vec<Vec3>,
    },
    /// Of what the bevels leave past the plane, the piece with these crossings for corners.
    Left {
        convex: bool,
        crossings: Vec<Point3>,
    },
}

/// The flat corner at `v`, where the picked edges `at` meet. Every edge there must be picked and
/// have the same sense, and the contact lines on the faces must cross in one plane. Where
/// `point`, none: the mitered bevels run on to where they meet, and need no plane of
/// their own to close them, whether or not their contact lines cross in one.
pub(super) fn find(
    body: &Brep,
    picked: &[Picked],
    sections: &[Section],
    outlines: &[Outline],
    at: &[usize],
    v: VertexId,
    point: bool,
) -> Result<Option<Flat>> {
    let unsupported = |why: &str| Err(Error::Unsupported(format!("chamfers meeting at {why}")));
    let corner = body.vertex(v).point;
    let faces = faces_at(body, v);
    let curved: Vec<_> = faces
        .iter()
        .map(|&f| body.face(f))
        .filter(|f| !matches!(f.surface, Surface::Plane(_)))
        .collect();
    let round = matches!(curved.as_slice(), [wall]
        if !wall.reversed && matches!(wall.surface, Surface::Cylinder(_)))
        && faces.len() == 3
        && at.len() == 3
        && at.iter().all(|&i| sections[i].convex);
    let mut edges_at = BTreeSet::new();
    let (mut convex, mut concave) = (false, false);
    for c in body.coedge_ids().filter(|&c| body.coedge_start(c) == v) {
        match run::convex(body, c) {
            Some(true) => convex = true,
            Some(false) => concave = true,
            None => return unsupported("a corner where faces meet tangentially"),
        }
        edges_at.insert(body.coedge(c).edge);
    }
    if convex && concave {
        return unsupported("a corner whose edges are convex and concave");
    }
    if concave && edges_at.len() != 3 {
        return unsupported("a concave corner of more than three edges");
    }
    let picked_at: BTreeSet<_> = at.iter().map(|&i| picked[i].edge).collect();
    if picked_at != edges_at {
        return unsupported("a corner with an edge that is not chamfered");
    }
    if !curved.is_empty()
        && !(round && beside_round::run_on(body, picked, sections, outlines, at, v, point)?)
    {
        return beside_round::find(body, picked, sections, outlines, at, v, point);
    }
    if point {
        return Ok(None);
    }
    // Where each chamfer's contact line on a face leaves the corner's section, and its direction.
    let contact = |i: usize, k: usize| -> Result<(Point3, Vec3, Path)> {
        let (s, o, pk) = (&sections[i], &outlines[i], &picked[i]);
        let (dir, w) = o.reach[k];
        let end = end_index(body, pk.edge, v) == 1;
        let d = leaving(body, pk.edge, v)
            .ok_or_else(|| Error::Numerical("an edge with no tangent".into()))?;
        Ok((s.path.place(s.p + dir * w, end), d, s.path))
    };
    let mut points = Vec::new();
    for &f in &faces {
        let lines: Vec<_> = at
            .iter()
            .filter_map(|&i| {
                let k = picked[i].faces.iter().position(|&g| g == f)?;
                Some(contact(i, k))
            })
            .collect::<Result<_>>()?;
        if let [(a, _, Path::Ring { circle, .. }), (b, d, _)]
        | [(b, d, _), (a, _, Path::Ring { circle, .. })] = lines[..]
        {
            let Some(p) = rim_crossing(circle, a, b, d) else {
                return unsupported("a corner whose contact lines do not cross");
            };
            points.push(p);
            continue;
        }
        let [(a, da, _), (b, db, _)] = lines[..] else {
            return unsupported("a corner whose faces are not each between two chamfers");
        };
        // a + s·da = b + t·db, by least squares in the face's plane.
        let (aa, ab, bb) = (da.dot(da), da.dot(db), db.dot(db));
        let det = aa * bb - ab * ab;
        if det.abs() <= tol::ANGULAR {
            return unsupported("a corner whose contact lines on a face run side by side");
        }
        let r = b - a;
        let s = (bb * r.dot(da) - ab * r.dot(db)) / det;
        points.push(a + da * s);
    }
    let crossings: BTreeMap<FaceId, Point3> =
        faces.iter().copied().zip(points.iter().copied()).collect();
    let centre = points.iter().fold(Point3::ZERO, |acc, &p| acc + p) * (1.0 / points.len() as f64);
    let inward = edges_at
        .iter()
        .filter_map(|&e| leaving(body, e, v))
        .fold(Vec3::ZERO, |acc, d| acc + d)
        .unit()
        .ok_or_else(|| Error::Numerical("a corner whose edges cancel".into()))?;
    let frame = Frame::new(corner, inward, inward.any_perpendicular())?;
    let angle = |p: Point3| {
        let l = frame.to_local(p);
        l.y.atan2(l.x)
    };
    points.sort_by(|a, b| angle(*a).total_cmp(&angle(*b)));
    // Newell's normal of the polygon the points make round the corner.
    let mut normal = Vec3::ZERO;
    for (k, &p) in points.iter().enumerate() {
        let q = points[(k + 1) % points.len()];
        normal += (p - centre).cross(q - centre);
    }
    let mut normal = normal
        .unit()
        .ok_or_else(|| Error::Numerical("a corner whose contact points fall on a line".into()))?;
    if points
        .iter()
        .any(|&p| (p - centre).dot(normal).abs() > tol::LINEAR)
    {
        return unsupported("a corner whose contact lines do not cross in one plane");
    }
    if normal.dot(corner - centre) < 0.0 {
        normal = -normal;
    }
    let height = normal.dot(corner - centre);
    if height <= tol::LINEAR {
        return unsupported("a corner the plane of its contact points does not stand clear of");
    }
    let past_the_end = || unsupported("a corner whose plane runs past the end of one of its edges");
    // Run on past the corner, the rim's cone can come round to a crossing it stands clear of at
    // the corner. Stopped short of the corner, it leaves that crossing.
    let taken = |(f, &p): (&FaceId, &Point3)| {
        at.iter()
            .any(|&i| !picked[i].faces.contains(f) && cuts_crossing(&sections[i], &outlines[i], p))
    };
    if round && crossings.iter().any(taken) {
        return beside_round::find(body, picked, sections, outlines, at, v, point);
    }
    let mut finish = if concave {
        Finish::Fill {
            corner,
            walls: faces.iter().map(|&f| outward(body, f, corner)).collect(),
        }
    } else {
        Finish::Cut
    };
    let mut reach = 0.0f64;
    let mut past_end = false;
    let mut edges = Vec::new();
    // Each bevel's plane as the points `x` from the corner with `n·x = 1`.
    let mut planes: Vec<Vec3> = Vec::new();
    for &i in at {
        if let Path::Ring { circle, .. } = sections[i].path {
            let length = at.iter().find_map(|&j| match sections[j].path {
                Path::Prism { frame, length } if super::parallel(frame.z, circle.z) => Some(length),
                _ => None,
            });
            let Some(length) = length else {
                return unsupported("a corner of faces other than planes");
            };
            let contacts = outlines[i].reach.map(|(d, w)| sections[i].p + d * w);
            finish = rim_bevel(circle, contacts, length);
            continue;
        }
        let d = leaving(body, picked[i].edge, v)
            .ok_or_else(|| Error::Numerical("an edge with no tangent".into()))?;
        let [p, q] = picked[i].faces.map(|f| crossings[&f] - corner);
        let across = d.cross(p - q);
        planes.push(across * (1.0 / across.dot(p)));
        if round {
            continue;
        }
        let along = -height / normal.dot(d);
        let edge = body.edge(picked[i].edge);
        let length = body
            .vertex(edge.start)
            .point
            .dist(body.vertex(edge.end).point);
        if !(along > 0.0 && along.is_finite()) {
            return past_the_end();
        }
        past_end |= along >= length - tol::LINEAR;
        reach = reach.max((corner + d * along).dist(centre));
        edges.push((d, length));
    }
    let on_face = |(&f, &p): (&FaceId, &Point3)| {
        !matches!(boolean::face_domain(body, f).locate(p), Where::Outside)
    };
    if (past_end || round)
        && !(planes.iter().all(|n| n.norm().is_finite()) && crossings.iter().all(on_face))
    {
        return past_the_end();
    }
    // Bevel `n` meets the edge along `d` at `1 / n·d`.
    let miters = |(k, &n): (usize, &Vec3)| {
        let others = planes.iter().zip(&edges).enumerate();
        others
            .filter(|&(j, _)| j != k)
            .filter(|&(_, (_, &(d, length)))| n.dot(d) * (length - tol::LINEAR) < 1.0)
            .filter_map(|(_, (&m, _))| (m - n).unit())
            .map(|keep| Clip::Plane {
                origin: corner,
                keep,
            })
            .collect()
    };
    let miters = if past_end {
        planes.iter().enumerate().map(miters).collect()
    } else {
        vec![Vec::new(); at.len()]
    };
    let mut bounds: Vec<_> = planes
        .iter()
        .map(|&n| (corner + n * (1.0 / n.norm2()), n))
        .collect();
    if round {
        bounds.push((centre, normal));
    }
    Ok(Some(Flat {
        centre,
        normal,
        reach,
        height,
        finish,
        past_end,
        bounds,
        miters,
        stops: Vec::new(),
    }))
}

/// The rim bevel leaves a cone down to its contact on the cylinder. The corner plane can
/// cut the cylinder again past that contact, so follow the wall to the foot of the upright.
fn rim_bevel(circle: Frame, mut contacts: [Vec2; 2], length: f64) -> Finish {
    contacts.sort_by(|a, b| a.x.total_cmp(&b.x));
    let [cap, wall] = contacts;
    let end = length.copysign(wall.y);
    let mut section = vec![Vec2::new(0.0, cap.y), cap, wall];
    if (end - wall.y).abs() > tol::LINEAR {
        section.push(Vec2::new(wall.x, end));
    }
    section.push(Vec2::new(0.0, end));
    Finish::Rim { circle, section }
}

/// The opposite bevel takes the crossing if it lies on the edge's side of the bevel in section.
fn cuts_crossing(s: &Section, o: &Outline, p: Point3) -> bool {
    let [a, b] = o.reach.map(|(d, w)| s.p + d * w);
    let side = |q| (b - a).cross(q - a);
    side(super::in_section(s, p).0) * side(s.p) > 0.0
}

/// The rim contact through `a` crosses the straight contact from `b` along `d`. On the wall
/// the latter is a generator. On the cap it enters the contact circle at the first root.
fn rim_crossing(circle: Frame, a: Point3, b: Point3, d: Vec3) -> Option<Point3> {
    if super::parallel(d, circle.z) {
        return Some(b + d * (a - b).dot(d));
    }
    let o = circle.origin;
    let foot = b + d * (o - b).dot(d);
    let h2 = (a - o).norm2() - (foot - o).norm2();
    (h2 >= 0.0).then(|| foot - d * h2.sqrt())
}

/// Close the mitered chamfers with flat corner faces named `<feature>.corner`.
pub(super) fn finish(out: Brep, flats: &[Flat], feature: &str) -> Result<Brep> {
    let mut out = out;
    // One such corner bounds every tool of the call, which was refused whole before: a box on
    // another corner's plane may reach a wall near it.
    let past_end = flats.iter().any(|flat| flat.past_end);
    for flat in flats {
        let mut tool = if let Finish::Rim { circle, section } = &flat.finish {
            sweep::revolve(
                &Profile::polygon(section, &["rim"]),
                &super::ring_frame(circle, 0.0),
                circle.origin,
                circle.z,
                TAU,
                feature,
            )?
        } else {
            let frame = Frame::new(flat.centre, flat.normal, flat.normal.any_perpendicular())?;
            let side = 2.0 * flat.reach * 1.25;
            let profile = Profile::rect(Vec2::ZERO, side, side);
            sweep::extrude(&profile, &frame, 2.0 * flat.height, feature)?
        };
        if past_end || matches!(flat.finish, Finish::Rim { .. }) {
            // Past the end of an edge the plane may run into the rest of the body, so the tool is
            // only what the bevels leave past it.
            for &(at, away) in &flat.bounds {
                let left = boolean::half_space(&tool, at, away)?;
                tool = boolean::intersection(&tool, &left)?;
            }
        } else if let Finish::Fill { corner, walls } = &flat.finish {
            // The tool overhangs the pocket, through a thin floor or past the stock.
            for &wall in walls {
                let inside = boolean::half_space(&tool, *corner, wall)?;
                tool = boolean::intersection(&tool, &inside)?;
            }
        }
        for f in tool.face_ids().collect::<Vec<_>>() {
            let on_plane = match &tool.face(f).surface {
                Surface::Plane(p) => {
                    (p.frame.origin - flat.centre).dot(flat.normal).abs() <= tol::LINEAR
                        && p.frame.z.cross(flat.normal).norm() <= tol::ANGULAR
                }
                _ => false,
            };
            let names = if on_plane {
                BTreeSet::from([FaceName::new(feature, "corner")])
            } else if let Finish::Left { .. } = flat.finish {
                BTreeSet::from([FaceName::new(SIDE_MARK, "corner")])
            } else {
                BTreeSet::new()
            };
            tool.set_face_names(f, names);
        }
        out = match &flat.finish {
            Finish::Cut | Finish::Rim { .. } => boolean::difference(&out, &tool)?,
            Finish::Fill { .. } => boolean::union(&out, &tool)?,
            Finish::Left { convex, crossings } => {
                beside_round::finish(&out, &tool, *convex, crossings)?
            }
        };
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        blend::{Kind, chamfer_edges, outline, section},
        mesh, primitive,
    };

    fn refuse_corner(body: &Brep, corner: Point3, why: &str) {
        let v = body
            .vertex_ids()
            .find(|&v| body.vertex(v).point.dist(corner) <= tol::LINEAR)
            .unwrap();
        let picked: Vec<_> = body
            .coedge_ids()
            .filter(|&c| body.coedge_start(c) == v && run::convex(body, c).is_some())
            .map(|c| {
                let edge = body.coedge(c).edge;
                let &[a, b] = body.edge_uses(edge) else {
                    panic!("the edge must have two coedges");
                };
                Picked {
                    edge,
                    pairs: BTreeSet::new(),
                    faces: [a, b].map(|c| body.coedge_face(c)),
                    coedges: [a, b],
                }
            })
            .collect();
        assert!(picked.len() >= 3);
        let sections: Vec<_> = picked.iter().map(|p| section(body, p).unwrap()).collect();
        let kind = Kind::Chamfer {
            setback: [1.0; 2],
            measure: crate::blend::Measure::Straight,
        };
        let outlines: Vec<_> = sections.iter().map(|s| outline(s, kind).unwrap()).collect();
        let at: Vec<_> = (0..picked.len()).collect();
        let error = find(body, &picked, &sections, &outlines, &at, v, false).unwrap_err();
        assert!(
            matches!(error, Error::Unsupported(ref message) if message == why),
            "{error:?}"
        );
        let edges: Vec<_> = picked.iter().map(|p| p.edge).collect();
        assert!(matches!(
            chamfer_edges(body, &edges, 1.0, "c"),
            Err(Error::Unsupported(_))
        ));
    }

    #[test]
    fn flat_corner_refuses_mixed_edges() {
        let plate = primitive::block(&Frame::WORLD, Vec3::new(20.0, 20.0, 10.0), "plate").unwrap();
        let corner = Vec3::new(10.0, 10.0, 10.0);
        let at = Frame::new(corner, Vec3::Z, Vec3::X).unwrap();
        let boss = primitive::block(&at, Vec3::new(10.0, 10.0, 10.0), "boss").unwrap();
        let body = boolean::union(&plate, &boss).unwrap();
        refuse_corner(
            &body,
            corner,
            "chamfers meeting at a corner whose edges are convex and concave",
        );
    }

    #[test]
    fn flat_corner_refuses_tangential_faces() {
        // The tetrahedron's base is split by a coplanar edge leaving the origin.
        let points = [
            Vec3::ZERO,
            Vec3::X,
            Vec3::Y,
            Vec3::Z,
            (Vec3::X + Vec3::Y) * 0.5,
        ];
        let points = points.map(|p| p * 10.0);
        let triangles = [
            [0, 4, 1],
            [0, 2, 4],
            [0, 1, 3],
            [0, 3, 2],
            [1, 4, 3],
            [4, 2, 3],
        ];
        let body = mesh::solid(&points, &triangles).unwrap();
        refuse_corner(
            &body,
            Vec3::ZERO,
            "chamfers meeting at a corner where faces meet tangentially",
        );
    }

    #[test]
    fn flat_corner_refuses_a_concave_corner_of_four_edges() {
        // A square pyramid pit: four concave edges meet at its bottom.
        let block = primitive::block(&Frame::WORLD, Vec3::new(20.0, 20.0, 10.0), "block").unwrap();
        let points = [
            Vec3::new(10.0, 10.0, 5.0),
            Vec3::new(3.0, 3.0, 12.0),
            Vec3::new(17.0, 3.0, 12.0),
            Vec3::new(17.0, 17.0, 12.0),
            Vec3::new(3.0, 17.0, 12.0),
        ];
        let triangles = [
            [1, 2, 3],
            [1, 3, 4],
            [0, 2, 1],
            [0, 3, 2],
            [0, 4, 3],
            [0, 1, 4],
        ];
        let pyramid = mesh::solid(&points, &triangles).unwrap();
        let body = boolean::difference(&block, &pyramid).unwrap();
        refuse_corner(
            &body,
            points[0],
            "chamfers meeting at a concave corner of more than three edges",
        );
    }
}
