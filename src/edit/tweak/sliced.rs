//! Planes tilted into faces they did not meet, built as the solid less what lies past them.
//!
//! A side drafted until it cuts into a hole beside it trims the hole's wall and is notched by it,
//! which no move that keeps the topology, or only closes faces, makes. Where a face turns inward
//! about its hinge, all of it past its new plane, and the faces round it only shrink to meet it,
//! the moved solid is the solid less the pieces of it past that plane that the face is on. A face
//! round it would have to grow where its own material stands out past the face's old plane beside
//! the edge they share, as a floor's does at the foot of a wall; a piece holding such material is
//! refused. The pieces are found on the solid as given, so faces tilted together cut it alike in
//! any order.

use super::plane_of;
use crate::{
    Error, Result,
    boolean::{self, domain::Where, face_domain},
    hash::HashMap,
    math::{Frame, Vec3},
    measure::{extent, face_extent},
    tol,
    topo::{Brep, FaceId},
};

fn unsupported<T>(why: &str) -> Result<T> {
    Err(Error::Unsupported(why.to_string()))
}

fn outward(b: &Brep, f: FaceId, frame: &Frame) -> Vec3 {
    if b.face(f).reversed {
        -frame.z
    } else {
        frame.z
    }
}

/// The faces of `piece`, cut from `b`, that lie in the plane of the planar face `f` of `b` and
/// face as it does, and whether each is part of `f`.
fn in_plane_of(b: &Brep, f: FaceId, piece: &Brep) -> Vec<(FaceId, bool)> {
    let Some(old) = plane_of(&b.face(f).surface) else {
        return Vec::new();
    };
    let (n, level) = (outward(b, f, &old), old.origin);
    let dom = face_domain(b, f);
    piece
        .face_ids()
        .filter_map(|g| {
            let fr = plane_of(&piece.face(g).surface)?;
            let same = outward(piece, g, &fr).dist(n) <= tol::ANGULAR
                && (fr.origin - level).dot(n).abs() <= tol::LINEAR;
            let uv = same.then(|| face_domain(piece, g).interior_point())??;
            let p = piece.face(g).surface.eval(uv.x, uv.y);
            Some((g, matches!(dom.locate(p), Where::Inside(_))))
        })
        .collect()
}

/// `b` with its planar faces `moved` tilted onto their new planes, where the pieces past those
/// planes that they are on make the difference; an error where a face does not turn inward
/// throughout, or where more than those pieces would change.
pub(super) fn sliced(b: &Brep, moved: &HashMap<FaceId, Frame>) -> Result<Brep> {
    let mut out = b.clone();
    for f in b.face_ids() {
        let Some(new) = moved.get(&f) else { continue };
        let Some(old) = plane_of(&b.face(f).surface) else {
            return unsupported("slicing by a face that is not a plane");
        };
        let z = outward(b, f, new);
        let (least, most) = face_extent(b, f, z);
        let level = z.dot(new.origin);
        if least < level - tol::LINEAR {
            return unsupported("slicing by a face that does not turn inward throughout");
        }
        if most <= level + tol::LINEAR {
            continue;
        }
        let mut half = boolean::half_space(b, new.origin, z)?;
        for g in half.face_ids().collect::<Vec<_>>() {
            half.set_face_names(g, b.face(f).names.clone());
        }
        let past = boolean::intersection(b, &half)?;
        let n = outward(b, f, &old);
        let mut cut = Vec::new();
        for s in past.solid_ids() {
            let piece = boolean::solids_of(&past, &[s]);
            let level = in_plane_of(b, f, &piece);
            if !level.iter().any(|&(_, on)| on) {
                continue;
            }
            if level.iter().any(|&(_, on)| !on)
                || extent(&piece, n).1 > n.dot(old.origin) + tol::LINEAR
            {
                return unsupported("slicing where a face beside the moved one would grow");
            }
            cut.push(s);
        }
        if cut.is_empty() {
            return unsupported("slicing by a face with no piece past its new plane");
        }
        out = if cut.len() == past.solid_ids().count() {
            boolean::difference(&out, &half)?
        } else {
            boolean::difference(&out, &boolean::solids_of(&past, &cut))?
        };
    }
    let kept = out.face_ids().any(|g| {
        let Some(uv) = face_domain(&out, g).interior_point() else {
            return false;
        };
        let p = out.face(g).surface.eval(uv.x, uv.y);
        moved.iter().any(|(&f, new)| {
            let z = outward(b, f, new);
            plane_of(&out.face(g).surface)
                .is_some_and(|fr| outward(&out, g, &fr).dist(z) <= tol::ANGULAR)
                && (p - new.origin).dot(z).abs() <= tol::LINEAR
        })
    });
    if !kept {
        return Err(Error::InvalidInput(
            "a face tilted past the whole of the solid".into(),
        ));
    }
    Ok(out)
}

/// The draft of planar faces of `b` about one `neutral` plane by `angle`, `moved` their new
/// planes: [`sliced`], or, where a face runs across the neutral plane and so turns inward on one
/// side of it and outward on the other, each side of that plane drafted on its own and the two
/// joined, as both keep their section there.
pub(super) fn drafted(
    b: &Brep,
    moved: &HashMap<FaceId, Frame>,
    neutral: &Frame,
    angle: f64,
) -> Result<Brep> {
    let level = neutral.z.dot(neutral.origin);
    let across = moved.keys().any(|&f| {
        let (lo, hi) = face_extent(b, f, neutral.z);
        lo < level - 2.0 * tol::LINEAR && hi > level + 2.0 * tol::LINEAR
    });
    if !across {
        return sliced(b, moved);
    }
    let (above, below) = boolean::split(b, neutral.origin, neutral.z)?;
    let mut sides = Vec::new();
    for side in [above, below] {
        let mut faces = Vec::new();
        for f in b.face_ids().filter(|f| moved.contains_key(f)) {
            let on = in_plane_of(b, f, &side);
            faces.extend(on.into_iter().filter(|&(_, on)| on).map(|(g, _)| g));
        }
        faces.sort_unstable();
        faces.dedup();
        sides.push(if faces.is_empty() {
            side
        } else {
            super::draft(&side, &faces, neutral, angle)?
        });
    }
    boolean::union(&sides[0], &sides[1])
}
