//! A sheet thickened into a solid, to its front, its back or both.

use std::collections::BTreeSet;

use super::{
    copy::flipped,
    near::{ON_SHEET, front},
};
use crate::{
    boolean, check,
    ctx::Ctx,
    edit,
    error::{Error, Result, invalid},
    geom::{Curve, Surface},
    math::Vec3,
    pick::{concave_edges, convex_edges},
    tol,
    topo::{Brep, EdgeId, FaceId},
};

/// How a thickened sheet closes the gap its moved faces leave where they part, at a crease its
/// thickened side turns convex at.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Corners {
    /// The moved faces extended until they meet.
    Sharp,
    /// The tube about the crease, and the ball about a corner where such creases meet: the points
    /// within the thickness of the sheet.
    Rounded,
}

/// The solid `sheet` sweeps moving from `back` behind it to `front` in front of it along its
/// faces' normals, each at least zero: the sheet's faces moved `front` along their normals and
/// `back` against them, and walls along the normals at its boundary. Where moved faces part at a
/// crease, `corners` closes the gap. The faces on the sheet and those moved from it keep its faces'
/// names, the walls are `<feature>.side` and the rounds `<feature>.round`.
pub fn thicken(
    sheet: &Brep,
    front: f64,
    back: f64,
    corners: Corners,
    feature: &str,
) -> Result<Brep> {
    twins::thicken(&Ctx::NONE, sheet, front, back, corners, feature)
}

/// The functions of [`crate::ctx::sheet`] that poll as they go: thickening, with a [`Ctx`] first.
pub(crate) mod twins {
    use super::Corners;
    use crate::{
        Result,
        ctx::{Ctx, Stage},
        topo::Brep,
    };

    /// [`crate::sheet::thicken`], under `ctx`. It reports
    /// [`Stage::Offsetting`](crate::ctx::Stage::Offsetting), and runs its booleans under the same
    /// context without progress of their own.
    pub fn thicken(
        ctx: &Ctx,
        sheet: &Brep,
        front: f64,
        back: f64,
        corners: Corners,
        feature: &str,
    ) -> Result<Brep> {
        ctx.poll()?;
        ctx.enter(Stage::Offsetting, None);
        let inner = ctx.clone_without_progress();
        ctx.finish(super::thicken_in(
            &inner, sheet, front, back, corners, feature,
        ))
    }
}

/// [`thicken`] under `ctx`, which its booleans poll; it records no progress.
fn thicken_in(
    ctx: &Ctx,
    sheet: &Brep,
    front: f64,
    back: f64,
    corners: Corners,
    feature: &str,
) -> Result<Brep> {
    if !(front >= 0.0 && back >= 0.0 && (front + back).is_finite()) {
        return invalid("a sheet's thickness on each side must be finite and at least zero");
    }
    if front + back <= tol::LINEAR {
        return invalid("a thickened sheet must be thicker than the tolerance");
    }
    if sheet.face_count() == 0 || sheet.solid_ids().next().is_some() {
        return invalid("only a sheet, faces in no solid, is thickened");
    }
    let issues = check::check_sheet(sheet);
    if !issues.is_empty() {
        let issues: Vec<String> = issues.into_iter().map(|i| i.message).collect();
        return invalid(format!("an invalid sheet: {}", issues.join("; ")));
    }
    let (mut front, mut back) = (front, back);
    for f in sheet.face_ids() {
        let face = sheet.face(f);
        let radius = match &face.surface {
            Surface::Cylinder(c) => c.radius,
            Surface::Torus(t) => t.minor,
            _ => continue,
        };
        let (inward, outward) = if face.reversed {
            (front, &mut back)
        } else {
            (back, &mut front)
        };
        if inward <= radius + tol::LINEAR {
            continue;
        }
        // Past its centre, a tube cut along a parallel or by the axis also sweeps the sector
        // opposite its arc.
        if let Surface::Torus(t) = &face.surface
            && (t.minor > t.major || sheet.edge_ids().any(|e| parallel(sheet, f, e, t.frame.z)))
        {
            return Err(Error::Unsupported(
                "thickening past its tube centre a torus whose tube is cut across".into(),
            ));
        }
        // A whole turn sweeps past the opposite wall as far as an outward thicken by the excess
        // over the diameter. The slab of any other cylinder face is refused past its axis.
        let excess = inward - 2.0 * radius;
        if excess > *outward + tol::LINEAR {
            if sheet.face_count() > 1 {
                return Err(Error::Unsupported(
                    "thickening one of several faces past its tube's opposite wall".into(),
                ));
            }
            *outward = excess;
        }
    }
    // A gap the sheet's tolerances close stays open in the pieces built from its edges.
    let side = |s: &Brep, d| {
        one_side(ctx, s, d, corners, feature).map_err(|e| match e {
            Error::InvalidInput(_) if sheet.has_tolerances() => {
                Error::Unsupported(format!("a sheet with gaps within tolerance: {e}"))
            }
            e => e,
        })
    };
    let mut parts = Vec::new();
    if front > tol::LINEAR {
        parts.push(side(sheet, front)?);
    }
    if back > tol::LINEAR {
        ctx.poll()?;
        parts.push(side(&flipped(sheet)?, back)?);
    }
    let mut out = match &parts[..] {
        [a, b] => boolean::twins::union_in(ctx, a, b)?,
        _ => parts.pop().expect("one side is thicker than the tolerance"),
    };
    for g in out.face_ids().collect::<Vec<_>>() {
        let mut names = BTreeSet::new();
        for n in &out.face(g).names {
            match n.feature.as_str() {
                ON_SHEET => {
                    let i: usize = n.face.parse().expect("a sheet face's index");
                    let f = sheet.face_ids().nth(i).expect("a face of the sheet");
                    names.extend(sheet.face(f).names.iter().cloned());
                }
                _ => {
                    names.insert(n.clone());
                }
            }
        }
        out.set_face_names(g, names);
    }
    Ok(out)
}

/// `sheet` thickened `d` to its front. Rounded, the points within `d` of it on that side. Sharp,
/// the sheet's faces moved `d` out of the solid of the points within `d` of it on its back, whose
/// faces beside the sheet's boundary lie along the sheet's normals there: that solid with them
/// moved, less it.
fn one_side(ctx: &Ctx, sheet: &Brep, d: f64, corners: Corners, feature: &str) -> Result<Brep> {
    match corners {
        Corners::Rounded => front(sheet, d, feature),
        Corners::Sharp if concave_edges(sheet)?.is_empty() && convex_edges(sheet)?.is_empty() => {
            front(sheet, d, feature)
        }
        Corners::Sharp => {
            let behind = front(&flipped(sheet)?, d, feature)?;
            let faces: Vec<FaceId> = behind
                .face_ids()
                .filter(|&g| behind.face(g).names.iter().any(|n| n.feature == ON_SHEET))
                .collect();
            if faces.is_empty() {
                return Err(Error::Unsupported(
                    "a sheet whose faces the solid behind it lost".into(),
                ));
            }
            // A surface with no exact offset is moved onto one fitted over its face's parameters
            // with a margin; where the sharp corner carries the moved face further than that, or
            // past the end of a B-spline surface's domain, the move fails. That is the limit of
            // the fit, not a fault in the sheet, and is refused as unsupported.
            edit::thicken_in(ctx, &behind, &faces, d).map_err(|e| match e {
                Error::InvalidInput(_) | Error::InvalidResult(_) if fitted(sheet) => {
                    Error::Unsupported(format!(
                        "sharp corners of a sheet with a face whose offset is fitted, where its \
                         moved face is not built: {e}"
                    ))
                }
                e => e,
            })
        }
    }
}

/// Whether edge `e` bounds face `f` of `sheet` once, along a circle about `axis`.
fn parallel(sheet: &Brep, f: FaceId, e: EdgeId, axis: Vec3) -> bool {
    let uses = sheet
        .edge_uses(e)
        .iter()
        .filter(|&&c| sheet.coedge_face(c) == f);
    uses.count() == 1
        && matches!(&sheet.edge(e).curve,
            Some(Curve::Circle(c)) if c.frame.z.cross(axis).norm() <= tol::ANGULAR)
}

/// Whether a face of `sheet` lies on a surface with no exact offset of its own kind, whose offset
/// [`edit::thicken`] fits.
fn fitted(sheet: &Brep) -> bool {
    sheet.face_ids().any(|f| {
        matches!(
            edit::tweak::offset_surface(&sheet.face(f).surface, 1.0),
            Err(Error::Unsupported(_))
        )
    })
}
