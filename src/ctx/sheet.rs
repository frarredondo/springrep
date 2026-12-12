//! The functions of [`crate::sheet`], with a [`Ctx`] first, each marking its context done when it
//! returns.
//!
//! Thickening reports [`Stage::Offsetting`](super::Stage::Offsetting) and polls as it goes,
//! within the booleans it runs. The other functions poll before they start.

pub use crate::sheet::twins::*;

use crate::{
    Result,
    ctx::Ctx,
    sew::Span,
    topo::{Brep, FaceId},
};

/// [`crate::sheet::from_faces`], under `ctx`.
pub fn from_faces(ctx: &Ctx, s: &Brep, faces: &[FaceId]) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::sheet::from_faces(s, faces))
}

/// [`crate::sheet::from_faces_of`], under `ctx`.
pub fn from_faces_of(ctx: &Ctx, faces: &[(&Brep, FaceId)], tolerance: Option<f64>) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::sheet::from_faces_of(faces, tolerance))
}

/// [`crate::sheet::flipped`], under `ctx`.
pub fn flipped(ctx: &Ctx, sheet: &Brep) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::sheet::flipped(sheet))
}

/// [`crate::sheet::fill`], under `ctx`.
pub fn fill(ctx: &Ctx, boundary: &[Span], feature: &str) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::sheet::fill(boundary, feature))
}
