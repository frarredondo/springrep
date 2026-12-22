//! A sheet of one given piece of a surface.

use crate::{
    Result,
    ctx::Ctx,
    sew::{self, Piece},
    topo::{Brep, FaceName},
};

/// The function of [`crate::ctx::sheet`] that polls as it goes: [`from_piece`], with a [`Ctx`]
/// first.
pub(crate) mod twins {
    use super::*;

    /// [`crate::sheet::from_piece`], under `ctx`. It polls as [`crate::ctx::sew::sew`] does.
    pub fn from_piece(ctx: &Ctx, piece: &Piece, feature: &str) -> Result<Brep> {
        ctx.poll()?;
        ctx.finish(sew::sheet_of(
            ctx,
            piece,
            FaceName::new(feature, piece.name()),
        ))
    }
}

/// A sheet of one face, `piece` itself, named `feature.<piece's name>` and fronting as the piece
/// does (see [`Piece`]). Edges and poles are made as [`crate::sew::sew`] makes them: two boundary
/// lines that lie on each other are one seam, so a surface closed both ways gives a sheet with no
/// boundary. A loop that is open or leaves the surface by more than the linear tolerance is
/// [`crate::Error::InvalidInput`].
pub fn from_piece(piece: &Piece, feature: &str) -> Result<Brep> {
    twins::from_piece(&Ctx::NONE, piece, feature)
}
