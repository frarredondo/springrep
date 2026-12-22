//! Sheets: open shells of faces with no solid behind them (doc/design.md, "Sheets"). A sheet is
//! made from faces of a solid or from a surface given with its loops, turned to face the other way,
//! checked by [`crate::check::check_sheet`] and offset, or thickened into a solid.

mod copy;
mod fill;
mod lofted;
mod near;
mod piece;
mod slab;
mod swept;
mod thicken;

pub use copy::{flipped, from_faces, from_faces_of};
pub use fill::fill;
pub use lofted::loft;
pub use piece::from_piece;
pub use swept::{along_curve, extrude, revolve};
pub(crate) use thicken::thicken_in;
pub use thicken::{Corners, offset, thicken};

/// The functions of [`crate::ctx::sheet`] that poll as they go.
pub(crate) mod twins {
    pub use super::{piece::twins::*, thicken::twins::*};
}

#[cfg(test)]
mod tests;
