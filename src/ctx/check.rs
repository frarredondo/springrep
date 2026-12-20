//! The functions of [`crate::check`], with a [`Ctx`] first. Each polls as it goes and marks its
//! context done when it returns.

use crate::{
    Result,
    check::{Issue, SelfCrossing},
    ctx::Ctx,
    topo::Brep,
};

/// [`crate::check::check`], under `ctx`.
pub fn check(ctx: &Ctx, b: &Brep) -> Result<Vec<Issue>> {
    ctx.poll()?;
    ctx.finish(crate::check::check_in(ctx, b))
}

/// [`crate::check::self_crossings`], under `ctx`.
pub fn self_crossings(ctx: &Ctx, b: &Brep) -> Result<Vec<SelfCrossing>> {
    ctx.poll()?;
    ctx.finish(crate::check::self_crossings_in(ctx, b))
}

/// [`crate::check::check_each`], under `ctx`.
pub fn check_each(ctx: &Ctx, b: &Brep) -> Result<Vec<Issue>> {
    ctx.poll()?;
    ctx.finish(crate::check::check_each_in(ctx, b))
}

/// [`crate::check::check_sheet`], under `ctx`.
pub fn check_sheet(ctx: &Ctx, b: &Brep) -> Result<Vec<Issue>> {
    ctx.poll()?;
    ctx.finish(crate::check::check_sheet_in(ctx, b))
}
