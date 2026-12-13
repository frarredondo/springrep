//! Selections, sizes and settings for edge blends.

use super::{CHAIN_ANGLE, EdgeName, Kind, Picked, fitted, rolling, shaped, twins};
use crate::{
    Error, Result,
    ctx::Ctx,
    error::invalid,
    math::{Point3, Vec2},
    tol,
    topo::{Brep, EdgeId, FaceId},
};
use std::f64::consts::PI;

/// The edges to blend, by name or by id.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub enum Edges<'a> {
    Names(&'a [EdgeName<'a>]),
    Ids(&'a [EdgeId]),
    /// Ids with the face a two-distance or angled chamfer is measured from.
    OnFace(&'a [EdgeId], FaceId),
}

/// The size of a fillet. For a section blend the constant is its setback or G2 offset.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub enum Radius<'a> {
    Constant(f64),
    /// One edge, starting at the end nearest `from`, as in [`super::fillet_variable`].
    Variable {
        from: Point3,
        r_from: f64,
        r_to: f64,
    },
    /// One radius per edge, as in [`super::fillet_radii`].
    PerEdge(&'a [f64]),
    /// One setback per edge. [`super::fillet_setback`] builds equal setbacks.
    Setback {
        radius: f64,
        setbacks: &'a [f64],
    },
}

/// The first distance is on [`EdgeName::a`] or the face in [`Edges::OnFace`].
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub enum ChamferSize {
    Distance(f64),
    Two(f64, f64),
    /// The angle in radians, as in [`super::chamfer_distance_angle`].
    DistanceAngle {
        distance: f64,
        angle: f64,
    },
}

macro_rules! setting {
    ($name:ident, $default:ident $(, $value:ident)*) => {
        #[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
        #[non_exhaustive]
        pub enum $name { #[default] $default, $($value),* }
    };
}

setting!(RimOther, Ride, Extend, Shrink);
setting!(RimSame, Cut, Shrink);
setting!(Fallback, Cut, Refuse);
setting!(OntoOther, Roll);
setting!(OntoSame, Trim, Roll);
setting!(Order, OddFirst, OddLast);
setting!(FilletEnd, Cap, Blend);
setting!(Law, Linear, Cubic);
setting!(Corner, Either, Point, Flat);
setting!(Measure, Straight, AlongFace);

/// The section across a fillet. Only a circular section takes the other fillet settings.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum FilletSection {
    Circular,
    /// As in [`super::fillet_conic`], with the measure of the setback.
    Conic {
        rho: f64,
        measure: Measure,
    },
    /// As in [`super::fillet_g2`].
    CurvatureContinuous {
        center: f64,
    },
    /// As in [`super::fillet_section`].
    Given {
        ctrl: Vec<Vec2>,
        weights: Vec<f64>,
    },
}

/// Settings for [`fillet_with`]. Defaults give [`super::fillet`].
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct FilletOptions {
    /// Maximum turn along a chain, in radians, from 0 to π/18.
    pub chain_angle: f64,
    pub section: FilletSection,
    /// Contact reaching a sharp edge of opposite convexity.
    pub rim_other: RimOther,
    /// Contact reaching a sharp edge of matching convexity.
    pub rim_same: RimSame,
    /// Where the ball cannot ride the rim or shrink to it.
    pub fallback: Fallback,
    /// Contacts crossing a smooth edge onto a face curving the other way or flat.
    pub onto_other: OntoOther,
    /// Contacts crossing onto a face curving the same way.
    pub onto_same: OntoSame,
    /// Which round goes first at a corner of mixed convexity.
    pub order: Order,
    /// How a single round ends at a vertex.
    pub end: FilletEnd,
    /// A point on each face of a feature to put back after rounding.
    pub keep: Vec<Point3>,
    /// How a variable radius changes with length.
    pub law: Law,
}

impl Default for FilletOptions {
    fn default() -> Self {
        Self {
            chain_angle: CHAIN_ANGLE,
            section: FilletSection::Circular,
            rim_other: RimOther::Ride,
            rim_same: RimSame::Cut,
            fallback: Fallback::Cut,
            onto_other: OntoOther::Roll,
            onto_same: OntoSame::Trim,
            order: Order::OddFirst,
            end: FilletEnd::Cap,
            keep: Vec::new(),
            law: Law::Linear,
        }
    }
}

/// Settings for [`chamfer_with`]. Defaults give [`super::chamfer`].
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct ChamferOptions {
    /// Maximum turn along a chain, in radians, from 0 to π/18.
    pub chain_angle: f64,
    /// How three or more bevels meet.
    pub corner: Corner,
    /// How distances are measured on a curved face.
    pub measure: Measure,
}

impl Default for ChamferOptions {
    fn default() -> Self {
        Self {
            chain_angle: CHAIN_ANGLE,
            corner: Corner::Either,
            measure: Measure::Straight,
        }
    }
}

fn unsupported<T>(setting: &str) -> Result<T> {
    Err(Error::Unsupported(format!("blend setting {setting}")))
}

macro_rules! builders {
    ($($field:ident: $ty:ty),+ $(,)?) => {
        $(
            #[must_use]
            pub fn $field(self, $field: $ty) -> Self {
                Self { $field, ..self }
            }
        )+

        fn check_settings(&self) -> Result<()> {
            let defaults = Self::default();
            $(
                if self.$field != defaults.$field {
                    return unsupported(stringify!($field));
                }
            )+
            Ok(())
        }
    };
}

impl FilletOptions {
    builders! {
        chain_angle: f64, rim_other: RimOther, rim_same: RimSame, fallback: Fallback,
        onto_other: OntoOther, onto_same: OntoSame, order: Order, end: FilletEnd,
        keep: Vec<Point3>, law: Law, section: FilletSection,
    }
}

impl ChamferOptions {
    builders! { chain_angle: f64, corner: Corner, measure: Measure }
}

/// Round the selected edges with the given settings. Unbuilt settings return
/// [`Error::Unsupported`] naming the setting.
pub fn fillet_with(
    body: &Brep,
    edges: Edges,
    radius: Radius,
    options: &FilletOptions,
    feature: &str,
) -> Result<Brep> {
    twins::fillet_with(&Ctx::NONE, body, edges, radius, options, feature)
}

/// Bevel the selected edges with the given settings. Unbuilt settings return
/// [`Error::Unsupported`] naming the setting.
pub fn chamfer_with(
    body: &Brep,
    edges: Edges,
    size: ChamferSize,
    options: &ChamferOptions,
    feature: &str,
) -> Result<Brep> {
    twins::chamfer_with(&Ctx::NONE, body, edges, size, options, feature)
}

impl Edges<'_> {
    fn selected(self, body: &Brep) -> Result<Vec<Picked>> {
        match self {
            Self::Names(pairs) => super::pick(body, pairs, &[], true),
            Self::Ids(ids) => ids
                .iter()
                .map(|&e| rolling::picked_edge(body, e, None))
                .collect(),
            Self::OnFace(..) => invalid("a first face is for an asymmetric chamfer"),
        }
    }
}

fn check_angle(angle: f64) -> Result<()> {
    if !(0.0..=PI / 18.0).contains(&angle) {
        return invalid("chain_angle must be between 0 and 10 degrees");
    }
    Ok(())
}

fn positive(d: f64) -> bool {
    d.is_finite() && d > tol::LINEAR
}

pub(super) fn fillet_in(
    ctx: &Ctx,
    body: &Brep,
    edges: Edges,
    radius: Radius,
    options: &FilletOptions,
    feature: &str,
) -> Result<Brep> {
    use Radius::*;
    check_angle(options.chain_angle)?;
    let size = match radius {
        Constant(r) => r,
        Variable { from, r_from, r_to } => {
            if !from.is_finite() || !positive(r_to) {
                return invalid("a variable fillet needs a finite point and positive radii");
            }
            r_from
        }
        PerEdge(rs) => {
            if !rs.iter().copied().all(positive) {
                return invalid("a fillet's radii must be positive");
            }
            *rs.first()
                .ok_or_else(|| Error::InvalidInput("no radii".into()))?
        }
        Setback { radius, setbacks } => {
            if setbacks.iter().any(|&s| !s.is_finite() || s <= radius) {
                return invalid("a corner must be set back further than its radius");
            }
            radius
        }
    };
    if !positive(size) {
        return invalid("a blend's size must be positive");
    }
    if let (Variable { .. } | PerEdge(_) | Setback { .. }, Edges::Names(_)) = (radius, edges) {
        return Err(Error::Unsupported(
            "a radius that varies, on edges given by name".into(),
        ));
    }
    match &options.section {
        FilletSection::Conic { rho, .. } if !(*rho > 0. && *rho < 1.) => {
            return invalid("a conic's rho lies between 0 and 1");
        }
        FilletSection::CurvatureContinuous { center } if !positive(*center) => {
            return invalid("a G2 fillet's center radius must be positive");
        }
        FilletSection::Given { ctrl, weights } => shaped::given_section(size, ctrl, weights)?,
        _ => {}
    }
    if options.section == FilletSection::Circular && !options.keep.is_empty() {
        let picked = edges.selected(body)?;
        for &point in &options.keep {
            if !point.is_finite()
                || !crate::measure::face_at(body, point).is_some_and(|(f, d)| {
                    d <= tol::LINEAR && !picked.iter().any(|pk| pk.faces.contains(&f))
                })
            {
                return invalid("keep needs a point on a face without a selected edge");
            }
        }
    }
    if options.section == FilletSection::Circular && options.fallback == Fallback::Refuse {
        for (i, pk) in edges.selected(body)?.iter().enumerate() {
            let r = match radius {
                PerEdge(rs) => *rs
                    .get(i)
                    .ok_or_else(|| Error::InvalidInput("missing radius".into()))?,
                _ => size,
            };
            check_fallback(ctx, body, pk, r, options)?;
        }
    }
    options.check_settings()?;
    if let Constant(r) = radius {
        return match edges {
            Edges::Names(names) => super::fillet_named_in(ctx, body, names, r, feature),
            Edges::Ids(ids) => super::fillet_edges_in(ctx, body, ids, r, feature),
            Edges::OnFace(..) => invalid("a fillet takes no first face"),
        };
    }
    let Edges::Ids(ids) = edges else {
        return invalid("a fillet takes no first face");
    };
    match radius {
        Variable { from, r_from, r_to } => {
            let &[e] = ids else {
                return invalid("a variable fillet takes one edge");
            };
            shaped::fillet_variable_in(ctx, body, e, from, r_from, r_to, feature)
        }
        PerEdge(rs) if ids.len() == rs.len() => {
            let pairs: Vec<_> = ids.iter().copied().zip(rs.iter().copied()).collect();
            shaped::fillet_radii_in(ctx, body, &pairs, feature)
        }
        Setback { radius, setbacks } if ids.len() == setbacks.len() => {
            let Some(&s) = setbacks.first() else {
                return invalid("no setbacks");
            };
            if setbacks.iter().any(|&d| d != s) {
                return unsupported("unequal setbacks");
            }
            shaped::fillet_setback_in(ctx, body, ids, radius, s, feature)
        }
        _ => invalid("a fillet needs one size per edge"),
    }
}

// Only a failed ride calls for the cut that `refuse` forbids. A valid request for a
// setting we cannot build still gets the setting's own refusal.
fn check_fallback(
    ctx: &Ctx,
    body: &Brep,
    pk: &Picked,
    radius: f64,
    options: &FilletOptions,
) -> Result<()> {
    if let Some(why) = super::edge_too_tight(body, pk.edge, radius) {
        return invalid(why);
    }
    match fitted(body, pk, Kind::Fillet { radius }, &[]) {
        Err(e @ Error::InvalidInput(_)) => return Err(e),
        Ok(Err(Error::Unsupported(_))) | Err(Error::Unsupported(_))
            if options.rim_other != RimOther::Extend => {}
        _ => return Ok(()),
    }
    let shape = rolling::Shape::Ball {
        radius,
        fallback: options.fallback,
    };
    match rolling::swept(
        ctx,
        body,
        std::slice::from_ref(pk),
        shape,
        None,
        &[Default::default()],
        &[],
    ) {
        Err(e @ (Error::Canceled | Error::InvalidInput(_))) => Err(e),
        _ => Ok(()),
    }
}

pub(super) fn chamfer_in(
    ctx: &Ctx,
    body: &Brep,
    edges: Edges,
    size: ChamferSize,
    options: &ChamferOptions,
    feature: &str,
) -> Result<Brep> {
    use ChamferSize::*;
    check_angle(options.chain_angle)?;
    match size {
        DistanceAngle { angle, .. } if !(angle > tol::ANGULAR && angle < PI - tol::ANGULAR) => {
            return invalid("a chamfer's angle must lie strictly between 0 and a half turn");
        }
        Distance(d) | DistanceAngle { distance: d, .. } if positive(d) => {}
        Two(a, b) if positive(a) && positive(b) => {}
        _ => return invalid("a blend's size must be positive"),
    }
    options.check_settings()?;
    match (edges, size) {
        (Edges::Names(pairs), Distance(d)) => super::chamfer_named_in(ctx, body, pairs, d, feature),
        (Edges::Ids(ids), Distance(d)) => super::chamfer_edges_in(ctx, body, ids, d, feature),
        (Edges::Names(pairs), Two(a, b)) => {
            super::chamfer_two_named_in(ctx, body, pairs, a, b, feature)
        }
        (Edges::OnFace([e], first), Two(a, b)) => {
            super::chamfer_two_edges_in(ctx, body, *e, first, a, b, feature)
        }
        (Edges::OnFace([e], first), DistanceAngle { distance, angle }) => {
            super::chamfer_distance_angle_in(ctx, body, *e, first, distance, angle, feature)
        }
        (Edges::OnFace(..), Distance(_)) => invalid("a symmetric chamfer takes no first face"),
        (Edges::Ids(_), _) => invalid("an asymmetric chamfer needs a first face"),
        (Edges::OnFace([], _), _) => invalid("no edges to chamfer"),
        (Edges::Names(_), _) => Err(Error::Unsupported(
            "a distance and angle on edges given by name".into(),
        )),
        (Edges::OnFace(..), _) => unsupported("an asymmetric chamfer on several edges"),
    }
}
