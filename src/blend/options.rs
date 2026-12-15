//! Selections, sizes and settings for edge blends.

use super::{CHAIN_ANGLE, EdgeName, Kind, Pairs, Picked, Skip, rolling, shaped, twins};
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
    /// Select by pairs of face names.
    Names(&'a [EdgeName<'a>]),
    /// Select the edges themselves.
    Ids(&'a [EdgeId]),
    /// Ids with the face a two-distance or angled chamfer is measured from.
    /// The face must lie beside each edge or its chain, or be the rest of one of the
    /// edge's own faces, on one surface with it across a split at an end of the edge.
    OnFace(&'a [EdgeId], FaceId),
}

/// The size of a fillet. For a section blend the constant is its setback or G2 offset.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub enum Radius<'a> {
    /// Use one size along all selected edges.
    Constant(f64),
    /// The chain of one edge, starting at the end nearest `from`, as in
    /// [`super::fillet_variable`]. A closed chain needs equal radii.
    Variable {
        from: Point3,
        r_from: f64,
        r_to: f64,
    },
    /// One radius per edge, as in [`super::fillet_radii`]. Each name must pick one edge.
    PerEdge(&'a [f64]),
    /// One setback per edge. [`super::fillet_setback`] builds equal setbacks.
    Setback { radius: f64, setbacks: &'a [f64] },
}

/// The first distance is on [`EdgeName::a`] or the face in [`Edges::OnFace`].
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub enum ChamferSize {
    /// Set back the same distance on both faces.
    Distance(f64),
    /// Set back the first distance on the first face and the second on the other.
    Two(f64, f64),
    /// The angle in radians, as in [`super::chamfer_distance_angle`]. On constant sections
    /// the nearest pick along the chain sets the second distance, the lower edge id breaking
    /// ties. Unequal distances require convex edges and a convex corner where groups meet.
    DistanceAngle { distance: f64, angle: f64 },
}

macro_rules! setting {
    ($(#[$doc:meta])* $name:ident { $($variants:tt)* }) => {
        $(#[$doc])*
        #[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
        #[non_exhaustive]
        pub enum $name { $($variants)* }
    };
}

setting! {
    /// How a round meets an unnamed sharp edge of the opposite convexity.
    RimOther {
        /// The ball touches the edge at full radius.
        #[default]
        Ride,
        /// Extend the contact face and limit the round to its side of the face beyond, which
        /// must be a plane, cylinder, cone, sphere or torus.
        Extend,
        /// Reduce the radius so the contact follows the edge.
        Shrink,
    }
}

setting! {
    /// How a round meets an unnamed sharp edge of the same convexity.
    RimSame {
        /// Run on at full radius and cut the round by the faces it meets.
        #[default]
        Cut,
        /// Reduce the radius so the contact follows the edge.
        Shrink,
    }
}

setting! {
    /// What to do where the ball cannot ride a rim or shrink to it.
    Fallback {
        /// Run on at full radius and cut the round by the faces it meets.
        #[default]
        Cut,
        /// Refuse the input.
        Refuse,
    }
}

setting! {
    /// How a contact crosses a smooth edge onto a flat face or one curving the other way.
    OntoOther {
        /// Roll onto the face without a crease.
        #[default]
        Roll,
    }
}

setting! {
    /// How a contact crosses a smooth edge onto a face curving the same way.
    OntoSame {
        /// Keep the radius and trim the round against the face along a crease.
        #[default]
        Trim,
        /// Roll onto the face, refusing a ball larger than its radius of curvature.
        Roll,
    }
}

setting! {
    /// Which round goes first at a vertex where one selected edge differs in convexity.
    Order {
        /// Round the odd edge first.
        #[default]
        OddFirst,
        /// Round the odd edge last.
        OddLast,
    }
}

setting! {
    /// How a round ends at a vertex with one selected edge.
    FilletEnd {
        /// Run on and cut the round by the end face.
        #[default]
        Cap,
        /// Close the end with a vertex blend.
        Blend,
    }
}

setting! {
    /// How the radius varies with the fraction `t` of the chain's length from the starting end.
    Law {
        /// Interpolate the two radii linearly in `t`.
        #[default]
        Linear,
        /// Interpolate the two radii at `3t² − 2t³`, with zero slope at both ends.
        Cubic,
    }
}

setting! {
    /// How three or more chamfers meet at a corner.
    Corner {
        /// Accept either a point or a flat.
        #[default]
        Either,
        /// Run the bevel planes on to the point where they meet.
        Point,
        /// Cut three bevels by the plane through the three crossings of their contact lines.
        Flat,
    }
}

setting! {
    /// How a chamfer distance or conic setback is measured in the plane square to the edge.
    Measure {
        /// Take the straight distance from the edge to the contact.
        #[default]
        Straight,
        /// Follow the face from the edge to the contact.
        AlongFace,
    }
}

/// The section across a fillet. Of the other fillet settings, a section that is not circular
/// takes only [`RimOther::Extend`], which no ball is needed to define.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum FilletSection {
    /// The round has a circular section.
    Circular,
    /// As in [`super::fillet_conic`], with the measure of the setback.
    Conic { rho: f64, measure: Measure },
    /// As in [`super::fillet_g2`].
    CurvatureContinuous { center: f64 },
    /// As in [`super::fillet_section`].
    Given { ctrl: Vec<Vec2>, weights: Vec<f64> },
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
#[derive(Clone, Debug, PartialEq)]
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
    /// The edges selected, before following their chains.
    pub(super) fn selected(self, body: &Brep) -> Result<Vec<Picked>> {
        let ids = match self {
            Self::Names(pairs) => return super::named(body, pairs, &Skip::default(), true),
            Self::Ids(ids) | Self::OnFace(ids, _) => ids,
        };
        let pick = |(i, &edge): (usize, &EdgeId)| {
            let uses = if edge.index() < body.edge_ids().count() {
                body.edge_uses(edge)
            } else {
                &[]
            };
            let &[a, b] = uses else {
                return invalid("a blended edge must lie between two faces");
            };
            let faces = [body.coedge_face(a), body.coedge_face(b)];
            if faces[0] == faces[1] {
                return invalid("a blended edge must lie between two faces");
            }
            Ok(Picked {
                edge,
                faces,
                coedges: [a, b],
                pairs: [i].into(),
            })
        };
        ids.iter().enumerate().map(pick).collect()
    }
}

fn positive(d: f64) -> bool {
    d.is_finite() && d > tol::LINEAR
}

fn check_angle(angle: f64) -> Result<()> {
    if !(0.0..=PI / 18.0).contains(&angle) {
        return invalid("chain_angle must be between 0 and 10 degrees");
    }
    Ok(())
}

fn check_radius(radius: Radius) -> Result<()> {
    let fits = match radius {
        Radius::Constant(r) => positive(r),
        Radius::Variable { from, r_from, r_to } => {
            if !from.is_finite() {
                return invalid("a variable fillet starts nearest a finite point");
            }
            positive(r_from) && positive(r_to)
        }
        Radius::PerEdge([]) | Radius::Setback { setbacks: [], .. } => {
            return invalid("a fillet needs one size per edge");
        }
        Radius::PerEdge(radii) => radii.iter().copied().all(positive),
        Radius::Setback { radius, setbacks } => {
            if setbacks.iter().any(|&s| !s.is_finite() || s <= radius) {
                return invalid("a corner must be set back further than its radius");
            }
            positive(radius)
        }
    };
    if !fits {
        return invalid("a blend's size must be positive");
    }
    Ok(())
}

fn check_section(section: &FilletSection) -> Result<()> {
    match section {
        FilletSection::Conic { rho, .. } if !(*rho > 0. && *rho < 1.) => {
            invalid("a conic's rho lies between 0 and 1")
        }
        FilletSection::CurvatureContinuous { center } if !positive(*center) => {
            invalid("a G2 fillet's center radius must be positive")
        }
        // Control points are in units of the setback, which `check_radius` has checked.
        FilletSection::Given { ctrl, weights } => shaped::given_section(1.0, ctrl, weights),
        _ => Ok(()),
    }
}

fn check_keep(body: &Brep, picked: &[Picked], keep: &[Point3]) -> Result<()> {
    for &point in keep {
        let free = |(f, d)| d <= tol::LINEAR && !picked.iter().any(|pk| pk.faces.contains(&f));
        if !point.is_finite() || !crate::measure::face_at(body, point).is_some_and(free) {
            return invalid("keep needs a point on a face without a selected edge");
        }
    }
    Ok(())
}

pub(super) fn fillet_in(
    ctx: &Ctx,
    body: &Brep,
    edges: Edges,
    radius: Radius,
    options: &FilletOptions,
    feature: &str,
) -> Result<Brep> {
    use FilletSection::*;
    use Radius::*;
    let chain_angle = options.chain_angle;
    check_angle(chain_angle)?;
    check_radius(radius)?;
    check_section(&options.section)?;
    if let Edges::OnFace(..) = edges {
        return invalid("a fillet takes no first face");
    }
    // What the build takes goes back to its default, so `check_settings` finds only the rest.
    let mut unbuilt = options.clone();
    let rim = options.rim_other;
    match (radius, &options.section) {
        (Constant(_), Circular) => unbuilt.chain_angle = CHAIN_ANGLE,
        (Constant(_), _) => unbuilt.section = Circular,
        _ => {}
    }
    if rim == RimOther::Extend {
        unbuilt.rim_other = RimOther::Ride;
    }
    let picked = match (radius, &options.section) {
        // The build picks these edges itself, so pick them here only if a setting stops it.
        (Constant(_), Circular) if unbuilt.check_settings().is_ok() => Vec::new(),
        _ => edges.selected(body)?,
    };
    let ids: Vec<EdgeId> = picked.iter().map(|pk| pk.edge).collect();
    let one_each = |sizes: &[f64]| {
        // A name that picks several edges, or an edge two names pick, leaves its size in doubt.
        let paired = (0..).zip(&picked).all(|(i, pk)| pk.pairs == [i].into());
        if sizes.len() != ids.len() || !paired {
            return invalid("a fillet needs one size per edge");
        }
        Ok(())
    };
    let with = |ids: &[EdgeId], radii: &[f64]| -> Vec<_> {
        ids.iter().copied().zip(radii.iter().copied()).collect()
    };
    match radius {
        Constant(_) => {}
        Variable { r_from, r_to, .. } => {
            if ids.len() != 1 {
                return invalid("a variable fillet takes one edge");
            }
            let chain = super::run_on(body, picked.clone(), chain_angle);
            if (r_from - r_to).abs() > tol::LINEAR && rolling::closed(body, &chain) {
                return invalid("a variable fillet on a closed chain needs equal radii");
            }
        }
        PerEdge(radii) => {
            one_each(radii)?;
            shaped::check_radii(body, &with(&ids, radii))?;
        }
        Setback { setbacks, .. } => {
            one_each(setbacks)?;
            shaped::setback_corner(body, &ids, setbacks)?;
        }
    }
    check_keep(body, &picked, &options.keep)?;
    unbuilt.check_settings()?;
    if let (Constant(r), Circular) = (radius, &options.section) {
        return match edges {
            Edges::Names(pairs) => {
                super::fillet_named_in(ctx, body, Pairs(pairs, chain_angle, rim), r, feature)
            }
            Edges::Ids(ids) | Edges::OnFace(ids, _) => {
                let kind = Kind::Fillet { radius: r };
                super::blend_edges(ctx, body, ids, chain_angle, rim, kind, feature)
            }
        };
    }
    let build = |body: &Brep, ids: &[EdgeId]| match (radius, &options.section) {
        (Constant(_), Conic { measure, .. }) if *measure != Measure::Straight => {
            unsupported("measure")
        }
        (Constant(r), Conic { rho, .. }) => {
            shaped::fillet_conic_in(ctx, body, ids, r, *rho, feature)
        }
        (Constant(r), CurvatureContinuous { center }) => {
            shaped::fillet_g2_in(ctx, body, ids, r, *center, feature)
        }
        (Constant(r), Given { ctrl, weights }) => {
            shaped::fillet_section_in(ctx, body, ids, r, ctrl, weights, feature)
        }
        (Constant(_), Circular) => unreachable!("built above"),
        (Variable { from, r_from, r_to }, _) => {
            shaped::fillet_variable_in(ctx, body, ids[0], from, r_from, r_to, feature)
        }
        (PerEdge(radii), _) => shaped::fillet_radii_in(ctx, body, &with(ids, radii), feature),
        (Setback { radius, setbacks }, _) => {
            if setbacks.iter().any(|&s| s != setbacks[0]) {
                return Err(Error::Unsupported("unequal setbacks".into()));
            }
            shaped::fillet_setback_in(ctx, body, ids, radius, setbacks[0], feature)
        }
    };
    if rim != RimOther::Extend {
        return build(body, &ids);
    }
    // Each edge of the chains with the reach of its own blend: a section's setback along its
    // faces, a round's radius, the larger where it varies.
    let chain = super::run_on(body, picked.clone(), chain_angle);
    let size = |pk: &Picked| match radius {
        Constant(d) => Kind::Chamfer { setback: [d; 2] },
        Variable { r_from, r_to, .. } => Kind::Fillet {
            radius: r_from.max(r_to),
        },
        PerEdge(radii) => Kind::Fillet {
            radius: pk.pairs.first().map_or(radii[0], |&i| radii[i]),
        },
        Setback { radius, .. } => Kind::Fillet { radius },
    };
    let sized: Vec<(&Picked, Kind)> = chain.iter().map(|pk| (pk, size(pk))).collect();
    let (rims, left) = super::rims_passed(body, &sized);
    // These builders roll no ball on a face's own surface run on, as the plain round's do.
    if left {
        return Err(Error::Unsupported(
            "blend setting rim_other: extend past a rim that no pad runs its face on past, with \
             a size or section of its own"
                .into(),
        ));
    }
    if rims.is_empty() {
        return build(body, &ids);
    }
    let reach = sized.iter().fold(0.0f64, |most, (_, kind)| match *kind {
        Kind::Fillet { radius } => most.max(radius),
        Kind::Chamfer { setback } => most.max(setback[0]),
    });
    super::blend_extended(ctx, body, &rims, &sized, reach, feature, |padded| {
        let carried: Option<Vec<EdgeId>> = ids
            .iter()
            .map(|&e| super::carried(body, e, padded))
            .collect();
        match carried {
            Some(ids) => build(padded, &ids),
            None => Err(Error::Unsupported(
                "blend setting rim_other: extend, where a picked edge ends on the rim".into(),
            )),
        }
    })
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
    let chain_angle = options.chain_angle;
    check_angle(chain_angle)?;
    match size {
        DistanceAngle { angle, .. } if !(angle > tol::ANGULAR && angle < PI - tol::ANGULAR) => {
            return invalid("a chamfer's angle must lie strictly between 0 and a half turn");
        }
        Distance(d) | DistanceAngle { distance: d, .. } if positive(d) => {}
        Two(a, b) if positive(a) && positive(b) => {}
        _ => return invalid("a blend's size must be positive"),
    }
    let unbuilt = options.clone().chain_angle(CHAIN_ANGLE);
    let apart = match (edges, size) {
        (Edges::OnFace(..), Distance(_)) => {
            return invalid("a symmetric chamfer takes no first face");
        }
        (Edges::Ids(_), Two(..) | DistanceAngle { .. }) => {
            return invalid("an asymmetric chamfer needs a first face");
        }
        (Edges::OnFace([], _), _) | (Edges::Names([]), DistanceAngle { .. }) => {
            return invalid("no edges to chamfer");
        }
        (Edges::OnFace(ids, first), _) => Some(super::on_face(
            body,
            ids,
            first,
            chain_angle,
            "the first face must lie beside the chamfer's chain",
        )?),
        _ => {
            // Otherwise the build picks the edges itself unless a setting stops it.
            if unbuilt != ChamferOptions::default() {
                edges.selected(body)?;
            }
            None
        }
    };
    unbuilt.check_settings()?;
    if let Some(apart) = apart {
        return super::chamfer_apart(ctx, body, apart, size, chain_angle, feature);
    }
    match (edges, size) {
        (Edges::Names(pairs), Distance(d)) => super::chamfer_named_in(
            ctx,
            body,
            Pairs(pairs, chain_angle, RimOther::Ride),
            d,
            feature,
        ),
        (Edges::Names(pairs), Two(a, b)) => super::chamfer_two_named_in(
            ctx,
            body,
            Pairs(pairs, chain_angle, RimOther::Ride),
            a,
            b,
            feature,
        ),
        (Edges::Names(pairs), DistanceAngle { distance, angle }) => super::angled(
            ctx,
            body,
            Pairs(pairs, chain_angle, RimOther::Ride),
            &Skip::default(),
            distance,
            angle,
            feature,
        ),
        (Edges::Ids(ids), Distance(d)) => {
            let kind = Kind::Chamfer { setback: [d; 2] };
            super::blend_edges(ctx, body, ids, chain_angle, RimOther::Ride, kind, feature)
        }
        _ => invalid("an asymmetric chamfer needs a first face"),
    }
}
