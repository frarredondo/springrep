//! Faces of a solid cut where a tool meets them, the solid itself left whole. The faces and the
//! tool are intersected as a boolean's inputs are, and each face is split along the curves that
//! divide it. Every piece is kept, and the solid is sewn back to its own plan, as an imprinted
//! part is.

use std::collections::BTreeSet;

use super::{
    BaseKind, Trim, Work, copy_solids,
    sew::{self, OutFace, PieceGeom, SolidPlan},
    simplify, snap, twins,
};
use crate::{
    Error, Result, check,
    ctx::{Ctx, Stage},
    error::invalid,
    hash::{HashMap, HashSet},
    math::Aabb,
    topo::{Brep, FaceId},
};

/// A solid with some of its faces cut.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct SplitFaces {
    /// The solid, with every piece of each cut face.
    pub body: Brep,
    /// `sources[j]` is the input face that face `j` of `body` is, or is a piece of.
    pub sources: Vec<FaceId>,
}

/// `s` with each of `faces` cut where the faces of `tool`, a sheet or a solid, meet it along a
/// curve. The result is the same solid with more faces: every piece of a cut face lies on its
/// surface and carries its names, and [`SplitFaces::sources`] tells which face it came from. Faces
/// not listed are not cut, even where the tool crosses them, though an edge one shares with a cut
/// face is split where a cut ends on it.
///
/// Only curves that divide a face cut it. A curve that ends inside the face, or that joins two of
/// its boundaries and leaves it in one piece, does nothing. A listed face that the tool misses, or
/// does not divide, is left whole and appears once in the sources. A face closed round an axis is
/// not divided at its seam: a cut across the seam gives the pieces the cut alone bounds.
///
/// Faces of `tool` may meet each other only along edges they share, as those of a checked sheet or
/// solid do: sheets that cross each other are given one after the other. A tool that is no checked
/// sheet is [`Error::InvalidInput`].
///
/// A tool that divides none of the faces is [`Error::InvalidInput`], as is a face of no solid.
pub fn split_faces(s: &Brep, faces: &[FaceId], tool: &Brep) -> Result<SplitFaces> {
    twins::split_faces(&Ctx::NONE, s, faces, tool)
}

pub(super) fn split_faces_in(
    ctx: &Ctx,
    s: &Brep,
    faces: &[FaceId],
    tool: &Brep,
) -> Result<SplitFaces> {
    ctx.poll()?;
    // Where two faces of the tool cross, their cuts would cross with no vertex there. Sheets
    // gathered in one arena can; those of a solid cannot.
    if tool.solid_ids().next().is_none() {
        let issues = check::check_sheet_in(ctx, tool)?;
        if let Some(first) = issues.first() {
            return invalid(format!("the tool is not a sheet: {}", first.message));
        }
    }
    let listed: BTreeSet<FaceId> = faces.iter().copied().collect();
    let mut found = 0;
    let mut body = Brep::new();
    let mut sources = Vec::new();
    let mut cut = false;
    for solid in s.solid_ids() {
        let own: Vec<FaceId> = (s.solid_faces(solid).into_iter())
            .filter(|f| listed.contains(f))
            .collect();
        found += own.len();
        let (one, _, copies, _) = copy_solids(s, &[solid]);
        let mut from: Vec<(FaceId, FaceId)> = copies.iter().map(|(&f, &c)| (c, f)).collect();
        from.sort_unstable();
        let own: Vec<FaceId> = own.iter().map(|f| copies[f]).collect();
        let split = if own.is_empty() {
            None
        } else {
            divided(ctx, &one, &own, tool)?
        };
        match split {
            Some(b) => {
                cut = true;
                sources.extend(b.sources.iter().map(|c| from[c.index()].1));
                body.append(&b.body);
            }
            None => {
                sources.extend(from.iter().map(|&(_, f)| f));
                body.append(&one);
            }
        }
    }
    if found != listed.len() {
        return invalid("a face to split that is no face of a solid");
    }
    if !cut {
        return invalid("the tool divides none of the faces to split");
    }
    Ok(SplitFaces { body, sources })
}

/// The one solid of `s` with `faces` divided by `tool`; `None` where it divides none of them.
fn divided(ctx: &Ctx, s: &Brep, faces: &[FaceId], tool: &Brep) -> Result<Option<SplitFaces>> {
    // Snapping keeps a solid valid; it has no such test for a sheet.
    let snapped = (tool.solid_ids().next().is_some())
        .then(|| snap::snapped(s, tool, snap::Reach::Exact))
        .flatten();
    let mut w = Work::new([s, snapped.as_ref().unwrap_or(tool)]);
    w.ctx = ctx;
    if w.many_pairs() {
        w.find_near();
    }
    w.keep_apart(faces);
    w.meet()?;
    ctx.poll()?;
    w.split_curves()?;
    w.imprint_on_faces();
    w.dedup();
    w.divide(faces)
}

impl Work<'_> {
    /// Takes the first input's faces other than `faces`, and the edges around none of these, out
    /// of every meeting: a face or an edge with an empty box meets nothing.
    fn keep_apart(&mut self, faces: &[FaceId]) {
        let listed: HashSet<usize> = faces.iter().map(|f| self.face_of[0][f.index()]).collect();
        let around: HashSet<usize> = listed.iter().flat_map(|&f| self.face_bases(f)).collect();
        for &fi in self.face_of[0].iter().filter(|f| !listed.contains(f)) {
            self.faces[fi].bbox = Aabb::EMPTY;
        }
        for &bi in self.edge_base[0].iter().filter(|b| !around.contains(b)) {
            self.bases[bi].bbox = Aabb::EMPTY;
        }
    }

    /// The first input sewn from its faces, those of `faces` that are divided in their pieces.
    fn divide(&mut self, faces: &[FaceId]) -> Result<Option<SplitFaces>> {
        let ctx = self.ctx;
        let b = self.breps[0];
        let cuts = self.face_cuts();
        let members = self.members();
        let mut dividing: Vec<(FaceId, BTreeSet<usize>)> = Vec::new();
        for &f in faces {
            ctx.poll()?;
            let fi = self.face_of[0][f.index()];
            let cuts = self.dividing(fi, &cuts[fi], &members)?;
            if !cuts.is_empty() {
                dividing.push((f, cuts));
            }
        }
        if dividing.is_empty() {
            return Ok(None);
        }
        self.join_edges(faces, &dividing, &members);
        let mut geoms = self.piece_geoms();
        let mut pieces: HashMap<FaceId, Vec<OutFace>> = HashMap::default();
        for (f, cuts) in ctx.counting(Stage::Cutting, dividing.iter()) {
            ctx.poll()?;
            let fi = self.face_of[0][f.index()];
            pieces.insert(*f, self.face_pieces(fi, cuts, &members, &mut geoms)?);
        }
        let mut out: Vec<OutFace> = Vec::new();
        let mut sources: Vec<FaceId> = Vec::new();
        let mut plan: Vec<SolidPlan> = Vec::new();
        for s in b.solid_ids() {
            let mut sheets = Vec::new();
            for &sh in &b.solid(s).shells {
                let first = out.len();
                for &f in &b.shell(sh).faces {
                    match pieces.remove(&f) {
                        Some(p) => out.extend(p),
                        None => out.push(self.whole_face(f)?),
                    }
                    sources.resize(out.len(), f);
                }
                sheets.push((first..out.len()).collect());
            }
            plan.push((sheets, b.solid(s).outer));
        }
        self.pin_cuts(&mut out, &mut geoms);
        ctx.poll()?;
        let (mut b, _) = sew::build(&out, &plan, &self.pool, &self.vtol, &geoms, true);
        b.pair_radial();
        // A seam no piece keeps leaves its ends on the edges it ran between.
        let body = simplify::merge_edges(b);
        ctx.poll()?;
        let issues = check::check_in(ctx, &body)?;
        if issues.is_empty() {
            Ok(Some(SplitFaces { body, sources }))
        } else {
            Err(Error::InvalidResult(
                issues.into_iter().map(|i| i.to_string()).collect(),
            ))
        }
    }

    /// Face `f` of the first input uncut, along the pieces its edges are split into.
    fn whole_face(&self, f: FaceId) -> Result<OutFace> {
        let fi = self.face_of[0][f.index()];
        let none = BTreeSet::new();
        let (mut regions, _, intact) = self.split_face(fi, &none, self.pieces.len(), &|_| false)?;
        let memo = intact.then(|| self.breps[0].shared_memo(f));
        let loops = regions.pop().expect("an uncut face is one region");
        Ok(OutFace {
            memo,
            ..self.out_face(fi, loops)
        })
    }

    fn out_face(&self, fi: usize, loops: Vec<Vec<Trim>>) -> OutFace {
        let face = &self.faces[fi];
        OutFace {
            surface: face.dom.surface.clone(),
            reversed: face.dom.reversed,
            names: self.breps[face.side].face(face.id).names.clone(),
            loops,
            memo: None,
            side: Some(face.side),
        }
    }

    /// The seams of face `fi` the tool does not run along, by their canonical pieces. The
    /// arrangement cuts the face open there, in the parameter plane, so regions either side of
    /// one are parts of one piece.
    fn joins(&self, fi: usize, members: &HashMap<usize, Vec<usize>>) -> HashSet<usize> {
        let mut joins = self.held_pieces(fi);
        joins.retain(|c| !members[c].iter().any(|&pi| self.cuts_along(pi, fi)));
        joins
    }

    /// Those of `cuts` with different pieces of face `fi` on their two sides.
    fn dividing(
        &self,
        fi: usize,
        cuts: &BTreeSet<usize>,
        members: &HashMap<usize, Vec<usize>>,
    ) -> Result<BTreeSet<usize>> {
        if cuts.is_empty() {
            return Ok(BTreeSet::new());
        }
        let (regions, _, _) = self.split_face(fi, cuts, self.pieces.len(), &|_| false)?;
        let mut sides: HashMap<usize, BTreeSet<usize>> = HashMap::default();
        for (g, group) in (grouped(&regions, &self.joins(fi, members)).iter()).enumerate() {
            for t in group.iter().flat_map(|&r| regions[r].iter().flatten()) {
                sides.entry(t.piece).or_default().insert(g);
            }
        }
        Ok((cuts.iter().copied())
            .filter(|c| sides.get(c).is_some_and(|g| g.len() > 1))
            .collect())
    }

    /// Joins the first input's edges again wherever they were split at a meeting that no
    /// dividing cut ends at and no stretch of the tool along a seam does.
    fn join_edges(
        &mut self,
        faces: &[FaceId],
        dividing: &[(FaceId, BTreeSet<usize>)],
        members: &HashMap<usize, Vec<usize>>,
    ) {
        let mut ends: HashSet<usize> = HashSet::default();
        let mut keep = |pi: usize| ends.extend([self.pieces[pi].v0, self.pieces[pi].v1]);
        for (_, cuts) in dividing {
            cuts.iter().for_each(|&pi| keep(pi));
        }
        for f in faces {
            let fi = self.face_of[0][f.index()];
            let joins = self.joins(fi, members);
            let held = self.held_pieces(fi);
            held.difference(&joins).for_each(|&pi| keep(pi));
        }
        for &bi in &self.edge_base[0] {
            let mut last: Option<usize> = None;
            let (pieces, canon) = (&mut self.pieces, &self.canon);
            self.base_pieces[bi].retain(|&pi| {
                // A piece another edge's stands for keeps that edge's ends.
                let own = canon[pi] == pi;
                if let Some(prev) = last.filter(|_| own && !ends.contains(&pieces[pi].v0)) {
                    (pieces[prev].v1, pieces[prev].range.1) = (pieces[pi].v1, pieces[pi].range.1);
                    return false;
                }
                last = own.then_some(pi);
                true
            });
        }
    }

    /// The pieces the dividing `cuts` make of face `fi`. Poles they end on are added to `geoms`.
    fn face_pieces(
        &self,
        fi: usize,
        cuts: &BTreeSet<usize>,
        members: &HashMap<usize, Vec<usize>>,
        geoms: &mut Vec<PieceGeom>,
    ) -> Result<Vec<OutFace>> {
        let (regions, poles, _) = self.split_face(fi, cuts, geoms.len(), &|_| false)?;
        let groups = grouped(&regions, &self.joins(fi, members));
        geoms.extend(poles);
        let slits = self.slits(fi);
        let faces: Vec<OutFace> = (regions.into_iter())
            .map(|loops| self.out_face(fi, loops))
            .collect();
        (groups.iter())
            .map(|group| {
                if let [one] = group[..] {
                    return Ok(faces[one].clone());
                }
                sew::merge_group(&faces, group, &self.vtol, geoms, &slits, |_, _| true).ok_or_else(
                    || {
                        let e = Error::Numerical(
                            "face split: the parts of a piece do not join across the face's seam"
                                .into(),
                        );
                        self.at_faces(e, &[fi])
                    },
                )
            })
            .collect()
    }

    /// Whether piece `pi` is where the tool meets face `fi`: a stretch of one of their
    /// intersection curves, or of an edge of the tool.
    fn cuts_along(&self, pi: usize, fi: usize) -> bool {
        let bi = self.pieces[pi].base;
        match self.bases[bi].kind {
            BaseKind::Cut { fa, .. } => fa == fi,
            BaseKind::Edge(side) => side == 1,
        }
    }

    /// The pieces face `fi` runs along and back at one place in its parameters: contacts it holds,
    /// where a seam's two uses are a period apart.
    fn slits(&self, fi: usize) -> BTreeSet<usize> {
        let s = &self.faces[fi].dom.surface;
        let boundary = self.boundary_trims(fi);
        let mut first: HashMap<usize, &Trim> = HashMap::default();
        let mut out = BTreeSet::new();
        for t in boundary.iter().flatten().filter(|t| t.curve.is_some()) {
            if let Some(o) = first.insert(t.piece, t)
                && sew::uv_gap(s, o.mid_uv(s), t.mid_uv(s)) <= 1e-5
            {
                out.insert(t.piece);
            }
        }
        out
    }
}

/// The regions of a face joined where two of them use a piece in `joins`, each group in order.
fn grouped(regions: &[Vec<Vec<Trim>>], joins: &HashSet<usize>) -> Vec<Vec<usize>> {
    let mut group: Vec<usize> = (0..regions.len()).collect();
    let mut user: HashMap<usize, usize> = HashMap::default();
    for (r, loops) in regions.iter().enumerate() {
        for t in loops.iter().flatten().filter(|t| joins.contains(&t.piece)) {
            let (a, b) = (group[*user.entry(t.piece).or_insert(r)], group[r]);
            for g in group.iter_mut().filter(|g| **g == a.max(b)) {
                *g = a.min(b);
            }
        }
    }
    (0..regions.len())
        .map(|r| (0..regions.len()).filter(|&k| group[k] == r).collect())
        .filter(|g: &Vec<usize>| !g.is_empty())
        .collect()
}

#[cfg(test)]
mod tests;
