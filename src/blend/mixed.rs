//! A fillet whose picked edges are no one chain, where the rolling ball is needed along some of
//! them: three or more of them meet at a vertex, as at a tub's bottom corner, where an upright
//! corner and the rim on either side of it are picked together, and the rim runs on round a
//! concave corner rounded earlier along an edge no constant section sweeps.
//!
//! The rolling ball follows one chain, so such a pick is made as the chains it holds, one after
//! the other: first the edges at those vertices that touch neither face of any edge the ball must
//! roll along (the upright corners), then the rest picked again from the result, where they run on
//! tangentially round the rounds just made into one chain (the rim), which the ball rolls along.
//!
//! That is the solid the one call describes. Where three faces meet at a vertex and all three
//! edges are rounded to one radius, the rounds close with the ball touching all three faces, the
//! rolling ball's corner (Rossignac and Requicha 1984, "Constant-radius blending in solid
//! modelling"). Made in turn, the corner's round is the ball's sweep between its two faces, whose
//! axis is where a ball of that radius touches both; the rim's ball, rolling along it, has its
//! centre on that axis where it also touches the third face, and there it touches the whole of a
//! circle of the round, stops and turns ([`super::rolling`]): its surface there is that same ball.
//! Away from such vertices the edges' rounds do not meet, and which is made first changes nothing.
//!
//! Round a prism whose wall no constant section sweeps, every edge picked, the ball is needed along
//! the wall's rims and uprights both, and every edge at a corner touches a face of a rolled edge.
//! Where nothing else makes such a pick, the uprights are made first, one at a time, each square at
//! both ends to the cap across from it: its round ends on the cap in its own section, a circular
//! arc, and the rim, picked whole round that corner, runs on round that arc into one chain along
//! the cap.

use std::collections::{BTreeMap, BTreeSet};

use super::Picked;
use crate::{
    hash::HashMap,
    topo::{Brep, FaceId, VertexId},
};

/// Of the picked edges `group` of `picked`, the rolling ball needed along those `rolled` says,
/// the ones to make first: where three or more of the group meet at a vertex, those there that
/// touch neither face of a rolled edge. None where no three meet at a vertex, or no edge there is
/// such, or every edge of the group would be made first.
pub(super) fn first(
    body: &Brep,
    picked: &[Picked],
    group: &[usize],
    rolled: impl Fn(usize) -> bool,
) -> Option<Vec<usize>> {
    let at = meeting(body, picked, group);
    let rolled_faces: BTreeSet<FaceId> = group
        .iter()
        .filter(|&&i| rolled(i))
        .flat_map(|&i| picked[i].faces)
        .collect();
    if rolled_faces.is_empty() {
        return None;
    }
    let mut out: BTreeSet<usize> = BTreeSet::new();
    for edges in at.values().filter(|edges| edges.len() >= 3) {
        out.extend(
            edges
                .iter()
                .filter(|&&i| !picked[i].faces.iter().any(|f| rolled_faces.contains(f))),
        );
    }
    (!out.is_empty() && out.len() < group.len()).then(|| out.into_iter().collect())
}

/// Of the picked edges `group` of `picked`, where three or more meet at each end of an edge, those
/// that at both ends are the one edge there to leave square the one face there it does not lie on.
/// None where there are none, or every edge of the group would be made first.
pub(super) fn uprights(body: &Brep, picked: &[Picked], group: &[usize]) -> Option<Vec<usize>> {
    let at = meeting(body, picked, group);
    let mut ends: BTreeMap<usize, usize> = BTreeMap::new();
    for (&v, edges) in at.iter().filter(|(_, edges)| edges.len() >= 3) {
        let p = body.vertex(v).point;
        let square: Vec<usize> = edges
            .iter()
            .copied()
            .filter(|&i| {
                let across: Vec<FaceId> = edges
                    .iter()
                    .flat_map(|&j| picked[j].faces)
                    .filter(|f| !picked[i].faces.contains(f))
                    .collect::<BTreeSet<_>>()
                    .into_iter()
                    .collect();
                let (Some(along), &[f]) = (super::leaving(body, picked[i].edge, v), &across[..])
                else {
                    return false;
                };
                super::parallel(along, super::outward(body, f, p))
            })
            .collect();
        if let [i] = square[..] {
            *ends.entry(i).or_default() += 1;
        }
    }
    let out: Vec<usize> = ends
        .into_iter()
        .filter(|&(_, n)| n == 2)
        .map(|(i, _)| i)
        .collect();
    (!out.is_empty() && out.len() < group.len()).then_some(out)
}

/// The edges of `group`, other than closed ones, at each of their ends.
fn meeting(body: &Brep, picked: &[Picked], group: &[usize]) -> HashMap<VertexId, Vec<usize>> {
    let mut at: HashMap<VertexId, Vec<usize>> = HashMap::default();
    for &i in group {
        let e = body.edge(picked[i].edge);
        if e.start == e.end {
            continue;
        }
        at.entry(e.start).or_default().push(i);
        at.entry(e.end).or_default().push(i);
    }
    at
}
