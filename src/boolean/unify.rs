//! Same-domain face merging on a finished solid: faces on
//! one surface, facing one way, that share an edge become one face carrying every name the merged
//! faces carried. Booleans already merge the faces they keep; this is for solids no boolean made,
//! such as an imported file's faces.

use std::rc::Rc;

use super::{
    coedge_uv_at,
    domain::{Sampler, Trim, UvMap},
    sew::{self, OutFace, PieceGeom},
    solids_of,
};
use crate::{
    Result,
    check::coedge_params,
    ctx::Ctx,
    math::{Point3, Vec2},
    topo::{Brep, CoedgeId, PCurve, SolidId},
};

/// `b` with its same-domain neighbours merged, or a copy of `b` when no two faces merge. The
/// result passes the checker or is an error. Faces merge only within a solid, so the solids of
/// several are unified one by one: they may touch, as an import's parts seated on a board do.
pub fn unify(b: &Brep) -> Result<Brep> {
    unify_in(&Ctx::NONE, b)
}

/// [`unify`], polling `ctx` as it goes.
pub(crate) fn unify_in(ctx: &Ctx, b: &Brep) -> Result<Brep> {
    ctx.poll()?;
    let solids: Vec<SolidId> = b.solid_ids().collect();
    if solids.len() < 2 {
        return Ok(unify_solid(ctx, b)?.unwrap_or_else(|| b.clone()));
    }
    let mut out = Brep::new();
    let mut merged = false;
    for s in solids {
        ctx.poll()?;
        let one = solids_of(b, &[s]);
        match unify_solid(ctx, &one)? {
            Some(u) => {
                merged = true;
                out.append(&u);
            }
            None => {
                out.append(&one);
            }
        }
    }
    Ok(if merged { out } else { b.clone() })
}

/// One solid with its same-domain neighbours merged; `None` where no two faces merge. Faces merge
/// on exact surfaces, so an imported solid's local tolerances only follow the edges and vertices
/// that remain.
fn unify_solid(ctx: &Ctx, b: &Brep) -> Result<Option<Brep>> {
    let (faces, pool, vtol, pieces) = sewing_parts(ctx, b)?;
    let n = faces.len();
    let partners = sew::pair_uses(&faces, &pieces)?;
    let merged =
        sew::merge_same_domain(ctx, faces, &pieces, &vtol, &partners, &Sampler::default())?;
    if merged.len() == n {
        ctx.poll()?;
        return Ok(None);
    }
    sew::assemble_in(ctx, merged, &pool, &vtol, &pieces).map(Some)
}

/// The faces of `b` as a boolean keeps them, with the vertices, their tolerances and the edges
/// they are sewn from: each edge is its own piece.
#[allow(clippy::type_complexity)]
fn sewing_parts(
    ctx: &Ctx,
    b: &Brep,
) -> Result<(Vec<OutFace>, Vec<Point3>, Vec<f64>, Vec<PieceGeom>)> {
    let pool: Vec<Point3> = b.vertex_ids().map(|v| b.vertex(v).point).collect();
    let vtol: Vec<f64> = b.vertex_ids().map(|v| b.vertex_tolerance(v)).collect();
    let curves: Vec<_> = b
        .edge_ids()
        .map(|e| b.edge(e).curve.clone().map(Rc::new))
        .collect();
    let pieces: Vec<PieceGeom> = b
        .edge_ids()
        .map(|e| {
            let edge = b.edge(e);
            PieceGeom {
                curve: curves[e.index()].clone(),
                range: edge.range,
                v0: edge.start.index(),
                v1: edge.end.index(),
                tol: b.edge_tolerance(e),
            }
        })
        .collect();
    let mut faces: Vec<OutFace> = Vec::with_capacity(b.face_count());
    for s in b.solid_ids() {
        for f in b.solid_faces(s) {
            ctx.poll()?;
            let face = b.face(f);
            let loops = face
                .loops
                .iter()
                .map(|&lp| {
                    b.lp(lp)
                        .coedges
                        .iter()
                        .map(|&c| trim(b, c, &curves, &pool))
                        .collect()
                })
                .collect();
            faces.push(OutFace {
                surface: face.surface.clone(),
                reversed: face.reversed,
                names: face.names.clone(),
                loops,
                memo: Some(b.shared_memo(f)),
                side: Some(0),
            });
        }
    }
    Ok((faces, pool, vtol, pieces))
}

/// A coedge as a whole trim of its own edge, the edge's index its piece.
fn trim(b: &Brep, c: CoedgeId, curves: &[Option<Rc<crate::geom::Curve>>], pool: &[Point3]) -> Trim {
    let co = b.coedge(c);
    let edge = b.edge(co.edge);
    let ts = coedge_params(b, c, 16);
    let uvs = coedge_uv_at(b, c, &ts);
    let map = match (&co.pcurve, &edge.curve) {
        (PCurve::Projected { .. }, None) => UvMap::Affine {
            origin: uvs[0],
            dir: Vec2::ZERO,
        },
        (pcurve, _) => UvMap::of(pcurve),
    };
    Trim {
        piece: co.edge.index(),
        forward: !co.reversed,
        curve: curves[co.edge.index()].clone(),
        pole: pool[edge.start.index()],
        t0: ts[0],
        t1: ts[ts.len() - 1],
        map,
        uv0: uvs[0],
        uv1: uvs[uvs.len() - 1],
        v0: b.coedge_start(c).index(),
        v1: b.coedge_end(c).index(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        check,
        math::Frame,
        measure,
        profile::{NamedSegment, Profile, ProfileLoop, Segment},
        sweep,
    };

    fn line(a: (f64, f64), b: (f64, f64), name: &str) -> NamedSegment {
        NamedSegment::new(
            Segment::Line {
                a: Vec2::new(a.0, a.1),
                b: Vec2::new(b.0, b.1),
            },
            name,
        )
    }

    #[test]
    fn coplanar_sides_merge_and_keep_both_names() {
        // The bottom edge in two collinear pieces sweeps two faces on one plane.
        let p = Profile {
            loops: vec![ProfileLoop {
                segments: vec![
                    line((0.0, 0.0), (4.0, 0.0), "left"),
                    line((4.0, 0.0), (10.0, 0.0), "right"),
                    line((10.0, 0.0), (10.0, 5.0), "u_max"),
                    line((10.0, 5.0), (0.0, 5.0), "v_max"),
                    line((0.0, 5.0), (0.0, 0.0), "u_min"),
                ],
            }],
        };
        let b = sweep::extrude(&p, &Frame::WORLD, 3.0, "f-x").unwrap();
        assert_eq!(b.face_count(), 7);
        let u = unify(&b).unwrap();
        assert!(check::check(&u).is_empty());
        assert_eq!(u.face_count(), 6);
        assert!((measure::volume(&u) - 150.0).abs() < 1e-9);
        let both = u.face_ids().filter(|&f| u.face(f).names.len() == 2).count();
        assert_eq!(both, 1);
        // Nothing is left to merge, so the solid comes back as it was.
        assert_eq!(unify(&u).unwrap(), u);
    }

    #[test]
    fn faces_sewn_inside_out_are_refused() {
        use crate::{Error, boolean, primitive};
        let at = |x: f64| {
            Frame::new(
                crate::math::Vec3::new(x, x, x),
                Frame::WORLD.z,
                Frame::WORLD.x,
            )
        };
        let size = crate::math::Vec3::new(10.0, 10.0, 10.0);
        let cube = |x: f64| primitive::block(&at(x).unwrap(), size, "b").unwrap();
        let bore = primitive::cylinder(&at(5.0).unwrap(), 3.0, 20.0, "h").unwrap();
        let ball = primitive::sphere(&at(10.0).unwrap(), 4.0, "s").unwrap();
        let results = [
            boolean::union(&cube(0.0), &cube(5.0)).unwrap(),
            boolean::difference(&cube(0.0), &bore).unwrap(),
            boolean::union(&cube(0.0), &ball).unwrap(),
        ];
        for r in &results {
            let (mut faces, pool, vtol, pieces) = sewing_parts(&Ctx::NONE, r).unwrap();
            let sewn = sew::assemble(faces.clone(), &pool, &vtol, &pieces).unwrap();
            assert_eq!(sewn.face_count(), r.face_count());
            // Every face turned over: the sheet still closes, each edge used twice in opposite
            // ways, and bounds the same region from the wrong side.
            faces.iter_mut().for_each(OutFace::flip);
            let Err(Error::InvalidResult(issues)) = sew::assemble(faces, &pool, &vtol, &pieces)
            else {
                panic!("a solid turned inside out was sewn");
            };
            assert!(
                issues.iter().any(|m| m.contains("has volume -")),
                "{issues:?}"
            );
        }
    }

    #[test]
    fn a_small_sheet_with_faces_against_their_loops_is_refused() {
        use crate::{Error, math::Vec3, primitive};
        let cube = |x: f64, size: f64| {
            let at = Frame::WORLD.translated(Vec3::new(x, 0.0, 0.0));
            primitive::block(&at, Vec3::new(size, size, size), "b").unwrap()
        };
        let mut both = cube(0.0, 10.0);
        both.append(&cube(20.0, 0.5));
        let (mut faces, pool, vtol, pieces) = sewing_parts(&Ctx::NONE, &both).unwrap();
        // The small cube's faces each turned against their loops: every face's area is negative,
        // though it is far wider than the tolerance and its edges still pair.
        for f in &mut faces[6..] {
            f.reversed = !f.reversed;
            f.memo = None;
        }
        assert!(matches!(
            sew::assemble(faces, &pool, &vtol, &pieces),
            Err(Error::InvalidResult(_))
        ));
    }

    #[test]
    fn unify_in_polls_even_when_no_faces_merge() {
        use crate::{Error, math::Vec3, primitive};
        let b = primitive::block(&Frame::WORLD, Vec3::new(10.0, 8.0, 6.0), "b").unwrap();
        assert!(matches!(
            unify_in(&Ctx::canceling_at(1), &b),
            Err(Error::Canceled)
        ));
        let counting = Ctx::canceling_at(u64::MAX);
        assert_eq!(unify_in(&counting, &b).unwrap(), b);
        let polls = counting.polls();
        assert!(
            polls >= b.face_count() as u64,
            "expected at least one poll per face (>= {}), got {polls}",
            b.face_count()
        );
        for n in [1, polls / 2, polls] {
            assert!(
                matches!(unify_in(&Ctx::canceling_at(n), &b), Err(Error::Canceled)),
                "poll {n} of {polls}"
            );
        }
    }

    #[test]
    fn assemble_in_polls_during_exact_thin_sheet_measurement() {
        use crate::{Error, math::Vec3, primitive, profile::Profile, sweep::extrude};
        use std::f64::consts::TAU;
        let build = |scale: f64| {
            let sides = 16usize;
            let pts: Vec<Vec2> = (0..sides)
                .map(|k| {
                    let a = TAU * k as f64 / sides as f64;
                    Vec2::new(0.3 * scale * a.cos(), 0.3 * scale * a.sin())
                })
                .collect();
            let names: Vec<String> = (0..sides).map(|k| format!("s{k}")).collect();
            let refs: Vec<&str> = names.iter().map(String::as_str).collect();
            let mut both =
                extrude(&Profile::polygon(&pts, &refs), &Frame::WORLD, scale, "p").unwrap();
            let cube = primitive::block(
                &Frame::WORLD.translated(Vec3::new(5.0 * scale, 0.0, 0.0)),
                Vec3::new(0.5 * scale, 0.5 * scale, 0.5 * scale),
                "c",
            )
            .unwrap();
            both.append(&cube);
            let (mut faces, pool, vtol, pieces) = sewing_parts(&Ctx::NONE, &both).unwrap();
            let split = sides + 2;
            // Turn the second sheet inside out so `assemble_checked` exits on stray void placement
            // right after the thin-sheet pass, before the final checker runs.
            for f in &mut faces[split..] {
                f.reversed = !f.reversed;
                f.memo = None;
            }
            (faces, pool, vtol, pieces)
        };
        // Scale 10.0 has volumes > 10 (skips exact thin-sheet measurement); scale 1.0 has volumes
        // < 1 (runs exact volume, area, and rim measurements on both sheets).
        let (big_faces, big_pool, big_vtol, big_pieces) = build(10.0);
        let big_ctx = Ctx::canceling_at(u64::MAX);
        assert!(matches!(
            sew::assemble_in(&big_ctx, big_faces, &big_pool, &big_vtol, &big_pieces),
            Err(Error::InvalidResult(_))
        ));
        let big_polls = big_ctx.polls();

        let (small_faces, small_pool, small_vtol, small_pieces) = build(1.0);
        let face_count = small_faces.len() as u64;
        let small_ctx = Ctx::canceling_at(u64::MAX);
        assert!(matches!(
            sew::assemble_in(
                &small_ctx,
                small_faces.clone(),
                &small_pool,
                &small_vtol,
                &small_pieces
            ),
            Err(Error::InvalidResult(_))
        ));
        let small_polls = small_ctx.polls();
        assert!(
            small_polls >= big_polls + 2 * face_count,
            "expected exact thin-sheet measurement polls (>= {}), got {small_polls} (big={big_polls})",
            big_polls + 2 * face_count
        );
        for n in [big_polls + 1, (big_polls + small_polls) / 2, small_polls] {
            let (f, p, vt, pc) = build(1.0);
            assert!(
                matches!(
                    sew::assemble_in(&Ctx::canceling_at(n), f, &p, &vt, &pc),
                    Err(Error::Canceled)
                ),
                "poll {n} of {small_polls}"
            );
        }
    }

    #[test]
    fn assemble_in_refuses_sheet_with_nan_face_frame() {
        use crate::{Error, geom::Surface, math::Vec3, primitive};
        let cube = |x: f64, size: f64| {
            let at = Frame::WORLD.translated(Vec3::new(x, 0.0, 0.0));
            primitive::block(&at, Vec3::new(size, size, size), "b").unwrap()
        };
        let mut both = cube(0.0, 10.0);
        both.append(&cube(20.0, 0.5));

        // Finite control retains both cubes (12 faces, 2 solids).
        let (ctrl_faces, ctrl_pool, ctrl_vtol, ctrl_pieces) =
            sewing_parts(&Ctx::NONE, &both).unwrap();
        let ctrl = sew::assemble_in(
            &Ctx::new(),
            ctrl_faces,
            &ctrl_pool,
            &ctrl_vtol,
            &ctrl_pieces,
        )
        .unwrap();
        assert_eq!(ctrl.face_count(), 12);
        assert_eq!(ctrl.solid_ids().count(), 2);

        // Corrupting the small sheet's face frames with NaN must still fail assembly rather than
        // dropping the sheet as narrow.
        let (mut faces, pool, vtol, pieces) = sewing_parts(&Ctx::NONE, &both).unwrap();
        for f in &mut faces[6..] {
            f.memo = None;
            if let Surface::Plane(p) = &mut f.surface {
                p.frame.x.x = f64::NAN;
            }
        }
        assert!(matches!(
            sew::assemble_in(&Ctx::new(), faces, &pool, &vtol, &pieces),
            Err(Error::InvalidResult(_))
        ));
    }
}
