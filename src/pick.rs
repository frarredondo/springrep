//! Finding a solid's faces and edges: by the names its faces carry, and by shape.

use std::collections::BTreeSet;

use crate::{
    blend::{self, EdgeName, has_name},
    boolean,
    ctx::Ctx,
    error::Result,
    math::{Point3, Vec3},
    tol,
    topo::{Brep, EdgeId, FaceId},
};

/// The faces `name` stands for when an operation picks faces by name: those carrying it, and every
/// face on the surface of one. A name picks by surface because an edge is defined by the surfaces
/// its two faces lie on: where a later feature's face runs on along a named face's surface (a pad
/// flush with a block's side), the edge between them runs on too. Empty when no face carries it.
pub fn faces_named(body: &Brep, name: &str) -> BTreeSet<FaceId> {
    let carriers: Vec<FaceId> = body
        .face_ids()
        .filter(|&f| has_name(body, f, name))
        .collect();
    body.face_ids()
        .filter(|&f| {
            carriers.iter().any(|&c| {
                c == f || boolean::same_domain(&body.face(c).surface, &body.face(f).surface)
            })
        })
        .collect()
}

/// The edges of `b` where its faces meet convexly, the solid's inside a wedge narrower than a half
/// turn. A face's material lies left of its coedge seen from outside, along `n × t`; the edge is
/// convex where the other face's outward normal leans away from that side. An edge the solid runs
/// out to in a cusp, its two faces tangent there and back along each other, is convex too.
pub fn convex_edges(b: &Brep) -> Result<Vec<EdgeId>> {
    convex_edges_in(&Ctx::NONE, b)
}

/// [`convex_edges`], polling `ctx` as it goes.
pub(crate) fn convex_edges_in(ctx: &Ctx, b: &Brep) -> Result<Vec<EdgeId>> {
    turned_edges(ctx, b, true)
}

/// The edges of `b` where its faces meet concavely, the solid's inside a wedge wider than a half
/// turn, a gap that ends in a cusp included.
pub(crate) fn concave_edges(b: &Brep) -> Result<Vec<EdgeId>> {
    concave_edges_in(&Ctx::NONE, b)
}

/// [`concave_edges`], polling `ctx` as it goes.
pub(crate) fn concave_edges_in(ctx: &Ctx, b: &Brep) -> Result<Vec<EdgeId>> {
    turned_edges(ctx, b, false)
}

/// The edges of `b` its solid runs out to in a cusp, or with `convex` false those a gap in it does.
pub(crate) fn cusps_in(ctx: &Ctx, b: &Brep, convex: bool) -> Result<Vec<EdgeId>> {
    edges_where(ctx, b, |cusp, _| cusp == Some(convex))
}

/// The edges of `b` whose faces meet at an angle: the convex ones, or the concave ones.
fn turned_edges(ctx: &Ctx, b: &Brep, convex: bool) -> Result<Vec<EdgeId>> {
    edges_where(ctx, b, |cusp, turn| {
        cusp.or((turn.abs() > 1e-7).then_some(turn < 0.0)) == Some(convex)
    })
}

/// The edges of `b` between two faces that `take` takes: given whether the faces close on the
/// solid in a [`cusp`] or on a gap, and how far the second face's normal leans toward the first
/// one's material.
fn edges_where(
    ctx: &Ctx,
    b: &Brep,
    take: impl Fn(Option<bool>, f64) -> bool,
) -> Result<Vec<EdgeId>> {
    let mut out = Vec::new();
    for e in b.edge_ids() {
        ctx.poll()?;
        let edge = b.edge(e);
        let Some(c) = &edge.curve else { continue };
        let uses: Vec<_> = b.coedge_ids().filter(|&o| b.coedge(o).edge == e).collect();
        let [cf, cg] = uses[..] else { continue };
        let (f, g) = (b.coedge_face(cf), b.coedge_face(cg));
        if f == g {
            continue;
        }
        let (p, dp) = c.d1(0.5 * (edge.range.0 + edge.range.1));
        let (n, m) = (blend::outward(b, f, p), blend::outward(b, g, p));
        let t = if b.coedge(cf).reversed { -dp } else { dp };
        let Some(side) = n.cross(t).unit() else {
            continue;
        };
        if take(cusp(b, [(f, n), (g, m)], p, t), m.dot(side)) {
            out.push(e);
        }
    }
    Ok(out)
}

/// Whether two faces, given with their outward normals at the point `p` of their edge, run back
/// along each other from it and close on the solid between them, a cusp, or on a gap in it. `along`
/// is the edge's direction there with the first one's material on its left. None where they meet at
/// an angle or run on into each other.
///
/// What angle rounding left between them says nothing of which it is ([`tol::bend_decides`]), but
/// how the two bend apart square to the edge does.
pub(crate) fn cusp(
    b: &Brep,
    [(f, n), (g, m)]: [(FaceId, Vec3); 2],
    p: Point3,
    along: Vec3,
) -> Option<bool> {
    if n.dot(m) >= 0.0 {
        return None;
    }
    let side = n.cross(along).unit()?;
    // How a face bends toward `n` along `side`, a unit tangent of it at `p`.
    let bend = |f: FaceId| {
        let s = &b.face(f).surface;
        let uv = crate::measure::face_params(b, f, p);
        let (_, su, sv) = s.d1(uv.x, uv.y);
        let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let (x, y) = (side.dot(su), side.dot(sv));
        let (u, v) = (g * x - f * y, e * y - f * x);
        let (suu, suv, svv) = s.d2(uv.x, uv.y);
        let bent = suu * (u * u) + suv * (2.0 * u * v) + svv * (v * v);
        bent.dot(n) / (e * g - f * f).powi(2)
    };
    let apart = bend(g) - bend(f);
    // A solid is thicker than the tolerance somewhere, so its faces, or the ones they run on into,
    // go on past where these two would meet again.
    let decides = tol::bend_decides(m.dot(side), apart, f64::INFINITY);
    (apart != 0.0 && decides).then_some(apart < 0.0)
}

/// The edges `pair` names, and every edge those run on into tangentially, as a blend of the pair
/// takes them. An error when the pair names no edge.
pub fn edges_named(body: &Brep, pair: &EdgeName) -> Result<Vec<EdgeId>> {
    blend::picked_edges(body, pair)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        Error,
        math::{Frame, Vec2},
        profile::Profile,
        sweep::extrude,
    };

    #[test]
    fn turned_edges_polls_once_per_edge() {
        let pts = [
            Vec2::new(0.0, 0.0),
            Vec2::new(10.0, 0.0),
            Vec2::new(10.0, 4.0),
            Vec2::new(4.0, 4.0),
            Vec2::new(4.0, 10.0),
            Vec2::new(0.0, 10.0),
        ];
        let names = ["e0", "e1", "e2", "e3", "e4", "e5"];
        let l = extrude(&Profile::polygon(&pts, &names), &Frame::WORLD, 5.0, "l").unwrap();
        let edges = l.edge_ids().count() as u64;
        for (label, plain, run) in [
            (
                "convex",
                convex_edges(&l).unwrap(),
                convex_edges_in as fn(&Ctx, &Brep) -> Result<Vec<EdgeId>>,
            ),
            (
                "concave",
                concave_edges(&l).unwrap(),
                concave_edges_in as fn(&Ctx, &Brep) -> Result<Vec<EdgeId>>,
            ),
        ] {
            assert!(!plain.is_empty(), "{label} should be nonempty");
            let counting = Ctx::canceling_at(u64::MAX);
            assert_eq!(run(&counting, &l).unwrap(), plain, "{label}");
            assert_eq!(counting.polls(), edges, "{label} polls");
            for n in 1..=edges {
                assert!(
                    matches!(run(&Ctx::canceling_at(n), &l), Err(Error::Canceled)),
                    "{label} poll {n} of {edges}"
                );
            }
            assert_eq!(run(&Ctx::canceling_at(edges + 1), &l).unwrap(), plain);
        }
    }
}
