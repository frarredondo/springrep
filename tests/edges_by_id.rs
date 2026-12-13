//! Chamfers and fillets of edges picked by id: the result's faces keep the names they had.

use std::f64::consts::PI;

use springrep::{
    blend::{EdgeName, chamfer_distances, chamfer_edges, fillet_conic, fillet_edges, fillet_radii},
    boolean::union,
    edit,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    pick::edges_named,
    profile::{NamedSegment, Profile},
    sweep::{extrude, revolve},
    topo::{Brep, EdgeId, FaceName},
};

/// A 20 × 20 block 10 tall, and its one edge between the `u_max` and `v_max` sides.
fn block_and_edge() -> (Brep, Vec<EdgeId>) {
    let square = Profile::rect(Vec2::ZERO, 20.0, 20.0);
    let b = extrude(&square, &Frame::WORLD, 10.0, "block").unwrap();
    let pair = EdgeName {
        a: "block.u_max",
        b: "block.v_max",
        exact: false,
    };
    let edges = edges_named(&b, &pair).unwrap();
    assert_eq!(edges.len(), 1);
    (b, edges)
}

const OWN: [&str; 6] = [
    "block.start",
    "block.end",
    "block.u_min",
    "block.u_max",
    "block.v_min",
    "block.v_max",
];

#[test]
fn a_fillet_of_an_edge_by_id_keeps_every_face_name() {
    let (b, edges) = block_and_edge();
    let out = fillet_edges(&b, &edges, 2.0, "f").unwrap();
    // The corner's 2 × 2 square less a quarter disc of radius 2 goes, 10 tall.
    let want = 4000.0 - 10.0 * (4.0 - PI);
    assert!((measure::volume(&out) - want).abs() < 1e-9 * want);
    let names = out.name_counts();
    for n in OWN {
        assert_eq!(names.get(n), Some(&1), "{n} in {names:?}");
    }
    assert_eq!(names.get("f.round_0"), Some(&1), "{names:?}");
    assert_eq!(names.len(), 7, "{names:?}");
}

#[test]
fn a_chamfer_of_an_edge_by_id_keeps_every_face_name() {
    let (b, edges) = block_and_edge();
    let out = chamfer_edges(&b, &edges, 2.0, "c").unwrap();
    // The corner's 2 × 2 triangle goes, 10 tall.
    let want = 4000.0 - 10.0 * 2.0;
    assert!((measure::volume(&out) - want).abs() < 1e-9 * want);
    let names = out.name_counts();
    for n in OWN {
        assert_eq!(names.get(n), Some(&1), "{n} in {names:?}");
    }
    assert_eq!(names.get("c.bevel_0"), Some(&1), "{names:?}");
    assert_eq!(names.len(), 7, "{names:?}");
}

#[test]
fn a_shaped_blend_names_what_it_makes_under_its_feature() {
    let (b, edges) = block_and_edge();
    let own = |names: &std::collections::BTreeMap<String, usize>| {
        OWN.iter().all(|n| names.get(*n) == Some(&1))
    };
    let radii = fillet_radii(&b, &[(edges[0], 2.0)], "r")
        .unwrap()
        .name_counts();
    assert!(
        own(&radii) && radii.get("r.round") == Some(&1) && radii.len() == 7,
        "{radii:?}"
    );
    let conic = fillet_conic(&b, &edges, 2.0, 0.5, "k")
        .unwrap()
        .name_counts();
    assert!(
        own(&conic) && conic.get("k.round") == Some(&1) && conic.len() == 7,
        "{conic:?}"
    );
    let bevels = chamfer_distances(&b, &[(edges[0], 2.0)], "c")
        .unwrap()
        .name_counts();
    assert!(
        own(&bevels) && bevels.get("c.bevel") == Some(&1) && bevels.len() == 7,
        "{bevels:?}"
    );
    // A block grown by 1 mm: its six faces, a round on each of twelve edges, a ball's patch at
    // each of eight corners.
    let grown = edit::offset(&b, 1.0, "g").unwrap().name_counts();
    assert!(
        own(&grown) && grown.get("g.corner") == Some(&8),
        "{grown:?}"
    );
    assert_eq!(
        grown.keys().filter(|n| n.starts_with("g.round_")).count(),
        12,
        "{grown:?}"
    );
    assert_eq!(grown.len(), 6 + 12 + 1, "{grown:?}");
}

/// The edges of `b` along the line through `on` in direction `dir`.
fn edges_along(b: &Brep, on: Point3, dir: Vec3) -> Vec<EdgeId> {
    b.edge_ids()
        .filter(|&e| {
            let edge = b.edge(e);
            let Some(c) = edge.curve.as_ref() else {
                return false;
            };
            [edge.range.0, edge.range.1]
                .iter()
                .all(|&t| (c.eval(t) - on).cross(dir).norm() < 1e-9)
        })
        .collect()
}

/// A 20 × 20 block 10 tall joined to its mirror image across its x = 10 side: the union's top and
/// back faces each span both, and the edge between them stays two edges, split at the join.
fn split_ridge() -> Brep {
    let (left, _) = block_and_edge();
    let mut right = left.clone();
    let mirror = [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    right
        .transform_similar(mirror, Vec3::new(20.0, 0.0, 0.0))
        .unwrap();
    union(&left, &right).unwrap()
}

#[test]
fn a_fillet_of_one_half_of_a_split_edge_rounds_the_whole_of_it() {
    let b = split_ridge();
    let ridge = edges_along(&b, Point3::new(0.0, 10.0, 10.0), Vec3::X);
    assert_eq!(ridge.len(), 2, "the model's edge is split in two");
    let out = fillet_edges(&b, &ridge[..1], 2.0, "f").unwrap();
    // The 2 × 2 square less a quarter disc of radius 2 goes along the whole 40 of the edge.
    let want = 8000.0 - 40.0 * (4.0 - PI);
    assert!((measure::volume(&out) - want).abs() < 1e-9 * want);
}

#[test]
fn each_rim_of_a_half_torus_takes_its_own_index() {
    let half = Profile::outline(vec![
        NamedSegment::arc(Vec2::new(5.0, 0.0), 2.0, 0.0, PI, "arc"),
        NamedSegment::line(Vec2::new(3.0, 0.0), Vec2::new(7.0, 0.0), "base"),
    ]);
    let xz = Frame::new(Vec3::ZERO, -Vec3::Y, Vec3::X).unwrap();
    let b = revolve(&half, &xz, Vec3::ZERO, Vec3::Z, 2.0 * PI, "t").unwrap();
    let rim = |r| measure::edge_at(&b, Vec3::new(0.0, r, 0.0)).unwrap().0;
    let (inner, outer) = (rim(3.0), rim(7.0));
    for edges in [[inner, outer], [outer, inner], [inner, inner]] {
        for (out, feature, name) in [
            (chamfer_edges(&b, &edges, 0.2, "c").unwrap(), "c", "bevel"),
            (fillet_edges(&b, &edges, 0.2, "f").unwrap(), "f", "round"),
        ] {
            for (i, edge) in edges.into_iter().enumerate() {
                let label = FaceName::new(feature, format!("{name}_{i}"));
                let faces: Vec<_> = out
                    .face_ids()
                    .filter(|&f| out.face(f).names.contains(&label))
                    .collect();
                assert_eq!(faces.len(), 1, "{label}");
                assert_eq!(
                    measure::face_bbox(&out, faces[0]).max.x < 5.0,
                    edge == inner
                );
            }
        }
    }
}

#[test]
fn a_rim_keeps_its_indices_after_a_concave_cut_takes_a_piece_of_it() {
    // A lug flush with the top parts the ridge into two rims. Its concave upright is cut first and
    // takes the 0.3 of the ridge between the lug and the join.
    let lug = Profile::rect(Vec2::new(7.7, 10.0), 4.0, 8.0);
    let base = Frame::WORLD.translated(Vec3::Z * 5.0);
    let b = union(&split_ridge(), &extrude(&lug, &base, 5.0, "lug").unwrap()).unwrap();
    let edge = |x, z| measure::edge_at(&b, Vec3::new(x, 10.0, z)).unwrap().0;
    let edges = [(9.85, 10.0), (9.7, 7.0), (20.0, 10.0), (0.0, 10.0)].map(|(x, z)| edge(x, z));
    let out = chamfer_edges(&b, &edges, 0.5, "c").unwrap();
    for (x, own) in [(20.0, vec![0, 2]), (0.0, vec![3])] {
        let f = measure::face_at(&out, Vec3::new(x, 9.75, 9.75)).unwrap().0;
        let own = own.iter().map(|i| FaceName::new("c", format!("bevel_{i}")));
        assert_eq!(out.face(f).names, own.collect());
    }
}
