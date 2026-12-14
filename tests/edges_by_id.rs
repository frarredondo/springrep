//! Chamfers and fillets of edges picked by id: the result's faces keep the names they had.

use std::f64::consts::PI;

use springrep::{
    blend::{
        ChamferOptions, ChamferSize, EdgeName, Edges, chamfer_distances, chamfer_edges,
        chamfer_with, fillet_conic, fillet_edges, fillet_radii,
    },
    boolean::union,
    edit,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    pick::edges_named,
    primitive,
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
    let base = measure::face_at(&b, Vec3::new(5., 0., 0.)).unwrap().0;
    for edges in [[inner, outer], [outer, inner], [inner, inner]] {
        let bevel = |size| {
            chamfer_with(
                &b,
                Edges::OnFace(&edges, base),
                size,
                &ChamferOptions::default(),
                "c",
            )
            .unwrap()
        };
        let angled = ChamferSize::DistanceAngle {
            distance: 0.2,
            angle: PI / 4.,
        };
        for (out, feature, name) in [
            (bevel(ChamferSize::Two(0.2, 0.3)), "c", "bevel"),
            (bevel(angled), "c", "bevel"),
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

/// A lug flush with the top parts the block's back ridge into two rims.
fn with_lug(block: &Brep, x: f64, width: f64) -> Brep {
    let lug = Profile::rect(Vec2::new(x, 10.0), width, 8.0);
    let base = Frame::WORLD.translated(Vec3::Z * 5.0);
    union(block, &extrude(&lug, &base, 5.0, "lug").unwrap()).unwrap()
}

#[test]
fn a_rim_keeps_its_indices_after_a_concave_cut_takes_a_piece_of_it() {
    // The concave upright takes the 0.3 of the ridge between the lug and the join.
    let b = with_lug(&split_ridge(), 7.7, 4.0);
    let edge = |x, z| measure::edge_at(&b, Vec3::new(x, 10.0, z)).unwrap().0;
    let edges = [(9.85, 10.0), (9.7, 7.0), (20.0, 10.0), (0.0, 10.0)].map(|(x, z)| edge(x, z));
    let out = chamfer_edges(&b, &edges, 0.5, "c").unwrap();
    for (x, own) in [(20.0, vec![0, 2]), (0.0, vec![3])] {
        let f = measure::face_at(&out, Vec3::new(x, 9.75, 9.75)).unwrap().0;
        let own = own.iter().map(|i| FaceName::new("c", format!("bevel_{i}")));
        assert_eq!(out.face(f).names, own.collect());
    }
}

#[test]
fn an_unpicked_rim_stays_sharp_when_a_cut_takes_its_midpoint() {
    // The left upright takes 0.5 of the 0.8 rim. Only the 15 on the right was picked.
    let b = with_lug(&block_and_edge().0, -7.1, 4.2);
    let edges = [(0.0, 10.0), (-9.2, 7.0), (-5.0, 7.0)]
        .map(|(x, z)| measure::edge_at(&b, Vec3::new(x, 10.0, z)).unwrap().0);
    let out = chamfer_edges(&b, &edges, 0.5, "c").unwrap();
    // Each upright adds a triangle 5 tall. At width w the top cut takes 14.5w − w²/2.
    let want = 4084.0 + (10.0 - 14.5) * 0.125 + 0.5_f64.powi(3) / 6.0;
    assert!((measure::volume(&out) - want).abs() < 1e-9 * want);
}

#[test]
fn a_chain_is_chamfered_even_when_the_picked_edge_is_gone() {
    let b = with_lug(&split_ridge(), 7.7, 4.0);
    let edges = [(9.85, 10.0), (9.7, 7.0)]
        .map(|(x, z)| measure::edge_at(&b, Vec3::new(x, 10.0, z)).unwrap().0);
    let out = chamfer_edges(&b, &edges, 0.5, "c").unwrap();
    // The upright takes the picked 0.3. At width w the top cut takes (20.3 − 0.5)w − w²/2.
    let want = 8080.0 + (5.0 - 19.8) * 0.125 + 0.5_f64.powi(3) / 6.0;
    assert!((measure::volume(&out) - want).abs() < 1e-9 * want);
}

#[test]
fn a_chain_is_chamfered_on_another_face_when_the_picked_edge_is_gone() {
    // The back wall turns by 1 in 20 at x = 0. The upright takes the 0.5 before the turn.
    let (slope, long) = (0.05, 100.25_f64.sqrt());
    let outline = [
        (-10., -10.),
        (10., -10.),
        (10., 9.5),
        (0., 10.),
        (-10., 10.),
    ];
    let outline = Profile::polygon(
        &outline.map(|(x, y)| Vec2::new(x, y)),
        &["front", "right", "turned", "back", "left"],
    );
    let block = extrude(&outline, &Frame::WORLD, 10.0, "block").unwrap();
    let lug = Profile::rect(Vec2::new(-2.5, 10.0), 4.0, 8.0);
    let b = union(&block, &extrude(&lug, &Frame::WORLD, 10.0, "lug").unwrap()).unwrap();
    let edges = [(-0.25, 10.0), (-0.5, 5.0)]
        .map(|(x, z)| measure::edge_at(&b, Vec3::new(x, 10.0, z)).unwrap().0);
    let out = chamfer_edges(&b, &edges, 0.5, "c").unwrap();
    // At width w the top cut runs from x + y = 10 to x = 10, along the turned wall.
    let shorter = (1.0 + slope) / (1.0 - slope) - slope;
    let want = 4135.0 + (10.0 - long) * 0.125 + shorter * 0.5_f64.powi(3) / 6.0;
    assert!((measure::volume(&out) - want).abs() < 1e-9 * want);
}

#[test]
fn a_picked_edge_is_chamfered_when_a_cut_makes_it_longer() {
    // A rib 2 wide and 1 tall along a plate. The bevel beside it fills the rib's side and widens
    // its top, and the edge across its end, from 2 to 5.
    let plate = primitive::block(&Frame::WORLD, Vec3::new(40.0, 40.0, 10.0), "plate").unwrap();
    let base = Frame::WORLD.translated(Vec3::X * 20.0);
    let rib = primitive::block(&base, Vec3::new(2.0, 40.0, 11.0), "rib").unwrap();
    let b = union(&plate, &rib).unwrap();
    let edges = [(22.0, 20.0, 10.0), (21.0, 0.0, 11.0), (30.0, 40.0, 10.0)]
        .map(|(x, y, z)| measure::edge_at(&b, Vec3::new(x, y, z)).unwrap().0);
    let out = chamfer_edges(&b, &edges, 4.0, "c").unwrap();
    // The bevel adds 3.5 × 40. The cuts across it take 5 and 14 of 4 × 4 / 2, and what one runs
    // on by at the bevel's slope the other stops short by.
    let want = 16080.0 + 3.5 * 40.0 - (5.0 + 14.0) * 8.0;
    assert!((measure::volume(&out) - want).abs() < 1e-9 * want);
}

#[test]
fn a_rim_made_by_filling_a_wall_stays_sharp() {
    // The lug reaches the right end of the rib. Filling the wall beside it makes a new rim
    // from x = 20 to 22, on the same two faces as the picked rim from 0 to 13.
    let block = |x, y, z, size, name| {
        primitive::block(&Frame::WORLD.translated(Vec3::new(x, y, z)), size, name).unwrap()
    };
    let plate = block(0., 0., 0., Vec3::new(40., 40., 10.), "plate");
    let rib = block(0., 0., 0., Vec3::new(20., 40., 11.), "rib");
    let lug = block(13., -6., 5., Vec3::new(7., 11., 6.), "lug");
    let b = union(&union(&plate, &rib).unwrap(), &lug).unwrap();
    let edges = [(20., 10., 10.), (5., 0., 11.), (25., 40., 10.)]
        .map(|(x, y, z)| measure::edge_at(&b, Vec3::new(x, y, z)).unwrap().0);
    let out = chamfer_edges(&b, &edges, 3.0, "c").unwrap();
    // The fill adds 2.5 × 40. The back bevel starts at x = 23 and loses one more mm on
    // average to the slope. The front bevel stops at the lug.
    let want = 16800.0 + 7.0 * 6.0 * 6.0 + 2.5 * 40.0 - (16.0 + 13.0) * 4.5;
    assert!((measure::volume(&out) - want).abs() < 1e-9 * want);
}
