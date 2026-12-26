//! Solids one of whose faces has a boundary that crosses itself: an import keeps such a solid and
//! reports where, the checker names the face, its edges and the point, and an operation that ends
//! with the check refuses it. Faces whose edges only meet tangent at the vertices they share pass.
//!
//! Each fixture is a prism 5 high on a profile whose segments cross, the issue's own (#234), its
//! two caps bounded by the profile's edges at z = 0 and z = 5.

use std::f64::consts::PI;

use springrep::{
    Error, blend, boolean, check,
    math::{Frame, Vec2, Vec3},
    mesh, primitive,
    profile::{NamedSegment, Profile, Segment},
    step::{self, ReadOptions},
    sweep::extrude,
    topo::{Brep, EdgeId},
};

const LINE_ACROSS_ARC: &[u8] = include_bytes!("fixtures/crossed-boundary-line-across-arc.step");
const LOOPED_CUBIC: &[u8] = include_bytes!("fixtures/crossed-boundary-looped-cubic.step");
const DIPPING_CUBIC: &[u8] = include_bytes!("fixtures/crossed-boundary-dipping-cubic.step");
const THREE_ARCS: &[u8] = include_bytes!("fixtures/crossed-boundary-three-arcs.step");

/// Where the profile's segments cross, each a point the face meets itself at.
fn crossings_by_hand() -> [(&'static str, &'static [u8], Vec<Vec2>); 4] {
    let p = Vec2::new;
    let at_angle = |a: f64| p(2.0 * a.cos(), 2.0 * a.sin());
    // The line from (0, 0) to (3, 4), (3s, 4s), meets (x - 2)² + y² = 4 where 25s² = 12s.
    let line_across_arc = vec![p(36.0 / 25.0, 48.0 / 25.0)];
    // The cubic on (0, 0), (3, 2), (-1, 2), (2, 0) is x = 9t - 21t² + 14t³, y = 6t(1 - t). Its x
    // takes one value at t and 1 - t where 7t(1 - t) = 1: there x = 1 and y = 6/7.
    let looped_cubic = vec![p(1.0, 6.0 / 7.0)];
    // x = 10t, y = 1000t(t - 0.07)(t - 0.11) is zero at t = 0.07 and 0.11.
    let dipping_cubic = vec![p(0.7, 0.0), p(1.1, 0.0)];
    // Arcs of one circle of radius 2 from 0 to 1.2π, back to 0.8π, and on to 2π overlap from 0.8π
    // to 1.2π: each meets another at an end of that.
    let three_arcs = vec![at_angle(0.8 * PI), at_angle(1.2 * PI)];
    [
        ("line across arc", LINE_ACROSS_ARC, line_across_arc),
        ("looped cubic", LOOPED_CUBIC, looped_cubic),
        ("dipping cubic", DIPPING_CUBIC, dipping_cubic),
        ("three arcs", THREE_ARCS, three_arcs),
    ]
}

fn near_one_of(at: Vec3, points: &[Vec2]) -> bool {
    points
        .iter()
        .any(|q| (at.x - q.x).hypot(at.y - q.y) <= 1e-6)
}

fn face_edges(b: &Brep, f: springrep::topo::FaceId) -> Vec<EdgeId> {
    b.face(f)
        .loops
        .iter()
        .flat_map(|&lp| b.lp(lp).coedges.iter().map(|&c| b.coedge(c).edge))
        .collect()
}

#[test]
fn an_import_keeps_a_solid_whose_face_meets_itself_and_reports_where_and_a_strict_one_refuses_it() {
    for (name, text, points) in crossings_by_hand() {
        let imp = step::read(text, "p").unwrap();
        assert!(imp.rejected.is_empty(), "{name}: {:?}", imp.rejected);
        assert_eq!(imp.brep.solid_ids().count(), 1, "{name}");
        let own: Vec<_> = imp
            .crossed
            .iter()
            .filter(|x| x.faces.0 == x.faces.1)
            .collect();
        assert!(
            own.iter().all(|x| near_one_of(x.at, &points)),
            "{name}: {own:?}"
        );
        for cap in [0.0, 5.0] {
            assert!(
                own.iter().any(|x| (x.at.z - cap).abs() <= 1e-9),
                "{name}: no face at z = {cap} meets itself: {:?}",
                imp.crossed
            );
        }
        let strict = step::read_with(text, "p", &ReadOptions::default().strict(true)).unwrap();
        assert_eq!(strict.brep.solid_ids().count(), 0, "{name}");
        assert_eq!(strict.rejected.len(), 1, "{name}: {:?}", strict.rejected);
    }
}

#[test]
fn the_check_names_the_face_the_edges_and_where_they_meet() {
    for (name, text, points) in crossings_by_hand() {
        let b = step::read(text, "p").unwrap().brep;
        let issues = check::check(&b);
        assert!(!issues.is_empty(), "{name}");
        for issue in &issues {
            let m = &issue.message;
            let numbers: Vec<f64> = m
                .split(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-'))
                .filter_map(|w| w.parse().ok())
                .collect();
            let (named, at) = numbers.split_at(numbers.len() - 3);
            let (face, edges) = named.split_last().unwrap();
            let named_edges = if m.starts_with("edges ") { 2 } else { 1 };
            assert_eq!(edges.len(), named_edges, "{name}: {m}");
            let face = b.face_ids().find(|f| f.index() == *face as usize).unwrap();
            assert!(
                edges
                    .iter()
                    .all(|&e| face_edges(&b, face).iter().any(|x| x.index() == e as usize)),
                "{name}: {m}"
            );
            let at = Vec3::new(at[0], at[1], at[2]);
            assert!(near_one_of(at, &points), "{name}: {m}");
            assert!(
                m.ends_with("the solid passes through itself"),
                "{name}: {m}"
            );
        }
    }
}

#[test]
fn a_face_that_meets_itself_is_not_meshed() {
    for (name, text, _) in crossings_by_hand() {
        let b = step::read(text, "p").unwrap().brep;
        for linear in [0.1, 1e-3] {
            let r = mesh::tessellate(&b, &mesh::MeshOptions::within(linear));
            assert!(matches!(r, Err(Error::Numerical(_))), "{name}: {r:?}");
        }
    }
}

#[test]
fn an_operation_ending_with_the_check_refuses_a_face_that_meets_itself() {
    // A small block cut from a corner of each prism away from where its caps meet themselves.
    for (name, text, corner) in [
        ("line across arc", LINE_ACROSS_ARC, (3.0, 4.0)),
        ("looped cubic", LOOPED_CUBIC, (2.0, 0.0)),
        ("dipping cubic", DIPPING_CUBIC, (10.0, 0.0)),
    ] {
        let b = step::read(text, "p").unwrap().brep;
        let at = Frame::WORLD.translated(Vec3::new(corner.0 - 0.1, corner.1 - 0.1, 1.0));
        let notch = primitive::block(&at, Vec3::new(0.2, 0.2, 3.0), "notch").unwrap();
        match boolean::difference(&b, &notch) {
            Err(Error::InvalidResult(issues)) => assert!(
                issues
                    .iter()
                    .any(|m| m.ends_with("the solid passes through itself")),
                "{name}: {issues:?}"
            ),
            other => panic!("{name}: {:?}", other.map(|r| r.face_count())),
        }
    }
}

#[test]
fn faces_whose_edges_meet_tangent_at_their_vertices_pass() {
    let p = Vec2::new;
    let slot = Profile::outline(vec![
        NamedSegment::line(p(-5.0, -1.0), p(5.0, -1.0), "bottom"),
        NamedSegment::arc(p(5.0, 0.0), 1.0, -PI / 2.0, PI, "right"),
        NamedSegment::line(p(5.0, 1.0), p(-5.0, 1.0), "top"),
        NamedSegment::arc(p(-5.0, 0.0), 1.0, PI / 2.0, PI, "left"),
    ]);
    // A cubic leaving the bottom line along it: its first two control points lie on the line.
    let ctrl = [(4.0, 0.0), (6.0, 0.0), (8.0, 2.0), (8.0, 4.0)];
    let bend = springrep::geom::BSpline::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        ctrl.iter().map(|&(x, y)| Vec3::new(x, y, 0.0)).collect(),
    )
    .unwrap();
    let spline_off_a_line = Profile::outline(vec![
        NamedSegment::line(p(0.0, 0.0), p(4.0, 0.0), "bottom"),
        NamedSegment::new(
            Segment::Spline {
                curve: bend,
                reversed: false,
            },
            "bend",
        ),
        NamedSegment::line(p(8.0, 4.0), p(0.0, 4.0), "top"),
        NamedSegment::line(p(0.0, 4.0), p(0.0, 0.0), "left"),
    ]);
    let block = primitive::block(&Frame::WORLD, Vec3::new(10.0, 8.0, 6.0), "block").unwrap();
    let edges: Vec<EdgeId> = block.edge_ids().collect();
    let rounded = blend::fillet_edges(&block, &edges, 1.5, "round").unwrap();
    let solids = [
        ("slot", extrude(&slot, &Frame::WORLD, 5.0, "slot").unwrap()),
        (
            "spline off a line",
            extrude(&spline_off_a_line, &Frame::WORLD, 5.0, "bend").unwrap(),
        ),
        ("rounded block", rounded),
    ];
    for (name, b) in solids {
        assert!(
            check::check(&b).is_empty(),
            "{name}: {:?}",
            check::check(&b)
        );
        assert!(check::self_crossings(&b).is_empty(), "{name}");
        let imp = step::read(step::write(&b, name).unwrap().as_bytes(), name).unwrap();
        assert!(imp.rejected.is_empty(), "{name}: {:?}", imp.rejected);
        assert!(imp.crossed.is_empty(), "{name}: {:?}", imp.crossed);
    }
}
