//! The top rim of a boss whose two spline walls meet at sharp corners, blended in one call. The
//! walls are cubics, C² at their knots, across which a blend's sections fit only at the second
//! order: cut at the knots each piece fits at the fourth.

use springrep::{
    blend::{chamfer_edges, fillet_edges},
    boolean::{intersection, union},
    check,
    geom::{BSpline, Curve, Surface},
    math::{Frame, Vec2, Vec3},
    profile::{NamedSegment, Profile, Segment},
    sweep::extrude,
    topo::{Brep, EdgeId},
};

/// The lens two beans of 10 control points share, one the other turned half a turn about (5, 0),
/// standing 4 high on a block.
fn boss() -> Brep {
    let bean = |turned: bool, name: &str| {
        let poles: Vec<Vec3> = (0..10)
            .map(|k| {
                let t = std::f64::consts::TAU * k as f64 / 10.0;
                let (x, y) = (14.0 * t.cos(), 8.0 * t.sin() + 5.0 * (2.0 * t).cos());
                if turned {
                    Vec3::new(10.0 - x, -y, 0.0)
                } else {
                    Vec3::new(x, y, 0.0)
                }
            })
            .collect();
        let side = Segment::Spline {
            curve: BSpline::periodic_uniform(3, &poles).unwrap(),
            reversed: false,
        };
        let profile = Profile::outline(vec![NamedSegment::new(side, "side")]);
        let below = Frame::new(Vec3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
        extrude(&profile, &below, 5.0, name).unwrap()
    };
    let at = Frame::new(Vec3::new(5.0, 0.0, -8.0), Vec3::Z, Vec3::X).unwrap();
    let block = extrude(&Profile::rect(Vec2::ZERO, 26.0, 20.0), &at, 8.0, "block").unwrap();
    let lens = intersection(&bean(false, "a"), &bean(true, "b")).unwrap();
    union(&block, &lens).unwrap()
}

/// The edges round the boss's top, each wall's cut where its closed spline starts.
fn rim(s: &Brep) -> Vec<EdgeId> {
    s.edge_ids()
        .filter(|&e| {
            let x = s.edge(e);
            x.curve.as_ref().is_some_and(|c| {
                [0.0, 0.3, 1.0]
                    .iter()
                    .all(|f| (c.eval(x.range.0 + (x.range.1 - x.range.0) * f).z - 4.0).abs() < 1e-9)
            })
        })
        .collect()
}

/// The most knot spans of any spline edge and, along either parameter, of any spline face.
fn most_spans(s: &Brep) -> (usize, usize) {
    let edges = s
        .edge_ids()
        .filter_map(|e| match s.edge(e).curve.as_ref()? {
            Curve::BSpline(b) => Some(b.control_points().len()),
            Curve::Intersection(c) => Some(c.approx.control_points().len()),
            _ => None,
        });
    let faces = s.face_ids().filter_map(|f| match &s.face(f).surface {
        Surface::Nurbs(n) => Some(n.counts().0.max(n.counts().1)),
        _ => None,
    });
    (edges.max().unwrap_or(0), faces.max().unwrap_or(0))
}

// The lens runs across five knots of each wall, and a piece between two of them fits by 128 or 256
// sections. Fitted whole each blend took 4096, and every edge beside it as many knots.
#[test]
fn a_rim_s_blend_is_cut_at_its_walls_knots_rather_than_finely_fitted_across_them() {
    let s = boss();
    let rim = rim(&s);
    assert!(rim.len() >= 2, "{}", rim.len());
    for made in [
        chamfer_edges(&s, &rim, 1.0, "blend").unwrap(),
        fillet_edges(&s, &rim, 1.0, "blend").unwrap(),
    ] {
        assert_eq!(check::check(&made), vec![]);
        let (edges, faces) = most_spans(&made);
        assert!(edges <= 1000 && faces <= 1000, "{edges} {faces}");
        assert!(faces > 100, "{faces}");
    }
}
