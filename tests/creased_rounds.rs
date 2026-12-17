//! Rounds that end on a face cut at a slant: where a round on a leaning edge meets its neighbour's
//! they cross in a crease, and a concave round that runs past a short edge is trimmed by the ramp
//! beyond it.

use std::f64::consts::PI;

use springrep::{
    Error,
    blend::{chamfer_edges, fillet, fillet_edges},
    boolean::{difference, unify, union},
    check,
    geom::Surface,
    loft::{Section, loft},
    math::{Frame, Vec2, Vec3},
    measure,
    profile::Profile,
    sweep::extrude,
    topo::Brep,
};

fn up(z: f64) -> Frame {
    Frame::new(Vec3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

/// A wedge ruled between two rectangles 30 deep, each from `x0` to `x1` on the plane at its `z`.
fn wedge(id: &str, sections: [(f64, f64, f64); 2]) -> Brep {
    let sections = sections.map(|(z, x0, x1)| {
        Section::new(
            Profile::rect(Vec2::new(0.5 * (x0 + x1), 0.0), x1 - x0, 30.0),
            up(z),
        )
    });
    loft(&sections, true, id).unwrap()
}

/// The 20 × 20 × 10 block with its +x top edge cut back along x + z = 15, a 135° edge on the top.
fn leaning_block() -> Brep {
    let block = extrude(
        &Profile::rect(Vec2::ZERO, 20.0, 20.0),
        &up(0.0),
        10.0,
        "block",
    )
    .unwrap();
    let lean = wedge("lean", [(5.0, 10.0, 11.0), (11.0, 4.0, 11.0)]);
    difference(&block, &lean).unwrap()
}

/// A triangular prism 10 tall on the xy plane whose first side is `wall`.
fn corner_cut(id: &str, points: [(f64, f64); 3]) -> Brep {
    let points = points.map(|(x, y)| Vec2::new(x, y));
    extrude(
        &Profile::polygon(&points, &["wall", "top", "back"]),
        &up(0.0),
        10.0,
        id,
    )
    .unwrap()
}

#[test]
fn rounds_on_a_square_and_a_leaning_edge_meet_in_a_crease() {
    let b = fillet(
        &leaning_block(),
        &[("block.end", "block.v_max"), ("block.end", "lean.side")],
        1.5,
        "rim",
    )
    .unwrap();
    assert!(check::check(&unify(&b).unwrap()).is_empty());
}

#[test]
fn rounds_on_a_diagonal_and_a_leaning_edge_meet_in_a_crease() {
    // A vertical wall along y = x + 2 cuts the block's +y corner, meeting the leaning edge at 45°.
    let diag = corner_cut("diag", [(-15.0, -13.0), (15.0, 17.0), (-15.0, 17.0)]);
    let b = fillet(
        &difference(&leaning_block(), &diag).unwrap(),
        &[("block.end", "diag.wall"), ("block.end", "lean.side")],
        1.5,
        "rim",
    )
    .unwrap();
    assert!(check::check(&unify(&b).unwrap()).is_empty());
}

#[test]
fn a_leaning_edges_round_creases_into_diagonal_rounds_at_both_ends() {
    // Walls along y = ±(x + 2) cut both of the block's +x corners, so both ends of the
    // leaning edge's round crease into a diagonal round.
    let diag = corner_cut("diag", [(-15.0, -13.0), (15.0, 17.0), (-15.0, 17.0)]);
    let diag2 = corner_cut("diag2", [(15.0, -17.0), (-15.0, 13.0), (-15.0, -17.0)]);
    let b = difference(&difference(&leaning_block(), &diag).unwrap(), &diag2).unwrap();
    let b = fillet(&b, &[("diag.wall", "diag2.wall")], 3.0, "corner").unwrap();
    let b = fillet(
        &b,
        &[("block.end", "diag.wall"), ("block.end", "lean.side")],
        1.5,
        "rim",
    )
    .unwrap();
    assert!(check::check(&unify(&b).unwrap()).is_empty());
}

#[test]
fn a_concave_round_past_a_short_edge_is_trimmed_by_the_ramp_beyond_it() {
    // A strut 10 × 10 × 10 (x 0–10, y ±5) against a block (x 10–15, y ±15, z 0–15), its top cut
    // back above z = x + 1, which leaves a 1 mm edge of its top at the block. The R2 rounds where
    // its walls meet the block run up to the top; past that 1 mm edge the ramp crosses their strip.
    let rect = |id: &str, cx: f64, w: f64, h: f64, d: f64| {
        extrude(&Profile::rect(Vec2::new(cx, 0.0), w, h), &up(0.0), d, id).unwrap()
    };
    let r = 2.0;
    let block = rect("block", 12.5, 5.0, 30.0, 15.0);
    let strut = rect("strut", 5.0, 10.0, 10.0, 10.0);
    let ramp = wedge("ramp", [(1.0, -1.0, 0.0), (10.5, -1.0, 9.5)]);
    let b = difference(&union(&block, &strut).unwrap(), &ramp).unwrap();
    let b = fillet(
        &b,
        &[
            ("strut.v_min", "block.u_min"),
            ("strut.v_max", "block.u_min"),
        ],
        r,
        "root",
    )
    .unwrap();
    let b = unify(&b).unwrap();
    assert!(check::check(&b).is_empty());
    // Each round's section is the R2 spandrel: at distance u from the block it is
    // L(u) = r − √(r² − (r − u)²) wide, and stands 10 high for u ≤ 1 and 11 − u (the ramp) beyond.
    // With t = r − u and S = √(r² − t²): ∫S dt = (t·S + r²·asin(t/r))/2 and
    // ∫t·S dt = −(r² − t²)^1.5/3.
    let s = |t: f64| (r * r - t * t).max(0.0).sqrt();
    let i0 = |t: f64| 0.5 * (t * s(t) + r * r * (t / r).asin());
    let i1 = |t: f64| -(r * r - t * t).powf(1.5) / 3.0;
    let flat = 10.0 * (r - (i0(r) - i0(r - 1.0)));
    let (t0, t1) = (0.0, r - 1.0);
    let sloped = (11.0 - r) * r * (t1 - t0) + r * (t1 * t1 - t0 * t0) / 2.0
        - ((11.0 - r) * (i0(t1) - i0(t0)) + (i1(t1) - i1(t0)));
    // Block 5 × 30 × 15, the strut less the ramp's 9 × 9 / 2 triangle over its 10 width, and two
    // rounds.
    let want = 2250.0 + (1000.0 - 405.0) + 2.0 * (flat + sloped);
    let got = measure::volume(&b);
    assert!((got - want).abs() < 1e-9 * want, "volume {got} for {want}");
    // Nothing of the rounds is left past the ramp: no face lies on a wall's plane beyond it.
    for f in b.face_ids() {
        if let Surface::Plane(p) = &b.face(f).surface
            && p.frame.z.y.abs() > 1.0 - 1e-12
            && (p.frame.origin.y.abs() - 5.0).abs() < 1e-9
        {
            for lp in &b.face(f).loops {
                for &c in &b.lp(*lp).coedges {
                    let at = b.vertex(b.coedge_start(c)).point;
                    assert!(at.z <= at.x + 1.0 + 1e-9, "a wall face reaches {at:?}");
                }
            }
        }
    }
}

/// The block x, y, z ∈ [`x0`, 20] × [`y0`, 20] × [`z0`, `z0` + 10].
fn box_from(id: &str, x0: f64, y0: f64, z0: f64) -> Brep {
    let r = Profile::rect(
        Vec2::new(0.5 * (20.0 + x0), 0.5 * (20.0 + y0)),
        20.0 - x0,
        20.0 - y0,
    );
    extrude(&r, &up(z0), 10.0, id).unwrap()
}

/// A prism on the outline `points`, `d` deep from `at`.
fn prism(id: &str, points: &[(f64, f64)], at: &Frame, d: f64) -> Brep {
    let points: Vec<Vec2> = points.iter().map(|&(a, b)| Vec2::new(a, b)).collect();
    extrude(&Profile::polygon(&points, &["side"]), at, d, id).unwrap()
}

/// A 20 × 20 × 10 block whose floor meets a wall along y = 12, the wall `side` on its +x side,
/// and a corner block on the outline `corner` between them.
fn pocket(side: Brep, corner: &[(f64, f64)]) -> Brep {
    let parts = [
        side,
        box_from("wall", 0.0, 12.0, 10.0),
        prism("corner", corner, &up(10.0), 10.0),
    ];
    parts.iter().fold(box_from("base", 0.0, 0.0, 0.0), |b, p| {
        union(&b, p).unwrap()
    })
}

/// The pocket whose wall on the +x side leans out from x = 12 at the floor to x = 14 at z = 20,
/// with the corner block cut back to (12 − s, 12), (12, 12 − s).
fn ramp_corner(s: f64) -> Brep {
    let side = Frame::new(Vec3::Y * 20.0, -Vec3::Y, Vec3::X).unwrap();
    let ramp = [(12.0, 10.0), (20.0, 10.0), (20.0, 20.0), (14.0, 20.0)];
    let corner = [
        (12.0 - s, 12.0),
        (12.0, 12.0 - s),
        (14.0, 12.0 - s),
        (14.0, 14.0),
        (12.0 - s, 14.0),
    ];
    pocket(prism("ramp", &ramp, &side, 20.0), &corner)
}

/// The edge along y = 12 where the pocket's floor meets its wall.
fn floor_edge(b: &Brep) -> springrep::topo::EdgeId {
    measure::edge_at(b, Vec3::new(6.0, 12.0, 10.0)).unwrap().0
}

/// Whether chamfering and filleting `b`'s floor edge 1 mm are both refused as unsupported.
fn both_refused(b: &Brep) -> Result<(), String> {
    for blend in [chamfer_edges, fillet_edges] {
        match blend(b, &[floor_edge(b)], 1.0, "c") {
            Err(Error::Unsupported(_)) => {}
            Ok(o) => {
                return Err(format!(
                    "added {}",
                    measure::volume(&o) - measure::volume(b)
                ));
            }
            Err(e) => return Err(format!("{e:?}")),
        }
    }
    Ok(())
}

#[test]
fn a_concave_blend_cut_short_of_a_leaning_wall_past_a_short_edge_is_refused() {
    // A 1 mm blend on the floor edge reaches y = 11 on the floor, past the corner's diagonal foot
    // and onto the ramp's foot along x = 12. Below the corner's face along y = 12 − s it would
    // fill out to the ramp, but the diagonal's plane, carried on, cuts it short of the ramp there.
    for s in [0.3, 0.6, 0.9] {
        assert_eq!(both_refused(&ramp_corner(s)), Ok(()), "s {s}");
    }
    // Where the diagonal reaches past the strip it ends the whole chamfer: the section
    // 0 ≤ z − 10 ≤ y − 11 ≤ 1 runs from x = 0 to x + y = 24 − s, adding ∫₀¹ (13 − s − t)t dt.
    for s in [1.0, 1.2] {
        let b = ramp_corner(s);
        let out = chamfer_edges(&b, &[floor_edge(&b)], 1.0, "c").unwrap();
        assert!(check::check(&out).is_empty());
        let got = measure::volume(&out) - measure::volume(&b);
        let want = (13.0 - s) / 2.0 - 1.0 / 3.0;
        assert!((got - want).abs() < 1e-9, "s {s}: added {got} for {want}");
    }
}

#[test]
fn a_concave_blend_cut_short_of_an_upright_wall_past_a_short_edge_is_refused() {
    // The corner steps back from the diagonal to (12, 11.39) and runs along y = 11.39 to an upright
    // wall at x = 12.2. Below y = 11.39 the blend would fill out to that wall, but the diagonal's
    // plane, carried on, cuts it off at x = 23.4 − y, short of it.
    let corner = [
        (11.4, 12.0),
        (11.95, 11.45),
        (12.0, 11.39),
        (14.0, 11.39),
        (14.0, 14.0),
        (11.4, 14.0),
    ];
    let b = pocket(box_from("upright", 12.2, 0.0, 10.0), &corner);
    assert_eq!(both_refused(&b), Ok(()));
}

#[test]
fn a_concave_blend_past_a_short_edge_fills_to_an_upright_wall_beside_a_rising_gusset() {
    // The pocket with an upright wall at x = 12 and the corner cut back to (11.4, 12), (12, 11.4),
    // and a gusset 2(x − 12) + (y − 11.4) + (z − 10)/2 ≥ 0 that rises from the floor only at
    // (12, 11.4, 10). With t = y − 11 and u = z − 10, the 1 mm chamfer's section 0 ≤ u ≤ t ≤ 1
    // runs from x = 0 to the upright wall for t < 0.4 and to the diagonal x = 12.4 − t past it:
    // ∫[0, 0.4] 12t dt + ∫[0.4, 1] (12.4 − t)t dt = 5.856. The gusset takes what lies past its
    // plane, a depth linear in t and u over the triangles (4/15, 4/15), (0.4, 0), (0.4, 0.4) and
    // (0.4, 0), (0.4, 0.4), (0.8, 0.8), of areas 2/75 and 2/25, 1/30 deep at each centroid.
    let corner = [
        (11.4, 12.0),
        (12.0, 11.4),
        (14.0, 11.4),
        (14.0, 14.0),
        (11.4, 14.0),
    ];
    let b = pocket(box_from("upright", 12.0, 0.0, 10.0), &corner);
    let n = Vec3::new(-2.0, -1.0, -0.5).unit().unwrap();
    let across = Vec3::new(1.0, -2.0, 0.0).unit().unwrap();
    let cut = Frame::new(Vec3::new(12.0, 11.4, 10.0), n, across).unwrap();
    let cut = extrude(&Profile::rect(Vec2::ZERO, 40.0, 40.0), &cut, 20.0, "cut").unwrap();
    let gusset = prism(
        "gusset",
        &[(10.0, 9.0), (14.0, 9.0), (14.0, 14.0), (10.0, 14.0)],
        &up(10.0),
        10.0,
    );
    let b = union(&b, &difference(&gusset, &cut).unwrap()).unwrap();
    let out = chamfer_edges(&b, &[floor_edge(&b)], 1.0, "c").unwrap();
    assert!(check::check(&out).is_empty());
    let got = measure::volume(&out) - measure::volume(&b);
    let want = 5.856 - (2.0 / 75.0 + 2.0 / 25.0) / 30.0;
    assert!((got - want).abs() < 1e-9, "added {got} for {want}");
    let out = fillet_edges(&b, &[floor_edge(&b)], 1.0, "c").unwrap();
    assert!(check::check(&out).is_empty());
}

/// The pocket [`ramp_corner`] with its floor and wall run on to x = −8 and a shelf 0.5 high on the
/// floor there, so the floor edge starts on the shelf's end plane x = 0.
fn shelved_ramp_corner(s: f64) -> Brep {
    let outline = |y0: f64, y1: f64| [(-8.0, y0), (0.0, y0), (0.0, y1), (-8.0, y1)];
    let parts = [
        prism("floor", &outline(0.0, 20.0), &up(0.0), 10.0),
        prism("wall", &outline(12.0, 20.0), &up(10.0), 10.0),
        prism("shelf", &outline(0.0, 12.0), &up(10.0), 0.5),
    ];
    parts
        .iter()
        .fold(ramp_corner(s), |b, p| union(&b, p).unwrap())
}

#[test]
fn a_concave_blend_from_a_shelf_to_a_short_edge_is_ended_by_its_far_end() {
    // The blend ends on the shelf's end plane, open above the shelf, so its end past the short
    // edge alone decides as without the shelf: refused short of the ramp, and where the diagonal
    // reaches past the strip the section runs from x = 0 to x + y = 24 − s. With t = y − 11 it
    // adds ∫ (13 − s − t) over the section: (13 − s)/2 − 1/3 for the chamfer and
    // (13 − s)(1 − π/4) − 1/6 for the fillet.
    for s in [0.3, 0.6, 0.9] {
        assert_eq!(both_refused(&shelved_ramp_corner(s)), Ok(()), "s {s}");
    }
    for s in [1.0, 1.2] {
        let b = shelved_ramp_corner(s);
        let wants = [
            (13.0 - s) / 2.0 - 1.0 / 3.0,
            (13.0 - s) * (1.0 - PI / 4.0) - 1.0 / 6.0,
        ];
        for (blend, want) in [chamfer_edges, fillet_edges].into_iter().zip(wants) {
            let out = blend(&b, &[floor_edge(&b)], 1.0, "c").unwrap();
            assert!(check::check(&out).is_empty(), "s {s}");
            let got = measure::volume(&out) - measure::volume(&b);
            assert!((got - want).abs() < 1e-9, "s {s}: added {got} for {want}");
        }
    }
}
