//! Rounds along the outer underside edge of a band whose side turns a slight corner: an underside
//! that runs flat, rises through a round and on up a ramp, cut to a plan whose side is an arc and
//! then, past a kink of a few degrees, a straight line. The chain turns too far at the kink to roll
//! through, so each run is rolled alone, run on past the kink, and the runs are cut from the band
//! one after the other.

use std::f64::consts::FRAC_PI_2;

use springrep::{
    blend::fillet,
    boolean::intersection,
    check,
    math::{Frame, Vec2, Vec3},
    measure,
    profile::{NamedSegment, Profile},
    sweep::extrude,
    topo::Brep,
};

/// The band: its underside flat along x to the origin, rising through a round R3 and on up a 30°
/// ramp, run along y; cut to a plan stood up z whose side is the arc of radius 40 about
/// (`cx`, −35) from x = −9 to x = `xk`, then a line that leaves the arc turned inward by `kink`
/// radians.
fn band(cx: f64, kink: f64, xk: f64) -> Brep {
    let (rr, a) = (3.0f64, 30f64.to_radians());
    let (sx, cz) = (rr * a.sin(), rr - rr * a.cos());
    let top = cz + (10.0 - sx) * a.tan();
    let q = |x: f64, z: f64| Vec2::new(x, -z);
    let across = extrude(
        &Profile::outline(vec![
            NamedSegment::line(q(-10.0, 20.0), q(-10.0, 0.0), "back"),
            NamedSegment::line(q(-10.0, 0.0), q(0.0, 0.0), "flat"),
            NamedSegment::arc(q(0.0, rr), rr, FRAC_PI_2, -a, "rise"),
            NamedSegment::line(q(sx, cz), q(10.0, top), "ramp"),
            NamedSegment::line(q(10.0, top), q(10.0, 20.0), "front"),
            NamedSegment::line(q(10.0, 20.0), q(-10.0, 20.0), "top"),
        ]),
        &Frame::new(Vec3::new(0.0, -10.0, 0.0), Vec3::Y, Vec3::X).unwrap(),
        20.0,
        "across",
    )
    .unwrap();
    let on = |x: f64| Vec2::new(x, -35.0 + (1600.0 - (x - cx) * (x - cx)).sqrt());
    let (p0, pk) = (on(-9.0), on(xk));
    let angle = |p: Vec2| (p.y + 35.0).atan2(p.x - cx);
    let (a0, ak) = (angle(p0), angle(pk));
    let dir = ak - FRAC_PI_2 - kink;
    let pe = pk + Vec2::new(dir.cos(), dir.sin()) * 9.0;
    let plan = extrude(
        &Profile::outline(vec![
            NamedSegment::line(Vec2::new(-9.0, -8.0), Vec2::new(pe.x, -8.0), "inner"),
            NamedSegment::line(Vec2::new(pe.x, -8.0), pe, "end"),
            NamedSegment::line(pe, pk, "line"),
            NamedSegment::arc(Vec2::new(cx, -35.0), 40.0, ak, a0 - ak, "arc"),
            NamedSegment::line(p0, Vec2::new(-9.0, -8.0), "start"),
        ]),
        &Frame::new(Vec3::new(0.0, 0.0, -5.0), Vec3::Z, Vec3::X).unwrap(),
        30.0,
        "plan",
    )
    .unwrap();
    intersection(&across, &plan).unwrap()
}

/// The band's outer underside edge rounded R0.2 all along: valid, less than the band, and with no
/// face but the band's and the round's, as the end of a run left in a groove past the kink would
/// be.
fn rounded(band: &Brep) -> Brep {
    let out = fillet(
        band,
        &[
            ("across.flat", "plan.arc"),
            ("across.rise", "plan.arc"),
            ("across.rise", "plan.line"),
            ("across.ramp", "plan.line"),
        ],
        0.2,
        "under",
    )
    .unwrap();
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
    assert!(measure::volume(&out) < measure::volume(band));
    assert!(out.face_ids().all(|f| !out.face(f).names.is_empty()));
    out
}

/// The side all but square to the line where the underside's flat meets its rise (the arc's
/// centre 0.15 off it): the round's contact on the underside crosses that line some 8e-4 before the
/// chain reaches it, and the run's own solid has a segment that short. Its contact edge leaves
/// the last segment's end along the face the next segment's blend lies on, and a root of the edge
/// on that face is found within the reach roots are taken in of the vertex the two share: that
/// vertex, and no place where the solid passes through itself.
#[test]
fn a_band_s_round_whose_contact_leads_its_chain_by_a_hair_has_a_sliver_segment() {
    rounded(&band(0.15, 0.087, 0.8));
}

/// The kink slight (2.3°) and on the rise, the arc's centre 12 off: the two runs' rounds are both
/// tangent to the rise, so they are tangent to each other where their contacts with it cross, and
/// the curve they cross along is traced to that point only to within the reach there. The edge of
/// one round's contact and the other round's face meet at that same point, found from the edge:
/// the two are one vertex, where the rise and both rounds meet.
#[test]
fn two_runs_rounds_tangent_to_one_face_meet_where_their_contacts_cross_on_it() {
    let out = rounded(&band(12.0, 0.04, 0.4));
    let mut found = 0;
    for v in out.vertex_ids() {
        let mut rise = false;
        let mut rounds = std::collections::BTreeSet::new();
        for e in out.edge_ids() {
            if out.edge(e).start != v && out.edge(e).end != v {
                continue;
            }
            for &u in out.edge_uses(e) {
                for n in &out.face(out.coedge_face(u)).names {
                    rise |= n.feature == "across" && n.face == "rise";
                    if n.feature == "under" {
                        rounds.insert(n.face.clone());
                    }
                }
            }
        }
        // Where the first run's round of the rise and the arc meets the second's of the rise and
        // the line: at the kink. (A run's own rounds meet on the rise too, where its contact
        // crosses onto it or off it.)
        let p = out.vertex(v).point;
        if rise && rounds.contains("round_1") && rounds.contains("round_2") {
            // On the rise, to within the reach the vertex holds as its tolerance.
            let off = (Vec3::new(p.x, 0.0, p.z - 3.0).norm() - 3.0).abs();
            assert!(off <= out.vertex_tolerance(v), "{off:e} off the rise");
            assert!(out.vertex_tolerance(v) < 1e-3);
            found += 1;
        }
    }
    assert_eq!(found, 1);
}

/// A round is one face for each pair of faces its contacts touch. Along the band whose contact
/// leads its chain by a hair, the contact on the underside crosses from the flat onto the rise
/// just before the chain's edges change there, and from the rise onto the ramp likewise: each
/// round's face ends where its contact changes face, is named for the pair it touches, and runs
/// on through the chain's vertex beside it, where nothing of the ball's changes.
#[test]
fn a_round_is_one_face_for_each_pair_of_faces_its_contacts_touch() {
    let out = rounded(&band(0.15, 0.087, 0.8));
    let mut faces = std::collections::BTreeMap::new();
    for f in out.face_ids() {
        for name in &out.face(f).names {
            if name.feature == "under" {
                *faces.entry(name.face.clone()).or_insert(0) += 1;
            }
        }
    }
    let each: Vec<(String, i32)> = faces.into_iter().collect();
    let one = |k: usize| (format!("round_{k}"), 1);
    assert_eq!(each, [one(0), one(1), one(2), one(3)]);
}
