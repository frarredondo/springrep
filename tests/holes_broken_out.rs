//! Holes widened until they break out of a side or into another hole, and sides drafted until they
//! cut into a hole beside them.
use springrep::{
    Error, Result,
    boolean::{difference, union},
    check, edit,
    math::{Frame, Vec2, Vec3},
    measure,
    mesh::{self, MeshOptions},
    pick::faces_named,
    primitive::{block, cylinder},
    profile::Profile,
    step,
    sweep::extrude,
    topo::{Brep, FaceId},
};
use std::f64::consts::PI;

const W: f64 = 40.0;
const D: f64 = 30.0;
const H: f64 = 8.0;

/// The world frame, and one turned and moved off it.
fn placings() -> [Frame; 2] {
    let axis = Vec3::new(0.3, -0.5, 0.8);
    let turned = Frame::new(Vec3::new(7.0, -3.0, 2.0), axis, Vec3::new(1.0, 0.4, 0.0));
    [Frame::WORLD, turned.unwrap()]
}

fn at(fr: &Frame, x: f64, y: f64, z: f64) -> Frame {
    fr.translated(fr.x * x + fr.y * y + fr.z * z)
}

fn drill(b: &Brep, fr: &Frame, [x, y]: [f64; 2], r: f64, name: &str) -> Brep {
    difference(b, &cylinder(&at(fr, x, y, -1.0), r, H + 2.0, name).unwrap()).unwrap()
}

fn plate(fr: &Frame) -> Brep {
    block(fr, Vec3::new(W, D, H), "stock").unwrap()
}

fn face(b: &Brep, name: &str) -> FaceId {
    let found = faces_named(b, name);
    assert_eq!(found.len(), 1, "{name}");
    *found.first().unwrap()
}

fn widened(b: &Brep, holes: &[&str], by: f64) -> Result<Brep> {
    edit::offset_faces(b, &holes.iter().map(|h| (face(b, h), -by)).collect())
}

/// Holds `b` and its STEP round trip to one sound solid of this volume, area and face count.
fn holds(b: &Brep, volume: f64, area: f64, faces: usize) {
    let text = step::write(b, "part").unwrap();
    let back = step::read_part(text.as_bytes(), "back").unwrap();
    for b in [b, &back] {
        assert!(check::check(b).is_empty(), "{:?}", check::check(b));
        assert_eq!(b.solid_ids().count(), 1);
        assert_eq!(b.face_count(), faces);
        let (a, v) = measure::area_and_volume(b);
        assert!((v - volume).abs() < 1e-7 * volume, "{v} for {volume}");
        assert!((a - area).abs() < 1e-7 * area, "{a} for {area}");
        let mesh = mesh::tessellate(b, &MeshOptions::new(0.01, 0.2)).unwrap();
        assert!(mesh::report(b, &mesh, b.solid_ids().next().unwrap()).watertight());
    }
}

/// The area of a disc of radius `r` short of a line `e` past its centre, the arc's length there
/// and the chord.
fn short_of(r: f64, e: f64) -> (f64, f64, f64) {
    let a = (e / r).acos();
    let s = r * a.sin();
    (r * r * (PI - a) + e * s, 2.0 * r * (PI - a), 2.0 * s)
}

#[test]
fn a_hole_widened_through_a_side_opens_a_notch() {
    // Its axis 5 inside each side in turn; the disc keeps the part short of the side.
    let sides = [
        ([5.0, 12.0], "stock.u_min"),
        ([W - 5.0, 12.0], "stock.u_max"),
        ([17.0, 5.0], "stock.v_min"),
        ([17.0, D - 5.0], "stock.v_max"),
    ];
    for fr in placings() {
        for (c, side) in sides {
            let part = drill(&plate(&fr), &fr, c, 3.0, "bore");
            for r in [5.0001, 6.5] {
                let out = widened(&part, &["bore.side"], r - 3.0).unwrap();
                let (disc, arc, chord) = short_of(r, 5.0);
                let plan = W * D - disc;
                let rim = 2.0 * (W + D) - chord + arc;
                holds(&out, plan * H, 2.0 * plan + rim * H, 8);
                assert_eq!(faces_named(&out, side).len(), 2);
                assert!(out.face(face(&out, "bore.side")).reversed);
                for end in ["stock.start", "stock.end"] {
                    assert_eq!(out.face(face(&out, end)).loops.len(), 1);
                }
            }
        }
    }
}

#[test]
fn a_hole_widened_through_the_corner_of_a_prism_takes_two_sides() {
    // A right triangle's corner lies 3√2 from the hole's axis, within the grown radius 5. The
    // grown disc holds the corner's 3 × 3 square, a sector past it, and a strip along each leg.
    let leg = 24.0;
    let tri = [Vec2::ZERO, Vec2::new(leg, 0.0), Vec2::new(0.0, leg)];
    let prism = extrude(
        &Profile::polygon(&tri, &["foot", "slope", "back"]),
        &Frame::WORLD,
        H,
        "stock",
    )
    .unwrap();
    let part = drill(&prism, &Frame::WORLD, [3.0, 3.0], 2.0, "bore");
    let out = widened(&part, &["bore.side"], 3.0).unwrap();
    // The arc runs from (7, 0) to (0, 7): a right angle, and asin(3/5) more at either end.
    let turn = PI / 2.0 + 2.0 * 0.6f64.asin();
    let taken = 9.0 + 2.0 * (3.0 * 4.0 / 2.0) + 25.0 * turn / 2.0;
    let plan = leg * leg / 2.0 - taken;
    let rim = leg * 2f64.sqrt() + 2.0 * (leg - 7.0) + 5.0 * turn;
    holds(&out, plan * H, 2.0 * plan + rim * H, 6);
}

#[test]
fn a_blind_hole_widened_through_a_side_keeps_its_floor() {
    let tool = cylinder(&at(&Frame::WORLD, 5.0, 12.0, 3.0), 3.0, H, "bore").unwrap();
    let part = difference(&plate(&Frame::WORLD), &tool).unwrap();
    let out = widened(&part, &["bore.side"], 3.0).unwrap();
    let (disc, arc, chord) = short_of(6.0, 5.0);
    let deep = H - 3.0;
    let area = 2.0 * (W * D + (W + D) * H) + (arc - chord) * deep;
    holds(&out, W * D * H - disc * deep, area, 8);
}

#[test]
fn holes_widened_into_one_another_open_into_one() {
    // Axes 12 apart: one widened to 9 into the other of radius 5, or both widened by 3.
    for fr in placings() {
        let one = drill(&plate(&fr), &fr, [13.0, 15.0], 4.0, "one");
        let part = drill(&one, &fr, [25.0, 15.0], 5.0, "two");
        for (names, by, r, q) in [
            (&["one.side"][..], 5.0, 9.0, 5.0),
            (&["one.side", "two.side"][..], 3.0, 7.0, 8.0),
        ] {
            let out = widened(&part, names, by).unwrap();
            // The circles' common chord stands `m` from the first axis.
            let m = (144.0 + r * r - q * q) / 24.0;
            let (a, p, _) = short_of(r, m);
            let (b, s, _) = short_of(q, 12.0 - m);
            let plan = W * D - a - b;
            let rim = 2.0 * (W + D) + p + s;
            holds(&out, plan * H, 2.0 * plan + rim * H, 8);
        }
    }
}

#[test]
fn a_hole_widened_past_the_plate_or_under_a_boss_is_refused() {
    let part = drill(
        &plate(&Frame::WORLD),
        &Frame::WORLD,
        [20.0, 15.0],
        3.0,
        "bore",
    );
    assert!(matches!(
        widened(&part, &["bore.side"], 30.0),
        Err(Error::InvalidInput(_))
    ));
    // The hole would undercut the boss, whose foot its rim meets.
    let boss = cylinder(&at(&Frame::WORLD, 28.0, 15.0, H), 3.0, 4.0, "boss").unwrap();
    let raised = union(&part, &boss).unwrap();
    assert!(widened(&raised, &["bore.side"], 1.0).is_ok());
    assert!(matches!(
        widened(&raised, &["bore.side"], 4.0),
        Err(Error::InvalidInput(_))
    ));
}

/// The volume and area of a hole of radius `r` and depth `h` down from the top of a plate, cut
/// short by a side leaning in by `t` per unit height from `cx` before the hole's axis at its foot:
/// what is left of the hole, of its wall, of its top, and what the hole takes of the leaning side.
/// The part of the disc short of the line `u` past its axis is `D(u)`, and
/// `∫ D = u·D(u) + ⅔(r² − u²)^{3/2}` up to `u`.
fn leaned(cx: f64, r: f64, t: f64, h: f64) -> [f64; 4] {
    let u = t * h - cx;
    let (short, arc, chord) = short_of(r, u);
    let s = chord / 2.0;
    let gone = (u * short + 2.0 / 3.0 * s * s * s) / t;
    // The wall short of the line `v` is `2r·acos(−v/r)` round, whose integral up to `u` is
    // `2r(u·β + s)`, `β` the half angle at `u`.
    let wall = (u * arc + 2.0 * r * s) / t;
    [
        PI * r * r * h - gone,
        2.0 * PI * r * h - wall,
        PI * r * r - short,
        (1.0 + t * t).sqrt() * short / t,
    ]
}

fn drafted(b: &Brep, fr: &Frame, sides: &[&str], z: f64, t: f64) -> Result<Brep> {
    let faces: Vec<FaceId> = sides.iter().map(|s| face(b, s)).collect();
    edit::draft(b, &faces, &at(fr, 0.0, 0.0, z), t.atan())
}

#[test]
fn a_side_drafted_into_a_hole_is_the_plate_cut_by_the_tilted_plane() {
    let (cx, r) = (6.0, 4.0);
    for fr in placings() {
        let part = drill(&plate(&fr), &fr, [cx, 13.0], r, "bore");
        for x in [4.0, 6.0, 8.5] {
            let t = x / H;
            let out = drafted(&part, &fr, &["stock.u_min"], 0.0, t).unwrap();
            let [hole, wall, top, mouth] = leaned(cx, r, t, H);
            let volume = W * D * H - D * t * H * H / 2.0 - hole;
            let area = W * D - PI * r * r + (W - x) * D - top
                + D * H
                + 2.0 * (W * H - x * H / 2.0)
                + (1.0 + t * t).sqrt() * D * H
                - mouth
                + wall;
            holds(&out, volume, area, 7);
            assert_eq!(out.face(face(&out, "stock.u_min")).loops.len(), 1);
            assert_eq!(out.face(face(&out, "stock.end")).loops.len(), 1);
        }
    }
}

#[test]
fn sides_drafted_into_holes_together_each_cut_their_own() {
    // Two opposite sides and one beside them lean in alike, each corner mitred.
    let (cx, r, x) = (6.0, 4.0, 5.0);
    let fr = Frame::WORLD;
    let one = drill(&plate(&fr), &fr, [cx, 15.0], r, "one");
    let part = drill(&one, &fr, [W - cx, 15.0], r, "two");
    let t = x / H;
    let sides = ["stock.u_min", "stock.u_max", "stock.v_min"];
    let out = drafted(&part, &fr, &sides, 0.0, t).unwrap();
    let [hole, wall, top, mouth] = leaned(cx, r, t, H);
    // Each level is W − 2t·z by D − t·z.
    let volume =
        W * D * H - t * (W + 2.0 * D) * H * H / 2.0 + 2.0 * t * t * H.powi(3) / 3.0 - 2.0 * hole;
    let slope = (1.0 + t * t).sqrt();
    let ends = slope * (D * H - x * H / 2.0);
    let area = W * D - 2.0 * PI * r * r + (W - 2.0 * x) * (D - x) - 2.0 * top
        + 2.0 * (ends - mouth + wall)
        + slope * (W * H - x * H)
        + (W * H - x * H);
    holds(&out, volume, area, 8);
}

#[test]
fn a_side_drafted_about_its_middle_leans_out_below_and_into_the_hole_above() {
    let (cx, r) = (5.0, 3.0);
    for fr in placings() {
        let part = drill(&plate(&fr), &fr, [cx, 13.0], r, "bore");
        let (t, half) = (4.0 / (H / 2.0), H / 2.0);
        let out = drafted(&part, &fr, &["stock.u_min"], half, t).unwrap();
        // As much leans out below as in above, but for the hole.
        let [hole, wall, top, mouth] = leaned(cx, r, t, half);
        let round = PI * r * r;
        let volume = W * D * H - round * half - hole;
        let area = 2.0 * W * D - round - top + D * H + 2.0 * W * H + (1.0 + t * t).sqrt() * D * H
            - mouth
            + 2.0 * PI * r * half
            + wall;
        holds(&out, volume, area, 7);
    }
}

#[test]
fn a_side_drafted_past_the_whole_plate_or_beside_a_ledge_is_refused() {
    let fr = Frame::WORLD;
    let part = drill(&plate(&fr), &fr, [6.0, 13.0], 4.0, "bore");
    // Hinged 100 below the plate, the side passes its far one before it reaches it.
    assert!(drafted(&part, &fr, &["stock.u_min"], -100.0, 1.0).is_err());
    assert!(edit::draft(&part, &[face(&part, "stock.u_min")], &fr, 2.0).is_err());
    // Hinged at its top, the side's foot would leave the ledge it stands on, which would have to
    // grow in under the plate: cutting off what lies past the plane would take the ledge too.
    let ledge = block(
        &at(&fr, -10.0, 0.0, -5.0),
        Vec3::new(W + 10.0, D, 5.0),
        "ledge",
    )
    .unwrap();
    let raised = union(&part, &ledge).unwrap();
    let side = face(&raised, "stock.u_min");
    assert!(edit::draft(&raised, &[side], &at(&fr, 0.0, 0.0, H), -0.7).is_err());
}
