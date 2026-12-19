//! Blends of the top rim of a double-D shaft (issue #675). Two flats x = h₀ and x = −h₁ cut a shaft
//! of radius `R`, leaving two arcs of the rim, each ending on both flats. With one flat (issue
//! #676), one arc is left, ending on it at both ends, and h₁ = `R` takes nothing.
//!
//! Where `q > h` a flat takes the angle `2·acos(h/q)` from the circle of radius `q`, and where
//! `q ≤ h` it takes nothing. A blend of both arcs that cuts `t(q)` deep at radius `q` takes the
//! integral of `t(q)·q·(2π − 2·acos(min(1, h₀/q)) − 2·acos(min(1, h₁/q)))` over the radii it
//! reaches.
//!
//! Where a flat's top edge is blended too (issue #681), the flat moves in with the arcs: `u` in from
//! the rim it lies at `h − u` and adds its chord `2·√(q² − (h − u)²)` across the circle of radius
//! `q = R − u`.
//!
//! A pocket cut to such an outline has the same arcs round its floor (issues #779 and #780). A
//! fill of them stands as high at each radius as the blend of the shaft's rim cuts deep there, so
//! it adds what that takes.

use std::f64::consts::PI;

use springrep::{
    Error,
    blend::{chamfer_edges, fillet_edges},
    boolean::{difference, union},
    check,
    math::{Frame, Vec2, Vec3},
    measure::{edge_at, volume},
    primitive::{block, cylinder},
    profile::{NamedSegment, Profile},
    rays::Rays,
    sweep::extrude,
    topo::{Brep, EdgeId},
};

const TOP: f64 = 12.0;

/// A shaft of radius `r` and height [`TOP`] with flats at x = `h[0]` and x = −`h[1]`.
fn double_d(r: f64, h: [f64; 2]) -> Brep {
    let t = h.map(|h| (h / r).acos());
    let p = |a: f64| Vec2::new(r * a.cos(), r * a.sin());
    let outline = Profile::outline(vec![
        NamedSegment::arc(Vec2::ZERO, r, t[0], PI - t[0] - t[1], "north"),
        NamedSegment::line(p(PI - t[1]), p(PI + t[1]), "left"),
        NamedSegment::arc(Vec2::ZERO, r, PI + t[1], PI - t[0] - t[1], "south"),
        NamedSegment::line(p(-t[0]), p(t[0]), "right"),
    ]);
    extrude(&outline, &Frame::WORLD, TOP, "d").unwrap()
}

/// A shaft of radius `r` and height [`TOP`] with one flat at x = `h`.
fn d_shaft(r: f64, h: f64) -> Brep {
    let t = (h / r).acos();
    let y = r * t.sin();
    let outline = Profile::outline(vec![
        NamedSegment::arc(Vec2::ZERO, r, t, 2.0 * (PI - t), "arc"),
        NamedSegment::line(Vec2::new(h, -y), Vec2::new(h, y), "flat"),
    ]);
    extrude(&outline, &Frame::WORLD, TOP, "d").unwrap()
}

/// A shaft of radius `r` and height [`TOP`] with three flats `h` from its axis, evenly spaced, the
/// first at x = `h`.
fn three_flats(r: f64, h: f64) -> Brep {
    let a = (h / r).acos();
    let step = 2.0 * PI / 3.0;
    let p = |t: f64| Vec2::new(r * t.cos(), r * t.sin());
    let mut sides = Vec::new();
    for t in [0.0, step, 2.0 * step] {
        sides.push(NamedSegment::line(p(t - a), p(t + a), "flat"));
        sides.push(NamedSegment::arc(
            Vec2::ZERO,
            r,
            t + a,
            step - 2.0 * a,
            "arc",
        ));
    }
    extrude(&Profile::outline(sides), &Frame::WORLD, TOP, "t").unwrap()
}

/// A plate from z = −2 to 6 with `shaft` cut from it: a pocket whose floor at z = 0 has the
/// shaft's outline.
fn pocket(shaft: &Brep) -> Brep {
    let at = Frame::WORLD.translated(Vec3::new(-20.0, -20.0, -2.0));
    let plate = block(&at, Vec3::new(40.0, 40.0, 8.0), "plate").unwrap();
    difference(&plate, shaft).unwrap()
}

/// `body` as built, and turned and moved off the axes, each with its edges through `on`.
fn placed(body: Brep, on: &[Vec3]) -> [(Brep, Vec<EdgeId>); 2] {
    let z = Vec3::new(0.27, -0.43, 0.86);
    let f = Frame::new(Vec3::new(3.1, -7.2, 11.5), z, Vec3::new(0.4, 0.9, 0.13)).unwrap();
    let mut moved = body.clone();
    let turn = [0, 1, 2].map(|i| [f.x, f.y, f.z].map(|a| [a.x, a.y, a.z][i]));
    moved.transform_similar(turn, f.origin).unwrap();
    [(body, Frame::WORLD), (moved, f)].map(|(b, f)| {
        let edges = on
            .iter()
            .map(|&p| edge_at(&b, f.to_world(p)).unwrap().0)
            .collect();
        (b, edges)
    })
}

fn arcs(body: &Brep, r: f64) -> [EdgeId; 2] {
    [r, -r].map(|y| edge_at(body, Vec3::new(0.0, y, TOP)).unwrap().0)
}

/// What a chamfer `d` wide of both arcs takes: it cuts `q − a` deep, where `a = R − d`. With
/// `s = √(q² − h²)`, `∫ q·acos(h/q) = q²/2·acos(h/q) − h·s/2` and
/// `∫ q²·acos(h/q) = q³/3·acos(h/q) − h/6·(q·s + h²·ln(q + s))`.
fn chamfer_takes<const N: usize>(r: f64, h: [f64; N], d: f64) -> f64 {
    let a = r - d;
    let poly = |q: f64| q.powi(3) / 3.0 - a * q * q / 2.0;
    let acos = |h: f64, q: f64| {
        let s = (q * q - h * h).sqrt();
        poly(q) * (h / q).acos() - h / 6.0 * (q * s + h * h * (q + s).ln()) + a * h * s / 2.0
    };
    let flats: f64 = h.iter().map(|&h| acos(h, r) - acos(h, h.max(a))).sum();
    2.0 * PI * (poly(r) - poly(a)) - 2.0 * flats
}

/// What a fillet of radius `f` of both arcs takes: it cuts `f − √(f² − (q − a)²)` deep, where
/// `a = R − f`, integrated by the midpoint rule.
fn fillet_takes<const N: usize>(r: f64, h: [f64; N], f: f64) -> f64 {
    const STEPS: usize = 200_000;
    let a = r - f;
    let dq = f / STEPS as f64;
    (0..STEPS)
        .map(|i| {
            let q = a + (i as f64 + 0.5) * dq;
            let flats: f64 = h.iter().map(|&h| 2.0 * (h / q).min(1.0).acos()).sum();
            let x = q - a;
            (f - (f * f - x * x).sqrt()) * q * (2.0 * PI - flats) * dq
        })
        .sum()
}

/// What a blend `d` wide of both arcs and the flats `cut` takes, cutting `t(u)` deep `u` in from
/// the rim, integrated by the midpoint rule.
fn rim_takes(r: f64, h: [f64; 2], cut: [bool; 2], d: f64, t: impl Fn(f64) -> f64) -> f64 {
    const STEPS: usize = 200_000;
    let du = d / STEPS as f64;
    (0..STEPS)
        .map(|i| {
            let u = (i as f64 + 0.5) * du;
            let q = r - u;
            let flats: f64 = (0..2)
                .map(|k| {
                    let h = if cut[k] { h[k] - u } else { h[k] };
                    let chord = if cut[k] { (q * q - h * h).sqrt() } else { 0.0 };
                    2.0 * (q * (h / q).min(1.0).acos() - chord)
                })
                .sum();
            t(u) * (2.0 * PI * q - flats) * du
        })
        .sum()
}

/// The four edges of a double-D shaft's top rim: its arcs, then the flats at x = `h[0]` and
/// x = −`h[1]`.
fn rim(body: &Brep, r: f64, h: [f64; 2]) -> [EdgeId; 4] {
    let [north, south] = arcs(body, r);
    let [right, left] = [h[0], -h[1]].map(|x| edge_at(body, Vec3::new(x, 0.0, TOP)).unwrap().0);
    [north, south, right, left]
}

/// `body` tilted by `tilt` about x, then turned by `turn` about z, and moved off the origin.
fn turned(mut body: Brep, turn: f64, tilt: f64) -> Brep {
    let (s, c) = turn.sin_cos();
    let (u, v) = tilt.sin_cos();
    let m = [[c, -s * v, s * u], [s, c * v, -c * u], [0.0, u, v]];
    body.transform_similar(m, Vec3::new(13.7, -41.3, 27.1))
        .unwrap();
    body
}

/// Chamfers and fillets `edges` `d` wide, each taking what [`rim_takes`] gives for a shaft of
/// radius `r` with flats `h`, those `cut` blended too.
fn blends_take(body: &Brep, edges: &[EdgeId], (r, h, cut): (f64, [f64; 2], [bool; 2]), d: f64) {
    let out = chamfer_edges(body, edges, d, "c").unwrap();
    took(body, &out, rim_takes(r, h, cut, d, |u| d - u));
    let out = fillet_edges(body, edges, d, "f").unwrap();
    took(body, &out, rim_takes(r, h, cut, d, |u| round(d, u)));
}

/// How deep a fillet of radius `f` cuts `u` in from its edge.
fn round(f: f64, u: f64) -> f64 {
    f - (2.0 * f * u - u * u).sqrt()
}

fn took(body: &Brep, out: &Brep, want: f64) {
    let issues = check::check(out);
    assert!(issues.is_empty(), "{issues:?}");
    let got = volume(body) - volume(out);
    assert!((got - want).abs() <= 1e-6 * want, "{got} vs {want}");
}

fn added(body: &Brep, out: &Brep, want: f64) {
    let issues = check::check(out);
    assert!(issues.is_empty(), "{issues:?}");
    let got = volume(out) - volume(body);
    assert!((got - want).abs() <= 1e-6 * want, "{got} vs {want}");
}

fn under_its_end(out: springrep::Result<Brep>) {
    let Err(Error::InvalidInput(why)) = out else {
        panic!("{:?}", out.map(|b| volume(&b)));
    };
    assert_eq!(
        why,
        "a blend on a circle whose section runs on round it under the face it ends on"
    );
}

// Blended as near the axis as a flat or nearer, both arcs make one ring, and each half of it ends
// on the other along the plane through the axis square to that flat. The section nearer the axis
// than the flat never reaches it, and the two arcs were refused together.
#[test]
fn a_chamfer_of_both_arcs_meets_inside_the_flats() {
    assert!((chamfer_takes(10.0, [9.75; 2], 1.5) - 65.072015).abs() <= 1e-6);
    for (h, d) in [
        ([9.75; 2], 0.25),
        ([9.75; 2], 0.5),
        ([9.75; 2], 1.5),
        ([9.75; 2], 3.0),
        ([9.75, 9.0], 1.5),
    ] {
        let body = double_d(10.0, h);
        let out = chamfer_edges(&body, &arcs(&body, 10.0), d, "c").unwrap();
        took(&body, &out, chamfer_takes(10.0, h, d));
    }
}

#[test]
fn a_fillet_of_both_arcs_meets_inside_the_flats() {
    let body = double_d(10.0, [9.75; 2]);
    for f in [0.25, 1.5] {
        let out = fillet_edges(&body, &arcs(&body, 10.0), f, "f").unwrap();
        took(&body, &out, fillet_takes(10.0, [9.75; 2], f));
    }
}

// With one arc picked, the other stays sharp and nothing ends the chamfer inside the flats. A
// flat milled 1 down from the top leaves a shoulder under it within the chamfer's 1.5, which a
// ring run on past the flat would cut.
#[test]
fn a_chamfer_past_a_flat_with_no_arc_or_no_air_beyond_it_is_refused() {
    let body = double_d(10.0, [9.75; 2]);
    under_its_end(chamfer_edges(&body, &arcs(&body, 10.0)[..1], 1.5, "c"));
    let mut body = cylinder(&Frame::WORLD, 10.0, TOP, "s").unwrap();
    for x in [9.75, -29.75] {
        let at = Frame::WORLD.translated(Vec3::new(x, -20.0, TOP - 1.0));
        let cut = block(&at, Vec3::new(20.0, 40.0, 2.0), "flat").unwrap();
        body = difference(&body, &cut).unwrap();
    }
    under_its_end(chamfer_edges(&body, &arcs(&body, 10.0), 1.5, "c"));
}

// Past the flats the ring runs on only through air. A wall standing 0.1 clear of a flat, and a lug
// on a flat below where the chamfer meets it, keep all their material.
#[test]
fn a_chamfer_of_both_arcs_leaves_what_stands_past_the_flats() {
    let shaft = double_d(10.0, [9.75; 2]);
    let at = Frame::WORLD.translated(Vec3::new(-15.0, -15.0, -2.0));
    let base = block(&at, Vec3::new(30.0, 30.0, 2.0), "base").unwrap();
    let at = Frame::WORLD.translated(Vec3::new(9.85, -5.0, -2.0));
    let wall = block(&at, Vec3::new(3.0, 10.0, TOP + 2.0), "wall").unwrap();
    let body = union(&union(&shaft, &base).unwrap(), &wall).unwrap();
    let out = chamfer_edges(&body, &arcs(&body, 10.0), 1.5, "c").unwrap();
    took(&body, &out, chamfer_takes(10.0, [9.75; 2], 1.5));
    let rays = Rays::new(&out).unwrap();
    assert_eq!(rays.holds(Vec3::new(9.92, 0.0, TOP - 0.5)), Some(true));

    let shaft = double_d(10.0, [7.0; 2]);
    let at = Frame::WORLD.translated(Vec3::new(7.0, -2.0, 0.0));
    let lug = block(&at, Vec3::new(4.0, 4.0, TOP - 1.5), "lug").unwrap();
    let body = union(&shaft, &lug).unwrap();
    let out = chamfer_edges(&body, &arcs(&body, 10.0), 4.0, "c").unwrap();
    took(&body, &out, chamfer_takes(10.0, [7.0; 2], 4.0));
    let rays = Rays::new(&out).unwrap();
    assert_eq!(rays.holds(Vec3::new(9.5, 0.0, TOP - 2.0)), Some(true));
}

// Walls rising past the flats from the shaft's top hold material on the far side of the flats'
// plane, and a corner edge picked at one end of a flat ends the far arc there with it, not on the
// plane between the arcs. Either way the arcs do not make one ring, and each is refused as if
// alone.
#[test]
fn arcs_that_do_not_both_end_across_a_flat_into_air_are_refused() {
    let mut body = cylinder(&Frame::WORLD, 10.0, TOP, "s").unwrap();
    for x in [9.75, -14.75] {
        let at = Frame::WORLD.translated(Vec3::new(x, -5.0, 0.0));
        let wall = block(&at, Vec3::new(5.0, 10.0, TOP + 6.0), "wall").unwrap();
        body = union(&body, &wall).unwrap();
    }
    under_its_end(chamfer_edges(&body, &arcs(&body, 10.0), 1.5, "c"));

    let body = double_d(10.0, [9.75; 2]);
    let y = (10.0_f64 * 10.0 - 9.75 * 9.75).sqrt();
    let corner = edge_at(&body, Vec3::new(9.75, -y, TOP / 2.0)).unwrap().0;
    let [north, south] = arcs(&body, 10.0);
    under_its_end(chamfer_edges(&body, &[north, south, corner], 1.5, "c"));
}

// Flats milled down to the chamfer's depth from the top of a turned shaft meet its section only
// at their corners, and the chamfer takes what it takes between full flats; milled 0.001 short of
// it they leave a shoulder within the section, and it is refused. Either way, wherever the shaft
// is turned about its axis.
#[test]
fn flats_milled_to_the_chamfers_depth_take_it_wherever_the_shaft_is_turned() {
    let z = Vec3::new(0.27, -0.43, 0.86).unit().unwrap();
    for turn in [1.13_f64, 3.89] {
        let x = Vec3::new(turn.cos(), turn.sin(), 0.13);
        let frame = Frame::new(Vec3::new(13.7, -41.3, 27.1), z, x).unwrap();
        for depth in [1.5, 1.499] {
            let mut body = cylinder(&frame, 10.0, TOP, "s").unwrap();
            for x in [9.75, -29.75] {
                let at = frame.translated(frame.x * x + frame.y * -20.0 + frame.z * (TOP - depth));
                let cut = block(&at, Vec3::new(20.0, 40.0, 3.5), "flat").unwrap();
                body = difference(&body, &cut).unwrap();
            }
            let arcs = [10.0, -10.0].map(|y| {
                edge_at(&body, frame.to_world(Vec3::new(0.0, y, TOP)))
                    .unwrap()
                    .0
            });
            let out = chamfer_edges(&body, &arcs, 1.5, "c");
            if depth == 1.5 {
                took(&body, &out.unwrap(), chamfer_takes(10.0, [9.75; 2], 1.5));
            } else {
                under_its_end(out);
            }
        }
    }
}

// A flat milled 1 down leaves a shoulder within the chamfer's 1.5, and a slot cut in from the other
// flat ends on a wall on that flat's plane, facing the axis. The step the shoulder would leave on
// that plane joins the slot's wall, so it adds no face there, only area.
#[test]
fn a_shoulder_past_a_flat_beside_a_wall_on_its_plane_is_refused() {
    let mut body = cylinder(&Frame::WORLD, 10.0, TOP, "s").unwrap();
    for (at, size) in [
        (
            Vec3::new(-29.75, -20.0, -1.0),
            Vec3::new(20.0, 40.0, TOP + 2.0),
        ),
        (
            Vec3::new(9.75, -20.0, TOP - 1.0),
            Vec3::new(20.0, 40.0, 2.0),
        ),
        (Vec3::new(-12.0, -1.5, 5.0), Vec3::new(21.75, 3.0, 5.8)),
    ] {
        let cut = block(&Frame::WORLD.translated(at), size, "cut").unwrap();
        body = difference(&body, &cut).unwrap();
    }
    under_its_end(chamfer_edges(&body, &arcs(&body, 10.0), 1.5, "c"));
}

// One flat takes 0.5 off a shaft of radius 5, and a blend of the one arc left reaches as near the
// axis as the flat or nearer. Its two ends make one ring, which runs round under the flat to meet
// itself. The arc was refused, since part of its section never reaches the flat it ends on.
#[test]
fn one_arc_meets_itself_across_a_d_shafts_flat() {
    let h = [4.5, 5.0];
    assert!((chamfer_takes(5.0, h, 1.0) - 13.483199).abs() <= 1e-6);
    assert!((fillet_takes(5.0, h, 1.0) - 5.776570).abs() <= 1e-6);
    let body = d_shaft(5.0, 4.5);
    let arc = edge_at(&body, Vec3::new(-5.0, 0.0, TOP)).unwrap().0;
    for d in [0.5, 1.0, 2.5] {
        let out = chamfer_edges(&body, &[arc], d, "c").unwrap();
        took(&body, &out, chamfer_takes(5.0, h, d));
    }
    for f in [0.5, 1.0] {
        let out = fillet_edges(&body, &[arc], f, "f").unwrap();
        took(&body, &out, fillet_takes(5.0, h, f));
    }
}

// A flat milled 1 down leaves a shoulder under it within the chamfer's 1.5, which the ring would
// cut.
#[test]
fn one_arc_past_a_shoulder_under_its_flat_is_refused() {
    let shaft = cylinder(&Frame::WORLD, 5.0, TOP, "s").unwrap();
    let at = Frame::WORLD.translated(Vec3::new(4.5, -10.0, TOP - 1.0));
    let cut = block(&at, Vec3::new(10.0, 20.0, 2.0), "flat").unwrap();
    let body = difference(&shaft, &cut).unwrap();
    let arc = edge_at(&body, Vec3::new(-5.0, 0.0, TOP)).unwrap().0;
    under_its_end(chamfer_edges(&body, &[arc], 1.5, "c"));
}

// A blend 5 wide reaches the axis, where its ring has no hole to close round, and is not built.
#[test]
fn one_arc_reaching_the_axis_is_unsupported() {
    let body = d_shaft(5.0, 4.5);
    let arc = edge_at(&body, Vec3::new(-5.0, 0.0, TOP)).unwrap().0;
    for out in [
        chamfer_edges(&body, &[arc], 5.0, "c"),
        fillet_edges(&body, &[arc], 5.0, "f"),
    ] {
        let Err(Error::Unsupported(why)) = out else {
            panic!("{:?}", out.map(|b| volume(&b)));
        };
        assert_eq!(
            why,
            "a blend reaching its circular edge's axis that ends on another face"
        );
    }
}

// With the flats' top edges blended too, each flat moves in as the arcs do and still crosses their
// circle at every depth, so the arcs make one ring as with the flats left sharp, and each flat's
// own piece takes what lies under it. Blended nearer the axis than the flats, the arcs were refused.
#[test]
fn a_blend_of_the_whole_rim_meets_inside_the_flats() {
    let h = [2.75; 2];
    for (f, want) in [(0.2, 0.158204), (1.5, 8.014008)] {
        assert!((rim_takes(3.0, h, [true; 2], f, |u| round(f, u)) - want).abs() <= 1e-6);
    }
    let body = double_d(3.0, h);
    let edges = rim(&body, 3.0, h);
    for d in [0.2, 1.5] {
        blends_take(&body, &edges, (3.0, h, [true; 2]), d);
    }
    blends_take(&body, &edges[..3], (3.0, h, [true, false]), 1.5);
    let h = [9.75, 9.0];
    let body = double_d(10.0, h);
    blends_take(&body, &rim(&body, 10.0, h), (10.0, h, [true; 2]), 2.5);
}

// The one arc of a D shaft and its flat: the arc meets itself across the flat as with the flat left
// sharp. The 1 mm blends were built a little short of what they take.
#[test]
fn one_arc_and_its_flat_meet_across_a_d_shafts_flat() {
    let body = d_shaft(5.0, 4.5);
    let edges =
        [(-5.0, 0.0), (4.5, 0.0)].map(|(x, y)| edge_at(&body, Vec3::new(x, y, TOP)).unwrap().0);
    for d in [1.0, 2.5] {
        blends_take(&body, &edges, (5.0, [4.5, 5.0], [true, false]), d);
    }
}

// A wall standing 0.1 clear of a flat keeps all its material; it lost some of it to the arcs' run
// on past the flat.
#[test]
fn a_blend_of_the_whole_rim_leaves_what_stands_past_the_flats() {
    let shaft = double_d(10.0, [9.75; 2]);
    let at = Frame::WORLD.translated(Vec3::new(-15.0, -15.0, -2.0));
    let base = block(&at, Vec3::new(30.0, 30.0, 2.0), "base").unwrap();
    let at = Frame::WORLD.translated(Vec3::new(9.85, -5.0, -2.0));
    let wall = block(&at, Vec3::new(3.0, 10.0, TOP + 2.0), "wall").unwrap();
    let body = union(&union(&shaft, &base).unwrap(), &wall).unwrap();
    let edges = rim(&body, 10.0, [9.75; 2]);
    blends_take(&body, &edges, (10.0, [9.75; 2], [true; 2]), 1.5);
    let out = chamfer_edges(&body, &edges, 1.5, "c").unwrap();
    let rays = Rays::new(&out).unwrap();
    assert_eq!(rays.holds(Vec3::new(9.92, 0.0, TOP - 0.5)), Some(true));
}

// Flats milled 1 down leave a shoulder under each within the chamfer's 1.5, which the arcs' ring
// would cut, as it would with the flats left sharp. It was built with part of each shoulder cut.
#[test]
fn the_whole_rim_past_a_shoulder_under_its_flats_is_refused() {
    let mut body = cylinder(&Frame::WORLD, 10.0, TOP, "s").unwrap();
    for x in [9.75, -29.75] {
        let at = Frame::WORLD.translated(Vec3::new(x, -20.0, TOP - 1.0));
        let cut = block(&at, Vec3::new(20.0, 40.0, 2.0), "flat").unwrap();
        body = difference(&body, &cut).unwrap();
    }
    under_its_end(chamfer_edges(&body, &rim(&body, 10.0, [9.75; 2]), 1.5, "c"));
}

// The issue's shaft turned and moved off the origin. Cut after the arcs' ring, the flats' pieces
// failed to split the faces it left there, and the fillet was refused.
#[test]
fn a_blend_of_the_whole_rim_of_a_turned_shaft_meets_inside_the_flats() {
    let h = [2.75; 2];
    let body = double_d(3.0, h);
    let edges = rim(&body, 3.0, h);
    let body = turned(body, 3.6251865886418173, 0.2841776662357715);
    blends_take(&body, &edges, (3.0, h, [true; 2]), 1.5);
}

// Picked round the rim, or the arcs and then the left flat before the right, a flat's piece cut
// after an arc's left a solid with open edges, and the fillet was refused.
#[test]
fn a_blend_of_the_whole_rim_of_a_turned_shaft_takes_the_same_however_it_is_picked() {
    let h = [2.75; 2];
    for (turn, tilt, order) in [
        (0.5, 0.3, [0, 3, 1, 2]),
        (3.6251865886418173, 0.2841776662357715, [0, 1, 3, 2]),
    ] {
        let body = double_d(3.0, h);
        let edges = rim(&body, 3.0, h);
        let body = turned(body, turn, tilt);
        blends_take(&body, &order.map(|k| edges[k]), (3.0, h, [true; 2]), 1.5);
    }
}

// A wall's foot filleted with the rim adds its piece before the rim's are cut, and takes off what
// a fillet fills along its 8 mm. The rim's fillet was refused as it was on the shaft alone.
#[test]
fn a_fillet_of_the_whole_rim_of_a_turned_shaft_meets_beside_a_filled_edge() {
    let h = [2.75; 2];
    let at = Frame::WORLD.translated(Vec3::new(-4.0, -4.0, -2.0));
    let base = block(&at, Vec3::new(12.0, 8.0, 2.0), "base").unwrap();
    let at = Frame::WORLD.translated(Vec3::new(7.0, -4.0, -2.0));
    let wall = block(&at, Vec3::new(1.0, 8.0, 5.0), "wall").unwrap();
    let body = union(&union(&double_d(3.0, h), &base).unwrap(), &wall).unwrap();
    let foot = edge_at(&body, Vec3::new(7.0, 0.0, 0.0)).unwrap().0;
    let edges = [&rim(&body, 3.0, h)[..], &[foot]].concat();
    let body = turned(body, 3.6251865886418173, 0.2841776662357715);
    let out = fillet_edges(&body, &edges, 1.5, "f").unwrap();
    let fills = (1.0 - PI / 4.0) * 1.5 * 1.5 * 8.0;
    let takes = rim_takes(3.0, h, [true; 2], 1.5, |u| round(1.5, u));
    took(&body, &out, takes - fills);
}

// A blend 0.2 wide of one arc stays outside the flats, and its contact on the top, at radius 9.8,
// runs on past each end of the arc at 12.839° to the flat at acos(9.75/9.8) = 5.790°. It takes
// half what both arcs take and adds one face, and the points 0.0001 under the top at 6.50° and
// 6.56° lie within its cut. It stopped short of each flat, leaving a cap there.
#[test]
fn one_arc_blended_short_of_the_flats_reaches_both() {
    let h = [9.75; 2];
    assert!((chamfer_takes(10.0, h, 0.2) / 2.0 - 0.548369).abs() <= 1e-6);
    assert!((fillet_takes(10.0, h, 0.2) / 2.0 - 0.233858).abs() <= 1e-6);
    let body = double_d(10.0, h);
    let arc = arcs(&body, 10.0)[0];
    for (out, takes) in [
        (
            chamfer_edges(&body, &[arc], 0.2, "c"),
            chamfer_takes(10.0, h, 0.2),
        ),
        (
            fillet_edges(&body, &[arc], 0.2, "f"),
            fillet_takes(10.0, h, 0.2),
        ),
    ] {
        let out = out.unwrap();
        assert_eq!(out.face_count(), 7);
        took(&body, &out, takes / 2.0);
        let rays = Rays::new(&out).unwrap();
        for p in [[9.746, 1.11], [9.746, 1.12], [-9.746, 1.11], [-9.746, 1.12]] {
            assert_eq!(rays.holds(Vec3::new(p[0], p[1], TOP - 1e-4)), Some(false));
        }
    }
}

// Blended just short of a D shaft's flat depth, the one arc runs on from both ends nearly to the
// plane through the axis square to the flat. It stops short of that plane, where its ends would
// meet, and so is neither closed into a ring nor refused.
#[test]
fn one_arc_blended_just_short_of_a_d_shafts_flat_depth_reaches_it() {
    for (r, h, d) in [(5.0, 4.5, 0.499), (10.0, 9.75, 0.249)] {
        let body = d_shaft(r, h);
        let arc = edge_at(&body, Vec3::new(-r, 0.0, TOP)).unwrap().0;
        for (out, takes) in [
            (
                chamfer_edges(&body, &[arc], d, "c"),
                chamfer_takes(r, [h, r], d),
            ),
            (
                fillet_edges(&body, &[arc], d, "f"),
                fillet_takes(r, [h, r], d),
            ),
        ] {
            let out = out.unwrap();
            assert_eq!(out.face_count(), 5);
            took(&body, &out, takes);
        }
    }
}

// A flat takes 1 off a pocket of radius 5, and a fill of the floor's one arc ends on it at both
// ends. Exactly 1 wide, the fill's contact touches the middle of the flat, where its ends meet; 1.5
// wide, its two ends make one ring that runs round past the flat into the body to meet itself. It
// was refused at both, since part of its section never reaches the flat it ends on.
#[test]
fn a_pocket_floor_fill_meets_itself_across_its_flat() {
    let h = [4.0, 5.0];
    for (d, [chamfer, fillet]) in [
        (0.9, [9.876154, 4.269142]),
        (1.0, [12.172924, 5.262582]),
        (1.5, [27.277020, 11.781985]),
    ] {
        assert!((chamfer_takes(5.0, h, d) - chamfer).abs() <= 1e-6);
        assert!((fillet_takes(5.0, h, d) - fillet).abs() <= 1e-6);
    }
    for (body, arc) in placed(pocket(&d_shaft(5.0, 4.0)), &[Vec3::new(-5.0, 0.0, 0.0)]) {
        for d in [0.9, 1.0, 1.5] {
            let out = chamfer_edges(&body, &arc, d, "c").unwrap();
            added(&body, &out, chamfer_takes(5.0, h, d));
            let out = fillet_edges(&body, &arc, d, "f").unwrap();
            added(&body, &out, fillet_takes(5.0, h, d));
        }
    }
}

// Three flats each take 0.5 off a pocket of radius 5, and fills 1 wide of all three floor arcs
// reach nearer the axis than the flats, where they make one ring. They were refused together.
#[test]
fn three_pocket_floor_fills_meet_across_their_flats() {
    let h = [4.5; 3];
    for (d, [chamfer, fillet]) in [(0.4, [1.540955, 0.644399]), (1.0, [11.128064, 4.448249])] {
        assert!((chamfer_takes(5.0, h, d) - chamfer).abs() <= 1e-6);
        assert!((fillet_takes(5.0, h, d) - fillet).abs() <= 1e-6);
    }
    let step = 2.0 * PI / 3.0;
    let on =
        [0.5, 1.5, 2.5].map(|i| Vec3::new(5.0 * (i * step).cos(), 5.0 * (i * step).sin(), 0.0));
    for (body, arcs) in placed(pocket(&three_flats(5.0, 4.5)), &on) {
        for d in [0.4, 1.0] {
            let out = chamfer_edges(&body, &arcs, d, "c").unwrap();
            added(&body, &out, chamfer_takes(5.0, h, d));
            let out = fillet_edges(&body, &arcs, d, "f").unwrap();
            added(&body, &out, fillet_takes(5.0, h, d));
        }
    }
}

// A window 0.2 high through the pocket's flat, 0.2 above the floor, leaves bare the end of a 1.5
// chamfer that the ring past the flat would trim there. A 1.5 fillet stands under 0.1 high where it
// meets the window, and adds what it adds without it.
#[test]
fn a_pocket_floor_fill_bared_by_a_window_in_its_flat_is_refused() {
    let at = Frame::WORLD.translated(Vec3::new(3.9, -0.5, 0.2));
    let window = block(&at, Vec3::new(0.6, 1.0, 0.2), "window").unwrap();
    let body = difference(&pocket(&d_shaft(5.0, 4.0)), &window).unwrap();
    for (body, arc) in placed(body, &[Vec3::new(-5.0, 0.0, 0.0)]) {
        under_its_end(chamfer_edges(&body, &arc, 1.5, "c"));
        let out = fillet_edges(&body, &arc, 1.5, "f").unwrap();
        added(&body, &out, fillet_takes(5.0, [4.0, 5.0], 1.5));
    }
}

// A hole 0.3 across drilled through the floor 0.2 inside the pocket's flat lies under a 1.5 fill's
// ring past the flat, which would close over it.
#[test]
fn a_pocket_floor_fill_over_a_hole_inside_its_flat_is_refused() {
    let at = Frame::WORLD.translated(Vec3::new(3.8, 0.0, -3.0));
    let hole = cylinder(&at, 0.15, 5.0, "hole").unwrap();
    let body = difference(&pocket(&d_shaft(5.0, 4.0)), &hole).unwrap();
    for (body, arc) in placed(body, &[Vec3::new(-5.0, 0.0, 0.0)]) {
        under_its_end(chamfer_edges(&body, &arc, 1.5, "c"));
        under_its_end(fillet_edges(&body, &arc, 1.5, "f"));
    }
}
