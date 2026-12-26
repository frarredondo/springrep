//! Round bars joined end to end a few nanometres to 0.1 µm out of line (#1090). Each end face keeps
//! a crescent where one bar overhangs the other, between two circles that part at a tiny angle and
//! run closer together than their chords sag. The crescents mesh, whatever the turn between the
//! bars' seams, and the mesh is closed.

use std::f64::consts::{PI, TAU};

use springrep::{
    boolean::union,
    check,
    math::{Frame, Transform, Vec2, Vec3},
    measure,
    mesh::{MeshOptions, report, tessellate},
    primitive::{cone, cylinder},
    profile::Profile,
    sweep::{extrude, revolve},
    topo::Brep,
};

/// Unites `a` and `b` in both orders, checks each union's volume and area against the closed
/// forms, and that it meshes closed. A mesh within `linear` of the faces is off in volume by no
/// more than `linear` over their whole area.
fn meshes_closed(name: &str, a: &Brep, b: &Brep, volume: f64, area: f64, size: f64) {
    for (order, u) in [("a + b", union(a, b)), ("b + a", union(b, a))] {
        let u = u.unwrap_or_else(|e| panic!("{name}, {order}: {e}"));
        assert!(check::check(&u).is_empty(), "{name}, {order}");
        let (v, s) = (measure::volume(&u), measure::area(&u));
        assert!((v / volume - 1.0).abs() < 1e-7, "{name}, {order}: {v}");
        assert!((s / area - 1.0).abs() < 1e-7, "{name}, {order}: {s}");
        for (linear, angular) in [(0.004 * size, 0.2), (0.05 * size, 0.5)] {
            let opt = MeshOptions::new(linear, angular);
            let mesh = tessellate(&u, &opt).unwrap_or_else(|e| panic!("{name}, {order}: {e}"));
            let solids: Vec<_> = u.solid_ids().collect();
            assert_eq!(solids.len(), 1, "{name}, {order}");
            let r = report(&u, &mesh, solids[0]);
            assert!(r.watertight(), "{name}, {order}: {r:?}");
            assert!((r.volume - v).abs() < linear * s, "{name}, {order}: {r:?}");
        }
    }
}

/// `z` up, `step` to the side in the direction `along`, the seam turned to `seam`.
fn stood_on(z: f64, step: f64, along: f64, seam: f64) -> Frame {
    let at = Vec3::new(step * along.cos(), step * along.sin(), z);
    Frame::new(at, Vec3::Z, Vec3::new(seam.cos(), seam.sin(), 0.0)).unwrap()
}

/// The area of the two crescents where two discs of radius `r` a small `step` apart overhang each
/// other: πr² less the lens they share, for each. To first order it is 4 r `step`.
fn crescents(r: f64, step: f64) -> f64 {
    let half = 0.5 * step;
    let lens = 2.0 * r * r * (half / r).acos() - step * (r * r - half * half).sqrt();
    2.0 * (PI * r * r - lens)
}

#[test]
fn two_bars_a_hair_out_of_line_mesh_at_any_turn_of_their_seams() {
    let turned = Transform::rotation(Vec3::new(3.0, -1.0, 2.0), Vec3::new(0.3, -0.5, 0.8), 1.1);
    for size in [0.3, 1.0, 10.0] {
        let (r, h) = (2.5 * size, 3.0 * size);
        for (step, along, seam) in [(3e-6, 0.0, 0.9), (1e-5, 0.5, 2.7), (2e-5, 2.0, 4.5)] {
            let name = format!("size {size}, step {step:e} along {along}, seam {seam}");
            let mut a = cylinder(&Frame::WORLD, r, h, "a").unwrap();
            let mut b = cylinder(&stood_on(h, step, along, seam), r, h, "b").unwrap();
            if seam > 1.0 {
                a.transform(&turned);
                b.transform(&turned);
            }
            let volume = 2.0 * PI * r * r * h;
            let area = 4.0 * PI * r * h + 2.0 * PI * r * r + crescents(r, step);
            meshes_closed(&name, &a, &b, volume, area, size);
        }
    }
}

#[test]
fn a_cone_on_a_bar_a_hair_out_of_line_meshes() {
    let (r, top, h) = (2.5f64, 1.5f64, 4.0f64);
    let slant = (h * h + (r - top) * (r - top)).sqrt();
    for (step, along, seam) in [(5e-6, 0.4, 0.9), (2e-5, 1.3, 2.2)] {
        let bar = cylinder(&Frame::WORLD, r, h, "bar").unwrap();
        let tip = cone(&stood_on(h, step, along, seam), r, top, h, "tip").unwrap();
        let volume = PI * h * (r * r + (r * r + r * top + top * top) / 3.0);
        let area = 2.0 * PI * r * h
            + PI * (r + top) * slant
            + PI * (r * r + top * top)
            + crescents(r, step);
        let name = format!("step {step:e} along {along}, seam {seam}");
        meshes_closed(&name, &bar, &tip, volume, area, 1.0);
    }
}

/// A tube bent in a plane 12.6° off level: a straight run, a bend, and an end run turned from a
/// rectangle, on a plane whose angle is rounded to four decimals of a degree. That sets the end run
/// 8e-6 to the side of the bend's end and tips it by 1e-7 rad.
#[test]
fn a_bent_tube_whose_end_run_is_rounded_off_line_meshes() {
    let (r, sweep, run, end) = (2.5, 54.814096016329565f64.to_radians(), 23.255, 9.0);
    let across = |x: f64| Frame::new(Vec3::new(x, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let straight = extrude(
        &Profile::circle(Vec2::ZERO, 2.0 * r),
        &across(69.925),
        run,
        "run",
    );
    let corner = across(93.18);
    let (hub, on) = (
        Vec2::new(114.81400829734305, -25.655115963098684),
        Vec2::new(116.99472379710689, -15.895788122048884),
    );
    let line = |f: &Frame, a: Vec2, b: Vec2| (f.at(a.x, a.y), f.at(b.x, b.y) - f.at(a.x, a.y));
    let (at, dir) = line(&corner, hub, on);
    let circle = Profile::circle(Vec2::ZERO, 2.0 * r);
    let bend = revolve(&circle, &corner, at, dir, sweep, "bend").unwrap();

    let tilt = (-12.5958f64).to_radians();
    let level = Frame::new(Vec3::ZERO, Vec3::new(0.0, -tilt.sin(), tilt.cos()), Vec3::X).unwrap();
    let rect = [
        Vec2::new(189.33002403007788, 49.854444954353745),
        Vec2::new(187.28680730863869, 51.29502311232758),
        Vec2::new(192.47288867734449, 58.65060330950867),
        Vec2::new(194.51610539878368, 57.210025151534836),
    ];
    let rect = Profile::polygon(&rect, &["a", "b", "c", "d"])
        .normalized()
        .unwrap();
    let (at, dir) = line(
        &level,
        Vec2::new(188.75379276688835, 49.03715826577807),
        Vec2::new(195.0923366619732, 58.027311840110514),
    );
    let last = revolve(&rect, &level, at, dir, TAU, "end").unwrap();

    // Pappus: a bend is as long as the way of its section's centre.
    let bent = hub.norm() * sweep;
    let step = 8e-6;
    let of = |long: f64| {
        (
            PI * r * r * long,
            2.0 * PI * r * (long + r) + crescents(r, step),
        )
    };
    let (volume, area) = of(bent + end);
    meshes_closed("bend and end run", &bend, &last, volume, area, 1.0);
    let begun = union(&straight.unwrap(), &bend).unwrap();
    let (volume, area) = of(run + bent + end);
    meshes_closed("the whole tube", &begun, &last, volume, area, 1.0);
}
