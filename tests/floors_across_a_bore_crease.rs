//! A pin cut down into a bar through which a bore is lofted from a circle through two stadiums,
//! its flat floor at the height of the bore's top (issue #863). The bore's top face has a double
//! knot along x = 0, where its normal turns by 0.07°, and the floor meets the face at so shallow an
//! angle there that their intersection turns by about 15° where it crosses that line. Where the
//! bore's top runs nearly level along the bore, at z = 200, it turns by nearly a right angle, and
//! past one at z = 100 and 150 (issue #868).
//!
//! Inside its footprint the pin takes the bar from the floor, or from the bore's top where that is
//! higher, up to the bar's top. So it takes the cylinder from the floor to the top, less the
//! integral over the footprint of how far the bore's top stands above the floor where it does. The
//! bore's top above each point is found on its face by Newton's method, and the integral is taken
//! by the midpoint rule in polar coordinates about the pin's axis.

use std::f64::consts::{PI, TAU};

use springrep::{
    boolean::difference,
    check,
    geom::Surface,
    loft::{Section, loft},
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::{block, cylinder},
    profile::{NamedSegment as S, Profile},
    topo::Brep,
};

/// The bar's top, at y = 30, which the pin passes.
const TOP: f64 = 30.0;
/// The pin: its radius, and how far up it runs from its floor. Its axis is the line x = 0 at
/// some z, over the bore's axis.
const PIN_RADIUS: f64 = 2.5;
const PIN_LENGTH: f64 = 10.0;

fn stadium(r: f64, h: f64) -> Profile {
    Profile::outline(vec![
        S::line(Vec2::new(-r, h), Vec2::new(-r, -h), "a"),
        S::arc(Vec2::new(0.0, -h), r, -PI, PI, "b"),
        S::line(Vec2::new(r, -h), Vec2::new(r, h), "c"),
        S::arc(Vec2::new(0.0, h), r, 0.0, PI, "d"),
    ])
}

/// The bar with the bore through it, and the surface of the bore's top face.
fn tube() -> (Brep, Surface) {
    let at = |z: f64| Frame::WORLD.translated(Vec3::new(0.0, 0.0, z));
    let bore = loft(
        &[
            Section::new(Profile::circle(Vec2::ZERO, 41.4), at(0.0)),
            Section::new(stadium(19.7, 1.5), at(344.3906)),
            Section::new(stadium(18.7, 5.0), at(626.1647)),
        ],
        false,
        "bore",
    )
    .unwrap();
    let bar = block(
        &at(10.0).translated(Vec3::new(-30.0, -30.0, 0.0)),
        Vec3::new(60.0, TOP + 30.0, 590.0),
        "bar",
    )
    .unwrap();
    let over_axis = Point3::new(0.0, 21.0, 300.0);
    let gap = |s: &Surface| {
        let uv = s.project(over_axis);
        s.eval(uv.x, uv.y).dist(over_axis)
    };
    let top = bore
        .face_ids()
        .map(|f| bore.face(f).surface.clone())
        .min_by(|a, b| gap(a).total_cmp(&gap(b)))
        .unwrap();
    (difference(&bar, &bore).unwrap(), top)
}

/// The height of the bore's top above `(x, z)`: the point of its face there, by Newton's method
/// in the face's parameters from `uv`, which it leaves at that point for the next.
fn height(top: &Surface, x: f64, z: f64, uv: &mut Vec2) -> f64 {
    for _ in 0..50 {
        let (p, su, sv) = top.d1(uv.x, uv.y);
        let (rx, rz) = (p.x - x, p.z - z);
        if rx.abs().max(rz.abs()) <= 1e-12 {
            return p.y;
        }
        let det = su.x * sv.z - su.z * sv.x;
        *uv = Vec2::new(
            uv.x - (rx * sv.z - rz * sv.x) / det,
            uv.y - (su.x * rz - su.z * rx) / det,
        );
    }
    panic!("no point of the bore's top found above ({x}, {z})");
}

/// What a pin at `z` with its floor at y = `floor` takes from the bar.
fn taken(top: &Surface, z: f64, floor: f64) -> f64 {
    let (rings, spokes) = (200, 400);
    let (dr, da) = (PIN_RADIUS / rings as f64, TAU / spokes as f64);
    let mut uv = top.project(Point3::new(0.0, floor, z));
    let mut above = 0.0;
    for i in 0..rings {
        let r = (i as f64 + 0.5) * dr;
        for j in 0..spokes {
            let a = (j as f64 + 0.5) * da;
            let b = height(top, r * a.cos(), z + r * a.sin(), &mut uv);
            above += (b - floor).max(0.0) * r * dr * da;
        }
    }
    (TOP - floor) * PI * PIN_RADIUS * PIN_RADIUS - above
}

/// Cuts pins at `z` with each floor out of the bar, each result valid and taking what it should.
fn pins_take_the_bar_above_the_bore(z: f64, floors: &[f64]) {
    let (tube, top) = tube();
    let before = measure::volume(&tube);
    for &floor in floors {
        let axis = Frame::new(Vec3::new(0.0, floor, z), Vec3::Y, Vec3::Z).unwrap();
        let pin = cylinder(&axis, PIN_RADIUS, PIN_LENGTH, "pin").unwrap();
        let cut = difference(&tube, &pin).unwrap_or_else(|e| panic!("floor {floor}: {e}"));
        let issues = check::check(&cut);
        assert!(issues.is_empty(), "floor {floor}: {issues:?}");
        // The grid gives the integral to about a millionth of a cubic millimetre: twice the cells
        // each way move it by less.
        let (got, want) = (before - measure::volume(&cut), taken(&top, z, floor));
        assert!(
            (got - want).abs() <= 1e-5,
            "floor {floor}: takes {got} mm³, not {want}"
        );
    }
}

#[test]
fn pins_floored_across_the_bores_top_line_take_the_bar_above_the_bore() {
    // The bore's top line rises from y = 20.966607 to 20.989012 across the pin's footprint, so the
    // four floors between cross it there.
    pins_take_the_bar_above_the_bore(300.0, &[20.96, 20.965, 20.97, 20.975, 20.98, 20.985, 20.99]);
}

#[test]
fn pins_floored_where_the_bores_top_is_nearly_level_take_the_bar_above_the_bore() {
    // Here the top line rises only from y = 20.642944 to 20.653498 across the footprint, and the
    // floor's intersection with the bore turns by 86° to 90° where it crosses it.
    pins_take_the_bar_above_the_bore(200.0, &[20.644, 20.648, 20.652]);
}

#[test]
fn pins_floored_where_the_floor_meets_the_bores_top_line_in_a_sharp_v_take_the_bar_above_the_bore()
{
    // The top line falls from y = 20.556292 to 20.554996 across the first footprint, and rises from
    // 20.569992 to 20.574621 across the second. The floors between turn back at a sharp V where
    // they cross it: by 166° at 20.556 and by 139° at 20.572.
    pins_take_the_bar_above_the_bore(100.0, &[20.55, 20.5555, 20.556, 20.56]);
    pins_take_the_bar_above_the_bore(150.0, &[20.565, 20.571, 20.572, 20.575]);
}
