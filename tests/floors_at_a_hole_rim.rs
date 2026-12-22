//! A pin cut round a hole that is drilled from above into a bored bar, its flat floor within the
//! tolerance of where the hole's rim turns back on the bore (issue #891). The rim passes through
//! the floor twice there and dips by less than the tolerance between, so it meets the floor once.
//! The bore meets the floor at so shallow an angle that between the two crossings the floor's curve
//! on the bore runs far more than the tolerance from the rim, inside the hole.
//!
//! The pin takes the ring between the hole and its own wall, from the floor, or from the bore's top
//! where that is higher, up to the bar's top. That is integrated over the ring by the midpoint rule
//! in polar coordinates, the bore's top in closed form or by Newton's method on its face.

use std::f64::consts::{PI, TAU};

use springrep::{
    boolean::difference,
    check,
    geom::Surface,
    loft::{Section, loft},
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::{block, cone, cylinder, sphere},
    profile::{NamedSegment as S, Profile},
    topo::Brep,
};

const HOLE_RADIUS: f64 = 2.1;
const PIN_RADIUS: f64 = 2.5;

fn at(z: f64) -> Frame {
    Frame::WORLD.translated(Vec3::new(0.0, 0.0, z))
}

/// A cylinder about the upright line x = 0 at `z`, from y = `floor` up.
fn upright(z: f64, floor: f64, r: f64, length: f64, name: &str) -> Brep {
    let axis = Frame::new(Vec3::new(0.0, floor, z), Vec3::Y, Vec3::Z).unwrap();
    cylinder(&axis, r, length, name).unwrap()
}

/// What the pin takes from a bar whose top is at y = `top` round the hole at `z`, over a bore whose
/// top above `(x, z)` is `height`.
fn ring(top: f64, z: f64, floor: f64, mut height: impl FnMut(f64, f64) -> f64) -> f64 {
    let (rings, spokes) = (100, 2000);
    let dr = (PIN_RADIUS - HOLE_RADIUS) / rings as f64;
    let da = TAU / spokes as f64;
    let mut sum = 0.0;
    for i in 0..rings {
        let r = HOLE_RADIUS + (i as f64 + 0.5) * dr;
        for j in 0..spokes {
            let (sin, cos) = ((j as f64 + 0.5) * da).sin_cos();
            sum += (top - floor.max(height(r * cos, z + r * sin))) * r * dr * da;
        }
    }
    sum
}

/// Cuts the hole and the pin at `z` out of the `bored` bar, in both orders, for each floor. Each
/// result is valid and lacks the ring the pin should take besides the hole.
fn pins_take_the_ring(
    bored: &Brep,
    (z, top): (f64, f64),
    floors: &[f64],
    mut height: impl FnMut(f64, f64) -> f64,
) {
    let drill = upright(z, 0.0, HOLE_RADIUS, 40.0, "drill");
    let holed = difference(bored, &drill).unwrap();
    for &floor in floors {
        let pin = upright(z, floor, PIN_RADIUS, 10.0, "pin");
        let want = ring(top, z, floor, &mut height);
        let pinned = difference(bored, &pin).unwrap();
        for (order, cut) in [
            ("hole first", difference(&holed, &pin)),
            ("pin first", difference(&pinned, &drill)),
        ] {
            let cut = cut.unwrap_or_else(|e| panic!("floor {floor}, {order}: {e}"));
            let issues = check::check(&cut);
            assert!(issues.is_empty(), "floor {floor}, {order}: {issues:?}");
            let got = measure::volume(&holed) - measure::volume(&cut);
            assert!(
                (got - want).abs() <= 1e-6,
                "floor {floor}, {order}: takes {got} mm³, not {want}"
            );
        }
    }
}

#[test]
fn pins_floored_at_a_hole_rims_vertex_on_a_conical_bore_take_the_ring_round_the_hole() {
    // The bore's radius grows by 0.0045 per millimetre and is 21 at the hole's axis, so its top is
    // at y = 21.00945 at the rim's farthest point, z = 2.1, where the rim has its vertex.
    let bore = cone(&at(-50.0), 20.775, 21.225, 100.0, "bore").unwrap();
    let corner = Vec3::new(-10.0, 15.0, -20.0);
    let bar = block(
        &Frame::WORLD.translated(corner),
        Vec3::new(20.0, 9.0, 40.0),
        "bar",
    )
    .unwrap();
    pins_take_the_ring(
        &difference(&bar, &bore).unwrap(),
        (0.0, 24.0),
        &[21.009449, 21.00944992, 21.00945, 21.009451],
        |x, z| ((21.0 + 0.0045 * z).powi(2) - x * x).sqrt(),
    );
}

#[test]
fn pins_floored_where_a_hole_rim_crosses_a_lofted_bores_top_line_take_the_ring_round_the_hole() {
    // The rim crosses the bore's top line, a crease of its face, at y = 20.96837802.
    let stadium = |r: f64, h: f64| {
        Profile::outline(vec![
            S::line(Vec2::new(-r, h), Vec2::new(-r, -h), "a"),
            S::arc(Vec2::new(0.0, -h), r, -PI, PI, "b"),
            S::line(Vec2::new(r, -h), Vec2::new(r, h), "c"),
            S::arc(Vec2::new(0.0, h), r, 0.0, PI, "d"),
        ])
    };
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
    let corner = Vec3::new(-30.0, -30.0, 250.0);
    let bar = block(
        &Frame::WORLD.translated(corner),
        Vec3::new(60.0, 60.0, 100.0),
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
    let mut uv = top.project(over_axis);
    pins_take_the_ring(
        &difference(&bar, &bore).unwrap(),
        (300.0, 30.0),
        &[
            20.968377,
            20.968378,
            20.96837804,
            20.96837807,
            20.96837812,
            20.968379,
        ],
        |x, z| {
            for _ in 0..50 {
                let (p, su, sv) = top.d1(uv.x, uv.y);
                let (rx, rz) = (p.x - x, p.z - z);
                if rx.abs().max(rz.abs()) <= 1e-12 {
                    return p.y;
                }
                let det = su.x * sv.z - su.z * sv.x;
                uv = Vec2::new(
                    uv.x - (rx * sv.z - rz * sv.x) / det,
                    uv.y - (su.x * rz - su.z * rx) / det,
                );
            }
            panic!("no point of the bore's top found above ({x}, {z})");
        },
    );
}

#[test]
fn pins_floored_at_a_hole_rims_vertex_on_a_spherical_bore_take_the_ring_round_the_hole() {
    // The floor's curve on the bore is a whole circle of radius 0.05 that turns inside the hole. The
    // ball's axis is laid so that the circle starts and ends where the rim touches it.
    let (r, off) = (21.0_f64, 0.05_f64);
    let pole = Vec3::new(0.0, 0.2, 1.0);
    let ball = sphere(&Frame::new(Vec3::ZERO, pole, Vec3::Y).unwrap(), r, "bore").unwrap();
    let corner = Vec3::new(-6.0, 15.0, -6.0);
    let bar = block(
        &Frame::WORLD.translated(corner),
        Vec3::new(12.0, 9.0, 12.0),
        "bar",
    )
    .unwrap();
    // The rim's vertex, at z = -0.05, is its highest point.
    let highest = (r * r - off * off).sqrt();
    pins_take_the_ring(
        &difference(&bar, &ball).unwrap(),
        (-HOLE_RADIUS - off, 24.0),
        &[highest - 1e-5, highest - 8e-8, highest + 1e-6],
        |x, z| (r * r - x * x - z * z).sqrt(),
    );
}
