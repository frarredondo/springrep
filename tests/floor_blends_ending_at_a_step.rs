//! A 20 mm slab 10 high with a wall standing on it from y = 12, and past x = 12 a step in front of
//! the wall's foot: a shelf on the floor, or the wall jogged forward. The floor's edge along the
//! wall, from x = 0 to 12, blended 1 mm, ends on the step's end plane x = 12, which is lower or
//! narrower than the blend: the part of the blend clear of the step is left open there. The blend
//! adds its section the whole 12 mm: a chamfer 12 × 1 × 1 / 2 = 6 mm³, a fillet 12 × (1 − π/4).

use std::f64::consts::PI;

use springrep::{
    blend::{chamfer_edges, fillet_edges},
    boolean::union,
    check,
    math::{Frame, Point3, Vec3},
    measure,
    primitive::block,
    rays::Rays,
    topo::Brep,
};

/// The box from `(x, y, z)` with sides `size`.
fn boxed((x, y, z): (f64, f64, f64), size: (f64, f64, f64), name: &str) -> Brep {
    let frame = Frame::WORLD.translated(Vec3::new(x, y, z));
    block(&frame, Vec3::new(size.0, size.1, size.2), name).unwrap()
}

/// The slab and the wall, `wall_len` long from x = 0, with `step` on them.
fn stepped(wall_len: f64, step: Brep) -> Brep {
    let slab = boxed((0.0, 0.0, 0.0), (20.0, 20.0, 10.0), "base");
    let wall = boxed((0.0, 12.0, 10.0), (wall_len, 8.0, 10.0), "wall");
    union(&union(&slab, &wall).unwrap(), &step).unwrap()
}

#[test]
fn a_floor_blend_ending_at_a_shelf_or_a_jog_fills_its_whole_edge() {
    let scenes = [
        (
            "a 0.5 mm shelf",
            stepped(20.0, boxed((12.0, 0.0, 10.0), (8.0, 12.0, 0.5), "shelf")),
        ),
        (
            "a shelf short of the slab's end",
            stepped(20.0, boxed((12.0, 0.0, 10.0), (5.0, 12.0, 0.5), "shelf")),
        ),
        (
            "the wall jogged forward 0.5 mm",
            stepped(12.0, boxed((12.0, 11.5, 10.0), (8.0, 8.5, 10.0), "jog")),
        ),
    ];
    for (name, body) in scenes {
        let edge = measure::edge_at(&body, Point3::new(6.0, 12.0, 10.0))
            .unwrap()
            .0;
        for (kind, out, added, inside) in [
            (
                "chamfer",
                chamfer_edges(&body, &[edge], 1.0, "c"),
                6.0,
                Point3::new(11.5, 11.9, 10.75),
            ),
            (
                "fillet",
                fillet_edges(&body, &[edge], 1.0, "f"),
                12.0 * (1.0 - PI / 4.0),
                Point3::new(11.5, 11.98, 10.6),
            ),
        ] {
            let out = out.unwrap_or_else(|e| panic!("{name}, {kind}: {e}"));
            assert!(check::check(&out).is_empty(), "{name}, {kind}");
            let got = measure::volume(&out) - measure::volume(&body);
            assert!(
                (got - added).abs() < 1e-9,
                "{name}, {kind}: added {got}, want {added}"
            );
            assert_eq!(
                Rays::new(&out).unwrap().holds(inside),
                Some(true),
                "{name}, {kind}"
            );
        }
    }
}
