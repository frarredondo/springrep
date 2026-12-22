use std::f64::consts::PI;

use super::*;
use crate::{
    edit::offset,
    math::{Frame, Vec2, Vec3},
    measure, primitive,
    profile::Profile,
    sweep::extrude,
};

/// A prism on the polygon `pts`, `h` tall, its sides named `e0`, `e1`, … from the first edge.
fn prism(pts: &[[f64; 2]], h: f64) -> Brep {
    let pts: Vec<Vec2> = pts.iter().map(|p| Vec2::new(p[0], p[1])).collect();
    let names: Vec<String> = (0..pts.len()).map(|i| format!("e{i}")).collect();
    let names: Vec<&str> = names.iter().map(String::as_str).collect();
    extrude(&Profile::polygon(&pts, &names), &Frame::WORLD, h, "p").unwrap()
}

fn top(b: &Brep) -> Vec<FaceId> {
    let end = FaceName::new("p", "end");
    b.face_ids()
        .filter(|&f| b.face(f).names.contains(&end))
        .collect()
}

fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() < 1e-7 * want.max(1.0),
        "{got} against {want}"
    );
}

const L: [[f64; 2]; 6] = [
    [0.0, 0.0],
    [20.0, 0.0],
    [20.0, 5.0],
    [5.0, 5.0],
    [5.0, 15.0],
    [0.0, 15.0],
];

const DUMBBELL: [[f64; 2]; 12] = [
    [0.0, 0.0],
    [10.0, 0.0],
    [10.0, 4.0],
    [14.0, 4.0],
    [14.0, 0.0],
    [24.0, 0.0],
    [24.0, 10.0],
    [14.0, 10.0],
    [14.0, 6.0],
    [10.0, 6.0],
    [10.0, 10.0],
    [0.0, 10.0],
];

#[test]
fn a_block_shrunk_keeps_its_edges_sharp() {
    let b = primitive::block(&Frame::WORLD, Vec3::new(10.0, 8.0, 6.0), "b").unwrap();
    close(
        measure::volume(&offset(&b, -1.0, "o").unwrap()),
        8.0 * 6.0 * 4.0,
    );
}

#[test]
fn shrinking_a_bore_to_a_thin_web() {
    let d = 4.999995;
    let h = 10. - 2. * d;
    let depth = h * 0.875;
    let r = h * 0.375;
    let frame = Frame::new(Vec3::new(-10., -10., 0.), Vec3::Z, Vec3::X).unwrap();
    let stock = primitive::block(&frame, Vec3::new(20., 20., 10.), "stock").unwrap();
    let base = Frame::new(Vec3::Z * (10. - depth), Vec3::Z, Vec3::X).unwrap();
    let drill = primitive::cylinder(&base, r, depth + 10., "drill").unwrap();
    let b = boolean::difference(&stock, &drill).expect("drill");
    let out = offset(&b, -d, "shrink").expect("shrink");
    assert!(crate::check::check(&out).is_empty());
    let void = PI
        * (r * r * depth
            + depth * depth * (d - depth / 3.)
            + r * (d * d * ((d - depth) / d).acos()
                - (d - depth) * (depth * (2. * d - depth)).sqrt()));
    assert!((measure::volume(&out) / ((20. - 2. * d).powi(2) * h - void) - 1.).abs() < 1e-7);
}

#[test]
fn shrinking_a_shallow_bore_in_rounded_stock() {
    let block = primitive::block(&Frame::WORLD, Vec3::new(20., 20., 10.), "stock").unwrap();
    let edges = crate::pick::convex_edges(&block).unwrap();
    let stock = blend::fillet_edges(&block, &edges, 2., "round").unwrap();
    let base = Frame::WORLD.translated(Vec3::new(10., 10., 9.5));
    let drill = primitive::cylinder(&base, 3., 2., "drill").unwrap();
    let drilled = boolean::difference(&stock, &drill).unwrap();
    let out = offset(&drilled, -1., "shrink").unwrap();
    // The remaining stock is a 16 × 16 × 6 box grown by 1. Subtract
    // disks of radius 3 + √(1-z²) from z = 1/2 to 1 below the floor.
    let rounded = 1536. + 896. + 38. * PI + 4. * PI / 3.;
    let void = PI * (5. - 7. / 24. + 6. * (PI / 6. - 3_f64.sqrt() / 8.));
    close(measure::volume(&out), rounded - void);
    let footprint = PI * (3. + 3_f64.sqrt() / 2.).powi(2);
    let area = 896. + 76. * PI + 4. * PI;
    close(
        measure::area(&out),
        area - footprint + 9. * PI + 2. * PI * (PI + 0.5),
    );
}

#[test]
fn shrinking_a_shallow_bore_clips_the_round_at_the_new_top() {
    let stock = primitive::block(&Frame::WORLD, Vec3::new(20., 20., 10.), "stock").unwrap();
    for depth in [0.008, 0.5, 1., 1.5] {
        let base = Frame::new(Vec3::new(10., 10., 10. - depth), Vec3::Z, Vec3::X).unwrap();
        let drill = primitive::cylinder(&base, 3., depth + 1., "drill").unwrap();
        let b = boolean::difference(&stock, &drill).unwrap();
        let out = offset(&b, -1., "shrink").unwrap();
        assert!(crate::check::check(&out).is_empty());
        // At z below the original floor the bore radius is 3 + sqrt(1 - z²).
        // Integrate the disk down to z = 1; above the floor its radius is 4.
        let disk = |z: f64| 10. * z - z.powi(3) / 3. + 3. * (z * (1. - z * z).sqrt() + z.asin());
        let void = PI * (disk(1.) - disk((1. - depth).max(0.)) + 16. * (depth - 1.).max(0.));
        close(measure::volume(&out), 18. * 18. * 8. - void);
    }
}

#[test]
fn an_l_prism_shrunk_rounds_its_concave_edge_both_ways() {
    // The section 150 in area and 70 round, shrunk by d: A − P·d + k·d², where each of the five
    // convex right corners gives back d² and the concave one, rounded, takes π·d²/4; 8 − 2d tall.
    let b = prism(&L, 8.0);
    let d = 1.0;
    let want = (8.0 - 2.0 * d) * (150.0 - 70.0 * d + (5.0 - PI / 4.0) * d * d);
    close(
        measure::volume(&moved_and_rounded(&Ctx::NONE, &b, &[], -d, "o").unwrap()),
        want,
    );
    close(
        measure::volume(&near_inside(&Ctx::NONE, &b, &[], d, "o").unwrap()),
        want,
    );
}

#[test]
fn a_torus_shrunk_is_the_torus_of_the_thinner_tube() {
    let t = primitive::torus(&Frame::WORLD, 10.0, 3.0, "t").unwrap();
    let out = offset(&t, -1.5, "o").unwrap();
    close(measure::volume(&out), 2.0 * PI * PI * 10.0 * 1.5 * 1.5);
}

#[test]
fn a_dumbbell_shrunk_past_its_neck_keeps_both_halves() {
    // A neck 2 wide shrunk by 1.5 closes; each half's section is the square 7 × 7 and the bulge
    // between x = 8.5 and the arcs of radius 1.5 about the neck's corners, which meet at
    // (10 − √5/2, 5): β = 3 − √5/2 − (9/4)·asin(2/3). Each half is 6 − 3 tall.
    let b = prism(&DUMBBELL, 6.0);
    let out = offset(&b, -1.5, "o").unwrap();
    let beta = 3.0 - 5f64.sqrt() / 2.0 - 2.25 * (2.0f64 / 3.0).asin();
    close(measure::volume(&out), 2.0 * 3.0 * (49.0 + beta));
    assert_eq!(out.solid_ids().count(), 2);
}

#[test]
fn an_l_prism_shelled_round_has_the_quarter_cylinder_inside_its_corner() {
    // The cavity is the section shrunk by 1, 85 − π/4, from z = 1 up to the open top at z = 8.
    let b = prism(&L, 8.0);
    let out = shell_rounded(&b, &top(&b), 1.0, Wall::Inward, "w").unwrap();
    close(measure::volume(&out), 8.0 * 150.0 - 7.0 * (85.0 - PI / 4.0));
}

#[test]
fn a_shell_rounded_wall_closing_a_neck_takes_the_points_near_the_walls() {
    // As the sharp shell: the walls cross in the neck, and each pocket is the square 7 × 7 and the
    // bulge β, 4.5 deep, in the plate of 208 × 6.
    let b = prism(&DUMBBELL, 6.0);
    let out = shell_rounded(&b, &top(&b), 1.5, Wall::Inward, "w").unwrap();
    let beta = 3.0 - 5f64.sqrt() / 2.0 - 2.25 * (2.0f64 / 3.0).asin();
    close(
        measure::volume(&out),
        208.0 * 6.0 - 4.5 * 2.0 * (49.0 + beta),
    );
}

#[test]
fn a_box_shelled_outward_round_is_the_box_grown_up_to_its_top() {
    // The walls 2t·c·(a + b), the quarter cylinders up the four sides πt²c, the floor ab·t, the
    // quarter cylinders round its rim πt²(a + b)/2 and the four eighths of a ball 2πt³/3.
    let b = prism(&[[0.0, 0.0], [10.0, 0.0], [10.0, 8.0], [0.0, 8.0]], 6.0);
    let out = shell_rounded(&b, &top(&b), 1.0, Wall::Outward, "w").unwrap();
    close(measure::volume(&out), 296.0 + 47.0 * PI / 3.0);
    let inner = FaceName::new("w", FaceName::INNER);
    let inside = out
        .face_ids()
        .filter(|&f| out.face(f).names.contains(&inner))
        .count();
    assert_eq!(inside, 5);
}

#[test]
fn near_inside_polls_while_filtering_concave_edges() {
    let b = prism(&DUMBBELL, 6.0);
    let edges = b.edge_ids().count() as u64;
    let concave = crate::pick::concave_edges(&b).unwrap().len() as u64;
    assert!(concave >= 4, "expected concave edges on dumbbell");
    let all_faces: Vec<FaceId> = b.face_ids().collect();

    let plain = near_inside(&Ctx::NONE, &b, &all_faces, 0.5, "w").unwrap();
    let diff_ctx = Ctx::canceling_at(u64::MAX);
    let _ = crate::boolean::twins::difference_in(&diff_ctx, &b, &Brep::new()).unwrap();
    let baseline = edges + 1 + diff_ctx.polls();

    let counting = Ctx::canceling_at(u64::MAX);
    let out = near_inside(&counting, &b, &all_faces, 0.5, "w").unwrap();
    assert_eq!(out, plain);
    let polls = counting.polls();
    // `concave_edges_in` polls once per edge, `union_all_in(&[])` polls once, and `difference_in`
    // takes `diff_ctx.polls()`; filtering each concave edge adds `concave` more polls.
    assert!(
        polls >= baseline + concave,
        "expected concave-edge filter polls (>= {}), got {polls} (baseline={baseline})",
        baseline + concave
    );
    for n in [edges + 1, edges + concave] {
        assert!(
            matches!(
                near_inside(&Ctx::canceling_at(n), &b, &all_faces, 0.5, "w"),
                Err(Error::Canceled)
            ),
            "poll {n} of {polls}"
        );
    }
}
