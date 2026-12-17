//! Chamfers of every edge round the top face of a cylinder with a block on its side. The rim's
//! chamfer, a cone, and the chamfer of each of the block's side edges, a plane, meet across the
//! concave edge where the block's side meets the cylinder's wall. No plane mirrors one onto the
//! other: they cross on a curve of their own, from where their contacts on the top face meet
//! down to the concave edge, which is shortened to end there.
//!
//! At depth `h` below the top face the chamfered body's section is a disc of radius `R − d + h`
//! with a rectangle out to `X − d + h` and `±(Y − d + h)`, for `h` up to the chamfer's distance
//! `d`, and the body's own section below. The area of the disc and the rectangle together is a
//! closed form, and the volume is its integral over the depth, by Simpson's rule.

use std::f64::consts::PI;

use springrep::{
    blend::{ChamferOptions, ChamferSize, Edges, chamfer_with},
    boolean, check,
    math::{Frame, Point3, Vec3},
    measure, primitive,
    topo::{Brep, EdgeId},
};

const R: f64 = 10.0;
const HEIGHT: f64 = 10.0;
/// The block runs from `X0`, inside the cylinder, out to `X`, and from `−Y` to `Y`.
const X0: f64 = 6.0;
const X: f64 = 12.0;
const Y: f64 = 6.0;

fn body() -> Brep {
    let cyl = primitive::cylinder(&Frame::WORLD, R, HEIGHT, "cyl").unwrap();
    let at = Frame::new(Point3::new(X0, -Y, 0.0), Vec3::Z, Vec3::X).unwrap();
    let block = primitive::block(&at, Vec3::new(X - X0, 2.0 * Y, HEIGHT), "block").unwrap();
    boolean::union(&cyl, &block).unwrap()
}

/// Every edge round the top face: the cylinder's rim and the block's three top edges.
fn top_edges(body: &Brep) -> Vec<EdgeId> {
    let top = body
        .face_ids()
        .find(|&f| {
            let b = measure::face_bbox(body, f);
            (b.min.z - HEIGHT).abs() < 1e-9 && (b.max.z - HEIGHT).abs() < 1e-9
        })
        .expect("a top face");
    let mut edges: Vec<EdgeId> = body
        .coedge_ids()
        .filter(|&c| body.coedge_face(c) == top)
        .map(|c| body.coedge(c).edge)
        .collect();
    edges.sort();
    edges.dedup();
    edges
}

/// The area of the disc of radius `r` about the origin together with the rectangle from inside
/// it out to `x`, between `−y` and `y`: the disc, and the rectangle less its part in the disc,
/// which is the disc's stretch between `−y` and `y` right of the rectangle's near side.
fn section_area(r: f64, x: f64, y: f64) -> f64 {
    assert!(X0 * X0 + y * y < r * r && x * x > r * r - y * y);
    let under = y * (r * r - y * y).sqrt() + r * r * (y / r).asin();
    PI * r * r + 2.0 * x * y - under
}

/// The volume of the body with its top edges chamfered by `d`.
fn chamfered_volume(d: f64) -> f64 {
    const N: usize = 2000;
    let area = |h: f64| section_area(R - d + h, X - d + h, Y - d + h);
    let step = d / N as f64;
    let simpson: f64 = (0..=N)
        .map(|k| {
            let weight = match k {
                0 | N => 1.0,
                k if k % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * area(k as f64 * step)
        })
        .sum::<f64>()
        * step
        / 3.0;
    (HEIGHT - d) * section_area(R, X, Y) + simpson
}

#[test]
fn the_body_is_the_union_it_is_described_as() {
    let body = body();
    assert!((measure::volume(&body) - HEIGHT * section_area(R, X, Y)).abs() < 1e-6);
    assert_eq!(top_edges(&body).len(), 4);
}

#[test]
fn chamfers_cross_between_the_rim_and_the_blocks_sides() {
    let body = body();
    let edges = top_edges(&body);
    // The largest turns the rim's bevel most of the way round to the block's sides.
    for d in [0.05, 0.5, 1.0, 1.9, 3.0] {
        let out = chamfer_with(
            &body,
            Edges::Ids(&edges),
            ChamferSize::Distance(d),
            &ChamferOptions::default(),
            "top",
        )
        .unwrap();
        assert!(check::check(&out).is_empty());
        let (got, want) = (measure::volume(&out), chamfered_volume(d));
        assert!((got - want).abs() < 1e-6, "{d}: volume {got}, not {want}");
        // The rim's cone and the block's three bevels, with the faces there were.
        assert_eq!(out.face_count(), body.face_count() + 4);
        // Each crease ends on the concave edge, `d` below the top face, where the block's side
        // meets the cylinder's wall.
        let x = (R * R - Y * Y).sqrt();
        for y in [-Y, Y] {
            let corner = Point3::new(x, y, HEIGHT - d);
            assert!(
                out.vertex_ids()
                    .any(|v| out.vertex(v).point.dist(corner) < 1e-7),
                "{d}: no vertex at {corner:?}"
            );
        }
    }
}
