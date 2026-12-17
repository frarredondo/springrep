//! Fillets of the edges round the top face of a cone frustum with a tapered block on its side.
//! The frustum's wall and the block's two sides lean out by one angle, so the rim's round, a
//! torus, and each side's round, a cylinder, come to the concave edge between their walls at one
//! point, and cross from there to where their contacts on the top face meet. The walls are not
//! square to the top face and the edge between them is no line, so no ball swings round it.
//!
//! At depth `h` below the top face the filleted body's section is a disc with a rectangle on its
//! side, as the body's own is. A wall that leans out by `a` is rounded by an arc whose center
//! lies `r` below the top face and `r/cos a − r tan a` in from the top edge; down to the depth
//! `r(1 − sin a)`, where the arc touches the wall, the section reaches `√(r² − (r − h)²)` out
//! from that center, and below it the wall. The area of the disc and the rectangle together is a
//! closed form, and the volume is its integral over the depth, by Simpson's rule on each stretch
//! the section is smooth over, an arc's stretch taken by its angle.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use springrep::{
    blend::fillet_edges,
    boolean, check,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    profile::Profile,
    sweep::{extrude, revolve},
    topo::{Brep, EdgeId},
};

/// The frustum's radius at its top, and its height.
const R: f64 = 10.0;
const HEIGHT: f64 = 10.0;
/// The tangent of the angle the frustum's wall and the block's sides lean out by.
const LEAN: f64 = 0.1;
/// The block runs from `X0`, inside the frustum, out to `X`, and at its top from `−Y` to `Y`.
const X0: f64 = 6.0;
const X: f64 = 13.0;
const Y: f64 = 6.0;

fn body() -> Brep {
    let wall = [
        Vec2::new(0.0, 0.0),
        Vec2::new(R + HEIGHT * LEAN, 0.0),
        Vec2::new(R, HEIGHT),
        Vec2::new(0.0, HEIGHT),
    ];
    let xz = Frame::new(Point3::new(0.0, 0.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    let frustum = revolve(
        &Profile::polygon(&wall, &["start", "wall", "end", "axis"]),
        &xz,
        Point3::new(0.0, 0.0, 0.0),
        Vec3::Z,
        TAU,
        "frustum",
    )
    .unwrap();
    let foot = Y + HEIGHT * LEAN;
    let section = [
        Vec2::new(-foot, 0.0),
        Vec2::new(foot, 0.0),
        Vec2::new(Y, HEIGHT),
        Vec2::new(-Y, HEIGHT),
    ];
    let yz = Frame::new(Point3::new(X0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let block = extrude(
        &Profile::polygon(&section, &["start", "left", "end", "right"]),
        &yz,
        X - X0,
        "block",
    )
    .unwrap();
    boolean::union(&frustum, &block).unwrap()
}

/// The edges round the top face: the frustum's rim and the block's two side edges, with the
/// block's end edge where `end`.
fn top_edges(body: &Brep, end: bool) -> Vec<EdgeId> {
    let top = body
        .face_ids()
        .find(|&f| {
            let b = measure::face_bbox(body, f);
            (b.min.z - HEIGHT).abs() < 1e-9 && (b.max.z - HEIGHT).abs() < 1e-9
        })
        .expect("a top face");
    let at_end = |e: EdgeId| {
        let edge = body.edge(e);
        [edge.start, edge.end]
            .iter()
            .all(|&v| (body.vertex(v).point.x - X).abs() < 1e-9)
    };
    let mut edges: Vec<EdgeId> = body
        .coedge_ids()
        .filter(|&c| body.coedge_face(c) == top)
        .map(|c| body.coedge(c).edge)
        .filter(|&e| end || !at_end(e))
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

/// Simpson's rule for `f` from `a` to `b`.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    const N: usize = 2000;
    let step = (b - a) / N as f64;
    (0..=N)
        .map(|k| {
            let weight = match k {
                0 | N => 1.0,
                k if k % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * f(a + k as f64 * step)
        })
        .sum::<f64>()
        * step
        / 3.0
}

/// The volume of the body, its top edges rounded at `r`: all of them where `end`, and all but
/// the block's end edge where not. No rounding at `r = 0`.
fn rounded_volume(r: f64, end: bool) -> f64 {
    let lean = LEAN.atan();
    // How far out a wall leaning by `a` reaches at depth `h`, from its top edge.
    let out = |h: f64, a: f64| {
        let touch = r * (1.0 - a.sin());
        if h < touch {
            r * a.tan() - r / a.cos() + (r * r - (r - h) * (r - h)).max(0.0).sqrt()
        } else {
            h * a.tan()
        }
    };
    let area = |h: f64| {
        let x = if end { X + out(h, 0.0) } else { X };
        section_area(R + out(h, lean), x, Y + out(h, lean))
    };
    // Down an arc the depth is `r(1 − cos φ)`: the sections change smoothly with `φ`, where
    // with the depth they leave the top face at an infinite rate.
    let by_angle =
        |from: f64, to: f64| simpson(|phi| area(r * (1.0 - phi.cos())) * r * phi.sin(), from, to);
    by_angle(0.0, FRAC_PI_2 - lean)
        + by_angle(FRAC_PI_2 - lean, FRAC_PI_2)
        + simpson(area, r, HEIGHT)
}

#[test]
fn the_body_is_the_union_it_is_described_as() {
    let body = body();
    assert!(check::check(&body).is_empty());
    assert!((measure::volume(&body) - rounded_volume(0.0, false)).abs() < 1e-6);
    assert_eq!(top_edges(&body, true).len(), 4);
    assert_eq!(top_edges(&body, false).len(), 3);
}

#[test]
fn rounds_cross_between_the_rim_and_the_blocks_sides() {
    let body = body();
    for end in [false, true] {
        let edges = top_edges(&body, end);
        for r in [0.5, 1.0, 2.0] {
            let out = fillet_edges(&body, &edges, r, "top").unwrap();
            assert!(check::check(&out).is_empty());
            let (got, want) = (measure::volume(&out), rounded_volume(r, end));
            assert!(
                (got - want).abs() < 1e-6,
                "{r}, {end}: volume {got}, not {want}"
            );
            // One round for each edge, with the faces there were.
            assert_eq!(out.face_count(), body.face_count() + edges.len());
            // Each crease ends on the concave edge where both rounds touch their walls.
            let lean = LEAN.atan();
            let depth = r * (1.0 - lean.sin());
            let (rho, y) = (R + depth * LEAN, Y + depth * LEAN);
            for side in [-1.0, 1.0] {
                let corner = Point3::new((rho * rho - y * y).sqrt(), side * y, HEIGHT - depth);
                assert!(
                    out.vertex_ids()
                        .any(|v| out.vertex(v).point.dist(corner) < 1e-7),
                    "{r}, {end}: no vertex at {corner:?}"
                );
            }
        }
    }
}
