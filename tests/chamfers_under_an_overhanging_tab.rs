//! A chamfer of the concave arc where a disc's wall meets the underside of a tab overhanging its
//! rim, together with one of the tab's convex edges that meet the arc's ends. The arc's bevel is a
//! cone whose apex lies on the disc's axis, many times the bevel's width away, but within the run
//! the tab edge's bevel takes past its vertex onto that cone. The trim there must reach along the
//! axis only as far as the bevel does.
//!
//! At height `z` the arc's bevel fills, under the tab, what lies between the disc's radius and the
//! cone's, `ρ = r + D − (TOP − z)`. The tab edge's bevel ends on the cone carried on above the
//! disc, so at height `z` it takes a strip `D − (z − TOP)` wide along that edge, out from the cone.
//! Each slice is a sum of integrals of `√(ρ² − t²)`, a closed form, and the volume is the slices'
//! integral over height, taken by Simpson's rule.

use springrep::{
    blend::chamfer_edges,
    boolean::union,
    check::check,
    math::{Frame, Vec3},
    measure::{edge_at, volume},
    primitive::{block, cylinder},
    topo::Brep,
};

const D: f64 = 0.4;
const TOP: f64 = 3.0;
/// The tab is `WIDTH` wide in x from the disc's rim at `x = −r`, and spans `NEAR ≤ y ≤ FAR`.
const WIDTH: f64 = 4.0;
const NEAR: f64 = 7.0;
const FAR: f64 = 13.0;

#[derive(Clone, Copy)]
enum Edge {
    /// The tab's convex edge along `x = WIDTH − r`.
    Side,
    /// The tab's convex edge along `y = NEAR`.
    End,
}

fn tabbed(r: f64) -> Brep {
    let disc = cylinder(&Frame::WORLD, r, TOP, "disc").unwrap();
    let corner = Vec3::new(-r, NEAR, TOP);
    let size = Vec3::new(WIDTH, FAR - NEAR, 2.0);
    let tab = block(&Frame::WORLD.translated(corner), size, "tab").unwrap();
    union(&disc, &tab).unwrap()
}

/// `∫ √(ρ² − t²) dt` from `a` to `b`.
fn under_circle(rho: f64, a: f64, b: f64) -> f64 {
    let f = |t: f64| 0.5 * (t * (rho * rho - t * t).sqrt() + rho * rho * (t / rho).asin());
    f(b) - f(a)
}

/// The area under the tab of a disc of radius `r` inside the circle of radius `rho`.
fn under_tab(r: f64, rho: f64) -> f64 {
    let side = WIDTH - r;
    let rim = -(rho * rho - NEAR * NEAR).sqrt();
    under_circle(rho, rim, side) - NEAR * (side - rim)
}

fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    const N: usize = 2000;
    let h = (b - a) / N as f64;
    let sum: f64 = (1..N)
        .map(|i| f(a + h * i as f64) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (f(a) + sum + f(b)) * h / 3.0
}

/// What bevels of the arc and of `edge` add to the tabbed disc of radius `r`.
fn added(r: f64, edge: Edge) -> f64 {
    let rho = |z: f64| r + D - (TOP - z);
    let fill = simpson(|z| under_tab(r, rho(z)) - under_tab(r, r), TOP - D, TOP);
    let strip = |z: f64| {
        let w = D - (z - TOP);
        match edge {
            Edge::Side => {
                let side = WIDTH - r;
                FAR * w - under_circle(rho(z), side - w, side)
            }
            Edge::End => r * w - under_circle(rho(z), NEAR, NEAR + w),
        }
    };
    fill - simpson(strip, TOP, TOP + D)
}

fn chamfered(r: f64, edge: Edge) {
    let body = tabbed(r);
    let side = WIDTH - r;
    let (y, x) = ((r * r - side * side).sqrt(), -(r * r - NEAR * NEAR).sqrt());
    let mid = 0.5 * (y.atan2(side) + NEAR.atan2(x));
    let at = |p: Vec3| edge_at(&body, p).unwrap().0;
    let arc = at(Vec3::new(r * mid.cos(), r * mid.sin(), TOP));
    let other = match edge {
        Edge::Side => at(Vec3::new(side, 0.5 * (y + FAR), TOP)),
        Edge::End => at(Vec3::new(0.5 * (x - r), NEAR, TOP)),
    };
    let out = chamfer_edges(&body, &[arc, other], D, "bevel").unwrap();
    assert!(check(&out).is_empty());
    let (got, want) = (volume(&out) - volume(&body), added(r, edge));
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{got:.12} against {want:.12}: off by {:e}",
        got - want
    );
}

#[test]
fn bevels_of_the_arc_and_the_tab_s_side_meet_on_the_arc_s_cone() {
    chamfered(15.0, Edge::Side);
}

#[test]
fn bevels_of_the_arc_and_the_tab_s_end_meet_on_the_arc_s_cone() {
    chamfered(15.0, Edge::End);
}

#[test]
fn bevels_of_the_arc_and_the_tab_s_end_meet_on_a_larger_disc_s_cone() {
    chamfered(20.0, Edge::End);
}
