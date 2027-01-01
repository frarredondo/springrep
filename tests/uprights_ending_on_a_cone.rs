//! Fillets and chamfers of the upright edges a slot leaves in a turned body whose rims are
//! bevelled, outside and in the bore, so that the edges end on the bevels' cones: a cone's apex
//! may lie far past the end of an edge, or within the blend's reach of it where the bevel is
//! shallow.
//!
//! Beside a slot's wall `x = w` the blend takes the same corner at every height, between that
//! wall, the turned wall's circle and the round or bevel, as far as the body reaches there: within
//! the rim's circle on the outside, beyond it in a bore. That area is a polygon and circular
//! segments, a closed form, and the volume is its integral over the height, by Simpson's rule
//! along a cone.

use std::f64::consts::TAU;

use springrep::{
    Error,
    blend::{chamfer, chamfer_edges, fillet, fillet_edges},
    boolean, check,
    edit::{Affine, affine},
    math::{Frame, Transform, Vec2, Vec3},
    measure,
    primitive::{block, cone},
    profile::Profile,
    sweep::revolve,
    topo::{Brep, EdgeId},
};

/// A bevel's legs along the radius and the height; none where both are zero.
type Rim = (f64, f64);
const SHARP: Rim = (0.0, 0.0);

/// A ring about z from z = 0 to `height`, or a disc where `bore` is zero, its slot between
/// `x = slot.0` and `x = slot.1` cut through the wall at +y. The bevels are those at the bottom and
/// the top.
#[derive(Clone, Copy)]
struct Turned {
    wall: f64,
    bore: f64,
    height: f64,
    outer: [Rim; 2],
    inner: [Rim; 2],
    slot: (f64, f64),
}

const RING: Turned = Turned {
    wall: 16.0,
    bore: 12.0,
    height: 9.0,
    outer: [SHARP; 2],
    inner: [SHARP; 2],
    slot: (-5.0, 5.0),
};

fn v(x: f64, y: f64) -> Vec2 {
    Vec2::new(x, y)
}

fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    const N: usize = 1000;
    let h = (b - a) / N as f64;
    let sum: f64 = (1..N)
        .map(|i| f(a + h * i as f64) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (f(a) + sum + f(b)) * h / 3.0
}

/// The area of the circular segment of `radius` over a chord as long as from `a` to `b`.
fn segment(radius: f64, a: Vec2, b: Vec2) -> f64 {
    let turn = 2.0 * (0.5 * (b - a).norm() / radius).asin();
    0.5 * radius * radius * (turn - turn.sin())
}

/// What a blend of size `d` takes, at a height where the rim's circle has radius `q`, from the
/// corner between the slot's wall `x = w`, the material beyond it, and the turned wall of radius
/// `r`: on the outside, or in the bore where not `boss`.
fn corner(w: f64, r: f64, boss: bool, d: f64, round: bool, q: f64) -> f64 {
    let out = if boss { 1.0 } else { -1.0 };
    let on = |radius: f64| v(w, (radius * radius - w * w).sqrt());
    // The ball touches the wall from its inside or its outside; the bevel's ends lie `d` from the
    // edge. Either way the blend leaves the slot's wall at `a` and the turned one at `b`.
    let m = r - out * d;
    let ball = v(w + d, (m * m - (w + d) * (w + d)).sqrt());
    let (a, b) = if round {
        (v(w, ball.y), ball * (r / m))
    } else {
        let turn = on(r).y.atan2(w) - 2.0 * (0.5 * d / r).asin();
        (v(w, on(r).y - out * d), v(turn.cos(), turn.sin()) * r)
    };
    if out * (q - a.norm()) <= 0.0 {
        return 0.0;
    }
    // Where the rim's circle crosses the blend, on the side of the edge.
    let p = if (q - r).abs() < 1e-12 {
        b
    } else if round {
        let to = ball * (1.0 / m);
        let along = (q * q + m * m - d * d) / (2.0 * m);
        to * along + v(-to.y, to.x) * (q * q - along * along).max(0.0).sqrt()
    } else {
        let to = (b - a) * (1.0 / (b - a).norm());
        let k = a.dot(to);
        a + to * (-k + out * (k * k - a.dot(a) + q * q).sqrt())
    };
    let (e, f) = (on(q) - a, p - a);
    let flat = 0.5 * (e.x * f.y - e.y * f.x).abs();
    let blend = if round { segment(d, a, p) } else { 0.0 };
    flat + out * segment(q, on(q), p) - blend
}

impl Turned {
    fn body(&self) -> Brep {
        let ([o0, o1], [i0, i1]) = (self.outer, self.inner);
        let (r, b, h) = (self.wall, self.bore, self.height);
        let mut section: Vec<Vec2> = Vec::new();
        for p in [
            v(b + i0.0, 0.0),
            v(r - o0.0, 0.0),
            v(r, o0.1),
            v(r, h - o1.1),
            v(r - o1.0, h),
            v(b + i1.0, h),
            v(b, h - i1.1),
            v(b, i0.1),
        ] {
            if section.iter().all(|q| (*q - p).norm() > 1e-9) {
                section.push(p);
            }
        }
        let names: Vec<String> = (0..section.len()).map(|i| format!("s{i}")).collect();
        let names: Vec<&str> = names.iter().map(String::as_str).collect();
        let xz = Frame::new(Vec3::ZERO, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
        let section = Profile::polygon(&section, &names);
        let ring = revolve(&section, &xz, Vec3::ZERO, Vec3::Z, TAU, "ring").unwrap();
        let (w0, w1) = self.slot;
        let corner = Frame::new(Vec3::new(w0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
        let slot = block(&corner, Vec3::new(w1 - w0, 2.0 * r, h + 2.0), "slot").unwrap();
        boolean::difference(&ring, &slot).unwrap()
    }

    /// The upright edges where the slot meets the turned walls.
    fn edges(&self, body: &Brep) -> Vec<EdgeId> {
        let turned = |p: Vec3| {
            let q = p.x.hypot(p.y);
            q > 1.0 && ((q - self.wall).abs() < 1e-6 || (q - self.bore).abs() < 1e-6)
        };
        let edges: Vec<EdgeId> = body
            .edge_ids()
            .filter(|&e| {
                let edge = body.edge(e);
                let (p, q) = (body.vertex(edge.start).point, body.vertex(edge.end).point);
                (p.x - q.x).hypot(p.y - q.y) < 1e-6 && turned(p) && turned(q) && p.y > 1e-6
            })
            .collect();
        let sides = if self.bore > 0.0 { 4 } else { 2 };
        assert_eq!(edges.len(), sides);
        edges
    }

    fn taken(&self, d: f64, round: bool) -> f64 {
        let mut sum = 0.0;
        for w in [-self.slot.0, self.slot.1] {
            for (r, boss, rims) in [
                (self.wall, true, self.outer),
                (self.bore, false, self.inner),
            ] {
                if r == 0.0 {
                    continue;
                }
                sum += (self.height - rims[0].1 - rims[1].1) * corner(w, r, boss, d, round, r);
                for (along, up) in rims {
                    // Closest together at the wall, where the blend's area leaves it like a root.
                    let across = |t: f64| {
                        let q = r - if boss { along } else { -along } * t * t;
                        2.0 * t * corner(w, r, boss, d, round, q)
                    };
                    sum += up * simpson(across, 0.0, 1.0);
                }
            }
        }
        sum
    }

    fn blended(&self, d: f64, round: bool) {
        self.blended_as(d, round, |b| b, 1.0);
    }

    /// Blends the edges once the body is `placed`, which takes its volume `scale` times.
    fn blended_as(&self, d: f64, round: bool, placed: impl Fn(Brep) -> Brep, scale: f64) {
        let body = self.body();
        let edges = self.edges(&body);
        let body = placed(body);
        let size = d * scale.cbrt();
        let blend = if round { fillet_edges } else { chamfer_edges };
        let out = blend(&body, &edges, size, "blend").unwrap();
        assert!(check::check(&out).is_empty());
        let got = measure::volume(&body) - measure::volume(&out);
        let want = scale * self.taken(d, round);
        assert!(
            (got - want).abs() <= 1e-7 * want,
            "{got:.12} against {want:.12}: off by {:e}",
            got - want
        );
    }
}

/// [`RING`] with these bevels outside, bottom and top, and these in the bore.
fn ring(outer: [Rim; 2], inner: [Rim; 2]) -> Turned {
    let mut ring = RING;
    (ring.outer, ring.inner) = (outer, inner);
    ring
}

fn both(body: Turned, d: f64) {
    body.blended(d, true);
    body.blended(d, false);
}

#[test]
fn a_slot_s_uprights_end_on_the_rims_bevels() {
    let bevel = (0.6, 0.6);
    both(ring([bevel, SHARP], [SHARP; 2]), 0.9);
    both(ring([SHARP; 2], [bevel, SHARP]), 0.9);
    both(ring([bevel, SHARP], [bevel, SHARP]), 0.9);
    both(ring([bevel, (0.4, 0.8)], [(0.8, 0.5), bevel]), 0.9);
}

#[test]
fn a_disc_s_uprights_end_on_its_rim_however_long_they_are() {
    for height in [2.0, 9.0, 200.0] {
        let mut disc = ring([(1.0, 1.0), SHARP], [SHARP; 2]);
        (disc.bore, disc.height) = (0.0, height);
        both(disc, 1.5);
    }
}

#[test]
fn uprights_end_on_bevels_steep_and_shallow() {
    // The shallowest's apex lies 0.16 below the edge's end, well within the blend's size.
    for bevel in [(0.5, 4.0), (1.0, 0.5), (1.5, 0.3), (2.0, 0.02)] {
        both(ring([bevel, SHARP], [SHARP; 2]), 0.8);
        both(ring([SHARP; 2], [bevel, SHARP]), 0.8);
        // From cone to cone.
        both(ring([bevel; 2], [SHARP; 2]), 0.8);
        both(ring([SHARP; 2], [bevel; 2]), 0.8);
    }
}

#[test]
fn a_slot_off_the_axis_leaves_uprights_on_the_bevels() {
    for bevel in [(0.6, 0.6), (1.5, 0.1)] {
        for slot in [(2.0, 7.0), (-9.0, -1.0)] {
            let mut ring = ring([bevel, SHARP], [bevel, SHARP]);
            ring.slot = slot;
            both(ring, 0.9);
        }
    }
}

#[test]
fn uprights_on_a_moved_mirrored_or_scaled_body_end_on_the_bevels() {
    let mut ring = ring([(0.6, 0.6), (1.5, 0.1)], [(1.5, 0.1), (0.6, 0.6)]);
    ring.slot = (-3.0, 5.0);
    let turned = |mut b: Brep| {
        let axis = Vec3::new(0.3, -0.8, 0.5).unit().unwrap();
        b.transform(&Transform::rotation(Vec3::new(4.0, 2.0, -7.0), axis, 1.1));
        b
    };
    let scaled = |k: f64, x: f64| {
        let m = [[x * k, 0.0, 0.0], [0.0, k, 0.0], [0.0, 0.0, k]];
        let t = Vec3::new(3.0, 1.0, 2.0);
        move |b: Brep| affine(&b, &Affine { m, t }).unwrap()
    };
    for round in [true, false] {
        ring.blended_as(0.9, round, turned, 1.0);
        ring.blended_as(0.9, round, scaled(1.0, -1.0), 1.0);
        ring.blended_as(0.9, round, scaled(0.1, 1.0), 1e-3);
        ring.blended_as(0.9, round, scaled(10.0, 1.0), 1e3);
    }
}

/// The volume under a cone of radius `r` and height `h` about z over the region the closed `path`
/// runs round, a point of it and its derivative for each stretch's parameter from 0 to 1. Both the
/// area and the distance from the axis over it are line integrals round it.
fn under_cone(h: f64, r: f64, path: &[&dyn Fn(f64) -> (Vec2, Vec2)]) -> f64 {
    path.iter()
        .map(|stretch| {
            let f = |t: f64| {
                let (p, d) = stretch(t);
                h * (0.5 - p.norm() / (3.0 * r)) * (p.x * d.y - p.y * d.x)
            };
            simpson(f, 0.0, 1.0)
        })
        .sum()
}

#[test]
fn an_upright_ends_beside_the_apex_of_a_pointed_post() {
    // Two flats leave an upright edge a hair beside the axis, up to just below the apex, which
    // lies within the blend's section between its sides.
    let (r, h) = (6.0, 9.0);
    let edge = v(0.3, 0.4);
    let post = cone(&Frame::WORLD, r, 0.0, h, "post").unwrap();
    let far = |x: f64, y: f64| {
        let corner = Frame::new(Vec3::new(x, y, -1.0), Vec3::Z, Vec3::X).unwrap();
        block(&corner, Vec3::new(20.0, 20.0, 11.0), "flat").unwrap()
    };
    let body = boolean::difference(&post, &far(edge.x, -10.0)).unwrap();
    let body = boolean::difference(&body, &far(-10.0, edge.y)).unwrap();
    let upright: Vec<EdgeId> = body
        .edge_ids()
        .filter(|&e| {
            let ends = [body.edge(e).start, body.edge(e).end].map(|v| body.vertex(v).point);
            ends.iter()
                .all(|p| (p.x - edge.x).hypot(p.y - edge.y) < 1e-9)
        })
        .collect();
    assert_eq!(upright.len(), 1);
    for (d, round) in [(1.1, false), (2.0, false), (2.0, true)] {
        let (a, b) = (v(edge.x, edge.y - d), v(edge.x - d, edge.y));
        let line = |p: Vec2, q: Vec2| move |t: f64| (p + (q - p) * t, q - p);
        let arc = |t: f64| {
            let (s, c) = ((1.0 - t) * TAU / 4.0).sin_cos();
            (edge - v(d, d) + v(c, s) * d, v(s, -c) * (d * TAU / 4.0))
        };
        let blend: &dyn Fn(f64) -> (Vec2, Vec2) = if round { &arc } else { &line(b, a) };
        let want = under_cone(h, r, &[&line(a, edge), &line(edge, b), blend]);
        let cut = if round { fillet_edges } else { chamfer_edges };
        let out = cut(&body, &upright, d, "blend").unwrap();
        assert!(check::check(&out).is_empty());
        let got = measure::volume(&body) - measure::volume(&out);
        assert!(
            (got - want).abs() <= 1e-7 * want,
            "{d}: {got:.12} against {want:.12}"
        );
    }
}

#[test]
fn an_edge_along_a_cone_s_ruling_ends_on_it() {
    // A conical hole opens along x from its apex, leaning down so that its topmost ruling runs
    // along the block's edge, the x axis. A line along x below that ruling enters the cone once
    // and never leaves it: where `(q·axis)² = |q|²·cos²`, `q` from the apex, linear in `x`.
    let apex = Vec3::new(-3.0, 0.5, 0.7);
    let corner = Frame::new(Vec3::new(-10.0, 0.0, -10.0), Vec3::Z, Vec3::X).unwrap();
    let slab = block(&corner, Vec3::new(20.0, 10.0, 10.0), "block").unwrap();
    for angle in [20f64, 25.0, 40.0, 45.0, 50.0] {
        let (sin, cos) = angle.to_radians().sin_cos();
        let axis = Vec3::new(cos, 0.0, -sin);
        let long = 24.0;
        let base = Frame::from_axis(apex + axis * long, -axis).unwrap();
        let hole = cone(&base, long * sin / cos, 0.0, long, "hole").unwrap();
        let body = boolean::difference(&slab, &hole).unwrap();
        let enters = |y: f64, z: f64| {
            let (y, z, tan) = (y - apex.y, apex.z - z, sin / cos);
            apex.x + (y * y + z * z * (1.0 - tan * tan)) / (2.0 * z * tan)
        };
        let d = 0.8;
        for round in [true, false] {
            // Down the front in steps that start like a root, as the round does, and in from it.
            let slice = |t: f64| {
                let down = d * t * t;
                let wide = d - if round {
                    d * t * (2.0 - t * t).sqrt()
                } else {
                    down
                };
                2.0 * d * t * simpson(|y| enters(y, -down) + 10.0, 0.0, wide)
            };
            let want = simpson(slice, 0.0, 1.0);
            let blend = if round { fillet } else { chamfer };
            let out = blend(&body, &[("block.end", "block.v_min")], d, "blend").unwrap();
            assert!(check::check(&out).is_empty());
            let got = measure::volume(&body) - measure::volume(&out);
            assert!(
                (got - want).abs() <= 1e-7 * want,
                "{angle}: {got:.12} against {want:.12}"
            );
        }
    }
}

#[test]
fn a_blend_deeper_than_a_dish_s_apex_misses_its_cone() {
    // The dish's cone would close 0.45 below the top, above the line the blend leaves the block's
    // front along. Below its apex there is no cone for that line to end on.
    let block = block(
        &Frame::new(Vec3::new(-10.0, 0.0, -10.0), Vec3::Z, Vec3::X).unwrap(),
        Vec3::new(20.0, 10.0, 10.0),
        "block",
    )
    .unwrap();
    let down = Frame::new(Vec3::ZERO, -Vec3::Z, Vec3::X).unwrap();
    let dish = cone(&down, 3.0, 1.0, 0.3, "dish").unwrap();
    let body = boolean::difference(&block, &dish).unwrap();
    for blend in [fillet, chamfer] {
        let out = blend(&body, &[("block.end", "block.v_min")], 0.8, "blend");
        assert!(matches!(out, Err(Error::Unsupported(why)) if why.contains("misses the cylinder")));
    }
}
