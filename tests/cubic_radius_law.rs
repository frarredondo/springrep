//! A variable round whose radius follows the cubic law: at the fraction `t` of the chain's
//! length from its starting end the ball's radius is `r₀ + (r₁ − r₀)(3t² − 2t³)`, level at both
//! ends. Each ball stands abreast of the point of the chain that sizes it, so between a plane
//! and a wall square to it the round's section there is the quarter circle of that radius, and
//! it leaves the plane that radius from the edge.

use std::f64::consts::FRAC_PI_4;

use springrep::{
    blend::{Edges, FilletOptions, Law, Radius, fillet_with},
    check,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::block,
    profile::{NamedSegment, Profile, Segment},
    sweep::extrude,
    topo::Brep,
};

fn cubic() -> FilletOptions {
    FilletOptions::default().law(Law::Cubic)
}

fn smooth(t: f64) -> f64 {
    t * t * (3.0 - 2.0 * t)
}

/// The edge through `at` rounded from `r_from` nearest `from` to `r_to`, by `options`, checked.
fn round(b: &Brep, at: Point3, from: Point3, r: [f64; 2], options: &FilletOptions) -> Brep {
    let (e, off) = measure::edge_at(b, at).unwrap();
    assert!(off <= 1e-9, "{off} from an edge");
    let radius = Radius::Variable {
        from,
        r_from: r[0],
        r_to: r[1],
    };
    let out = fillet_with(b, Edges::Ids(&[e]), radius, options, "f").unwrap();
    let problems = check::check(&out);
    assert!(problems.is_empty(), "{:?}", problems.first());
    out
}

/// Simpson's rule for `f` over 0 to 1.
fn integral(f: impl Fn(f64) -> f64) -> f64 {
    let n = 2000;
    let sum: f64 = (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * f(i as f64 / n as f64)
        })
        .sum();
    sum / (3.0 * n as f64)
}

/// The points along the edges of `b` that lie in the plane z = `top`, off the plane's own
/// outline at x = 0, x = `right` and y = `back`.
fn contact_on_top(b: &Brep, top: f64, right: f64, back: f64) -> Vec<Point3> {
    let mut points = Vec::new();
    for e in b.edge_ids() {
        let edge = b.edge(e);
        let Some(curve) = &edge.curve else { continue };
        let (t0, t1) = edge.range;
        let along: Vec<Point3> = (0..=32)
            .map(|i| curve.eval(t0 + (t1 - t0) * i as f64 / 32.0))
            .collect();
        let inside = |p: &Point3| {
            (p.z - top).abs() <= 1e-9 && p.x > 1e-6 && p.x < right - 1e-6 && p.y < back - 1e-6
        };
        // An edge of the top, but for its ends on the outline.
        if along[1..32].iter().all(inside) {
            points.extend(&along[1..32]);
        }
    }
    points
}

#[test]
fn a_cubic_round_along_a_straight_edge_has_its_radius_at_every_section() {
    // A cube's top edge along x at y = 0, from 1 at x = 0 to 2 at x = 10: the round takes the
    // square of the radius less its quarter disc at each x, and leaves the top the radius in
    // from the edge.
    let cube = block(&Frame::WORLD, Vec3::new(10.0, 10.0, 10.0), "b").unwrap();
    let at = Point3::new(5.0, 0.0, 10.0);
    let radius = |x: f64| 1.0 + smooth(x / 10.0);
    let out = round(&cube, at, Point3::ZERO, [1.0, 2.0], &cubic());
    let taken = 10.0 * (1.0 - FRAC_PI_4) * integral(|t| radius(10.0 * t).powi(2));
    let got = 1000.0 - measure::volume(&out);
    assert!((got - taken).abs() <= 1e-6, "{got} against {taken}");
    let contact = contact_on_top(&out, 10.0, 10.0, 10.0);
    assert!(contact.len() >= 31);
    for p in contact {
        assert!((p.y - radius(p.x)).abs() <= 1e-6, "{p:?}");
    }
    // The line's round takes less: the mean of the radius squared is 7/3 along a line and
    // 83/35 along the cubic.
    let linear = round(
        &cube,
        at,
        Point3::ZERO,
        [1.0, 2.0],
        &FilletOptions::default(),
    );
    assert!(measure::volume(&linear) > measure::volume(&out) + 1e-3);
    // Started from the other end, it is the same round turned about.
    let back = round(
        &cube,
        at,
        Point3::new(10.0, 0.0, 10.0),
        [2.0, 1.0],
        &cubic(),
    );
    assert!((measure::volume(&back) - measure::volume(&out)).abs() <= 1e-9);
}

/// The plan's wall: a cubic from (0, 0) to (10, 0) bowed toward −y.
fn wall(t: f64) -> Vec2 {
    let c = [
        Vec2::new(0.0, 0.0),
        Vec2::new(3.0, -2.0),
        Vec2::new(7.0, -2.0),
        Vec2::new(10.0, 0.0),
    ];
    let s = 1.0 - t;
    c[0] * (s * s * s) + c[1] * (3.0 * s * s * t) + c[2] * (3.0 * s * t * t) + c[3] * (t * t * t)
}

#[test]
fn a_cubic_round_along_a_curved_edge_follows_its_length() {
    // A prism 6 high whose wall toward −y is a cubic, its top edge along that wall rounded from
    // 0.6 to 1.2: each point where the round leaves the top lies its radius from the wall's
    // curve, the radius of the fraction of the wall's length at the nearest point of it.
    let q = Vec2::new;
    let plan = Profile::outline(vec![
        NamedSegment::new(
            Segment::Bezier {
                ctrl: vec![q(0.0, 0.0), q(3.0, -2.0), q(7.0, -2.0), q(10.0, 0.0)],
                weights: vec![1.0; 4],
            },
            "wall",
        ),
        NamedSegment::line(q(10.0, 0.0), q(10.0, 10.0), "right"),
        NamedSegment::line(q(10.0, 10.0), q(0.0, 10.0), "back"),
        NamedSegment::line(q(0.0, 10.0), q(0.0, 0.0), "left"),
    ]);
    let body = extrude(&plan, &Frame::WORLD, 6.0, "p").unwrap();
    let mid = wall(0.5);
    let out = round(
        &body,
        Point3::new(mid.x, mid.y, 6.0),
        Point3::new(0.0, 0.0, 6.0),
        [0.6, 1.2],
        &cubic(),
    );
    // The wall's length to each of 4000 steps of its parameter.
    let n = 4000;
    let mut length = vec![0.0; n + 1];
    for i in 1..=n {
        let (a, b) = (wall((i - 1) as f64 / n as f64), wall(i as f64 / n as f64));
        length[i] = length[i - 1] + (b - a).norm();
    }
    let mut beside = 0;
    for p in contact_on_top(&out, 6.0, 10.0, 10.0) {
        let (i, from_wall) = (0..=n)
            .map(|i| (i, (wall(i as f64 / n as f64) - Vec2::new(p.x, p.y)).norm()))
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .unwrap();
        // Past the wall's end the round runs on to the side there, beside no point of the wall.
        if i == 0 || i == n {
            continue;
        }
        let radius = 0.6 + 0.6 * smooth(length[i] / length[n]);
        assert!(
            (from_wall - radius).abs() <= 1e-4,
            "{p:?}: {from_wall} for {radius}"
        );
        beside += 1;
    }
    assert!(beside >= 25, "{beside}");
}

#[test]
fn a_cubic_round_runs_its_law_over_the_whole_chain() {
    // A plate with one end a half circle: the top edge along one straight side runs on round the
    // end and back along the other side, 20 + 3π in all. From the first side's free end the
    // radius follows the length along all three.
    let q = Vec2::new;
    let half_turn = std::f64::consts::PI;
    let plan = Profile::outline(vec![
        NamedSegment::line(q(0.0, 0.0), q(10.0, 0.0), "side"),
        NamedSegment::new(
            Segment::Arc {
                center: q(10.0, 3.0),
                radius: 3.0,
                start: -half_turn / 2.0,
                sweep: half_turn,
            },
            "end",
        ),
        NamedSegment::line(q(10.0, 6.0), q(0.0, 6.0), "far"),
        NamedSegment::line(q(0.0, 6.0), q(0.0, 0.0), "left"),
    ]);
    let body = extrude(&plan, &Frame::WORLD, 4.0, "p").unwrap();
    let out = round(
        &body,
        Point3::new(5.0, 0.0, 4.0),
        Point3::new(0.0, 0.0, 4.0),
        [0.5, 1.0],
        &cubic(),
    );
    let total = 20.0 + 3.0 * half_turn;
    let radius = |length: f64| 0.5 + 0.5 * smooth(length / total);
    let mut found = [0; 3];
    for p in contact_on_top(&out, 4.0, 14.0, 7.0) {
        // How far along the chain the nearest point of it lies, and how far from it `p` is.
        let (part, length, off) = if p.x <= 10.0 && p.y < 3.0 {
            (0, p.x, p.y)
        } else if p.x <= 10.0 {
            (2, 10.0 + 3.0 * half_turn + 10.0 - p.x, 6.0 - p.y)
        } else {
            let d = Vec2::new(p.x - 10.0, p.y - 3.0);
            (1, 10.0 + 3.0 * d.x.atan2(-d.y), 3.0 - d.norm())
        };
        assert!((off - radius(length)).abs() <= 1e-6, "{p:?}");
        found[part] += 1;
    }
    assert!(found.iter().all(|&n| n >= 31), "{found:?}");
}
