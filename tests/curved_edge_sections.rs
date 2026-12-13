//! Chamfers along curved edges no constant section sweeps: an elliptic cylinder's rim, an elliptic
//! hole's rim, an elliptic boss's foot and a spline prism's rim. Each bevel is the straight line,
//! in the plane square to the edge, between the points of the two faces there at the chamfer's
//! straight distances from the edge, swept along the edge and fitted; or, for a chamfer of a
//! distance and an angle, from the point of the first face at that distance, leaving its trace at
//! that angle, to where it meets the other face.
//!
//! The measures are worked from the section by Pappus and Steiner: a section of area `A` whose
//! centroid lies `x̄` from the edge, square to a plane curve of curvature `κ` and swept along it,
//! fills `∫ A·(1 ∓ κ·x̄) ds`, the sign `−` where `x̄` is toward the centre of curvature; and round
//! any simple closed curve `∫ κ ds = 2π` (Hopf's Umlaufsatz). So a section that is the same all
//! along fills `A·(L ∓ 2π·x̄)`, `L` the curve's length; a strip `w` wide on the plane beside the
//! curve has the area `w·L ∓ π·w²`, and the bevel, a line `ℓ` long whose middle lies `x̄` from
//! the edge, the area `ℓ·(L ∓ 2π·x̄)`.

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, SQRT_2, TAU};

use springrep::{
    Error,
    blend::{
        EdgeName, chamfer, chamfer_distance_angle, chamfer_edges, chamfer_two_named,
        chamfer_variable, fillet_edges, fillet_variable, fillet_variable_section,
    },
    boolean::{difference, union},
    check,
    geom::{Curve, Surface},
    loft::{Section, loft},
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    pick::edges_named,
    profile::{NamedSegment, PointsInterp, Profile, ProfileLoop, Segment},
    sweep::{extrude, revolve},
    topo::{Brep, EdgeId, FaceId},
};

fn up(z: f64) -> Frame {
    Frame::new(Vec3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

/// The perimeter of the ellipse of semi-axes `a ≥ b`, `4a·E(1 − b²/a²)`, by the
/// arithmetic–geometric mean: `2π/M(a, b)·(a² − Σ 2ⁿ⁻¹ cₙ²)`, with `c₀² = a² − b²` and `cₙ₊₁ = (aₙ −
/// bₙ)/2`, which converges quadratically, to rounding in a handful of steps (Borwein and Borwein,
/// *Pi and the AGM*, 1987, §1.4).
fn perimeter(a: f64, b: f64) -> f64 {
    let (mut x, mut y) = (a, b);
    let mut sum = 0.5 * (a * a - b * b);
    let mut power = 1.0;
    for _ in 0..8 {
        let c = 0.5 * (x - y);
        sum += power * c * c;
        (x, y) = (0.5 * (x + y), (x * y).sqrt());
        power *= 2.0;
    }
    2.0 * PI / x * (a * a - sum)
}

#[test]
fn an_ellipses_perimeter_by_the_agm_is_a_circles_and_lies_within_its_known_bounds() {
    // A circle's is 2πr; an ellipse's lies above Ramanujan's second approximation, which falls
    // short of it by far less than a part in 10⁸ at this eccentricity, and below the perimeter of
    // the circle of the larger semi-axis.
    assert!((perimeter(3.0, 3.0) - 6.0 * PI).abs() <= 1e-13);
    let (a, b) = (10.0f64, 6.0f64);
    let h = ((a - b) / (a + b)).powi(2);
    let ramanujan = PI * (a + b) * (1.0 + 3.0 * h / (10.0 + (4.0 - 3.0 * h).sqrt()));
    let p = perimeter(a, b);
    assert!(
        p >= ramanujan && p - ramanujan <= 1e-8 * p,
        "{p} vs {ramanujan}"
    );
    assert!(p < TAU * a);
}

/// The ellipse x²/a² + y²/b² ≤ 1 drawn in two halves named `name`.
fn ellipse(a: f64, b: f64, name: &str) -> Profile {
    let half = |start: f64| {
        NamedSegment::new(
            Segment::Ellipse {
                center: Vec2::ZERO,
                rotation: 0.0,
                major: a,
                minor: b,
                start,
                sweep: PI,
            },
            name,
        )
    };
    Profile {
        loops: vec![ProfileLoop {
            segments: vec![half(0.0), half(PI)],
        }],
    }
}

/// `got` within `rel` of `want`, relative to it.
fn close(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what} {got} against {want}: {:.2e}",
        (got - want).abs() / want.abs()
    );
}

/// How many faces of `b` carry a name of `feature`.
fn faces_of(b: &Brep, feature: &str) -> usize {
    b.face_ids()
        .filter(|&f| b.face(f).names.iter().any(|n| n.feature == feature))
        .count()
}

/// The ellipse 10 × 6 stood 8 high: it bends to a radius no less than b²/a = 3.6, so a section
/// reaching 2 in from its rim sweeps without folding.
fn drum() -> Brep {
    extrude(&ellipse(10.0, 6.0, "side"), &up(0.0), 8.0, "drum").unwrap()
}

#[test]
fn a_spline_rims_chamfer_ends_on_the_two_straight_chamfers() {
    let x = Vec2::new(10.0, 0.0);
    let y = Vec2::new(0.0, 10.0);
    let profile = Profile::outline(vec![
        NamedSegment::line(Vec2::ZERO, x, "x"),
        NamedSegment::new(
            Segment::Bezier {
                ctrl: vec![x, x + y, y],
                weights: vec![1.0, SQRT_2 / 2.0, 1.0],
            },
            "arc",
        ),
        NamedSegment::line(y, Vec2::ZERO, "y"),
    ]);
    let mut body = extrude(&profile, &Frame::WORLD, 5.0, "disc").unwrap();
    let wedge = Profile::polygon(
        &[
            Vec2::new(0.0, 4.0),
            Vec2::new(1.0, 5.0),
            Vec2::new(0.0, 5.0),
        ],
        &["bevel", "top", "side"],
    );
    for (origin, normal) in [(-Vec3::X, Vec3::X), (11.0 * Vec3::Y, -Vec3::Y)] {
        let frame = Frame::new(origin, normal, Vec3::Z.cross(normal)).unwrap();
        let tool = extrude(&wedge, &frame, 12.0, "wedge").unwrap();
        body = difference(&body, &tool).unwrap();
    }
    let edges = edges_named(
        &body,
        &EdgeName {
            a: "disc.end",
            b: "disc.arc",
            exact: false,
        },
    )
    .unwrap();
    assert_eq!(edges.len(), 1);
    let out = chamfer_edges(&body, &edges, 1.0, "bevel").unwrap();
    assert!(check::check(&out).is_empty());

    // At depth 1 − s the slice keeps x, y ≥ s inside the circle of radius 10 − s (#363).
    let area = |s: f64| {
        let r = 10.0 - s;
        r * r * (FRAC_PI_4 - (s / r).asin()) - s * (r * r - s * s).sqrt() + s * s
    };
    let slices: f64 = gauss_legendre(24)
        .iter()
        .map(|&(x, w)| 0.5 * w * area(0.5 * (1.0 + x)))
        .sum();
    close(measure::volume(&out), 100.0 * PI + slices, 1e-10, "volume");
    assert_eq!(out.face_count(), 8);
}

#[test]
fn an_elliptic_cylinders_rim_takes_a_chamfer_by_pappus() {
    // The drum's top rim chamfered 2: each section the right triangle of legs 2, area 2, its
    // centroid 2/3 in from the wall, toward the centre of curvature. The top loses the strip 2 wide
    // inside the rim, the wall the strip 2 deep below it, and the bevel 2√2 across, its middle 1 in,
    // is gained. One bevel face beside each half of the wall.
    let (a, b, h, d) = (10.0, 6.0, 8.0, 2.0);
    let out = chamfer(&drum(), &[("drum.end", "drum.side")], d, "c").unwrap();
    assert!(check::check(&out).is_empty());
    assert_eq!((faces_of(&out, "c"), out.face_count()), (2, 6));
    let l = perimeter(a, b);
    let volume = PI * a * b * h - 0.5 * d * d * (l - TAU * d / 3.0);
    let area = 2.0 * PI * a * b + l * h - (d * l - PI * d * d) - d * l + SQRT_2 * d * (l - PI * d);
    close(measure::volume(&out), volume, 1e-11, "volume");
    close(measure::area(&out), area, 1e-11, "area");
}

#[test]
fn a_chamfer_reaching_past_an_elliptic_rims_bend_is_refused_rather_than_folded() {
    // The drum's ellipse bends to its least radius of curvature, 3.6, at the ends of its long
    // axis. A chamfer of 3.5 sets its bevel back 3.5 in on the top, short of the centre of
    // curvature, and is made, by Pappus as above. One of 3.7 sets it back past that centre: the
    // planes square to the rim there cross before they reach the bevel, whose sections would sweep
    // back over the ones before them, the bevel folding over itself. It is refused as past its
    // limit.
    let (a, b, h, d) = (10.0, 6.0, 8.0, 3.5);
    let out = chamfer(&drum(), &[("drum.end", "drum.side")], d, "c").unwrap();
    assert!(check::check(&out).is_empty());
    let volume = PI * a * b * h - 0.5 * d * d * (perimeter(a, b) - TAU * d / 3.0);
    close(measure::volume(&out), volume, 1e-11, "volume");
    match chamfer(&drum(), &[("drum.end", "drum.side")], 3.7, "c") {
        Err(Error::InvalidInput(m)) => assert!(m.contains("fold"), "{m}"),
        other => panic!("a folded bevel: {:?}", other.map(|b| measure::volume(&b))),
    }
}

#[test]
fn an_elliptic_cylinders_rim_takes_a_chamfer_of_two_distances_by_pappus() {
    // The drum's top rim chamfered 2 along the top and 1 down the wall: the right triangle of legs
    // 2 and 1, its centroid 2/3 in from the wall; the bevel √5 across, its middle 1 in.
    let (a, b, h) = (10.0, 6.0, 8.0);
    let (top, wall) = (2.0, 1.0);
    let pair = EdgeName {
        a: "drum.end",
        b: "drum.side",
        exact: false,
    };
    let out = chamfer_two_named(&drum(), &[pair], top, wall, "c").unwrap();
    assert!(check::check(&out).is_empty());
    let l = perimeter(a, b);
    let volume = PI * a * b * h - 0.5 * top * wall * (l - TAU * top / 3.0);
    let area = 2.0 * PI * a * b + l * h - (top * l - PI * top * top) - wall * l
        + (top * top + wall * wall).sqrt() * (l - PI * top);
    close(measure::volume(&out), volume, 1e-11, "volume");
    close(measure::area(&out), area, 1e-11, "area");
}

#[test]
fn an_elliptic_holes_rim_takes_a_countersink_by_pappus() {
    // A 40 × 30 × 8 plate with the ellipse 10 × 6 bored through, the hole's top rim chamfered 1:
    // the right triangle of legs 1 lies outside the ellipse, away from its centre of curvature.
    let (a, b, t, d) = (10.0, 6.0, 8.0, 1.0);
    let plate = extrude(&Profile::rect(Vec2::ZERO, 40.0, 30.0), &up(0.0), t, "plate").unwrap();
    let bore = extrude(&ellipse(a, b, "side"), &up(-1.0), t + 2.0, "hole").unwrap();
    let body = difference(&plate, &bore).unwrap();
    let out = chamfer(&body, &[("plate.end", "hole.side")], d, "c").unwrap();
    assert!(check::check(&out).is_empty());
    let l = perimeter(a, b);
    let volume = (1200.0 - PI * a * b) * t - 0.5 * d * d * (l + TAU * d / 3.0);
    let area = 2.0 * (1200.0 - PI * a * b) + 140.0 * t + l * t - (d * l + PI * d * d) - d * l
        + SQRT_2 * d * (l + PI * d);
    close(measure::volume(&out), volume, 1e-11, "volume");
    close(measure::area(&out), area, 1e-11, "area");
}

#[test]
fn an_elliptic_bosss_foot_gains_a_chamfer_by_pappus() {
    // The ellipse 10 × 6 standing 8 high on a 40 × 30 × 4 plate, its foot chamfered 1: a concave
    // edge, the right triangle of legs 1 added outside the ellipse, away from its centre of
    // curvature.
    let (a, b, d) = (10.0, 6.0, 1.0);
    let plate = extrude(
        &Profile::rect(Vec2::ZERO, 40.0, 30.0),
        &up(0.0),
        4.0,
        "plate",
    )
    .unwrap();
    let boss = extrude(&ellipse(a, b, "side"), &up(2.0), 10.0, "boss").unwrap();
    let body = union(&plate, &boss).unwrap();
    let out = chamfer(&body, &[("plate.end", "boss.side")], d, "c").unwrap();
    assert!(check::check(&out).is_empty());
    let l = perimeter(a, b);
    let volume = 1200.0 * 4.0 + PI * a * b * 8.0 + 0.5 * d * d * (l + TAU * d / 3.0);
    let area =
        2400.0 + 140.0 * 4.0 + l * 8.0 - (d * l + PI * d * d) - d * l + SQRT_2 * d * (l + PI * d);
    close(measure::volume(&out), volume, 1e-11, "volume");
    close(measure::area(&out), area, 1e-11, "area");
}

/// The bean outline: one closed C² cubic through ten points of `(14 cos t, 8 sin t + 5 cos 2t)`,
/// two lobes either side of a dent, the cubic's third derivative jumping at each knot.
fn bean() -> Profile {
    let points: Vec<Vec2> = (0..10)
        .map(|k| {
            let t = TAU * k as f64 / 10.0;
            Vec2::new(14.0 * t.cos(), 8.0 * t.sin() + 5.0 * (2.0 * t).cos())
        })
        .collect();
    Profile::points(&points, PointsInterp::PeriodicSpline, "side").unwrap()
}

/// The `n` nodes and weights of Gauss–Legendre quadrature on [−1, 1], each node by Newton steps
/// on the Legendre polynomial from the usual cosine estimate (Abramowitz and Stegun 1964, 25.4.29).
fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let mut x = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
            let mut dp = 1.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let k = k as f64;
                    (p0, p1) = (p1, ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k);
                }
                dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
                let step = p1 / dp;
                x -= step;
                if step.abs() <= 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// The bean's enclosed area and its length, by 16-point Gauss–Legendre quadrature over each of
/// its cubic pieces cut into `parts`, and its least radius of curvature at those nodes.
fn bean_measures(parts: usize) -> (f64, f64, f64) {
    let Segment::Spline { curve, .. } = &bean().loops[0].segments[0].segment else {
        panic!("the bean is one spline");
    };
    let (a, b) = curve.domain();
    let mut knots = vec![a];
    knots.extend(curve.breakpoints(a, b));
    knots.push(b);
    let rule = gauss_legendre(16);
    let (mut area, mut length, mut least) = (0.0, 0.0, f64::INFINITY);
    for w in knots.windows(2) {
        let h = (w[1] - w[0]) / parts as f64;
        for p in 0..parts {
            let (t0, t1) = (w[0] + h * p as f64, w[0] + h * (p + 1) as f64);
            for &(x, wt) in &rule {
                let t = 0.5 * (t0 + t1) + 0.5 * (t1 - t0) * x;
                let [c, d, dd] = curve.eval_ders(t, 2);
                let jw = 0.5 * (t1 - t0) * wt;
                area += 0.5 * (c.x * d.y - c.y * d.x) * jw;
                length += d.norm() * jw;
                least = least.min(d.norm().powi(3) / (d.x * dd.y - d.y * dd.x).abs());
            }
        }
    }
    (area.abs(), length, least)
}

#[test]
fn a_spline_prisms_rim_takes_a_chamfer_by_pappus() {
    // The bean stood 6 high, its top rim chamfered 1: a closed periodic cubic whose curvature turns
    // at every knot. The area's integrand is a polynomial of degree 5 on each piece, which 16
    // points integrate exactly; the length's is smooth on each piece, and a rule twice as fine
    // agrees with it to rounding. The outline bends to no radius below 2, so the triangle of legs
    // 1 sweeps without folding.
    let (area0, l, least) = bean_measures(4);
    let (area1, l1, _) = bean_measures(8);
    assert!((area0 - area1).abs() < 1e-13 * area0 && (l - l1).abs() < 1e-13 * l);
    assert!(least > 2.0, "least radius of curvature {least}");
    let (h, d) = (6.0, 1.0);
    let prism = extrude(&bean(), &up(0.0), h, "bean").unwrap();
    let out = chamfer(&prism, &[("bean.end", "bean.side")], d, "c").unwrap();
    assert!(check::check(&out).is_empty());
    let removed = 0.5 * d * d * (l - TAU * d / 3.0);
    close(measure::volume(&out), area0 * h - removed, 1e-11, "volume");
    let area = 2.0 * area0 + l * h - (d * l - PI * d * d) - d * l + SQRT_2 * d * (l - PI * d);
    close(measure::area(&out), area, 1e-11, "area");
    // One bevel face all round, beside the prism's three faces: the bevel is fitted piece by
    // piece between the outline's knots, and the pieces are joined into one spline with knots
    // where they meet.
    assert_eq!((faces_of(&out, "c"), out.face_count()), (1, 4));
}

/// A 20 × 20 block 10 high, its top cut to the plane z = 7.5 − x/4.
fn sloped_block() -> Brep {
    let block = extrude(
        &Profile::rect(Vec2::ZERO, 20.0, 20.0),
        &up(0.0),
        10.0,
        "block",
    )
    .unwrap();
    let sections = [(4.0, 14.0, 16.0), (11.0, -14.0, 16.0)].map(|(z, x0, x1): (f64, f64, f64)| {
        Section::new(
            Profile::rect(Vec2::new(0.5 * (x0 + x1), 0.0), x1 - x0, 30.0),
            up(z),
        )
    });
    difference(&block, &loft(&sections, true, "slope").unwrap()).unwrap()
}

/// The edges of `b` between a face carrying a name of feature `a` and one of feature `b`, with
/// their curves and ranges.
fn edges_between(body: &Brep, a: &str, b: &str) -> Vec<(Curve, (f64, f64))> {
    let has = |f, feature: &str| body.face(f).names.iter().any(|n| n.feature == feature);
    body.edge_ids()
        .filter(|&e| {
            let faces: Vec<_> = body
                .edge_uses(e)
                .iter()
                .map(|&c| body.coedge_face(c))
                .collect();
            faces.iter().any(|&f| has(f, a)) && faces.iter().any(|&f| has(f, b))
        })
        .map(|e| {
            let x = body.edge(e);
            (x.curve.clone().expect("an edge with a curve"), x.range)
        })
        .collect()
}

/// Every bevel face of `feature` on `out` holds to the chamfer's definition along `edges`, the
/// edges chamfered on the body before: across each of 200 rows of its surface, both ends lie in
/// the plane square to the edge through one point `e` of it, the edge's nearest point to them,
/// at the straight distance `d` from `e`. Each row is a section of the fit, which holds to the
/// true one within a tenth of the tolerance.
fn bevel_holds(out: &Brep, feature: &str, edges: &[(Curve, (f64, f64))], d: f64) {
    for f in out.face_ids() {
        if !out.face(f).names.iter().any(|n| n.feature == feature) {
            continue;
        }
        let Surface::Nurbs(s) = &out.face(f).surface else {
            panic!("a bevel is a fitted surface");
        };
        let ((u0, u1), (v0, v1)) = s.domain();
        for i in 0..=200 {
            let u = u0 + (u1 - u0) * i as f64 / 200.0;
            let (p, q) = (s.eval(u, v0), s.eval(u, v1));
            let (e, t) = edges
                .iter()
                .map(|(c, r)| {
                    let x = c.project(p, r.0, r.1);
                    let (e, t) = c.d1(x);
                    (e, t.unit().expect("a tangent"))
                })
                .min_by(|a, b| a.0.dist(p).total_cmp(&b.0.dist(p)))
                .expect("an edge");
            for x in [p, q] {
                assert!(
                    (x.dist(e) - d).abs() < 1e-7,
                    "{x:?} {} from {e:?}",
                    x.dist(e)
                );
                assert!((x - e).dot(t).abs() < 1e-7, "{x:?} off the plane at {e:?}");
            }
        }
    }
}

#[test]
fn chamfers_along_the_rims_a_slope_makes_hold_to_their_definition() {
    // The rims where a ⌀6 rod and a slot 14 × 6 (flat sides into round ends) stand through the
    // sloped block's top, each chamfered 1, hole and boss: an ellipse, and a chain of two
    // ellipses and two lines whose contact on the wall crosses from a flat side onto a round end
    // at a junction between faces that meet tangentially, a little way from the chain's vertex.
    let slot = Profile::outline(vec![
        NamedSegment::line(Vec2::new(-4.0, -3.0), Vec2::new(4.0, -3.0), "side"),
        NamedSegment::arc(Vec2::new(4.0, 0.0), 3.0, -FRAC_PI_2, PI, "side"),
        NamedSegment::line(Vec2::new(4.0, 3.0), Vec2::new(-4.0, 3.0), "side"),
        NamedSegment::arc(Vec2::new(-4.0, 0.0), 3.0, FRAC_PI_2, PI, "side"),
    ]);
    for profile in [Profile::circle(Vec2::ZERO, 6.0), slot] {
        for boss in [false, true] {
            let tool = extrude(&profile, &up(0.0), 14.0, "rod").unwrap();
            let body = if boss {
                union(&sloped_block(), &tool).unwrap()
            } else {
                difference(&sloped_block(), &tool).unwrap()
            };
            let out = chamfer(&body, &[("rod.side", "slope.side")], 1.0, "c").unwrap();
            assert!(check::check(&out).is_empty());
            let (before, after) = (measure::volume(&body), measure::volume(&out));
            assert!(if boss { after > before } else { after < before });
            bevel_holds(&out, "c", &edges_between(&body, "rod", "slope"), 1.0);
        }
    }
}

#[test]
fn a_chamfer_round_a_vanes_foot_on_a_spherical_crown_holds_to_its_definition() {
    // An obround vane 4 wide standing on a disc whose top is a spherical crown of radius 800, its
    // foot chamfered 1: a closed chain of two flat runs and two half rounds, each an intersection
    // of the vane's wall with the sphere, whose tangents at the vertices agree only to within the
    // tolerance. Each segment's sections stand square to its own edge, up to its ends.
    let p = Vec2::new;
    let c = 3.0 - 100.0 * 63f64.sqrt();
    let from = (3.0 - c).atan2(100.0);
    let plane = Frame::new(Vec3::ZERO, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    let disc = revolve(
        &Profile::outline(vec![
            NamedSegment::line(p(0.0, 0.0), p(100.0, 0.0), "bottom"),
            NamedSegment::line(p(100.0, 0.0), p(100.0, 3.0), "rim"),
            NamedSegment::arc(p(0.0, c), 800.0, from, FRAC_PI_2 - from, "crown"),
            NamedSegment::line(p(0.0, c + 800.0), p(0.0, 0.0), "axis"),
        ]),
        &plane,
        Vec3::ZERO,
        Vec3::Z,
        TAU,
        "disc",
    )
    .unwrap();
    let foot = Profile::outline(vec![
        NamedSegment::line(p(22.0, -2.0), p(88.0, -2.0), "side"),
        NamedSegment::arc(p(88.0, 0.0), 2.0, -FRAC_PI_2, PI, "side"),
        NamedSegment::line(p(88.0, 2.0), p(22.0, 2.0), "side"),
        NamedSegment::arc(p(22.0, 0.0), 2.0, FRAC_PI_2, PI, "side"),
    ]);
    let vane = extrude(&foot, &up(1.0), 30.0, "vane").unwrap();
    let body = union(&disc, &vane).unwrap();
    let out = chamfer(&body, &[("disc.crown", "vane.side")], 1.0, "c").unwrap();
    assert!(check::check(&out).is_empty());
    assert!(measure::volume(&out) > measure::volume(&body));
    bevel_holds(&out, "c", &edges_between(&body, "disc", "vane"), 1.0);
}

/// A half cylinder of radius `R` = 10 along z from 0 to `H` = 12, its flat side on the plane
/// y = 0; its top rim, the half circle from (10, 0, 12) at angle 0 to (−10, 0, 12) at π; and its
/// top face.
fn half_cylinder() -> (Brep, EdgeId, FaceId) {
    let p = Vec2::new;
    let outline = Profile::outline(vec![
        NamedSegment::line(p(-10.0, 0.0), p(10.0, 0.0), "flat"),
        NamedSegment::arc(p(0.0, 0.0), 10.0, 0.0, PI, "side"),
    ]);
    let body = extrude(&outline, &up(0.0), 12.0, "half").unwrap();
    let rim = body
        .edge_ids()
        .find(|&e| {
            let x = body.edge(e);
            matches!(x.curve, Some(Curve::Circle(_))) && body.vertex(x.start).point.z > 6.0
        })
        .unwrap();
    let top = body
        .face_ids()
        .find(|&f| body.face(f).names.iter().any(|n| n.face == "end"))
        .unwrap();
    (body, rim, top)
}

/// `∫∫ f` over [0, π] × [0, 1] by 24-point Gauss–Legendre quadrature in each direction on
/// `panels` panels along the first: `f` is analytic on the rectangle, and a rule twice as fine
/// agrees to rounding.
fn quad(f: impl Fn(f64, f64) -> f64, panels: usize) -> f64 {
    let rule = gauss_legendre(24);
    let mut sum = 0.0;
    for k in 0..panels {
        let (a, b) = (
            PI * k as f64 / panels as f64,
            PI * (k + 1) as f64 / panels as f64,
        );
        for &(x, wx) in &rule {
            let t = 0.5 * (a + b) + 0.5 * (b - a) * x;
            for &(y, wy) in &rule {
                sum += 0.25 * (b - a) * wx * wy * f(t, 0.5 * (1.0 + y));
            }
        }
    }
    sum
}

fn has_vertex(b: &Brep, p: Point3) -> bool {
    b.vertex_ids().any(|v| b.vertex(v).point.dist(p) <= 1e-7)
}

// On the half cylinder's rim every plane square to the edge is a half plane through the axis,
// and it meets the top in a line and the wall in a line, square to each other: in that half
// plane, with ρ out from the axis and z up, the corner (R, H). So each section is the one a
// square corner takes, set in at the angle θ round the axis, and the blend is exactly a piece of
// a surface of revolution's kind, but not one: its size runs with θ. Neither its contact on the
// top (the Archimedes spiral ρ = R − d(θ)) nor on the wall (the helix z = H − d(θ)) is rational.
// By Pappus, a section of area A(θ) whose first moment about the axis is M(θ) sweeps ∫ M dθ, and
// a strip on the top from ρ = R − d to R has the area ∫ (R·d − d²/2) dθ. The sizes run evenly
// with length along the rim, so with θ: d = 1 + θ/π, from 1 at angle 0, nearest (10, 0, 12), to
// 2 at π; and ∫₀^π d² dθ = 7π/3, ∫₀^π d³ dθ = 15π/4.

/// The half cylinder's volume and area with its rim rounded from 1 at angle 0 to 2 at π by a
/// section square to the rim that is the r × r corner less a quarter disc.
///
/// That section has area r²(1 − π/4) and first moment about the wall r³(5/6 − π/4), so its moment
/// about the axis is R·r²(1 − π/4) − r³(5/6 − π/4). The flat side, at each end, loses that section
/// where the round runs out onto it: the radii 1 and 2. The round's own area is that of the arc
/// ρ = R − r + r sin φ, z = H − r + r cos φ for φ from 0 to π/2, turned through θ with r = r(θ):
/// its area element is r·√(ρ² + r′²(1 − sin φ − cos φ)²) dφ dθ, which the quadrature integrates.
fn rim_round_measures() -> (f64, f64) {
    let (big_r, h) = (10.0, 12.0);
    let (sq, cu) = (7.0 * PI / 3.0, 15.0 * PI / 4.0);
    let removed = big_r * (1.0 - FRAC_PI_4) * sq - (5.0 / 6.0 - FRAC_PI_4) * cu;
    let volume = 0.5 * PI * big_r * big_r * h - removed;
    let slope = 1.0 / PI;
    let round = |panels| {
        quad(
            |t, y| {
                let (phi, r) = (FRAC_PI_2 * y, 1.0 + t * slope);
                let rho = big_r - r + r * phi.sin();
                let twist = slope * (1.0 - phi.sin() - phi.cos());
                FRAC_PI_2 * r * (rho * rho + twist * twist).sqrt()
            },
            panels,
        )
    };
    let (a8, a16) = (round(8), round(16));
    assert!((a8 - a16).abs() < 1e-13 * a8, "{a8} {a16}");
    let top = 0.5 * PI * big_r * big_r - (big_r * 1.5 * PI - 0.5 * sq);
    let wall = PI * big_r * h - big_r * 1.5 * PI;
    let flat = 2.0 * big_r * h - (1.0 - FRAC_PI_4) * (1.0 + 4.0);
    let area = top + 0.5 * PI * big_r * big_r + wall + flat + a8;
    (volume, area)
}

#[test]
fn a_round_whose_radius_runs_along_a_half_cylinders_rim_holds_pappus() {
    let (body, rim, _) = half_cylinder();
    let from = Point3::new(10.0, 0.0, 12.0);
    let out = fillet_variable_section(&body, rim, from, 1.0, 2.0, "r").unwrap();
    assert!(check::check(&out).is_empty());
    assert!(named(&out, "r", "round"));
    let (volume, area) = rim_round_measures();
    close(measure::volume(&out), volume, 1e-11, "volume");
    close(measure::area(&out), area, 1e-11, "area");
    // The radius 1 nearest `from`, at angle 0, and 2 at π: the contacts' ends on the flat side.
    for p in [(9.0, 12.0), (10.0, 11.0), (-8.0, 12.0), (-10.0, 10.0)] {
        assert!(has_vertex(&out, Point3::new(p.0, 0.0, p.1)), "{p:?}");
    }
    // Started from the other end, the round is the same one turned over.
    let other = Point3::new(-10.0, 0.0, 12.0);
    let back = fillet_variable_section(&body, rim, other, 2.0, 1.0, "r").unwrap();
    close(
        measure::volume(&back),
        volume,
        1e-11,
        "volume from the other end",
    );
    assert!(has_vertex(&back, Point3::new(9.0, 0.0, 12.0)));
}

// A ball whose radius runs along the rim stands in the plane square to the rim at the point that
// sizes it ([`fillet_variable`]). That plane is a half plane through the axis, and both faces'
// normals lie in it, so the ball's feet do too: its section is the quarter circle of the round
// above, and so are its measures.

#[test]
fn a_ball_whose_radius_runs_along_a_half_cylinders_rim_holds_pappus() {
    let (body, rim, _) = half_cylinder();
    let from = Point3::new(10.0, 0.0, 12.0);
    let out = fillet_variable(&body, rim, from, 1.0, 2.0, "r").unwrap();
    assert!(check::check(&out).is_empty());
    assert!(named(&out, "r", "round"));
    let (volume, area) = rim_round_measures();
    close(measure::volume(&out), volume, 1e-11, "volume");
    close(measure::area(&out), area, 1e-11, "area");
    for p in [(9.0, 12.0), (10.0, 11.0), (-8.0, 12.0), (-10.0, 10.0)] {
        assert!(has_vertex(&out, Point3::new(p.0, 0.0, p.1)), "{p:?}");
    }
    let other = Point3::new(-10.0, 0.0, 12.0);
    let back = fillet_variable(&body, rim, other, 2.0, 1.0, "r").unwrap();
    close(
        measure::volume(&back),
        volume,
        1e-11,
        "volume from the other end",
    );
}

/// The block 20 × 10 × 6 whose corner at (20, 10) is rounded to 4: its top edge runs from
/// (20, 0) up the side x = 20, round the quarter circle about (16, 6) and along y = 10 to
/// (0, 10), tangent at both joins and square to the block's other sides at both ends.
fn rounded_corner_block() -> (Brep, EdgeId) {
    let p = Vec2::new;
    let outline = Profile::outline(vec![
        NamedSegment::line(p(0.0, 0.0), p(20.0, 0.0), "front"),
        NamedSegment::line(p(20.0, 0.0), p(20.0, 6.0), "right"),
        NamedSegment::arc(p(16.0, 6.0), 4.0, 0.0, FRAC_PI_2, "corner"),
        NamedSegment::line(p(16.0, 10.0), p(0.0, 10.0), "back"),
        NamedSegment::line(p(0.0, 10.0), p(0.0, 0.0), "left"),
    ]);
    let body = extrude(&outline, &up(0.0), 6.0, "block").unwrap();
    let arc = body
        .edge_ids()
        .find(|&e| {
            let x = body.edge(e);
            matches!(x.curve, Some(Curve::Circle(_))) && body.vertex(x.start).point.z > 3.0
        })
        .unwrap();
    (body, arc)
}

#[test]
fn a_ball_whose_radius_runs_along_a_tangent_chain_holds_pappus() {
    // Named by its arc, the round runs the whole chain, side, arc and back, 6 + 2π + 16 long, its
    // radius r(L) = 0.5 + L/T from the end at (20, 0) to 1.5 at (0, 10). The top and the walls
    // meet square all along, so each ball's section is the r × r corner less a quarter disc, and
    // the round ends square on the front and the left. By Pappus the straight parts lose
    // (1 − π/4)·r² per length, and the arc, its section's centroid toward the corner's centre,
    // (1 − π/4)·r² − (5/6 − π/4)·r³/4. With r linear in L, ∫ r² dL = Δ(r³)/(3k) and ∫ r³ dL =
    // Δ(r⁴)/(4k), k the radius's slope.
    let (body, arc) = rounded_corner_block();
    let total = 6.0 + TAU + 16.0;
    let (r0, r1) = (0.5, 1.5);
    let k = (r1 - r0) / total;
    let r = |l: f64| r0 + k * l;
    let squares = |a: f64, b: f64| (r(b).powi(3) - r(a).powi(3)) / (3.0 * k);
    let cubes = |a: f64, b: f64| (r(b).powi(4) - r(a).powi(4)) / (4.0 * k);
    let removed = (1.0 - FRAC_PI_4) * squares(0.0, total)
        - (5.0 / 6.0 - FRAC_PI_4) / 4.0 * cubes(6.0, 6.0 + TAU);
    let volume = (200.0 - 16.0 * (1.0 - FRAC_PI_4)) * 6.0 - removed;
    let out = fillet_variable(&body, arc, Point3::new(20.0, 0.0, 6.0), r0, r1, "r").unwrap();
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
    assert!(named(&out, "r", "round"));
    close(measure::volume(&out), volume, 1e-11, "volume");
    // The contacts' ends on the front at radius 0.5 and on the left at 1.5.
    for p in [
        [19.5, 0.0, 6.0],
        [20.0, 0.0, 5.5],
        [0.0, 8.5, 6.0],
        [0.0, 10.0, 4.5],
    ] {
        assert!(has_vertex(&out, Point3::new(p[0], p[1], p[2])), "{p:?}");
    }
}

/// The stadium of two half circles of radius 4 about (0, 0) and (10, 0) joined by lines, stood 6
/// high: its top rim is a closed chain of four edges, each tangent to the next.
fn stadium() -> (Brep, EdgeId) {
    let p = Vec2::new;
    let outline = Profile::outline(vec![
        NamedSegment::line(p(0.0, -4.0), p(10.0, -4.0), "south"),
        NamedSegment::arc(p(10.0, 0.0), 4.0, -FRAC_PI_2, PI, "east"),
        NamedSegment::line(p(10.0, 4.0), p(0.0, 4.0), "north"),
        NamedSegment::arc(p(0.0, 0.0), 4.0, FRAC_PI_2, PI, "west"),
    ]);
    let body = extrude(&outline, &up(0.0), 6.0, "stadium").unwrap();
    let arc = body
        .edge_ids()
        .find(|&e| {
            let x = body.edge(e);
            matches!(x.curve, Some(Curve::Circle(_))) && body.vertex(x.start).point.z > 3.0
        })
        .unwrap();
    (body, arc)
}

#[test]
fn a_ball_round_a_closed_tangent_chain_keeps_one_radius() {
    // A closed chain has no end for the radius to run between: unequal radii are refused. Equal
    // ones give the fillet: by Pappus round a closed curve of length L, the section of area
    // A = r²(1 − π/4) and first moment about the wall r³(5/6 − π/4) takes A·L − 2π·r³(5/6 − π/4).
    let (body, arc) = stadium();
    let from = Point3::new(14.0, 0.0, 6.0);
    match fillet_variable(&body, arc, from, 1.0, 1.5, "r") {
        Err(Error::InvalidInput(_)) => {}
        other => panic!("{other:?}"),
    }
    let r = 1.0;
    let length = 20.0 + 8.0 * PI;
    let removed = (1.0 - FRAC_PI_4) * r * r * length - TAU * r.powi(3) * (5.0 / 6.0 - FRAC_PI_4);
    let volume = (40.0 * 2.0 + 16.0 * PI) * 6.0 - removed;
    let out = fillet_variable(&body, arc, from, r, r, "r").unwrap();
    assert!(check::check(&out).is_empty());
    close(measure::volume(&out), volume, 1e-11, "volume");
    let edges = fillet_edges(&body, &[arc], r, "f").unwrap();
    close(
        measure::volume(&edges),
        volume,
        1e-11,
        "the fillet's volume",
    );
}

#[test]
fn a_chamfer_whose_distances_run_along_a_half_cylinders_rim_holds_pappus() {
    // The bevel's section is the right triangle of legs d, of area d²/2 and first moment about
    // the wall d³/6. Each end of the flat side loses its triangle. The bevel's own area is that of
    // the line ρ = R − d(1 − t), z = H − d·t for t from 0 to 1, turned through θ with d = d(θ):
    // its area element is d·√(2ρ² + d′²) dt dθ.
    let (body, rim, top) = half_cylinder();
    let (big_r, h) = (10.0, 12.0);
    let from = Point3::new(10.0, 0.0, 12.0);
    let out = chamfer_variable(&body, rim, from, top, [1.0, 2.0], [1.0, 2.0], "c").unwrap();
    assert!(check::check(&out).is_empty());
    assert!(named(&out, "c", "bevel"));
    let (sq, cu) = (7.0 * PI / 3.0, 15.0 * PI / 4.0);
    let volume = 0.5 * PI * big_r * big_r * h - (0.5 * big_r * sq - cu / 6.0);
    let slope = 1.0 / PI;
    let bevel = |panels| {
        quad(
            |t, y| {
                let d = 1.0 + t * slope;
                let rho = big_r - d * (1.0 - y);
                d * (2.0 * rho * rho + slope * slope).sqrt()
            },
            panels,
        )
    };
    let (a8, a16) = (bevel(8), bevel(16));
    assert!((a8 - a16).abs() < 1e-13 * a8, "{a8} {a16}");
    let top_area = 0.5 * PI * big_r * big_r - (big_r * 1.5 * PI - 0.5 * sq);
    let wall = PI * big_r * h - big_r * 1.5 * PI;
    let flat = 2.0 * big_r * h - 0.5 * (1.0 + 4.0);
    let area = top_area + 0.5 * PI * big_r * big_r + wall + flat + a8;
    close(measure::volume(&out), volume, 1e-11, "volume");
    close(measure::area(&out), area, 1e-11, "area");
    for p in [(9.0, 12.0), (10.0, 11.0), (-8.0, 12.0), (-10.0, 10.0)] {
        assert!(has_vertex(&out, Point3::new(p.0, 0.0, p.1)), "{p:?}");
    }
    // Distances of their own on each face: 1 to 2 on the top, 2 to 1 down the wall. The triangle
    // of legs a and b has area ab/2 and first moment about the wall a²b/6, with
    // ∫₀^π a·b dθ = ∫₀^π (1 + θ/π)(2 − θ/π) dθ = 13π/6 and ∫₀^π a²b dθ = 13π/4.
    let two = chamfer_variable(&body, rim, from, top, [1.0, 2.0], [2.0, 1.0], "c").unwrap();
    assert!(check::check(&two).is_empty());
    let removed = 0.5 * big_r * 13.0 * PI / 6.0 - (13.0 * PI / 4.0) / 6.0;
    close(
        measure::volume(&two),
        0.5 * PI * big_r * big_r * h - removed,
        1e-11,
        "volume",
    );
    for p in [(9.0, 12.0), (10.0, 10.0), (-8.0, 12.0), (-10.0, 11.0)] {
        assert!(has_vertex(&two, Point3::new(p.0, 0.0, p.1)), "{p:?}");
    }
}

#[test]
fn a_variable_blend_on_a_curved_edge_refuses_a_size_of_0_and_a_closed_edge() {
    // A size of 0 would pinch the section to a point on the edge, which the sweep does not reach;
    // a closed edge has no end for its sizes to start from. (A section that would fold is refused
    // as a constant chamfer's is, above.)
    let (body, rim, top) = half_cylinder();
    let from = Point3::new(10.0, 0.0, 12.0);
    assert!(matches!(
        fillet_variable_section(&body, rim, from, 0.0, 2.0, "r"),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        chamfer_variable(&body, rim, from, top, [0.0, 1.0], [1.0, 1.0], "c"),
        Err(Error::InvalidInput(_))
    ));
    // A whole circular rim, one closed edge, is refused.
    let ring = extrude(&Profile::circle(Vec2::ZERO, 12.0), &up(0.0), 8.0, "ring").unwrap();
    let rim = ring
        .edge_ids()
        .find(|&e| {
            let x = ring.edge(e);
            x.start == x.end && ring.vertex(x.start).point.z > 4.0
        })
        .unwrap();
    let from = ring.vertex(ring.edge(rim).start).point;
    match fillet_variable_section(&ring, rim, from, 1.0, 2.0, "r") {
        Err(Error::Unsupported(m)) => assert!(m.contains("closed"), "{m}"),
        other => panic!("{:?}", other.map(|b| measure::volume(&b))),
    }
}

/// Whether some face of `b` carries a name of `feature`, and every such name is `feature.face`.
fn named(b: &Brep, feature: &str, face: &str) -> bool {
    let of: Vec<_> = b
        .face_ids()
        .flat_map(|f| b.face(f).names.clone())
        .filter(|n| n.feature == feature)
        .collect();
    !of.is_empty() && of.iter().all(|n| n.face == face)
}

/// One edge of `b`'s rim at height `z` and the faces it lies between, `top` first: its top face
/// (`top` carries a face name "end") and the wall.
fn rim_at(b: &Brep, z: f64) -> (EdgeId, FaceId, FaceId) {
    let e = b
        .edge_ids()
        .find(|&e| {
            let x = b.edge(e);
            x.curve.as_ref().is_some_and(|c| {
                let mid = c.eval(0.5 * (x.range.0 + x.range.1));
                (mid.z - z).abs() < 1e-9
            })
        })
        .expect("a rim edge");
    let faces: Vec<FaceId> = b.edge_uses(e).iter().map(|&c| b.coedge_face(c)).collect();
    let is_top = |f: FaceId| b.face(f).names.iter().any(|n| n.face == "end");
    let top = *faces.iter().find(|&&f| is_top(f)).expect("a top face");
    let wall = *faces.iter().find(|&&f| !is_top(f)).expect("a wall");
    (e, top, wall)
}

#[test]
fn an_elliptic_cylinders_rim_takes_a_chamfer_of_a_distance_and_an_angle_by_pappus() {
    // The top and the wall meet square in every plane square to the rim, so a bevel set back `d`
    // on one at `α` to it, turned back toward the rim, meets the other `d·tan α` from the rim: the
    // chamfer of two distances, by Pappus as above. Set back 2 on the top at atan ½, it reaches 1
    // down the wall; set back 1 down the wall at a third of a half turn, √3 in on the top.
    let (a, b, h) = (10.0, 6.0, 8.0);
    let l = perimeter(a, b);
    let drum = drum();
    let (rim, top_face, wall_face) = rim_at(&drum, h);
    for (on_top, d, angle) in [(true, 2.0, 0.5f64.atan()), (false, 1.0, PI / 3.0)] {
        let (top, wall) = if on_top {
            (d, d * angle.tan())
        } else {
            (d * angle.tan(), d)
        };
        let first = if on_top { top_face } else { wall_face };
        let out = chamfer_distance_angle(&drum, rim, first, d, angle, "c").unwrap();
        assert!(check::check(&out).is_empty());
        assert_eq!((faces_of(&out, "c"), out.face_count()), (2, 6));
        let volume = PI * a * b * h - 0.5 * top * wall * (l - TAU * top / 3.0);
        let area = 2.0 * PI * a * b + l * h - (top * l - PI * top * top) - wall * l
            + (top * top + wall * wall).sqrt() * (l - PI * top);
        close(measure::volume(&out), volume, 1e-11, "volume");
        close(measure::area(&out), area, 1e-11, "area");
    }
}

#[test]
fn a_spline_prisms_rim_takes_a_chamfer_of_a_distance_and_an_angle_by_pappus() {
    // The bean stood 6 high, its top rim set back 1 on the top at a third of a half turn: the
    // bevel meets the wall √3 below the rim all along, the right triangle of legs 1 and √3, its
    // centroid 1/3 in from the wall; the bevel 2 across, its middle ½ in.
    let (area0, l, _) = bean_measures(4);
    let (h, d, angle) = (6.0, 1.0, PI / 3.0);
    let wall = d * angle.tan();
    let prism = extrude(&bean(), &up(0.0), h, "bean").unwrap();
    let (rim, top, _) = rim_at(&prism, h);
    let out = chamfer_distance_angle(&prism, rim, top, d, angle, "c").unwrap();
    assert!(check::check(&out).is_empty());
    let removed = 0.5 * d * wall * (l - TAU * d / 3.0);
    close(measure::volume(&out), area0 * h - removed, 1e-11, "volume");
    let area = 2.0 * area0 + l * h - (d * l - PI * d * d) - wall * l
        + (d * d + wall * wall).sqrt() * (l - PI * d);
    close(measure::area(&out), area, 1e-11, "area");
    // One bevel face all round, its pieces joined as the chamfer's of a distance are.
    assert_eq!((faces_of(&out, "c"), out.face_count()), (1, 4));
}
