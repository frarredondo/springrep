use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};

use springrep::{
    Error,
    blend::{chamfer, chamfer_edges, chamfer_two_edges, fillet},
    boolean::{difference, intersection, union},
    check,
    geom::{BSpline, Surface},
    loft::{Section, loft},
    math::{Frame, Vec2, Vec3},
    measure,
    primitive::block,
    profile::{NamedSegment, Profile, Segment},
    sweep::extrude,
    topo::Brep,
};

const QUARTER_HEIGHT: f64 = 5.0;
const PRISM_HEIGHT: f64 = 10.0;
const X_EDGE: [(&str, &str); 1] = [("quarter.end", "quarter.x")];
const RIM: [(&str, &str); 3] = [
    X_EDGE[0],
    ("quarter.end", "quarter.wall"),
    ("quarter.end", "quarter.y"),
];

fn quarter_profile(radius: f64, wall: Segment) -> Profile {
    Profile::outline(vec![
        NamedSegment::line(Vec2::ZERO, Vec2::new(radius, 0.0), "x"),
        NamedSegment::new(wall, "wall"),
        NamedSegment::line(Vec2::new(0.0, radius), Vec2::ZERO, "y"),
    ])
}

fn quarter(radius: f64, wall: Segment) -> Brep {
    let profile = quarter_profile(radius, wall);
    extrude(&profile, &Frame::WORLD, QUARTER_HEIGHT, "quarter").unwrap()
}

fn circular_wall(radius: f64) -> Segment {
    Segment::Arc {
        center: Vec2::ZERO,
        radius,
        start: 0.0,
        sweep: FRAC_PI_2,
    }
}

fn rational_wall(radius: f64, control: f64) -> Segment {
    Segment::Bezier {
        ctrl: vec![
            Vec2::new(radius, 0.0),
            Vec2::new(control, control),
            Vec2::new(0.0, radius),
        ],
        weights: vec![1.0, FRAC_1_SQRT_2, 1.0],
    }
}

fn quarter_discs(radius: f64) -> [(Segment, &'static str); 2] {
    [
        (circular_wall(radius), "circle"),
        (rational_wall(radius, radius), "rational quadratic"),
    ]
}

// Five-point Gauss–Legendre on each of 16 equal panels.
fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    const RULE: [(f64, f64); 5] = [
        (-0.906_179_845_938_664, 0.236_926_885_056_189),
        (-0.538_469_310_105_683, 0.478_628_670_499_366),
        (0.0, 0.568_888_888_888_889),
        (0.538_469_310_105_683, 0.478_628_670_499_366),
        (0.906_179_845_938_664, 0.236_926_885_056_189),
    ];
    let half = (b - a) / 32.0;
    (0..16)
        .map(|i| {
            let mid = a + (2.0 * f64::from(i) + 1.0) * half;
            half * RULE
                .iter()
                .map(|&(x, w)| w * f(mid + half * x))
                .sum::<f64>()
        })
        .sum()
}

// ∫₀ˣ √(r² − y²) dy.
fn under_circle(r: f64, x: f64) -> f64 {
    0.5 * (x * (r * r - x * x).sqrt() + r * r * (x / r).asin())
}

fn quarter_volume(radius: f64) -> f64 {
    PI * radius * radius / 4.0 * QUARTER_HEIGHT
}

fn volume_after_x_chamfer(radius: f64, d: f64) -> f64 {
    // At depth d − s the chamfer removes the strip y ≤ s: ∫₀ᵈ (d − y)√(R² − y²) dy.
    let removed =
        d * under_circle(radius, d) - (radius.powi(3) - (radius * radius - d * d).powf(1.5)) / 3.0;
    quarter_volume(radius) - removed
}

fn assert_volume(body: &Brep, want: f64, tolerance: f64, case: &str) {
    let problems = check::check(body);
    assert!(problems.is_empty(), "{case}: {problems:?}");
    let got = measure::volume(body);
    assert!(
        (got - want).abs() < tolerance,
        "{case}: {got:.12} vs {want:.12}"
    );
}

#[test]
fn a_blend_can_end_on_a_spline_wall_that_bends_away() {
    let radius: f64 = 2.0;
    let disc_radius = 2.0 * radius;
    let prism = quarter(disc_radius, rational_wall(disc_radius, disc_radius));
    let rounded = fillet(&prism, &X_EDGE, radius, "round").expect("spline wall fillet");
    // At y from the x edge the cut is radius − √(y(2 radius − y)) deep and
    // √(disc_radius² − y²) wide. With disc_radius = 2 radius the product of the
    // roots becomes (2 radius − y)√(y(y + 2 radius)), whose integral from 0 to radius is curved_part.
    let sqrt3 = 3.0_f64.sqrt();
    let curved_part = radius.powi(3) * (2.0 * sqrt3 - 1.5 * (2.0 + sqrt3).ln());
    let removed = radius * under_circle(disc_radius, radius) - curved_part;
    assert_volume(
        &rounded,
        quarter_volume(disc_radius) - removed,
        1e-7,
        "spline wall fillet",
    );
    assert_eq!(rounded.face_count(), 6, "spline wall fillet faces");

    let (r, d) = (10.0, 1.0);
    let want = volume_after_x_chamfer(r, d);
    for (wall, case) in quarter_discs(r) {
        let body = chamfer(&quarter(r, wall), &X_EDGE, d, "bevel")
            .unwrap_or_else(|e| panic!("{case}: {e:?}"));
        assert_volume(&body, want, 1e-7, case);
        assert_eq!(body.face_count(), 6, "{case}");
    }

    let top = 9.0;
    let top_frame = Frame::new(Vec3::Z * QUARTER_HEIGHT, Vec3::Z, Vec3::X).unwrap();
    let sections = [
        Section::new(quarter_profile(r, circular_wall(r)), Frame::WORLD),
        Section::new(quarter_profile(top, circular_wall(top)), top_frame),
    ];
    let cone = loft(&sections, true, "quarter").unwrap();
    assert!(
        cone.face_ids()
            .any(|f| matches!(cone.face(f).surface, Surface::Nurbs(_)))
    );
    let frustum = PI / 4.0 * QUARTER_HEIGHT / 3.0 * (r * r + r * top + top * top);
    // At depth u the radius grows, and the chamfer removes the strip y ≤ d − u.
    let slope = (r - top) / QUARTER_HEIGHT;
    let want = frustum - integral(0.0, d, |u| under_circle(top + slope * u, d - u));
    let body = chamfer(&cone, &X_EDGE, d, "bevel").expect("lofted quarter cone");
    assert_volume(&body, want, 1e-7, "lofted quarter cone");
}

#[test]
fn a_chamfer_round_a_quarter_disc_turns_from_a_spline_into_straight_edges() {
    let (r, d) = (10.0, 1.0);
    // At depth d − s, keep x > s, y > s and r < ρ = R − s.
    let kept = |s: f64| {
        let rho = r - s;
        let far = (rho * rho - s * s).sqrt();
        under_circle(rho, far) - under_circle(rho, s) - s * (far - s)
    };
    let want = quarter_volume(r) * (1.0 - d / QUARTER_HEIGHT) + integral(0.0, d, kept);
    for (wall, case) in quarter_discs(r) {
        let body = chamfer(&quarter(r, wall), &RIM, d, "bevel")
            .unwrap_or_else(|e| panic!("{case}: {e:?}"));
        assert_volume(&body, want, 1e-7, case);
        assert_eq!(body.face_count(), 8, "{case}");
    }
}

#[test]
fn a_chamfer_named_by_the_spline_cannot_leave_the_straight_rim_sharp() {
    // The straight rim turns 4° into the spline, within the 5° chain angle.
    let (s, c) = 4.0_f64.to_radians().sin_cos();
    let start = Vec2::new(-20.0 * c, 20.0 * s);
    let p = [(0.0, 0.0), (8.0, 0.0), (16.0, -0.8), (23.92, -2.4)].map(|(x, y)| Vec2::new(x, y));
    let back = start + Vec2::new(s, c) * 15.0;
    let right = p[3] + Vec2::new(0.2, 0.99) * 15.0;
    let spline = Segment::Bezier {
        ctrl: p.to_vec(),
        weights: vec![1.0; 4],
    };
    let profile = Profile::outline(vec![
        NamedSegment::line(start, p[0], "line"),
        NamedSegment::new(spline, "spline"),
        NamedSegment::line(p[3], right, "right"),
        NamedSegment::line(right, back, "back"),
        NamedSegment::line(back, start, "left"),
    ]);
    let plate = extrude(&profile, &Frame::WORLD, PRISM_HEIGHT, "plate").unwrap();
    // The bottom rim leaves the second pass an edge to pick, which is not the straight rim.
    let pairs = [("plate.end", "plate.spline"), ("plate.start", "plate.back")];
    for pairs in [&pairs[..1], &pairs] {
        let bevel = chamfer(&plate, pairs, 0.2, "bevel");
        assert!(matches!(bevel, Err(Error::Unsupported(_))), "{pairs:?}");
    }
}

#[test]
fn chamfers_refuse_three_edges_at_a_spline_corner_and_a_wall_that_bows_forward() {
    let body = quarter(10.0, rational_wall(10.0, 10.0));
    let mut edges = RIM.to_vec();
    edges.extend([
        ("quarter.x", "quarter.wall"),
        ("quarter.wall", "quarter.y"),
        ("quarter.y", "quarter.x"),
    ]);
    assert!(matches!(
        chamfer(&body, &edges, 1.0, "bevel"),
        Err(Error::Unsupported(_))
    ));

    let (r, d) = (1000.0, 0.5);
    let concave = quarter(r, rational_wall(r, 400.0));
    assert!(matches!(
        chamfer(&concave, &X_EDGE, d, "bevel"),
        Err(Error::Unsupported(_))
    ));
    let convex = quarter(r, rational_wall(r, r));
    let body = chamfer(&convex, &X_EDGE, d, "bevel").expect("the convex twin");
    assert_volume(&body, volume_after_x_chamfer(r, d), 1e-6, "convex twin");
}

// Interpolate at chord lengths and add the two natural end conditions C″ = 0.
// Evaluating a spline with one unit control point gives a column of the collocation matrix.
fn natural_cubic(fit: &[(f64, f64)]) -> BSpline {
    let points: Vec<_> = fit.iter().map(|&(x, y)| Vec3::new(x, y, 0.0)).collect();
    let mut params = vec![0.0];
    for pair in points.windows(2) {
        params.push(params.last().unwrap() + pair[0].dist(pair[1]));
    }
    let end = *params.last().unwrap();
    let mut knots = vec![0.0; 4];
    knots.extend_from_slice(&params[1..params.len() - 1]);
    knots.extend([end; 4]);

    let n = points.len() + 2;
    let mut matrix = vec![vec![0.0; n]; n];
    for j in 0..n {
        let mut poles = vec![Vec3::ZERO; n];
        poles[j] = Vec3::X;
        let basis = BSpline::new(3, knots.clone(), poles).unwrap();
        for (i, &t) in params.iter().enumerate() {
            matrix[i][j] = basis.eval(t).x;
        }
        matrix[n - 2][j] = basis.eval_ders(0.0, 2)[2].x;
        matrix[n - 1][j] = basis.eval_ders(end, 2)[2].x;
    }

    let mut poles = points;
    poles.extend([Vec3::ZERO; 2]);
    for i in 0..n {
        let pivot = (i..n)
            .max_by(|&a, &b| matrix[a][i].abs().total_cmp(&matrix[b][i].abs()))
            .unwrap();
        matrix.swap(i, pivot);
        poles.swap(i, pivot);
        let diagonal = matrix[i][i];
        assert_ne!(diagonal, 0.0);
        for value in &mut matrix[i][i..] {
            *value /= diagonal;
        }
        poles[i] = poles[i] / diagonal;
        let (row, pole) = (matrix[i].clone(), poles[i]);
        for (j, (other, rhs)) in matrix.iter_mut().zip(&mut poles).enumerate() {
            if j != i {
                let factor = other[i];
                for (value, &coefficient) in other[i..].iter_mut().zip(&row[i..]) {
                    *value -= factor * coefficient;
                }
                *rhs -= pole * factor;
            }
        }
    }
    BSpline::new(3, knots, poles).unwrap()
}

fn crossing(mut a: f64, mut b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let positive = f(a) > 0.0;
    assert_ne!(
        positive,
        f(b) > 0.0,
        "the offset meets the chord on this span"
    );
    for _ in 0..50 {
        let mid = a.midpoint(b);
        if (f(mid) > 0.0) == positive {
            a = mid;
        } else {
            b = mid;
        }
    }
    a.midpoint(b)
}

fn inset_area(curve: &BSpline, s: f64) -> f64 {
    let inset = |t| {
        let [p, v, a] = curve.eval_ders(t, 2);
        let speed = v.norm();
        let tangent = v / speed;
        let turn = (a - tangent * tangent.dot(a)) / speed;
        let y = p.y - s * tangent.x;
        let dx = v.x + s * turn.y;
        (y, dx)
    };
    let (start, end) = curve.domain();
    let knots = curve.breakpoints(start, end);
    let (lo, hi) = if s == 0.0 {
        (start, end)
    } else {
        let above_chord = |t| inset(t).0 - s;
        (
            crossing(start, knots[0], above_chord),
            crossing(knots[knots.len() - 1], end, above_chord),
        )
    };
    let breaks: Vec<_> = [lo].into_iter().chain(knots).chain([hi]).collect();
    // Green's theorem along the offset from left to right. The return chord at y = s contributes zero.
    breaks
        .windows(2)
        .map(|w| {
            integral(w[0], w[1], |t| {
                let (y, dx) = inset(t);
                (y - s) * dx
            })
        })
        .sum()
}

#[test]
fn chamfers_follow_the_whole_top_rim_of_natural_cubic_prisms() {
    let fits: [&[(f64, f64)]; 2] = [
        &[
            (0.0, 0.0),
            (7.0, 9.0),
            (15.0, 5.0),
            (22.0, 11.0),
            (30.0, 0.0),
        ],
        &[(0.0, 0.0), (10.0, 6.0), (20.0, 7.0), (30.0, 0.0)],
    ];
    let d = 0.7;
    for fit in fits {
        let curve = natural_cubic(fit);
        // At depth d − s every wall has moved in by s, leaving area A(s).
        let want = inset_area(&curve, 0.0) * (PRISM_HEIGHT - d)
            + integral(0.0, d, |s| inset_area(&curve, s));
        let profile = Profile::outline(vec![
            NamedSegment::new(
                Segment::Spline {
                    curve,
                    reversed: true,
                },
                "spline",
            ),
            NamedSegment::line(Vec2::ZERO, Vec2::new(30.0, 0.0), "chord"),
        ]);
        let prism = extrude(&profile, &Frame::WORLD, PRISM_HEIGHT, "prism").unwrap();
        let rim = [("prism.end", "prism.spline"), ("prism.end", "prism.chord")];
        let case = format!("{} fit points", fit.len());
        let body = chamfer(&prism, &rim, d, "bevel").unwrap_or_else(|e| panic!("{case}: {e:?}"));
        assert_volume(&body, want, 1e-7, &case);
    }
}

fn lens(z: f64) -> (Brep, Brep, BSpline) {
    // Start the periodic cubic away from the arc the lens keeps.
    let poles: Vec<_> = (4..14)
        .map(|k| {
            let t = PI * f64::from(k % 10) / 5.0;
            Vec3::new(14.0 * t.cos(), 8.0 * t.sin() + 5.0 * (2.0 * t).cos(), 0.0)
        })
        .collect();
    let curve = BSpline::periodic_uniform(3, &poles).unwrap();
    let profile = Profile::outline(vec![NamedSegment::new(
        Segment::Spline {
            curve: curve.clone(),
            reversed: false,
        },
        "wall",
    )]);
    let frame = |x, y, z, axis| Frame::new(Vec3::new(x, y, z), Vec3::Z, axis).unwrap();
    let a = extrude(&profile, &frame(0.0, 0.0, z, Vec3::X), 4.0, "a").unwrap();
    let b = extrude(&profile, &frame(10.0, 0.0, z, -Vec3::X), 4.0, "b").unwrap();
    let base = block(
        &frame(-8.0, -10.0, -8.0, Vec3::X),
        Vec3::new(26.0, 20.0, 8.0),
        "base",
    )
    .unwrap();
    (base, intersection(&a, &b).unwrap(), curve)
}

// Green's theorem along the two arcs offset inward by a and b. The second arc is
// the first turned half a turn about (5, 0), which we use as the origin.
fn lens_area(curve: &BSpline, a: f64, b: f64) -> f64 {
    let offset = |t, s: f64| {
        let [p, v, acc] = curve.eval_ders(t, 2);
        let normal = Vec3::Z.cross(v) / v.norm();
        let curvature = normal.dot(acc) / v.dot(v);
        (p - Vec3::X * 5.0 + normal * s, v * (1.0 - s * curvature))
    };
    // Newton steps for the two tip parameters where the offsets sum to zero.
    let tip = |mut u, mut v| {
        for _ in 0..8 {
            let (p, du) = offset(u, a);
            let (q, dv) = offset(v, b);
            let det = du.cross(dv).z;
            u -= (p + q).cross(dv).z / det;
            v -= du.cross(p + q).z / det;
        }
        (u, v)
    };
    let (a0, b1) = tip(4.0, 7.5);
    let (a1, b0) = tip(7.5, 4.0);
    let arc = |lo, hi, s| {
        let mut t = lo;
        let mut area = 0.0;
        for end in curve.breakpoints(lo, hi).into_iter().chain([hi]) {
            area += integral(t, end, |u| {
                let (p, v) = offset(u, s);
                p.cross(v).z / 2.0
            });
            t = end;
        }
        area
    };
    arc(a0, a1, a) + arc(b0, b1, b)
}

#[test]
fn lens_boss_chamfers_meet_at_both_tips() {
    let (base, prism, curve) = lens(0.0);
    let boss = union(&base, &prism).unwrap();
    let p = curve.eval(6.0);
    let edges =
        [p, Vec3::X * 10.0 - p].map(|q| measure::edge_at(&boss, q + Vec3::Z * 4.0).unwrap().0);
    let out = chamfer_edges(&boss, &edges, 1.0, "bevel").unwrap();
    let want = 26.0 * 20.0 * 8.0
        + 3.0 * lens_area(&curve, 0.0, 0.0)
        + integral(0.0, 1.0, |s| lens_area(&curve, s, s));
    assert_volume(&out, want, 1e-7, "boss");
    assert_eq!(out.face_count(), 11);
}

#[test]
fn lens_pocket_chamfer_ends_on_the_other_wall_continued() {
    let (base, prism, curve) = lens(-4.0);
    let pocket = difference(&base, &prism).unwrap();
    let p = curve.eval(6.0);
    let edge = measure::edge_at(&pocket, p).unwrap().0;
    let wall = measure::face_at(&pocket, p - Vec3::Z).unwrap().0;
    let out = chamfer_two_edges(&pocket, edge, wall, 1.0, 0.5, "bevel").unwrap();
    let want = 26.0 * 20.0 * 8.0
        - 3.0 * lens_area(&curve, 0.0, 0.0)
        - integral(0.0, 1.0, |s| lens_area(&curve, -0.5 * s, 0.0));
    assert_volume(&out, want, 1e-7, "pocket");
    assert_eq!(out.face_count(), 10);
}
