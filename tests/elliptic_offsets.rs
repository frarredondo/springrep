//! An elliptic cylinder grown past its ellipse's least radius of curvature: its rims are rounded
//! by the pipe of the distance about each rim's ellipse, fitted from its exact form, on the outside
//! of the bend, though a whole tube about the rim would fold. Checked against Steiner's formula for
//! a convex body moved out by `d`: volume V + Sd + Md² + 4πd³/3 and area S + 2Md + 4πd², where for
//! the cylinder of ellipse `a × b` and height `h`, V = πabh, S = 2πab + ph and M = πh + πp/2, `p`
//! the ellipse's perimeter (each rim adds its length times half its turning angle, π/4 a side, to
//! the side's πh).

use std::f64::consts::PI;

use springrep::{
    boolean::unify,
    check, edit,
    geom::{Curve, Ellipse, Surface},
    math::{Frame, Vec2, Vec3},
    measure,
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    sweep::extrude,
};

/// The perimeter of the ellipse of semi-axes `a ≥ b`, `4a·E(1 − b²/a²)`, by the arithmetic–geometric
/// mean: `2π/M(a, b)·(a² − Σ 2ⁿ⁻¹ cₙ²)`, with `c₀² = a² − b²` and `cₙ₊₁ = (aₙ − bₙ)/2`, which converges
/// quadratically, to rounding in a handful of steps (Borwein and Borwein, *Pi and the AGM*, 1987,
/// §1.4).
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
fn an_ellipses_perimeter_by_the_agm_is_a_circles_and_its_known_bounds() {
    // A circle's is 2πr; an ellipse's lies between Ramanujan's second approximation, which falls
    // short of it by a part in 10¹⁰ at this eccentricity, and the circle of the larger semi-axis.
    assert!((perimeter(3.0, 3.0) - 6.0 * PI).abs() <= 1e-13);
    let (a, b) = (10.0f64, 2.0f64);
    let h = ((a - b) / (a + b)).powi(2);
    let ramanujan = PI * (a + b) * (1.0 + 3.0 * h / (10.0 + (4.0 - 3.0 * h).sqrt()));
    let p = perimeter(a, b);
    assert!(
        p >= ramanujan && p - ramanujan <= 1e-6 * p,
        "{p} vs {ramanujan}"
    );
}

#[test]
fn an_elliptic_draft_moves_each_section_along_the_normal() {
    use springrep::{Error, pick::faces_named, step};
    let (a, b, h) = (12., 9., 3.);
    let profile = Profile::outline(vec![NamedSegment::new(
        Segment::Ellipse {
            center: Vec2::ZERO,
            rotation: 0.,
            major: a,
            minor: b,
            start: 0.,
            sweep: 2. * PI,
        },
        "wall",
    )]);
    let at = Frame::new(Vec3::new(15., 21., -2.), Vec3::X, Vec3::Y).unwrap();
    let drum = extrude(&profile, &at, -h, "pad").unwrap();
    let walls = faces_named(&drum, "pad.wall")
        .into_iter()
        .collect::<Vec<_>>();
    assert_eq!(walls.len(), 1);
    for angle in [3_f64.to_radians(), -3_f64.to_radians()] {
        let out = edit::draft(&drum, &walls, &at, angle).unwrap();
        assert!(check::check(&out).is_empty());
        // At distance z back from the face, the area is A + P d + πd²,
        // d = z tan α (Steiner's formula, before the first cusp).
        let d = h * angle.tan();
        let want = h * (PI * a * b + perimeter(a, b) * d / 2. + PI * d * d / 3.);
        let got = measure::volume(&out);
        assert!((got - want).abs() < 1e-8 * want, "{got} for {want}");
        let sides = faces_named(&out, "pad.wall");
        assert_eq!(sides.len(), 2);
        for i in 0..37 {
            let t = 2. * PI * i as f64 / 37.;
            let (s, c) = t.sin_cos();
            let n = (at.x * (c / a) + at.y * (s / b)).unit().unwrap();
            for z in [0., 0.37 * h, h] {
                let p =
                    at.origin + at.x * (a * c) + at.y * (b * s) - at.z * z + n * (z * angle.tan());
                assert!(sides.iter().any(|&id| {
                    let wall = &out.face(id).surface;
                    let uv = wall.project(p);
                    wall.eval(uv.x, uv.y).dist(p) < springrep::tol::LINEAR
                }));
            }
        }
        let text = step::write(&out, "draft").unwrap();
        let back = step::read_part(text.as_bytes(), "read").unwrap();
        assert!((measure::volume(&back) - want).abs() < 1e-8 * want);
    }
    let cusp = -(b * b / (a * h)).atan();
    assert!(matches!(
        edit::draft(&drum, &walls, &at, cusp),
        Err(Error::InvalidInput(_))
    ));
    // A neutral plane midway along the extrusion cancels the linear
    // perimeter term. The separate pull may oppose the plane normal.
    let middle = at.translated(-at.z * (0.5 * h));
    let angle = 0.12_f64;
    let hinged = [(walls[0], middle)];
    let out = edit::draft_faces(&drum, &hinged, -at.z, angle).unwrap();
    let want = PI * h * (a * b + (h * angle.tan()).powi(2) / 12.);
    assert!((measure::volume(&out) - want).abs() < 1e-8 * want);
    for (name, z) in [("pad.start", 0.), ("pad.end", -h)] {
        let cap = faces_named(&out, name);
        assert_eq!(cap.len(), 1);
        let Surface::Plane(p) = &out.face(*cap.first().unwrap()).surface else {
            panic!("lost cap")
        };
        assert!(((p.frame.origin - at.origin).dot(at.z) - z).abs() < springrep::tol::LINEAR);
    }
    assert!(matches!(
        edit::draft_faces(&drum, &hinged, at.x, angle),
        Err(Error::Unsupported(_))
    ));
}

#[test]
fn a_narrow_elliptic_draft_resolves_the_tips_without_refining_the_whole_wall() {
    let (a, b) = (100., 2.);
    let profile = Profile::outline(vec![NamedSegment::new(
        Segment::Ellipse {
            center: Vec2::ZERO,
            rotation: 0.,
            major: a,
            minor: b,
            start: 0.,
            sweep: 2. * PI,
        },
        "wall",
    )]);
    let angle = 1_f64.to_radians();
    for h in [1., 10.] {
        let drum = extrude(&profile, &Frame::WORLD, h, "drum").unwrap();
        let wall = *springrep::pick::faces_named(&drum, "drum.wall")
            .first()
            .unwrap();
        let out = edit::draft(&drum, &[wall], &Frame::WORLD, -angle).unwrap();
        assert!(check::check(&out).is_empty());
        let sides = springrep::pick::faces_named(&out, "drum.wall");
        assert_eq!(sides.len(), 2);
        for &id in &sides {
            let Surface::Nurbs(surface) = &out.face(id).surface else {
                panic!("expected ruled spline")
            };
            // Leave room for different knots but rule out a uniformly fine wall.
            assert!(surface.control_points().len() < 1000);
        }
        // Sample by normal direction, independently of the spline parameter.
        // The support point of an ellipse is the gradient of hypot(a nx, b ny).
        let d = h * angle.tan();
        for i in 0..127 {
            let (s, c) = (2. * PI * i as f64 / 127.).sin_cos();
            let p = Vec3::new(a * a * c, b * b * s, 0.) / (a * c).hypot(b * s)
                + Vec3::new(d * c, d * s, h);
            assert!(
                sides.iter().any(|&id| {
                    let surface = &out.face(id).surface;
                    let uv = surface.project(p);
                    surface.eval(uv.x, uv.y).dist(p) < springrep::tol::LINEAR
                }),
                "missing support point {p:?}"
            );
        }
        let want = h * (PI * a * b + perimeter(a, b) * d / 2. + PI * d * d / 3.);
        assert!((measure::volume(&out) - want).abs() < 1e-8 * want);
    }
}

#[test]
fn a_flat_elliptic_cylinder_grown_past_its_ellipses_bend_has_pipe_rims() {
    // The ellipse x²/100 + y²/4 ≤ 1, drawn as two halves, extruded from z = 0 to 10 and unified, so
    // its side and each rim are one face and one edge; its least radius of curvature is b²/a = 0.4.
    let (a, b, h, d) = (10.0f64, 2.0f64, 10.0f64, 1.0f64);
    let half = |start: f64| Segment::Ellipse {
        center: Vec2::ZERO,
        rotation: 0.0,
        major: a,
        minor: b,
        start,
        sweep: PI,
    };
    let outline = Profile {
        loops: vec![ProfileLoop {
            segments: vec![
                NamedSegment::new(half(0.0), "side"),
                NamedSegment::new(half(PI), "side"),
            ],
        }],
    };
    let at = Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap();
    let drum = unify(&extrude(&outline, &at, h, "drum").unwrap()).unwrap();
    let grown = edit::offset(&drum, d, "grown").unwrap();
    let issues = check::check(&grown);
    assert!(issues.is_empty(), "{issues:?}");
    // The rims are rounded by the pipes about the rims' ellipses: B-spline surfaces exact round
    // the pipe and fitted along it to a tenth of the tolerance, each circle a whole turn over
    // `v` in [0, 1] from half a turn behind the round's middle. The round's own quarter turn, `v`
    // in [3/8, 5/8], lies on the outside of the rim's bend, where a point's nearest on the rim is
    // the one it stands off: its points, on a grid, are within the fit of the pipe, measured
    // exactly, by their distance from the rim's nearest point less the distance grown. (Inside
    // the bend, past its least radius of curvature, the whole pipe folds through itself.)
    let mut pipes = 0;
    for f in grown.face_ids() {
        let Surface::Nurbs(s) = &grown.face(f).surface else {
            continue;
        };
        let ((u0, u1), (v0, v1)) = s.domain();
        // The side, the ellipse's offset fitted and extruded, is a B-spline surface too: the
        // rims' rounds are the faces past the drum's top and bottom.
        let z = s.eval(0.5 * (u0 + u1), 0.5 * (v0 + v1)).z;
        if (0.0..=h).contains(&z) {
            continue;
        }
        let mut worst = 0.0f64;
        for i in 0..=64 {
            for j in 0..=32 {
                let v = v0 + (v1 - v0) * (0.375 + 0.25 * j as f64 / 32.0);
                let p = s.eval(u0 + (u1 - u0) * i as f64 / 64.0, v);
                let rim = if p.z < 0.5 * h { 0.0 } else { h };
                let ellipse = Curve::Ellipse(Ellipse {
                    frame: Frame::new(Vec3::new(0.0, 0.0, rim), Vec3::Z, Vec3::X).unwrap(),
                    major: a,
                    minor: b,
                });
                let t = ellipse.project(p, 0.0, 2.0 * PI);
                worst = worst.max((p.dist(ellipse.eval(t)) - d).abs());
            }
        }
        assert!(worst <= 1e-8, "a rim strays {worst} from its pipe");
        pipes += 1;
    }
    assert!(pipes >= 2, "{pipes} pipe faces");

    let p = perimeter(a, b);
    let s = 2.0 * PI * a * b + p * h;
    let m = PI * h + PI * p / 2.0;
    let volume = PI * a * b * h + s * d + m * d * d + 4.0 * PI * d * d * d / 3.0;
    let area = s + 2.0 * m * d + 4.0 * PI * d * d;
    let (v, ar) = (measure::volume(&grown), measure::area(&grown));
    // The side is the ellipse's offset curve fitted to a tenth of the tolerance and extruded, and
    // the rims' edges the contacts fitted to the tolerance, so the measures are within about a
    // part in 10⁹.
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "volume {v} vs {volume}"
    );
    assert!((ar - area).abs() <= 1e-9 * area, "area {ar} vs {area}");
}

#[test]
fn an_elliptic_cylinder_grown_within_its_bend_has_steiners_measures_drawn_either_way() {
    // The ellipse x²/25 + y²/9 ≤ 1, drawn as two halves and extruded 10, grown by 1, below its least
    // radius of curvature b²/a = 1.8, so its whole rim tube is regular: as drawn, its side two faces
    // and each rim two edges that run on into each other tangentially, and unified, one of each.
    let (a, b, h, d) = (5.0f64, 3.0f64, 10.0f64, 1.0f64);
    let half = |start: f64| Segment::Ellipse {
        center: Vec2::ZERO,
        rotation: 0.0,
        major: a,
        minor: b,
        start,
        sweep: PI,
    };
    let outline = Profile {
        loops: vec![ProfileLoop {
            segments: vec![
                NamedSegment::new(half(0.0), "side"),
                NamedSegment::new(half(PI), "side"),
            ],
        }],
    };
    let at = Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap();
    let drawn = extrude(&outline, &at, h, "drum").unwrap();
    let p = perimeter(a, b);
    let s = 2.0 * PI * a * b + p * h;
    let m = PI * h + PI * p / 2.0;
    let volume = PI * a * b * h + s * d + m * d * d + 4.0 * PI * d * d * d / 3.0;
    let area = s + 2.0 * m * d + 4.0 * PI * d * d;
    for drum in [drawn.clone(), unify(&drawn).unwrap()] {
        let grown = edit::offset(&drum, d, "grown").unwrap();
        let issues = check::check(&grown);
        assert!(issues.is_empty(), "{issues:?}");
        let (v, ar) = (measure::volume(&grown), measure::area(&grown));
        assert!(
            (v - volume).abs() <= 1e-9 * volume,
            "volume {v} vs {volume}"
        );
        assert!((ar - area).abs() <= 1e-9 * area, "area {ar} vs {area}");
    }
}
