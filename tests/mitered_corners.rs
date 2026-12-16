//! Constant rounds meeting at a sharp upright. Integrate horizontal slices, independently
//! of the construction of the blend surfaces and the curve where they meet.

use springrep::{
    blend::{
        EdgeName, Edges, FilletOptions, Radius, chamfer, chamfer_edges, fillet, fillet_edges,
        fillet_radii, fillet_with,
    },
    boolean::union,
    check, edit,
    math::{Frame, Vec2, Vec3},
    measure, pick,
    profile::{NamedSegment, Profile},
    sweep::extrude,
    topo::Brep,
};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

fn verify(b: &Brep, volume: f64, area: f64) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{issues:?}");
    for (got, want) in [(measure::volume(b), volume), (measure::area(b), area)] {
        assert!((got - want).abs() < 1e-9 * want, "{got} against {want}");
    }
}

fn defaults(b: &Brep, pairs: &[(&str, &str)], points: &[Vec3], volume: f64, area: f64) {
    let ids: Vec<_> = points
        .iter()
        .map(|&p| {
            let (e, d) = measure::edge_at(b, p).unwrap();
            assert!(d < 1e-9);
            e
        })
        .collect();
    let names: Vec<_> = pairs
        .iter()
        .map(|&(a, b)| EdgeName { a, b, exact: true })
        .collect();
    verify(&fillet(b, pairs, 1., "f").unwrap(), volume, area);
    verify(&fillet_edges(b, &ids, 1., "f").unwrap(), volume, area);
    for edges in [Edges::Names(&names), Edges::Ids(&ids)] {
        let out = fillet_with(
            b,
            edges,
            Radius::Constant(1.),
            &FilletOptions::default(),
            "f",
        )
        .unwrap();
        verify(&out, volume, area);
    }
}

// At distance z from the horizontal face a unit round reaches w = 1 - √(2z - z²).
// Integrals of w and w² for z in [0,1], and of w along the quarter arc.
const STRIP: f64 = 1. - FRAC_PI_4;
const SQUARE: f64 = 5. / 3. - FRAC_PI_2;
const ARC: f64 = FRAC_PI_2 - 1.;

#[test]
fn the_two_inner_walls_of_an_l_keep_a_square_corner() {
    let p = [
        (-10., -10.),
        (10., -10.),
        (10., 0.),
        (2., 0.),
        (2., 10.),
        (-10., 10.),
    ]
    .map(|(x, y)| Vec2::new(x, y));
    let l = Profile::polygon(&p, &["a", "b", "c", "d", "e", "f"]);
    let b = extrude(&l, &Frame::WORLD, 10., "l").unwrap();
    // Remove two strips and their square, two end sections, the top footprint and two
    // wall strips. The two cylinders together run 18 + 2w along the arc.
    let volume = 3200. - 18. * STRIP - SQUARE;
    let area = 1440. - 2. * STRIP - 19. - 18. + 18. * FRAC_PI_2 + 2. * ARC;
    let points = [Vec3::new(6., 0., 10.), Vec3::new(2., 5., 10.)];
    defaults(
        &b,
        &[("l.end", "l.c"), ("l.end", "l.d")],
        &points,
        volume,
        area,
    );
    // Radii a < b: the smaller miter takes the square. The step between the
    // end sections adds (b²-a²) STRIP, leaving a net loss of 2a² STRIP.
    let (a, big) = (0.5_f64, 0.8);
    let volume = 3200. - (8. * a * a + 10. * big * big) * STRIP - a.powi(3) * SQUARE;
    let area =
        1440. + (8. * a + 10. * big) * (FRAC_PI_2 - 2.) + a * a * (2. * ARC - 1. - 2. * STRIP);
    let [i, j] = points.map(|p| measure::edge_at(&b, p).unwrap().0);
    let names = ["l.c", "l.d"].map(|a| EdgeName {
        a,
        b: "l.end",
        exact: true,
    });
    let named = fillet_with(
        &b,
        Edges::Names(&names),
        Radius::PerEdge(&[a, big]),
        &FilletOptions::default(),
        "f",
    )
    .unwrap();
    verify(&named, volume, area);
    verify(
        &fillet_radii(&b, &[(j, big), (i, a)], "f").unwrap(),
        volume,
        area,
    );
}

#[test]
fn the_larger_round_continues_around_a_distant_tangent_arc() {
    // The far corner can be swallowed by both radii, just the larger one,
    // or neither. The only change from two independent cuts is at the L.
    for r in [0.25, 0.6, 0.8, 2.] {
        let line = |[x, y]: [f64; 2], [u, v]: [f64; 2], name| {
            NamedSegment::line(Vec2::new(x, y), Vec2::new(u, v), name)
        };
        let p = Profile::outline(vec![
            line([-10., -10.], [10., -10.], "a"),
            line([10., -10.], [10., 0.], "b"),
            line([10., 0.], [2., 0.], "c"),
            line([2., 0.], [2., 10. - r], "d"),
            NamedSegment::arc(Vec2::new(2. - r, 10. - r), r, 0., FRAC_PI_2, "arc"),
            line([2. - r, 10.], [-10., 10.], "e"),
            line([-10., 10.], [-10., -10.], "f"),
        ]);
        let b = extrude(&p, &Frame::WORLD, 10., "l").unwrap();
        let [i, j] = [Vec3::new(6., 0., 10.), Vec3::new(2., 2., 10.)]
            .map(|p| measure::edge_at(&b, p).unwrap().0);
        let small = fillet_edges(&b, &[i], 0.5, "s").unwrap();
        let big = fillet_edges(&b, &[j], 0.8, "b").unwrap();
        let both = fillet_radii(&b, &[(i, 0.5), (j, 0.8)], "f").unwrap();
        // Replace the two exposed end sections with the step between
        // them, extend both cylinders, and remove the square on the top.
        let volume =
            measure::volume(&small) + measure::volume(&big) - measure::volume(&b) - 0.125 * SQUARE;
        let area = measure::area(&small) + measure::area(&big) - measure::area(&b)
            + 0.25 * (2. * ARC - 1. - 2. * STRIP);
        verify(&both, volume, area);
    }
}

fn on_plate(post: &Brep) -> Brep {
    let plate = extrude(
        &Profile::rect(Vec2::ZERO, 30., 30.),
        &Frame::WORLD,
        -3.,
        "plate",
    )
    .unwrap();
    union(&plate, post).unwrap()
}

#[test]
fn a_short_foot_still_extends_outward_to_the_miter() {
    // The short edge is only half the radius but the miter lies beyond it, not on it.
    let post = extrude(
        &Profile::rect(Vec2::ZERO, 5., 0.5),
        &Frame::WORLD,
        5.,
        "post",
    )
    .unwrap();
    let b = on_plate(&post);
    let volume = 2700. + 5. * 0.5 * 5. + 5.5 * STRIP + SQUARE;
    // Two exposed end sections, two cylinders extended by w, minus the covered
    // plate footprint and the strips on the walls.
    let area = 2160. + 11. * 5. + 2. * STRIP + 5.5 * FRAC_PI_2 + 2. * ARC - 6.5 - 5.5;
    // The bevel adds two triangular ends and a diagonal of length √2
    // along the two edges extended by 1-z. Its corner volume is ∫(1-z)² dz.
    let bevel = springrep::blend::chamfer(
        &b,
        &[("post.u_max", "plate.start"), ("post.v_max", "plate.start")],
        1.,
        "c",
    )
    .unwrap();
    verify(
        &bevel,
        2712.5 + 5.5 / 2. + 1. / 3.,
        2215. + 1. + 6.5 * 2f64.sqrt() - 6.5 - 5.5,
    );
    defaults(
        &b,
        &[("post.u_max", "plate.start"), ("post.v_max", "plate.start")],
        &[Vec3::new(2.5, 0., 0.), Vec3::new(0., 0.25, 0.)],
        volume,
        area,
    );
}

#[test]
fn unequal_sides_of_a_triangle_meet_at_three_different_angles() {
    let p = [(0., 0.), (8., 0.), (0., 6.)].map(|(x, y)| Vec2::new(x, y));
    let tri = Profile::polygon(&p, &["a", "b", "c"]);
    let b = on_plate(&extrude(&tri, &Frame::WORLD, 5., "post").unwrap());
    // A parallel triangle w out has inradius 2 + w, hence area 6(2 + w)² and
    // perimeter 12(2 + w). The three new patches have that perimeter along the arc.
    let volume = 2700. + 24. * 5. + 24. * STRIP + 6. * SQUARE;
    let area = 2160. + 24. * 5. - 30. - 24. + 24. * FRAC_PI_2 + 12. * ARC;
    defaults(
        &b,
        &[
            ("post.a", "plate.start"),
            ("post.b", "plate.start"),
            ("post.c", "plate.start"),
        ],
        &[
            Vec3::new(4., 0., 0.),
            Vec3::new(4., 3., 0.),
            Vec3::new(0., 3., 0.),
        ],
        volume,
        area,
    );
}

#[test]
fn a_drafted_post_meets_the_plate_in_four_mitered_rounds() {
    let post = extrude(
        &Profile::rect(Vec2::ZERO, 8., 8.),
        &Frame::WORLD,
        5.,
        "post",
    )
    .unwrap();
    let walls = ["post.u_min", "post.u_max", "post.v_min", "post.v_max"];
    let faces: Vec<_> = walls
        .iter()
        .flat_map(|name| pick::faces_named(&post, name))
        .collect();
    let slope: f64 = 0.2;
    let post = edit::draft(&post, &faces, &Frame::WORLD, slope.atan()).unwrap();
    let b = on_plate(&post);
    // At z the square's side is 8 - 2 slope z. Up to tangency at h replace it
    // by 8 + 2(c - √(2z - z²)), c the center's distance past the bottom edge.
    let scale = slope.hypot(1.);
    let c = scale - slope;
    let theta = FRAC_PI_2 - slope.atan();
    let h = 1. - theta.cos();
    let side = 8. + 2. * c;
    // ∫√(2z - z²) dz from 0 to h is the circular segment below.
    let segment = (theta - theta.sin() * theta.cos()) / 2.;
    let rounded = side * side * h - 4. * side * segment + 4. * (h * h - h.powi(3) / 3.);
    let top = 8. - 2. * slope * h;
    let frustum = |a: f64, b: f64, z: f64| z * (a * a + a * b + b * b) / 3.;
    let volume = 2700. + rounded + frustum(top, 6., 5. - h);
    // Exposed plate, top, remaining sloped walls and the perimeter along the arc.
    let area = 2160. - side * side
        + 36.
        + 2. * (top + 6.) * (5. - h) * scale
        + 4. * (side * theta - 2. * h);
    defaults(
        &b,
        &walls.map(|s| (s, "plate.start")),
        &[
            Vec3::new(-4., 0., 0.),
            Vec3::new(4., 0., 0.),
            Vec3::new(0., -4., 0.),
            Vec3::new(0., 4., 0.),
        ],
        volume,
        area,
    );
}

#[test]
fn a_cylindrical_wall_meets_a_flat_back_at_right_and_acute_angles() {
    for angle in [0., PI / 6., PI / 4.] {
        circular_segment(angle);
    }
}

fn circular_segment(angle: f64) {
    let (x, h) = (4. * angle.cos(), 4. * angle.sin());
    let profile = Profile::outline(vec![
        NamedSegment::arc(Vec2::ZERO, 4., angle, PI - 2. * angle, "arc"),
        NamedSegment::line(Vec2::new(-x, h), Vec2::new(x, h), "back"),
    ]);
    let b = on_plate(&extrude(&profile, &Frame::WORLD, 5., "post").unwrap());
    let pairs = [("post.arc", "plate.start"), ("post.back", "plate.start")];
    // At z = 1 - cos t the disk of radius 4 + w is clipped at y = h-w,
    // w = 1 - sin t. Integrate its area in z and perimeter along the arc.
    let section = |w: f64| {
        let r = 4. + w;
        let w = w - h;
        let half = FRAC_PI_2 + (w / r).asin();
        let x = (r * r - w * w).sqrt();
        (r * r * half + w * x, 2. * (r * half + x))
    };
    let integral = |f: &dyn Fn(f64) -> f64| {
        let dt = FRAC_PI_2 / 512.;
        (0..512)
            .map(|i| {
                let t = i as f64 * dt;
                dt * (f(t) + 4. * f(t + dt / 2.) + f(t + dt)) / 6.
            })
            .sum::<f64>()
    };
    let volume = 2700. + 4. * section(0.).0 + integral(&|t| section(1. - t.sin()).0 * t.sin());
    let area = 2160. - section(1.).0
        + section(0.).0
        + 4. * section(0.).1
        + integral(&|t| section(1. - t.sin()).1);
    defaults(
        &b,
        &pairs,
        &[Vec3::new(0., 4., 0.), Vec3::new(0., h, 0.)],
        volume,
        area,
    );
}

#[test]
fn a_diagonal_rim_can_clear_the_sweep_but_cut_the_miter() {
    // From (2,2) to x+y=5.6 is 1.6/√2, between 1 and √2.
    let p = [
        (-10., -10.),
        (10., -10.),
        (10., -4.4),
        (-4.4, 10.),
        (-10., 10.),
    ]
    .map(|(x, y)| Vec2::new(x, y));
    let plate = extrude(
        &Profile::polygon(&p, &["a", "b", "c", "d", "e"]),
        &Frame::WORLD,
        -3.,
        "plate",
    )
    .unwrap();
    let post = extrude(
        &Profile::rect(Vec2::ZERO, 4., 4.),
        &Frame::WORLD,
        5.,
        "post",
    )
    .unwrap();
    let b = union(&plate, &post).unwrap();
    assert_only_sweep_fits(&b);
}

#[test]
fn a_hole_can_clear_the_sweep_and_the_tip_but_cut_the_miter() {
    let post = extrude(
        &Profile::rect(Vec2::ZERO, 4., 4.),
        &Frame::WORLD,
        5.,
        "post",
    )
    .unwrap();
    let plate = on_plate(&post);
    // Relative to (2,2), the entire bore lies outside the unit disk.
    // The first two bores lie inside opposite halves of the unit square,
    // the third crosses its side. None contains the tip (3,3).
    let drill = |x, y| {
        let hole = springrep::primitive::cylinder(
            &Frame::WORLD.translated(Vec3::new(x, y, -4.)),
            0.06,
            5.,
            "hole",
        )
        .unwrap();
        springrep::boolean::difference(&plate, &hole).unwrap()
    };
    for (x, y) in [(2.92, 2.64), (2.64, 2.92), (2.98, 2.9)] {
        assert_only_sweep_fits(&drill(x, y));
    }
    // A bore just beyond the square leaves the entire miter intact.
    let b = drill(3.1, 2.85);
    // The bevel covers the same unit square at the plate. At height z
    // the extra square has side 1-z; its two sloping faces gain √2 in area.
    let pairs = [("post.u_max", "plate.start"), ("post.v_max", "plate.start")];
    verify(
        &chamfer(&b, &pairs, 1., "c").unwrap(),
        measure::volume(&b) + 4. + 1. / 3.,
        measure::area(&b) + 1. + 9. * 2_f64.sqrt() - 17.,
    );
    defaults(
        &b,
        &[("post.u_max", "plate.start"), ("post.v_max", "plate.start")],
        &[Vec3::new(2., 0., 0.), Vec3::new(0., 2., 0.)],
        measure::volume(&b) + 8. * STRIP + SQUARE,
        measure::area(&b) + 2. * STRIP + 8. * FRAC_PI_2 + 2. * ARC - 17.,
    );
}

#[test]
fn a_bore_under_the_crossing_of_differently_drafted_walls_is_detected() {
    let post = extrude(
        &Profile::rect(Vec2::ZERO, 4., 4.),
        &Frame::WORLD,
        5.,
        "post",
    )
    .unwrap();
    let face = [*pick::faces_named(&post, "post.u_max").first().unwrap()];
    let slope = 0.2_f64;
    let post = edit::draft(&post, &face, &Frame::WORLD, slope.atan()).unwrap();
    // Only one wall leans. The plate contacts extend to x = 2 + √1.04 - 0.2
    // and y = 3. The bore is wholly inside, clear of both end sections.
    let drill = springrep::primitive::cylinder(
        &Frame::WORLD.translated(Vec3::new(2.7, 2.9, -4.)),
        0.05,
        5.,
        "hole",
    )
    .unwrap();
    let b = springrep::boolean::difference(&on_plate(&post), &drill).unwrap();
    let names = [("post.u_max", "plate.start"), ("post.v_max", "plate.start")];
    let ids =
        [Vec3::new(2., 0., 0.), Vec3::new(0., 2., 0.)].map(|p| measure::edge_at(&b, p).unwrap().0);
    for result in [fillet(&b, &names, 1., "f"), fillet_edges(&b, &ids, 1., "f")] {
        assert!(matches!(result,Err(springrep::Error::Unsupported(why)) if why.contains("rim")));
    }
}

#[test]
fn the_circular_contact_bounds_the_miter_on_a_plate() {
    let profile = Profile::outline(vec![
        NamedSegment::arc(Vec2::ZERO, 4., 0., PI, "arc"),
        NamedSegment::line(Vec2::new(-4., 0.), Vec2::new(4., 0.), "back"),
    ]);
    let b = on_plate(&extrude(&profile, &Frame::WORLD, 5., "post").unwrap());
    // At the right upright the contacts are x²+y²=25 and y=-1.
    // The first bore is enclosed, the second crosses the circle and
    // the third clears it even though its center has x < 5.
    check_bores(
        &b,
        [("post.arc", "plate.start"), ("post.back", "plate.start")],
        [Vec3::new(0., 4., 0.), Vec3::ZERO],
        1.,
        0.05,
        [4.82, 4.97, 4.99].map(|x| Vec3::new(x, -0.83, -4.)),
    );
}

#[test]
fn the_contact_circles_bound_the_miter_on_a_ball() {
    let radius = 41.23_f64;
    let ball = springrep::primitive::sphere(&Frame::WORLD, radius, "ball").unwrap();
    let post = extrude(
        &Profile::rect(Vec2::ZERO, 28.5, 28.5),
        &Frame::WORLD,
        60.,
        "post",
    )
    .unwrap();
    let b = union(&ball, &post).unwrap();
    // The rolling center lies at x or y = 14.25+r on the sphere
    // of radius R+r. Project it radially to get the contact planes.
    let r = 5.92;
    let tip = (14.25 + r) * radius / (radius + r);
    let z = (radius * radius - 14.25_f64.powi(2) - 1.).sqrt();
    check_bores(
        &b,
        [("post.u_max", "ball.skin"), ("post.v_max", "ball.skin")],
        [Vec3::new(14.25, 1., z), Vec3::new(1., 14.25, z)],
        r,
        0.13,
        [tip - 0.3, tip, tip + 0.3].map(|x| Vec3::new(x, tip - 0.3, 25.)),
    );
}

fn check_bores(
    body: &Brep,
    names: [(&str, &str); 2],
    points: [Vec3; 2],
    r: f64,
    bore: f64,
    starts: [Vec3; 3],
) {
    let options = FilletOptions::default().corner_other(springrep::blend::CornerOther::Sweep);
    for (i, start) in starts.into_iter().enumerate() {
        let tool =
            springrep::primitive::cylinder(&Frame::WORLD.translated(start), bore, 30., "hole")
                .unwrap();
        let b = springrep::boolean::difference(body, &tool).unwrap();
        let ids = points.map(|p| measure::edge_at(&b, p).unwrap().0);
        for out in [fillet(&b, &names, r, "f"), fillet_edges(&b, &ids, r, "f")] {
            if i < 2 {
                assert!(
                    matches!(out,Err(springrep::Error::Unsupported(ref why)) if why.contains("rim")),
                    "{start:?}: {:?}",
                    out.err()
                );
            } else {
                assert!(check::check(&out.unwrap()).is_empty());
            }
        }
        let swept = fillet_with(&b, Edges::Ids(&ids), Radius::Constant(r), &options, "f").unwrap();
        assert!(check::check(&swept).is_empty());
    }
}

fn assert_only_sweep_fits(b: &Brep) {
    let names = [("post.u_max", "plate.start"), ("post.v_max", "plate.start")];
    let ids =
        [Vec3::new(2., 0., 0.), Vec3::new(0., 2., 0.)].map(|p| measure::edge_at(b, p).unwrap().0);
    for result in [
        fillet(b, &names, 1., "f"),
        fillet_edges(b, &ids, 1., "f"),
        chamfer(b, &names, 1., "c"),
        chamfer_edges(b, &ids, 1., "c"),
    ] {
        assert!(matches!(result,Err(springrep::Error::Unsupported(why)) if why.contains("rim")));
    }
    let options = FilletOptions::default().corner_other(springrep::blend::CornerOther::Sweep);
    let sweep = fillet_with(b, Edges::Ids(&ids), Radius::Constant(1.), &options, "f").unwrap();
    assert!(check::check(&sweep).is_empty());
    assert!(
        (measure::volume(&sweep) - measure::volume(b) - 8. * STRIP - FRAC_PI_4 * SQUARE).abs()
            < 1e-9
    );
}
