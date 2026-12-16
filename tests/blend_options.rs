use springrep::{
    Error, Result,
    blend::*,
    boolean::{difference, split, union},
    codec,
    math::{Frame, Vec2, Vec3},
    measure, primitive,
    profile::{NamedSegment, Profile},
    sweep::extrude,
    tol,
    topo::Brep,
};
use std::f64::consts::{FRAC_PI_4, PI};

fn block() -> Brep {
    primitive::block(&Frame::WORLD, Vec3::new(10., 10., 10.), "b").unwrap()
}

const PAIR: EdgeName<'static> = EdgeName {
    a: "b.end",
    b: "b.v_min",
    exact: false,
};

fn same(got: Result<Brep>, old: Result<Brep>) {
    assert_eq!(
        codec::to_bytes(&[got.unwrap()]),
        codec::to_bytes(&[old.unwrap()])
    );
}

#[test]
fn defaults_give_the_closed_volumes_and_the_shaped_builders_solids() {
    let b = block();
    let names = Edges::Names(&[PAIR]);
    let at = |p| measure::edge_at(&b, p).unwrap().0;
    let e = at(Vec3::new(5., 0., 10.));
    let r = Radius::Constant(1.);
    let d = ChamferSize::Distance(1.);
    let ids = Edges::Ids(&[e]);
    let first = measure::face_at(&b, Vec3::new(5., 5., 10.)).unwrap().0;
    let on = Edges::OnFace(&[e], first);
    let round = |edges, r| fillet_with(&b, edges, r, &FilletOptions::default(), "f");
    let bevel = |edges, size| chamfer_with(&b, edges, size, &ChamferOptions::default(), "f");
    // The section removed over length 10 is a unit square less a quarter disc,
    // or a right triangle with unit legs.
    for edges in [names, ids] {
        let volume = measure::volume(&round(edges, r).unwrap());
        assert!((volume - (1000. - 10. * (1. - FRAC_PI_4))).abs() < 1e-9);
        let volume = measure::volume(&bevel(edges, d).unwrap());
        assert!((volume - 995.).abs() < 1e-9);
        same(
            round(edges, variable()),
            fillet_variable(&b, e, Vec3::ZERO, 1., 2., "f"),
        );
    }
    same(
        bevel(names, ChamferSize::Two(1., 2.)),
        chamfer_two_named(&b, &[PAIR], 1., 2., "f"),
    );
    same(
        bevel(on, ChamferSize::Two(1., 2.)),
        chamfer_two_edges(&b, e, first, 1., 2., "f"),
    );
    let angled = ChamferSize::DistanceAngle {
        distance: 1.,
        angle: 0.5,
    };
    for edges in [on, names] {
        same(
            bevel(edges, angled),
            chamfer_distance_angle(&b, e, first, 1., 0.5, "f"),
        );
    }
    let corner = [e, at(Vec3::new(0., 5., 10.)), at(Vec3::new(0., 0., 5.))];
    let by_name = [
        ("b.end", "b.v_min"),
        ("b.end", "b.u_min"),
        ("b.v_min", "b.u_min"),
    ]
    .map(|(a, b)| EdgeName { a, b, exact: false });
    for edges in [Edges::Ids(&corner), Edges::Names(&by_name)] {
        same(
            round(edges, Radius::PerEdge(&[1., 2., 3.])),
            fillet_radii(&b, &[(e, 1.), (corner[1], 2.), (corner[2], 3.)], "f"),
        );
        same(
            round(
                edges,
                Radius::Setback {
                    radius: 1.,
                    setbacks: &[3.; 3],
                },
            ),
            fillet_setback(&b, &corner, 1., 3., "f"),
        );
    }
}

#[test]
fn a_zero_chain_angle_stops_at_a_one_degree_kink() {
    // The straight rim runs into a circular one whose tangent turns inward by 1°.
    let kink = 1.0_f64.to_radians();
    let joint = Vec2::new(kink.sin(), -kink.cos()) * 10.;
    let start = Vec2::new(-20., joint.y);
    let back = Vec2::new(-20., 0.);
    let plate = Profile::outline(vec![
        NamedSegment::line(start, joint, "v_min"),
        NamedSegment::arc(Vec2::ZERO, 10., kink - PI / 2., PI / 2. - kink, "arc"),
        NamedSegment::line(Vec2::new(10., 0.), back, "back"),
        NamedSegment::line(back, start, "left"),
    ]);
    let b = extrude(&plate, &Frame::WORLD, 10., "b").unwrap();
    let first = [-10., 0.1].map(|x| Vec3::new(x, joint.y, 10.));
    let next = Vec3::new(6., -8., 10.);
    let e = measure::edge_at(&b, first[0]).unwrap().0;
    let top = measure::face_at(&b, Vec3::new(0., -2., 10.)).unwrap().0;
    let (names, ids) = (Edges::Names(&[PAIR]), Edges::Ids(&[e]));
    let on = Edges::OnFace(&[e], top);
    let d = ChamferSize::Distance(0.1);
    let two = ChamferSize::Two(0.1, 0.08);
    let angled = ChamferSize::DistanceAngle {
        distance: 0.1,
        angle: FRAC_PI_4,
    };
    for angle in [PI / 36., 0.] {
        let f = FilletOptions::default().chain_angle(angle);
        let c = ChamferOptions::default().chain_angle(angle);
        let round = |edges| fillet_with(&b, edges, Radius::Constant(0.1), &f, "f");
        let bevel = |edges, size| chamfer_with(&b, edges, size, &c, "c");
        for out in [
            round(names),
            round(ids),
            bevel(names, d),
            bevel(ids, d),
            bevel(names, two),
            bevel(on, two),
            bevel(on, angled),
        ] {
            let out = out.unwrap();
            let remains = |p| measure::edge_at(&out, p).unwrap().1 <= tol::LINEAR;
            assert!(!first.into_iter().any(remains));
            assert_eq!(remains(next), angle == 0.);
        }
    }
}

#[test]
fn a_chain_resumed_after_a_cut_still_stops_at_a_kink() {
    // The upright's bevel takes the whole 0.2 picked beside the lug. Its chain continues
    // straight to x = 0, then turns by about 4.6°.
    let p = Vec2::new;
    let rim = [
        p(-8., 0.),
        p(10., 0.),
        p(10., 9.2),
        p(0., 10.),
        p(-3.8, 10.),
        p(-4., 10.),
        p(-4., 14.),
        p(-8., 14.),
    ];
    let b = extrude(&Profile::polygon(&rim, &["wall"]), &Frame::WORLD, 10., "b").unwrap();
    let ids = [(-3.9, 10.), (-4., 5.)]
        .map(|(x, z)| measure::edge_at(&b, Vec3::new(x, 10., z)).unwrap().0);
    let zero = ChamferOptions::default().chain_angle(0.);
    let out = chamfer_with(&b, Edges::Ids(&ids), ChamferSize::Distance(0.2), &zero, "c").unwrap();
    let sharp = |x, y| measure::edge_at(&out, Vec3::new(x, y, 10.)).unwrap().1 <= tol::LINEAR;
    assert!(!sharp(-2., 10.));
    assert!(sharp(5., 9.6));
}

#[test]
fn a_rim_past_a_kink_takes_only_the_index_that_reaches_it() {
    // A notch parts the front rim, so both picks lie between the same two faces. The second runs
    // on past an 8° turn.
    let rim = [(-10., 0.), (10., 0.), (20., 1.4), (20., 20.), (-10., 20.)];
    let rim = rim.map(|(x, y)| Vec2::new(x, y));
    let b = extrude(&Profile::polygon(&rim, &["wall"]), &Frame::WORLD, 10., "b").unwrap();
    let notch = Frame::WORLD.translated(Vec3::new(-1., -1., 7.));
    let notch = primitive::block(&notch, Vec3::new(2., 4., 5.), "n").unwrap();
    let b = difference(&b, &notch).unwrap();
    let ids = [-5., 5.].map(|x| measure::edge_at(&b, Vec3::new(x, 0., 10.)).unwrap().0);
    let wide = ChamferOptions::default().chain_angle(PI / 18.);
    let out = chamfer_with(&b, Edges::Ids(&ids), ChamferSize::Distance(0.2), &wide, "c").unwrap();
    let past = measure::face_at(&out, Vec3::new(15., 0.8, 9.9)).unwrap().0;
    let names: Vec<_> = out.face(past).names.iter().map(|n| n.to_string()).collect();
    assert_eq!(names, ["c.bevel_1"]);
}

#[test]
fn a_zero_chain_angle_keeps_a_tangent_chain() {
    // Turned, so that rounding leaves the tangent joint's angle a little off zero.
    let turned = Frame::from_axis(Vec3::ZERO, Vec3::new(1., 2., 3.)).unwrap();
    let b = primitive::block(&turned, Vec3::new(10., 10., 10.), "b").unwrap();
    let b = fillet(&b, &[("b.v_min", "b.u_min")], 3., "join").unwrap();
    let zero = FilletOptions::default().chain_angle(0.);
    let (names, r) = (Edges::Names(&[PAIR]), Radius::Constant(1.));
    same(
        fillet_with(&b, names, r, &zero, "f"),
        fillet_named(&b, &[PAIR], 1., "f"),
    );
}

#[test]
fn sections_match_their_builders_to_the_bit() {
    let b = block();
    let ids = &[measure::edge_at(&b, Vec3::new(5., 0., 10.)).unwrap().0];
    for edges in [Edges::Names(&[PAIR]), Edges::Ids(ids)] {
        let round = |section| {
            let options = FilletOptions::default().section(section);
            fillet_with(&b, edges, Radius::Constant(1.), &options, "f")
        };
        same(
            round(FilletSection::Conic {
                rho: 0.4,
                measure: Measure::Straight,
            }),
            fillet_conic(&b, ids, 1., 0.4, "f"),
        );
        same(
            round(FilletSection::CurvatureContinuous { center: 0.9 }),
            fillet_g2(&b, ids, 1., 0.9, "f"),
        );
        let ctrl = vec![Vec2::new(1., 0.), Vec2::ZERO, Vec2::new(0., 1.)];
        let weights = vec![1., 0.8, 1.];
        same(
            round(FilletSection::Given {
                ctrl: ctrl.clone(),
                weights: weights.clone(),
            }),
            fillet_section(&b, ids, 1., &ctrl, &weights, "f"),
        );
    }
}

fn variable() -> Radius<'static> {
    Radius::Variable {
        from: Vec3::ZERO,
        r_from: 1.,
        r_to: 2.,
    }
}

#[test]
fn a_posts_foot_is_mitered_unless_a_swept_corner_is_requested() {
    let post = primitive::block(
        &Frame::WORLD.translated(Vec3::new(3., 3., 9.)),
        Vec3::new(4., 4., 6.),
        "post",
    )
    .unwrap();
    let b = union(&block(), &post).unwrap();
    let names = ["u_min", "u_max", "v_min", "v_max"].map(|s| format!("post.{s}"));
    let pairs = names.each_ref().map(|a| EdgeName {
        a,
        b: "b.end",
        exact: true,
    });
    let ids = [(3., 5.), (7., 5.), (5., 3.), (5., 7.)]
        .map(|(x, y)| measure::edge_at(&b, Vec3::new(x, y, 10.)).unwrap().0);
    // At height z above the plate the fill is w = 1 - √(1 - (1 - z)²) wide.
    // Four strips of length 4 and four squares of side w, or four quarter discs
    // where the ball swings. The integrals of w and w² from 0 to 1 are below.
    let strips = 16. * (1. - FRAC_PI_4);
    let square = 5. / 3. - PI / 2.;
    let base = 1000. + 4. * 4. * 5.;
    // Two passes by opposite walls and one pass around the post give the same miter.
    let first = fillet_named(&b, &pairs[..2], 1., "first").unwrap();
    let split = fillet_named(&first, &pairs[2..], 1., "second").unwrap();
    assert!(springrep::check::check(&split).is_empty());
    let area = 600. + 16. * 5. - 16. - (36. - 16.) + 4. * (6. * PI / 2. - 2.);
    assert!((measure::volume(&split) - (base + strips + 4. * square)).abs() < 1e-9);
    assert!((measure::area(&split) - area).abs() < 1e-9);
    for edges in [Edges::Names(&pairs), Edges::Ids(&ids)] {
        // A unit bevel has w = 1-z. Its area is the integral of the perimeter
        // 16 + 8w along the diagonal, and it covers the same strips as the round.
        let bevel = |options: ChamferOptions| {
            chamfer_with(&b, edges, ChamferSize::Distance(1.), &options, "bevel")
        };
        let opts = ChamferOptions::default();
        assert_eq!(opts.corner_same, CornerSame::Miter);
        let cut = bevel(opts.clone()).unwrap();
        assert!(springrep::check::check(&cut).is_empty());
        assert!((measure::volume(&cut) - (base + 8. + 4. / 3.)).abs() < 1e-9);
        assert!((measure::area(&cut) - (680. - 36. + 20. * 2f64.sqrt())).abs() < 1e-9);
        unsupported(bevel(opts.corner_other(CornerOther::Sweep)), "corner_other");
        for rim in [RimOther::Ride, RimOther::Extend] {
            let opts = FilletOptions::default().rim_other(rim);
            let round = |opts: &FilletOptions| {
                fillet_with(&b, edges, Radius::Constant(1.), opts, "root").unwrap()
            };
            let swung = round(&opts.clone().corner_other(CornerOther::Sweep));
            assert!((measure::volume(&swung) - (base + strips + PI * square)).abs() < 1e-9);
            let mitered = round(&opts);
            assert!(springrep::check::check(&mitered).is_empty());
            assert!((measure::volume(&mitered) - (base + strips + 4. * square)).abs() < 1e-9);
            // Each cylindrical patch has length 4 + 2w along its quarter arc.
            // Remove the covered strips on the post and the plate's square frame.
            assert!((measure::area(&mitered) - area).abs() < 1e-9);
        }
    }
}

fn unsupported(got: Result<Brep>, setting: &str) {
    assert!(
        matches!(&got, Err(Error::Unsupported(s)) if s.contains(setting)),
        "{setting}: {got:?}"
    );
}

#[test]
fn unbuilt_settings_are_named() {
    let b = block();
    let edges = Edges::Names(&[PAIR]);
    let f = FilletOptions::default;
    let r = Radius::Constant(1.);
    let ask = |edges, radius, options: &FilletOptions| fillet_with(&b, edges, radius, options, "f");
    for (name, options) in [
        ("rim_other", f().rim_other(RimOther::Shrink)),
        ("rim_same", f().rim_same(RimSame::Shrink)),
        ("onto_same", f().onto_same(OntoSame::Roll)),
        ("order", f().order(Order::OddLast)),
        ("end", f().end(FilletEnd::Blend)),
        ("keep", f().keep(vec![Vec3::new(5., 5., 0.)])),
    ] {
        unsupported(ask(edges, r, &options), name);
    }
    let e = measure::edge_at(&b, Vec3::new(5., 0., 10.)).unwrap().0;
    let ids = Edges::Ids(&[e]);
    let conic = |measure| f().section(FilletSection::Conic { rho: 0.5, measure });
    let section = conic(Measure::Straight);
    unsupported(
        ask(ids, variable(), &f().corner_other(CornerOther::Sweep)),
        "corner_other",
    );
    unsupported(
        ask(ids, r, &section.clone().corner_other(CornerOther::Sweep)),
        "corner_other",
    );
    unsupported(ask(ids, variable(), &section), "section");
    unsupported(ask(ids, r, &section.clone().chain_angle(0.)), "chain_angle");
    unsupported(ask(ids, r, &section.clone().end(FilletEnd::Blend)), "end");
    unsupported(
        ask(ids, r, &section.clone().fallback(Fallback::Refuse)),
        "fallback",
    );
    // A setback along a face is the straight one between planes.
    same(
        ask(ids, r, &conic(Measure::AlongFace)),
        ask(ids, r, &conic(Measure::Straight)),
    );
    for radius in [variable(), Radius::PerEdge(&[1.])] {
        unsupported(ask(ids, radius, &f().chain_angle(0.)), "chain_angle");
    }
    // A law has nothing to run between where the radius is one, and no rim is in reach here for
    // a ball to fail to ride.
    for options in [f().law(Law::Cubic), f().fallback(Fallback::Refuse)] {
        for radius in [r, Radius::PerEdge(&[1.])] {
            same(ask(ids, radius, &options), ask(ids, radius, &f()));
        }
    }
    same(
        ask(ids, variable(), &f().fallback(Fallback::Refuse)),
        ask(ids, variable(), &f()),
    );
    let cubic = ask(ids, variable(), &f().law(Law::Cubic)).unwrap();
    let linear = ask(ids, variable(), &f()).unwrap();
    assert!(measure::volume(&cubic) < measure::volume(&linear) - 1e-3);
    // A face run on past its rim changes nothing where no rim is in reach.
    let extend = f().rim_other(RimOther::Extend);
    for radius in [r, variable(), Radius::PerEdge(&[1.])] {
        same(ask(ids, radius, &extend), ask(ids, radius, &f()));
    }
    let section = conic(Measure::Straight);
    same(
        ask(ids, r, &section.clone().rim_other(RimOther::Extend)),
        ask(ids, r, &section),
    );
    // One chamfer meets no other at a corner, and lies between planes.
    let c = ChamferOptions::default;
    let bevel =
        |options: &ChamferOptions| chamfer_with(&b, edges, ChamferSize::Distance(1.), options, "f");
    unsupported(bevel(&c().corner_other(CornerOther::Sweep)), "corner_other");
    for options in [
        c().corner(Corner::Flat),
        c().corner(Corner::Point),
        c().measure(Measure::AlongFace),
    ] {
        same(bevel(&options), bevel(&c()));
    }
}

#[test]
fn invalid_inputs_take_precedence() {
    let b = block();
    let edges = Edges::Names(&[PAIR]);
    let at = |p| measure::edge_at(&b, p).unwrap().0;
    let e = at(Vec3::new(5., 0., 10.));
    let other = at(Vec3::new(0., 5., 10.));
    let first = measure::face_at(&b, Vec3::new(5., 5., 10.)).unwrap().0;
    let wrong = measure::face_at(&b, Vec3::new(5., 5., 0.)).unwrap().0;
    let ids = Edges::Ids(&[e]);
    let two = Edges::Ids(&[e, other]);
    let corner = Edges::Ids(&[e, other, at(Vec3::new(0., 0., 5.))]);
    let apart = Edges::Ids(&[e, other, at(Vec3::new(10., 10., 5.))]);
    let on = Edges::OnFace(&[e], first);
    let missing = Edges::Names(&[EdgeName {
        b: "missing",
        ..PAIR
    }]);
    let f = || FilletOptions::default().rim_same(RimSame::Shrink);
    let c = ChamferOptions::default().corner(Corner::Flat);
    let invalid = |got| assert!(matches!(got, Err(Error::InvalidInput(_))), "{got:?}");
    for angle in [-0.1, 0.2, f64::NAN] {
        invalid(fillet_with(
            &b,
            edges,
            Radius::Constant(1.),
            &f().chain_angle(angle),
            "f",
        ));
        invalid(chamfer_with(
            &b,
            edges,
            ChamferSize::Distance(1.),
            &c.clone().chain_angle(angle),
            "c",
        ));
    }
    let r = Radius::Constant(1.);
    let conic = FilletSection::Conic {
        rho: 2.,
        measure: Measure::Straight,
    };
    let setback = |setbacks| Radius::Setback {
        radius: 1.,
        setbacks,
    };
    for (selection, size, settings) in [
        (on, r, f()),
        (missing, r, f()),
        (two, variable(), f()),
        (Edges::Ids(&[]), variable(), f()),
        (ids, Radius::PerEdge(&[1., 2.]), f()),
        (two, setback(&[3.]), f()),
        (Edges::Ids(&[]), setback(&[]), f()),
        (ids, Radius::Constant(f64::NAN), f()),
        (
            ids,
            Radius::Variable {
                from: Vec3::ZERO,
                r_from: 1.,
                r_to: 0.,
            },
            f(),
        ),
        (two, Radius::PerEdge(&[1., -1.]), f()),
        (ids, setback(&[1.]), f()),
        (two, Radius::PerEdge(&[11., 1.]), f()),
        (corner, setback(&[3., 3., 10.]), f()),
        (apart, setback(&[3.; 3]), f()),
        (edges, variable(), f().section(conic.clone())),
        (
            edges,
            r,
            f().section(FilletSection::CurvatureContinuous { center: 0. }),
        ),
        (
            ids,
            r,
            f().section(FilletSection::Given {
                ctrl: vec![],
                weights: vec![],
            }),
        ),
        (
            edges,
            r,
            f().section(conic).keep(vec![Vec3::new(5., 5., 10.)]),
        ),
        (ids, r, f().keep(vec![Vec3::new(5., 5., 5.)])),
    ] {
        invalid(fillet_with(&b, selection, size, &settings, "f"));
    }
    use ChamferSize::*;
    let angled = |angle| DistanceAngle {
        distance: 1.,
        angle,
    };
    for (selection, size) in [
        (missing, Distance(1.)),
        (ids, Two(1., 2.)),
        (ids, angled(FRAC_PI_4)),
        (on, Distance(1.)),
        (Edges::OnFace(&[], first), Two(1., 2.)),
        (Edges::OnFace(&[e], wrong), angled(FRAC_PI_4)),
        (edges, Distance(0.)),
        (on, Two(1., f64::INFINITY)),
        (on, angled(PI)),
    ] {
        invalid(chamfer_with(&b, selection, size, &c, "c"));
    }
}

#[test]
fn a_ball_that_cannot_ride_a_rim_is_refused_where_asked() {
    // At midspan the ball's foot on the wall is the centre of the rod's end.
    // It would touch the whole rim at once, with no way to roll along it.
    let axis = Frame::from_axis(Vec3::new(8., 5., 1.), Vec3::X).unwrap();
    let rod = primitive::cylinder(&axis, 0.5, 5., "rod").unwrap();
    let b = springrep::boolean::union(&block(), &rod).unwrap();
    let e = measure::edge_at(&b, Vec3::new(10., 5., 0.)).unwrap().0;
    let ask = |r, fallback| {
        let options = FilletOptions::default().fallback(fallback);
        fillet_with(&b, Edges::Ids(&[e]), Radius::Constant(r), &options, "f")
    };
    let refused = ask(1., Fallback::Refuse);
    assert!(
        matches!(refused, Err(Error::InvalidInput(_))),
        "{refused:?}"
    );
    assert!(ask(1., Fallback::Cut).is_ok());
    // A ball of 0.6 rides the foot, which is refused under neither.
    same(ask(0.6, Fallback::Refuse), ask(0.6, Fallback::Cut));
}

#[test]
fn a_variable_radius_follows_the_chain_of_one_named_edge() {
    // Rounding the upright joins two sides of the top rim with a tangent arc.
    let b = fillet(&block(), &[("b.v_min", "b.u_min")], 3., "join").unwrap();
    let e = measure::edge_at(&b, Vec3::new(5., 0., 10.)).unwrap().0;
    same(
        fillet_with(
            &b,
            Edges::Names(&[PAIR]),
            variable(),
            &FilletOptions::default(),
            "f",
        ),
        fillet_variable(&b, e, Vec3::ZERO, 1., 2., "f"),
    );
}

#[test]
fn a_closed_rim_needs_equal_radii_whatever_its_law() {
    let b = primitive::cylinder(&Frame::WORLD, 5., 10., "b").unwrap();
    let pair = EdgeName {
        b: "b.side",
        ..PAIR
    };
    let edges = Edges::Names(&[pair]);
    let law = FilletOptions::default().law(Law::Cubic);
    let got = fillet_with(&b, edges, variable(), &law, "f");
    assert!(matches!(got, Err(Error::InvalidInput(_))), "{got:?}");
    let e = measure::edge_at(&b, Vec3::new(5., 0., 10.)).unwrap().0;
    let equal = Radius::Variable {
        from: Vec3::ZERO,
        r_from: 1.,
        r_to: 1.,
    };
    same(
        fillet_with(&b, edges, equal, &FilletOptions::default(), "f"),
        fillet_edges(&b, &[e], 1., "f"),
    );
}

#[test]
fn a_chain_is_judged_at_the_angle_asked_for() {
    // The front rim turns by 7° into the next, past the default chain angle and within 10°.
    let (sin, cos) = 7f64.to_radians().sin_cos();
    let points = [(0., 0.), (10., 0.), (10. + 10. * cos, 10. * sin), (0., 20.)];
    let outline = Profile::polygon(
        &points.map(|(x, y)| Vec2::new(x, y)),
        &["front", "next", "back", "left"],
    );
    let b = extrude(&outline, &Frame::WORLD, 10., "b").unwrap();
    let e = measure::edge_at(&b, Vec3::new(5., 0., 10.)).unwrap().0;
    let on_next = Vec3::new(10. + 5. * cos, 5. * sin, 5.);
    let next = measure::face_at(&b, on_next).unwrap().0;
    let ask = |options| {
        let size = ChamferSize::Two(1., 2.);
        chamfer_with(&b, Edges::OnFace(&[e], next), size, &options, "c")
    };
    let got = ask(ChamferOptions::default());
    assert!(matches!(got, Err(Error::InvalidInput(_))), "{got:?}");
    let wide = ChamferOptions::default().chain_angle(PI / 18.);
    same(ask(wide.clone().corner(Corner::Flat)), ask(wide.clone()));
    let out = ask(wide.clone()).unwrap();
    let rim = Vec3::new(on_next.x, on_next.y, 10.);
    assert!(measure::edge_at(&out, rim).unwrap().1 > tol::LINEAR);

    let bottom = measure::edge_at(&b, Vec3::new(on_next.x, on_next.y, 0.))
        .unwrap()
        .0;
    let both = Edges::OnFace(&[bottom, e], next);
    let batch = |options| chamfer_with(&b, both, ChamferSize::Two(1., 2.), &options, "c");
    let along = ChamferOptions::default().measure(Measure::AlongFace);
    assert!(matches!(batch(along.clone()), Err(Error::InvalidInput(_))));
    same(batch(along.chain_angle(PI / 18.)), batch(wide.clone()));
    let out = batch(wide).unwrap();
    for z in [1., 9.] {
        assert!(measure::edge_at(&out, Vec3::new(5., 0., z)).unwrap().1 <= tol::LINEAR);
    }
}

fn check_bevels(out: &Brep, volume: f64, count: usize) {
    assert!((measure::volume(out) - volume).abs() < 1e-9 * volume);
    let names = out.name_counts();
    for i in 0..count {
        assert_eq!(names.get(&format!("c.bevel_{i}")), Some(&1), "{names:?}");
    }
}

#[test]
fn a_short_diagonal_is_picked_before_either_neighbour_can_take_it() {
    let points = [(0., 0.), (10., 0.), (10., 9.8), (9.8, 10.), (0., 10.)];
    let plan = Profile::polygon(&points.map(|(x, y)| Vec2::new(x, y)), &["side"]);
    let b = extrude(&plan, &Frame::WORLD, 10., "b").unwrap();
    let top = measure::face_at(&b, Vec3::new(5., 5., 10.)).unwrap().0;
    let ids = [(10., 5.), (9.9, 9.9), (5., 10.)]
        .map(|(x, y)| measure::edge_at(&b, Vec3::new(x, y, 10.)).unwrap().0);
    let on = Edges::OnFace(&ids, top);
    let out = chamfer_with(
        &b,
        on,
        ChamferSize::Two(1., 2.),
        &ChamferOptions::default(),
        "c",
    )
    .unwrap();
    // Above the first 8, integrate (10 − i)² less half the square of the clip's leg
    // max(0, 0.2 − (2 − √2)i) as the inset i goes from 0 to 1 in height 2.
    let clip = 0.2_f64.powi(3) / (3. * (2. - 2_f64.sqrt()));
    check_bevels(&out, 8. * 99.98 + 2. * (90. + 1. / 3.) - clip, 3);
}

fn xz(points: &[(f64, f64)], names: &[&str]) -> Brep {
    let points: Vec<_> = points.iter().map(|&(x, z)| Vec2::new(x, z)).collect();
    let frame = Frame::new(Vec3::ZERO, -Vec3::Y, Vec3::X).unwrap();
    extrude(&Profile::polygon(&points, names), &frame, 10., "b").unwrap()
}

const ANGLED: ChamferSize = ChamferSize::DistanceAngle {
    distance: 1.,
    angle: FRAC_PI_4,
};

fn split_wall_roof(rise: f64) -> Brep {
    use springrep::sew::{Piece, Span, sew};

    let section = [(0, 0), (5, 0), (10, 0), (10, 10), (5, 10), (0, 10)];
    let point = |i: usize| {
        let (x, z) = section[i % 6];
        let z = z as f64 + if i % 6 == 3 { rise } else { 0. };
        Vec3::new(x as f64, if i < 6 { 0. } else { 8. }, z)
    };
    let face = |ids: &[usize]| {
        let rim = ids
            .iter()
            .zip(ids.iter().cycle().skip(1))
            .map(|(&i, &j)| Span::line(point(i), point(j)).unwrap())
            .collect();
        Piece::planar(vec![rim], "wall").unwrap()
    };
    let pieces = [
        face(&[0, 1, 4, 5]),
        face(&[1, 2, 3, 4]),
        face(&[11, 10, 9, 8, 6]),
        face(&[0, 6, 8, 2, 1]),
        face(&[2, 8, 9, 3]),
        face(&[3, 9, 10, 4]),
        face(&[4, 10, 11, 5]),
        face(&[5, 11, 6, 0]),
    ];
    sew(&pieces, 0., "b").unwrap()
}

#[test]
fn a_split_wall_sets_the_side_at_any_turn() {
    // The rims turn by 22° and by 4°, within the default chain angle.
    for rise in [2., 0.35] {
        let b = split_wall_roof(rise);
        let rim = measure::edge_at(&b, Vec3::new(2., 0., 10.)).unwrap().0;
        let [left, right] = [2., 8.].map(|x| measure::face_at(&b, Vec3::new(x, 0., 5.)).unwrap().0);
        let d = rise / 4.;
        let angled = ChamferSize::DistanceAngle {
            distance: d,
            angle: FRAC_PI_4,
        };
        for opts in chain_angles() {
            let bevel =
                |face, size| chamfer_with(&b, Edges::OnFace(&[rim], face), size, &opts, "c");
            for size in [ChamferSize::Two(d, d), angled] {
                let out = bevel(right, size).unwrap();
                // At depth s the slope ends the strip at x = 5 − 5s/rise. The integral of
                // (5 − 5s/rise)(d − s) from 0 to d = rise/4 is 5d²/2 − 5d²/24.
                check_bevels(&out, 800. + 20. * rise - 55. / 24. * d * d, 1);
            }
            let two = ChamferSize::Two(d, 2. * d);
            same(bevel(right, two), bevel(left, two));
            same(
                bevel(right, two),
                chamfer_two_edges(&b, rim, right, d, 2. * d, "c"),
            );
            same(
                bevel(right, angled),
                chamfer_distance_angle(&b, rim, right, d, FRAC_PI_4, "c"),
            );
        }
    }
}

fn chain_angles() -> [ChamferOptions; 2] {
    [
        ChamferOptions::default(),
        ChamferOptions::default().chain_angle(0.),
    ]
}

#[test]
fn a_split_wall_needs_one_surface() {
    use springrep::{boolean, profile::Segment};

    let refused = |b: &Brep, rim, wall| {
        let e = measure::edge_at(b, rim).unwrap().0;
        let first = measure::face_at(b, wall).unwrap().0;
        let on = Edges::OnFace(&[e], first);
        for opts in chain_angles() {
            for size in [ChamferSize::Two(1., 2.), ANGLED] {
                let got = chamfer_with(b, on, size, &opts, "c");
                assert!(matches!(got, Err(Error::InvalidInput(_))), "{got:?}");
            }
        }
    };
    for wall in [Vec3::new(5., 10., 5.), Vec3::new(0., 5., 5.)] {
        refused(&block(), Vec3::new(5., 0., 10.), wall);
    }

    let p = Vec2::new;
    let bezier = |ctrl: Vec<Vec2>| Segment::Bezier {
        weights: vec![1.; ctrl.len()],
        ctrl,
    };
    let arc = |y, sweep| NamedSegment::arc(p(15., y), 15. - y, PI / 2., sweep, "arc").segment;
    // y = 0.01x² + c x³ on either side of 0, specified by its far end (x,y).
    let o = Vec2::ZERO;
    let cubic = |x, y| bezier(vec![o, p(x / 3., 0.), p(2. * x / 3., 1. / 3.), p(x, y)]);
    // The two halves of the quartic with poles (0,0), (−8,0), (0,16), (8,0), (0,0).
    let half = |x| bezier(vec![o, p(x, 0.), p(x, 4.), p(x / 2., 6.), p(0., 6.)]);
    for (mut left, right) in [
        (arc(4.95, PI / 2.), arc(5., -PI / 2.)),
        (cubic(-10., 0.85), cubic(10., 2.)),
        (half(-4.), half(4.)),
    ] {
        let (a, b, x) = (left.at(0.5), right.at(0.5), left.start().x);
        let (l, r) = (left.end(), right.end());
        left.reverse();
        let mut sides = vec![
            NamedSegment::new(left, "left"),
            NamedSegment::new(right, "right"),
        ];
        if l != r {
            let (u, v) = (p(r.x, -5.), p(l.x, -5.));
            sides.extend([(r, u), (u, v), (v, l)].map(|(a, b)| NamedSegment::line(a, b, "base")));
        }
        let body = extrude(&Profile::outline(sides), &Frame::WORLD, 10., "b").unwrap();
        // Slope the right roof so the tangent walls' rims are on different chains.
        let (body, _) =
            boolean::split(&body, Vec3::new(x, 0., 10.), Vec3::new(-0.3, 0., -1.)).unwrap();
        refused(&body, Vec3::new(a.x, a.y, 10.), Vec3::new(b.x, b.y, 5.));
    }
}

#[test]
fn four_edges_on_a_sloping_top_have_three_second_distances() {
    let b = xz(
        &[(0., 0.), (20., 0.), (20., 5.), (0., 10.)],
        &["base", "low", "top", "high"],
    );
    let top = measure::face_at(&b, Vec3::new(10., -5., 7.5)).unwrap().0;
    let ids = [
        (10., 0., 7.5),
        (20., -5., 5.),
        (10., -10., 7.5),
        (0., -5., 10.),
    ]
    .map(|(x, y, z)| measure::edge_at(&b, Vec3::new(x, y, z)).unwrap().0);
    let names = ["b.start", "b.low", "b.end", "b.high"].map(|b| EdgeName {
        a: "b.top",
        b,
        exact: true,
    });
    let bevel = |edges: Edges, size| chamfer_with(&b, edges, size, &ChamferOptions::default(), "c");
    for edges in [Edges::OnFace(&ids, top), Edges::Names(&names)] {
        let out = bevel(edges, ANGLED).unwrap();
        // At depth t normal to the top the two long cuts leave width 10 − 2(1 − t)₊.
        // The end cuts take that width times (1 − 5t/4)₊ and (1 − 3t/4)₊.
        // Integrating to 4/5 and 4/3 gives 256/75 and 71/12.
        check_bevels(&out, 1500. - 425_f64.sqrt() - 256. / 75. - 71. / 12., 4);
    }
    for e in ids {
        let on = Edges::OnFace(&[e], top);
        same(
            bevel(on, ANGLED),
            chamfer_distance_angle(&b, e, top, 1., FRAC_PI_4, "c"),
        );
        same(
            bevel(on, ChamferSize::Two(1., 2.)),
            chamfer_two_edges(&b, e, top, 1., 2., "c"),
        );
    }
}

#[test]
fn unequal_reaches_cannot_be_intersected_across_a_concave_edge() {
    let b = xz(
        &[
            (0., 0.),
            (20., 0.),
            (20., 3.),
            (10., 5.),
            (10., 10.),
            (0., 10.),
        ],
        &["wall"],
    );
    let bevel = |b: &Brep, ids: [(f64, f64); 2], first| {
        let ids = ids.map(|(x, z)| measure::edge_at(b, Vec3::new(x, -5., z)).unwrap().0);
        let first = measure::face_at(b, first).unwrap().0;
        let on = Edges::OnFace(&ids, first);
        chamfer_with(b, on, ANGLED, &ChamferOptions::default(), "c")
    };
    // The lower bevel adds 10 × 1.25/2 on the 1 in 5 slope. Intersection loses it.
    let riser = Vec3::new(10., -5., 7.);
    unsupported(bevel(&b, [(10., 5.), (10., 10.)], riser), "concave");
    // Cut alone on a leaning front, each bevel stops at the other's wall. Together they must
    // also take the corner between them.
    let origin = Vec3::new(0., -5., 0.);
    let b = split(&b, origin, Vec3::new(0.1, 1., 0.)).unwrap().1;
    let front = Vec3::new(5., -5.5, 5.);
    unsupported(bevel(&b, [(15., 4.), (10., 7.)], front), "concave");
    // Both bevels are 1 wide on a top only 1.5 wide.
    let b = xz(&[(0., 0.), (1.5, 0.), (1.5, 10.), (0., 9.9)], &["wall"]);
    let top = Vec3::new(0.75, -5., 9.95);
    unsupported(bevel(&b, [(0., 9.9), (1.5, 10.)], top), "overlap");
}

#[test]
fn each_edge_sets_its_own_side_and_its_chains_second_distance() {
    let top_of = |b: &Brep, p| measure::face_at(b, p).unwrap().0;
    let removed = |b: &Brep, points: &[Vec3], first, size| {
        let ids: Vec<_> = points
            .iter()
            .map(|&p| measure::edge_at(b, p).unwrap().0)
            .collect();
        let on = Edges::OnFace(&ids, first);
        let out = chamfer_with(b, on, size, &ChamferOptions::default(), "c").unwrap();
        measure::volume(b) - measure::volume(&out)
    };
    let check = |b: &Brep, points: [Vec3; 2], first, size| {
        let apart = points.map(|p| removed(b, &[p], first, size));
        let both = removed(b, &points, first, size);
        assert!(
            (both - apart[0] - apart[1]).abs() < 1e-9,
            "{both} {apart:?}"
        );
    };
    // The front turns twice by 3° under a top sloping both ways.
    let y = 10. * 3_f64.to_radians().tan();
    let points = [
        (-10., y),
        (0., 0.),
        (10., 0.),
        (20., y),
        (20., 20.),
        (-10., 20.),
    ];
    let plan = Profile::polygon(&points.map(|(x, y)| Vec2::new(x, y)), &["side"]);
    let b = extrude(&plan, &Frame::WORLD, 20., "b").unwrap();
    let b = split(&b, Vec3::Z * 10., Vec3::new(-0.2, -0.2, 1.))
        .unwrap()
        .1;
    let top = top_of(&b, Vec3::new(0., 10., 12.));
    let a = Vec3::new(-5., y / 2., 9. + y / 10.);
    let z = Vec3::new(15., y / 2., 13. + y / 10.);
    check(&b, [a, Vec3::new(0., 20., 14.)], top, ANGLED);
    // Both picks reach the middle piece in one step. Reversing them must keep its bevel.
    let cut = |ends: [Vec3; 2]| removed(&b, &ends, top, ANGLED);
    assert!((cut([a, z]) - cut([z, a])).abs() < 1e-9);

    // From the notch, the top's rim rounds the corner to the left wall on the front's side,
    // and the front's rim runs under the block to the same wall on the top's side.
    let at = |z| Frame::WORLD.translated(Vec3::Z * z);
    let half = |z| primitive::block(&at(z), Vec3::new(30., 10., 5.), "b").unwrap();
    let round = |b: &Brep, pairs: &[(&str, &str)], f| fillet(b, pairs, 2., f).unwrap();
    let b = union(&round(&half(5.), &[("b.v_min", "b.u_min")], "r"), &half(0.)).unwrap();
    let under = [
        ("b.end", "b.u_max"),
        ("b.u_max", "b.start"),
        ("b.start", "b.u_min"),
    ];
    let b = round(&b, &under, "s");
    let notch = at(5.).translated(Vec3::new(13., -1., 0.));
    let notch = primitive::block(&notch, Vec3::new(4., 4., 9.), "n").unwrap();
    let b = difference(&b, &notch).unwrap();
    let ends = [8., 22.].map(|x| Vec3::new(x, 0., 10.));
    let left = top_of(&b, Vec3::new(0., 6., 5.));
    check(&b, ends, left, ChamferSize::Two(0.5, 1.));
}
