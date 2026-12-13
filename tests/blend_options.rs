use springrep::{
    Error, Result,
    blend::*,
    codec,
    math::{Frame, Vec2, Vec3},
    measure, primitive,
    profile::Profile,
    sweep::extrude,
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

fn variable() -> Radius<'static> {
    Radius::Variable {
        from: Vec3::ZERO,
        r_from: 1.,
        r_to: 2.,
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
    let conic = FilletSection::Conic {
        rho: 0.5,
        measure: Measure::Straight,
    };
    for (name, options) in [
        ("rim_other", f().rim_other(RimOther::Extend)),
        ("rim_same", f().rim_same(RimSame::Shrink)),
        ("fallback", f().fallback(Fallback::Refuse)),
        ("onto_same", f().onto_same(OntoSame::Roll)),
        ("order", f().order(Order::OddLast)),
        ("end", f().end(FilletEnd::Blend)),
        ("keep", f().keep(vec![Vec3::new(5., 5., 0.)])),
        ("chain_angle", f().chain_angle(0.)),
        ("section", f().section(conic.clone())),
        ("chain_angle", f().section(conic).chain_angle(PI / 18.)),
    ] {
        unsupported(
            fillet_with(&b, edges, Radius::Constant(1.), &options, "f"),
            name,
        );
    }
    let e = measure::edge_at(&b, Vec3::new(5., 0., 10.)).unwrap().0;
    let law = f().law(Law::Cubic);
    unsupported(
        fillet_with(&b, Edges::Ids(&[e]), variable(), &law, "f"),
        "law",
    );
    let c = ChamferOptions::default;
    for (name, options) in [
        ("corner", c().corner(Corner::Flat)),
        ("measure", c().measure(Measure::AlongFace)),
        ("chain_angle", c().chain_angle(PI / 18.)),
    ] {
        unsupported(
            chamfer_with(&b, edges, ChamferSize::Distance(1.), &options, "f"),
            name,
        );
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
fn fallback_is_unbuilt_even_where_the_ball_cannot_ride_a_rim() {
    // At midspan the ball's foot on the wall is the centre of the rod's end.
    // It would touch the whole rim at once, with no way to roll along it.
    let axis = Frame::from_axis(Vec3::new(8., 5., 1.), Vec3::X).unwrap();
    let rod = primitive::cylinder(&axis, 0.5, 5., "rod").unwrap();
    let b = springrep::boolean::union(&block(), &rod).unwrap();
    let e = measure::edge_at(&b, Vec3::new(10., 5., 0.)).unwrap().0;
    let options = FilletOptions::default().fallback(Fallback::Refuse);
    let ask = |r| fillet_with(&b, Edges::Ids(&[e]), Radius::Constant(r), &options, "f");
    unsupported(ask(0.6), "fallback");
    unsupported(ask(1.), "fallback");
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
fn a_closed_rim_needs_equal_radii_even_with_an_unbuilt_law() {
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
    unsupported(ask(wide), "chain_angle");
}
