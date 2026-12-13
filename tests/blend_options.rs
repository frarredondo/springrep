use springrep::{
    Error, Result,
    blend::*,
    codec,
    math::{Frame, Vec3},
    measure, primitive,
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
fn defaults_keep_the_whole_solid_to_the_bit() {
    let b = block();
    let names = Edges::Names(&[PAIR]);
    let pairs = &[(PAIR.a, PAIR.b)];
    let at = |p| measure::edge_at(&b, p).unwrap().0;
    let e = at(Vec3::new(5., 0., 10.));
    let r = Radius::Constant(1.);
    let d = ChamferSize::Distance(1.);
    let ids = Edges::Ids(&[e]);
    let first = measure::face_at(&b, Vec3::new(5., 5., 10.)).unwrap().0;
    let on = Edges::OnFace(&[e], first);
    let round = |edges, r| fillet_with(&b, edges, r, &FilletOptions::default(), "f");
    let bevel = |edges, size| chamfer_with(&b, edges, size, &ChamferOptions::default(), "f");
    same(round(names, r), fillet(&b, pairs, 1., "f"));
    same(round(ids, r), fillet_edges(&b, &[e], 1., "f"));
    same(bevel(names, d), chamfer(&b, pairs, 1., "f"));
    same(bevel(ids, d), chamfer_edges(&b, &[e], 1., "f"));
    same(
        bevel(names, ChamferSize::Two(1., 2.)),
        chamfer_two_named(&b, &[PAIR], 1., 2., "f"),
    );
    same(
        bevel(on, ChamferSize::Two(1., 2.)),
        chamfer_two_edges(&b, e, first, 1., 2., "f"),
    );
    same(
        bevel(
            on,
            ChamferSize::DistanceAngle {
                distance: 1.,
                angle: FRAC_PI_4,
            },
        ),
        chamfer_distance_angle(&b, e, first, 1., FRAC_PI_4, "f"),
    );
    same(
        round(ids, variable()),
        fillet_variable(&b, e, Vec3::ZERO, 1., 2., "f"),
    );
    let corner = [e, at(Vec3::new(0., 5., 10.)), at(Vec3::new(0., 0., 5.))];
    let edges = Edges::Ids(&corner);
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
    let invalid = |got| assert!(matches!(got, Err(Error::InvalidInput(_))), "{got:?}");
    for angle in [-0.1, 0.2, f64::NAN] {
        let f = FilletOptions::default()
            .rim_same(RimSame::Shrink)
            .chain_angle(angle);
        let c = ChamferOptions::default()
            .corner(Corner::Flat)
            .chain_angle(angle);
        invalid(fillet_with(&b, edges, Radius::Constant(1.), &f, "f"));
        invalid(chamfer_with(&b, edges, ChamferSize::Distance(1.), &c, "f"));
    }
}

#[test]
fn refuse_when_the_ball_cannot_ride_a_rim() {
    // At midspan the ball's foot on the wall is the centre of the rod's end.
    // It would touch the whole rim at once, with no way to roll along it.
    let axis = Frame::from_axis(Vec3::new(8., 5., 1.), Vec3::X).unwrap();
    let rod = primitive::cylinder(&axis, 0.5, 5., "rod").unwrap();
    let b = springrep::boolean::union(&block(), &rod).unwrap();
    let e = measure::edge_at(&b, Vec3::new(10., 5., 0.)).unwrap().0;
    let options = FilletOptions::default().fallback(Fallback::Refuse);
    let ask = |r| fillet_with(&b, Edges::Ids(&[e]), Radius::Constant(r), &options, "f");
    unsupported(ask(0.6), "fallback");
    let got = ask(1.);
    assert!(matches!(got, Err(Error::InvalidInput(_))), "{got:?}");
}
