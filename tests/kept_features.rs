//! Rounds made with `keep`: the faces named are taken out, the gap closed by their neighbours
//! run on, the rounds made on that solid, and the feature made again as its own tool. A kept
//! pocket is cut from the rounds, on through a fill that covers its mouth by its walls run on;
//! a kept boss stands on through them, run on down to a round that cuts under it.

use std::f64::consts::{FRAC_PI_4, PI, TAU};

use springrep::{
    Error,
    blend::{
        EdgeName, Edges, FilletOptions, FilletSection, Measure, Radius, fillet_edges, fillet_with,
    },
    boolean::{difference, union},
    check,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::{block, cylinder, sphere},
    profile::{NamedSegment, Profile, Segment},
    sweep::extrude,
    topo::Brep,
};

fn boxed(lo: [f64; 3], hi: [f64; 3], name: &str) -> Brep {
    let corner = Frame::new(Vec3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = Vec3::new(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]);
    block(&corner, size, name).unwrap()
}

/// A plate 20 × 10 × 4.
fn plate() -> Brep {
    boxed([0.0; 3], [20.0, 10.0, 4.0], "plate")
}

/// The plate's top edge along x at y = 0.
const RIM: Point3 = Point3::new(15.0, 0.0, 4.0);

fn edge(b: &Brep, at: Point3) -> springrep::topo::EdgeId {
    let (e, off) = measure::edge_at(b, at).unwrap();
    assert!(off <= 1e-9, "{off} from an edge");
    e
}

fn keeping(points: &[Point3]) -> FilletOptions {
    FilletOptions::default().keep(points.to_vec())
}

fn sound(b: &Brep) {
    let problems = check::check(b);
    assert!(problems.is_empty(), "{:?}", problems.first());
}

/// `∫ f(y)` over the disc of radius `rad` about a point at `y = mid`, by Simpson's rule round
/// each of 400 rings and across them.
fn over_disc(mid: f64, rad: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 400;
    let simpson = |i: usize| match i {
        0 => 1.0,
        i if i == n => 1.0,
        i if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    let mut sum = 0.0;
    for i in 0..=n {
        let rho = rad * i as f64 / n as f64;
        let mut ring = 0.0;
        for j in 0..=n {
            ring += simpson(j) * f(mid + rho * (TAU * j as f64 / n as f64).sin());
        }
        sum += simpson(i) * rho * ring * (TAU / n as f64 / 3.0);
    }
    sum * rad / n as f64 / 3.0
}

/// How far a round of radius `r` stands from the face it leaves, `d` from its edge along that
/// face: the depth it cuts, or the height it fills.
fn round_at(r: f64, d: f64) -> f64 {
    r - (r * r - (r - d) * (r - d)).sqrt()
}

fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "{got:.12} against {want:.12}: off by {:e}",
        got - want
    );
}

#[test]
fn a_round_over_a_kept_hole_is_the_round_with_the_hole_drilled_after() {
    // A hole of radius 0.5 down through the plate, 1 in from its edge, which is rounded 2: the
    // hole's rim lies within the round. The round is the bare plate's, and the hole loses what
    // the round takes above it: at `y` from the edge the round stands
    // `2 − √(4 − (2 − y)²)` under the top.
    let (r, bore) = (2.0, 0.5);
    let down = Frame::from_axis(Point3::new(10.0, 1.0, -1.0), Vec3::Z).unwrap();
    let hole = cylinder(&down, bore, 6.0, "hole").unwrap();
    let body = difference(&plate(), &hole).unwrap();
    let options = keeping(&[Point3::new(10.0 + bore, 1.0, 2.0)]);
    let e = edge(&body, RIM);
    let got = fillet_with(&body, Edges::Ids(&[e]), Radius::Constant(r), &options, "f").unwrap();
    sound(&got);
    let over = over_disc(1.0, bore, |y| r - (r * r - (r - y) * (r - y)).sqrt());
    let want = 800.0 - 20.0 * r * r * (1.0 - FRAC_PI_4) - (4.0 * PI * bore * bore - over);
    close(measure::volume(&got), want);
    // Both halves of the edge the hole does not part are one round.
    let after = difference(
        &fillet_edges(&plate(), &[edge(&plate(), RIM)], r, "f").unwrap(),
        &hole,
    );
    close(measure::volume(&got), measure::volume(&after.unwrap()));
}

#[test]
fn a_kept_boss_stands_on_the_round_cut_under_it() {
    // A post 2 × 2 standing on the plate's top, 1 in from the edge rounded 2: half of its foot
    // lies over the round, which cuts under it. The post's walls run on down to the round, so
    // it gains what the round took under its foot: across its width of 2, the round's depth
    // from 1 to 2 in from the edge, `∫₀¹ (2 − √(4 − u²)) du = 2 − (√3/2 + π/3)`.
    let post = boxed([9.0, 1.0, 4.0], [11.0, 3.0, 8.0], "post");
    let body = union(&plate(), &post).unwrap();
    let sides = [
        Point3::new(10.0, 1.0, 6.0),
        Point3::new(10.0, 3.0, 6.0),
        Point3::new(9.0, 2.0, 6.0),
        Point3::new(11.0, 2.0, 6.0),
        Point3::new(10.0, 2.0, 8.0),
    ];
    let e = edge(&body, RIM);
    let got = fillet_with(
        &body,
        Edges::Ids(&[e]),
        Radius::Constant(2.0),
        &keeping(&sides),
        "f",
    )
    .unwrap();
    sound(&got);
    let under = 2.0 * (2.0 - (3f64.sqrt() / 2.0 + PI / 3.0));
    close(
        measure::volume(&got),
        800.0 - 20.0 * 4.0 * (1.0 - FRAC_PI_4) + 16.0 + under,
    );
    // No gap is left under the post: its front wall runs down to the round.
    let (_, off) =
        measure::face_at(&got, Point3::new(10.0, 1.0, 4.0 - 0.5 * round_at(2.0, 1.0))).unwrap();
    assert!(off <= 1e-9, "{off}");
}

#[test]
fn a_kept_post_stands_on_the_round_cut_under_it() {
    // A round post of radius ½ on the plate's top, its axis 1 in from the edge rounded 2: all
    // of its foot lies over the round. It is the round plus the post, with the post's cylinder
    // from its old foot down to the round's surface.
    let (r, rad) = (2.0, 0.5);
    let up = Frame::from_axis(Point3::new(10.0, 1.0, 4.0), Vec3::Z).unwrap();
    let post = cylinder(&up, rad, 4.0, "post").unwrap();
    let body = union(&plate(), &post).unwrap();
    let faces = [
        Point3::new(10.0 + rad, 1.0, 6.0),
        Point3::new(10.0, 1.0, 8.0),
    ];
    let e = edge(&body, RIM);
    let got = fillet_with(
        &body,
        Edges::Ids(&[e]),
        Radius::Constant(r),
        &keeping(&faces),
        "f",
    )
    .unwrap();
    sound(&got);
    let under = over_disc(1.0, rad, |y| round_at(r, y));
    close(
        measure::volume(&got),
        800.0 - 20.0 * r * r * (1.0 - FRAC_PI_4) + 4.0 * PI * rad * rad + under,
    );
}

/// The plate with a notch 2 wide, 1 deep and 1 down cut through the rim at x from 9 to 11, and
/// a point on each of the notch's faces.
fn notched() -> (Brep, Brep, [Point3; 4]) {
    let notch = boxed([9.0, -1.0, 3.0], [11.0, 1.0, 5.0], "notch");
    let faces = [
        Point3::new(9.0, 0.5, 3.5),
        Point3::new(11.0, 0.5, 3.5),
        Point3::new(10.0, 1.0, 3.5),
        Point3::new(10.0, 0.5, 3.0),
    ];
    (difference(&plate(), &notch).unwrap(), notch, faces)
}

#[test]
fn a_kept_notch_through_the_edge_is_cut_from_the_one_round() {
    // The notch parts the edge in two. Either half, or both, picked by id is the bare plate's
    // whole edge, as the names of its faces pick it; the notch is cut from that round.
    let (body, notch, faces) = notched();
    let bare = fillet_edges(&plate(), &[edge(&plate(), RIM)], 2.0, "f").unwrap();
    let want = measure::volume(&difference(&bare, &notch).unwrap());
    let (left, right) = (edge(&body, Point3::new(4.0, 0.0, 4.0)), edge(&body, RIM));
    let named = [EdgeName {
        a: "plate.end",
        b: "plate.v_min",
        exact: false,
    }];
    for edges in [
        Edges::Ids(&[left]),
        Edges::Ids(&[right]),
        Edges::Ids(&[left, right]),
        Edges::Names(&named),
    ] {
        let got = fillet_with(&body, edges, Radius::Constant(2.0), &keeping(&faces), "f").unwrap();
        sound(&got);
        close(measure::volume(&got), want);
    }
}

#[test]
fn other_sizes_and_sections_keep_a_feature() {
    let (body, notch, faces) = notched();
    let (left, right) = (edge(&body, Point3::new(4.0, 0.0, 4.0)), edge(&body, RIM));
    let whole = edge(&plate(), RIM);
    let varies = Radius::Variable {
        from: Point3::new(0.0, 0.0, 4.0),
        r_from: 1.0,
        r_to: 2.0,
    };
    let conic = FilletSection::Conic {
        rho: 0.5,
        measure: Measure::Straight,
    };
    for (given, radius, bare, section) in [
        (
            Edges::Ids(&[right]),
            varies,
            varies,
            FilletSection::Circular,
        ),
        (
            Edges::Ids(&[left, right]),
            Radius::PerEdge(&[1.5, 1.5]),
            Radius::PerEdge(&[1.5]),
            FilletSection::Circular,
        ),
        (
            Edges::Ids(&[left]),
            Radius::Constant(2.0),
            Radius::Constant(2.0),
            conic,
        ),
    ] {
        let plain = FilletOptions::default().section(section.clone());
        let round = fillet_with(&plate(), Edges::Ids(&[whole]), bare, &plain, "f").unwrap();
        let want = measure::volume(&difference(&round, &notch).unwrap());
        let options = keeping(&faces).section(section);
        let got = fillet_with(&body, given, radius, &options, "f").unwrap();
        sound(&got);
        close(measure::volume(&got), want);
    }
    // Two halves of unlike sizes are one edge of the bare plate, which has one.
    let unlike = fillet_with(
        &body,
        Edges::Ids(&[left, right]),
        Radius::PerEdge(&[1.0, 1.5]),
        &keeping(&faces),
        "f",
    );
    assert!(matches!(unlike, Err(Error::InvalidInput(_))), "{unlike:?}");
}

/// An L: a floor 20 × 10 × 2 with a wall 2 thick and 6 high along its side y = 0, and a point
/// of the wall's foot.
fn ell() -> (Brep, Point3) {
    let body = union(
        &boxed([0.0; 3], [20.0, 10.0, 2.0], "floor"),
        &boxed([0.0, 0.0, 2.0], [20.0, 2.0, 8.0], "wall"),
    )
    .unwrap();
    (body, Point3::new(10.0, 2.0, 2.0))
}

#[test]
fn a_filling_round_keeps_a_pocket_open_and_a_peg_standing() {
    // The wall's foot rounded 2 fills over a pocket sunk in the floor and round a peg standing
    // out of the wall, both within the round. Kept, the peg stands through the fill, and the
    // pocket is cut on up through it by its four walls: open, as if sunk after the round.
    let (ell, foot) = ell();
    let pocket = boxed([4.0, 2.5, 1.0], [6.0, 3.5, 2.0], "pocket");
    let peg = boxed([14.0, 1.0, 2.5], [16.0, 5.0, 3.5], "peg");
    let body = union(&difference(&ell, &pocket).unwrap(), &peg).unwrap();
    let faces = [
        Point3::new(5.0, 2.5, 1.5),
        Point3::new(5.0, 3.5, 1.5),
        Point3::new(4.0, 3.0, 1.5),
        Point3::new(6.0, 3.0, 1.5),
        Point3::new(5.0, 3.0, 1.0),
        Point3::new(15.0, 3.0, 2.5),
        Point3::new(15.0, 3.0, 3.5),
        Point3::new(14.0, 3.0, 3.0),
        Point3::new(16.0, 3.0, 3.0),
        Point3::new(15.0, 5.0, 3.0),
    ];
    let got = fillet_with(
        &body,
        Edges::Ids(&[edge(&body, foot)]),
        Radius::Constant(2.0),
        &keeping(&faces),
        "f",
    )
    .unwrap();
    sound(&got);
    // The pocket sunk from above the fill, and the fill over its mouth: 2 wide, from ½ to 1½
    // out from the wall, `∫ (2 − √(4 − u²)) du` over u from ½ to 1½.
    let sunk = boxed([4.0, 2.5, 1.0], [6.0, 3.5, 5.0], "sunk");
    let bare = fillet_edges(&ell, &[edge(&ell, foot)], 2.0, "f").unwrap();
    let want = union(&difference(&bare, &sunk).unwrap(), &peg).unwrap();
    close(measure::volume(&got), measure::volume(&want));
    let part = |u: f64| 0.5 * u * (4.0 - u * u).sqrt() + 2.0 * (0.5 * u).asin();
    let over = 2.0 * (2.0 - (part(1.5) - part(0.5)));
    let sealed = union(&difference(&bare, &pocket).unwrap(), &peg).unwrap();
    close(measure::volume(&sealed) - measure::volume(&got), over);
    // The way up out of the pocket is open.
    assert!(
        measure::face_at(&got, Point3::new(5.0, 3.0, 2.2))
            .unwrap()
            .1
            > 0.1
    );
}

#[test]
fn a_kept_hole_stays_open_through_the_fill_over_its_mouth() {
    // A hole of radius 0.4 down through the floor, its axis 1 out from the wall whose foot is
    // rounded 2: the fill covers its mouth. Kept, the hole is drilled on through the fill, which
    // loses the hole's cylinder where it passes through.
    let (r, bore) = (2.0, 0.4);
    let (ell, foot) = ell();
    let down = Frame::from_axis(Point3::new(10.0, 3.0, -1.0), Vec3::Z).unwrap();
    let body = difference(&ell, &cylinder(&down, bore, 4.0, "hole").unwrap()).unwrap();
    let options = keeping(&[Point3::new(10.0 + bore, 3.0, 1.0)]);
    let e = edge(&body, foot);
    let got = fillet_with(&body, Edges::Ids(&[e]), Radius::Constant(r), &options, "f").unwrap();
    sound(&got);
    let through = over_disc(1.0, bore, |d| round_at(r, d));
    close(
        measure::volume(&got),
        640.0 - 2.0 * PI * bore * bore + 20.0 * r * r * (1.0 - FRAC_PI_4) - through,
    );
}

#[test]
fn a_pocket_whose_walls_close_inside_the_fill_is_refused() {
    // A dovetail pocket sunk in the floor, 1.2 wide at its bottom and 0.2 at its mouth: its two
    // long walls lean together and, run on, meet 0.2 above the floor, inside a fill 0.57 high
    // there. The pocket cannot be cut on through, and is not left sealed.
    let (ell, foot) = ell();
    let q = Vec2::new;
    let dovetail = Profile::polygon(
        &[q(2.0, 1.0), q(3.2, 1.0), q(2.7, 2.0), q(2.5, 2.0)],
        &["bottom", "out", "mouth", "in"],
    );
    // The profile's x runs along y and its y up, the pocket 2 long along x.
    let along_x = Frame::new(Point3::new(4.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let pocket = extrude(&dovetail, &along_x, 2.0, "pocket").unwrap();
    let body = difference(&ell, &pocket).unwrap();
    let faces = [
        Point3::new(5.0, 2.25, 1.5),
        Point3::new(5.0, 2.95, 1.5),
        Point3::new(5.0, 2.6, 1.0),
        Point3::new(4.0, 2.6, 1.5),
        Point3::new(6.0, 2.6, 1.5),
    ];
    for &p in &faces {
        assert!(measure::face_at(&body, p).unwrap().1 <= 1e-9, "{p:?}");
    }
    let got = fillet_with(
        &body,
        Edges::Ids(&[edge(&body, foot)]),
        Radius::Constant(2.0),
        &keeping(&faces),
        "f",
    );
    assert!(
        matches!(&got, Err(Error::Unsupported(why))
            if why.contains("keep") && why.contains("before they clear it")),
        "{got:?}"
    );
    // Under a round too small to cover its mouth, 0.5 out from the wall, it is kept as it is.
    let small = fillet_with(
        &body,
        Edges::Ids(&[edge(&body, foot)]),
        Radius::Constant(0.4),
        &keeping(&faces),
        "f",
    )
    .unwrap();
    sound(&small);
    close(
        measure::volume(&small),
        measure::volume(&body) + 20.0 * 0.16 * (1.0 - FRAC_PI_4),
    );
}

#[test]
fn a_dimple_under_a_fill_has_no_wall_to_run_on() {
    // A ball of radius 0.6 sunk half into the floor 1 out from the wall: its bowl has no wall a
    // plane, cylinder or cone carries on through the fill.
    let (ell, foot) = ell();
    let ball = sphere(
        &Frame::from_axis(Point3::new(10.0, 3.0, 2.0), Vec3::Z).unwrap(),
        0.6,
        "ball",
    );
    let body = difference(&ell, &ball.unwrap()).unwrap();
    let options = keeping(&[Point3::new(10.0, 3.0, 1.4)]);
    let e = edge(&body, foot);
    let got = fillet_with(
        &body,
        Edges::Ids(&[e]),
        Radius::Constant(2.0),
        &options,
        "f",
    );
    assert!(
        matches!(&got, Err(Error::Unsupported(why))
            if why.contains("keep") && why.contains("sphere")),
        "{got:?}"
    );
}

/// The L with `pocket` sunk in its floor, its foot rounded 2 keeping the faces at `faces`.
fn filled_over(pocket: &Brep, faces: &[Point3], radius: f64) -> springrep::Result<Brep> {
    let (ell, foot) = ell();
    let body = difference(&ell, pocket).unwrap();
    for &p in faces {
        assert!(measure::face_at(&body, p).unwrap().1 <= 1e-9, "{p:?}");
    }
    let e = edge(&body, foot);
    fillet_with(
        &body,
        Edges::Ids(&[e]),
        Radius::Constant(radius),
        &keeping(faces),
        "f",
    )
}

fn not_its_walls_meet(got: springrep::Result<Brep>) {
    assert!(
        matches!(&got, Err(Error::Unsupported(why))
            if why.contains("keep") && why.contains("not the meet of its walls' sides")),
        "{got:?}"
    );
}

#[test]
fn a_slot_under_a_fill_is_not_the_meet_of_its_walls_sides() {
    // A slot 1 deep in the floor, 1 long between ends of radius 0.3, its middle 1 out from the
    // wall: the insides of its two end cylinders share nothing, so its walls' sides hold none
    // of it, and run on they would leave it sealed under the fill.
    let end = |x: f64| {
        let down = Frame::from_axis(Point3::new(x, 3.0, 1.0), Vec3::Z).unwrap();
        cylinder(&down, 0.3, 1.0, "end").unwrap()
    };
    let middle = boxed([9.5, 2.7, 1.0], [10.5, 3.3, 2.0], "middle");
    let slot = union(&union(&middle, &end(9.5)).unwrap(), &end(10.5)).unwrap();
    let faces = [
        Point3::new(10.0, 2.7, 1.5),
        Point3::new(10.0, 3.3, 1.5),
        Point3::new(9.2, 3.0, 1.5),
        Point3::new(10.8, 3.0, 1.5),
        Point3::new(10.0, 3.0, 1.0),
    ];
    not_its_walls_meet(filled_over(&slot, &faces, 2.0));
    // A round that stops short of the slot leaves it as it was.
    let short = filled_over(&slot, &faces, 0.5).unwrap();
    sound(&short);
}

#[test]
fn an_l_shaped_pocket_under_a_fill_is_not_the_meet_of_its_walls_sides() {
    // Two legs 0.5 wide, one 2 long along the wall and one 1.3 long out from it: the sides of
    // the two walls in the pocket's inner corner each cut a leg off.
    let pocket = union(
        &boxed([4.0, 2.5, 1.0], [6.0, 3.0, 2.0], "along"),
        &boxed([4.0, 2.5, 1.0], [4.5, 3.8, 2.0], "out"),
    )
    .unwrap();
    let faces = [
        Point3::new(5.0, 2.5, 1.5),
        Point3::new(6.0, 2.75, 1.5),
        Point3::new(5.25, 3.0, 1.5),
        Point3::new(4.5, 3.4, 1.5),
        Point3::new(4.25, 3.8, 1.5),
        Point3::new(4.0, 3.0, 1.5),
        Point3::new(4.25, 2.75, 1.0),
    ];
    not_its_walls_meet(filled_over(&pocket, &faces, 2.0));
}

#[test]
fn faces_that_touch_are_kept_as_one_feature() {
    // A counterbored hole 1.2 in from the edge rounded 2: its bore, its counterbore and the
    // shoulder between them share edges, and go and come back together.
    let down = |z: f64| Frame::from_axis(Point3::new(10.0, 1.2, z), Vec3::Z).unwrap();
    let hole = union(
        &cylinder(&down(-1.0), 0.4, 6.0, "bore").unwrap(),
        &cylinder(&down(3.0), 0.8, 2.0, "counterbore").unwrap(),
    )
    .unwrap();
    let body = difference(&plate(), &hole).unwrap();
    let faces = [
        Point3::new(10.4, 1.2, 1.0),
        Point3::new(10.8, 1.2, 3.5),
        Point3::new(10.6, 1.2, 3.0),
    ];
    let e = edge(&body, RIM);
    let got = fillet_with(
        &body,
        Edges::Ids(&[e]),
        Radius::Constant(2.0),
        &keeping(&faces),
        "f",
    )
    .unwrap();
    sound(&got);
    let bare = fillet_edges(&plate(), &[edge(&plate(), RIM)], 2.0, "f").unwrap();
    close(
        measure::volume(&got),
        measure::volume(&difference(&bare, &hole).unwrap()),
    );
}

/// A plate 20 × 20 × 4 with an elliptic boss 8 × 6 standing 6 on its middle, and the point of
/// the boss's foot furthest along y.
fn bossed() -> (Brep, Point3) {
    let ellipse = Profile::outline(vec![NamedSegment::new(
        Segment::Ellipse {
            center: Vec2::new(10.0, 10.0),
            rotation: 0.0,
            major: 4.0,
            minor: 3.0,
            start: 0.0,
            sweep: std::f64::consts::TAU,
        },
        "side",
    )]);
    let on_top = Frame::new(Point3::new(0.0, 0.0, 4.0), Vec3::Z, Vec3::X).unwrap();
    let boss = extrude(&ellipse, &on_top, 6.0, "boss").unwrap();
    let body = union(&boxed([0.0; 3], [20.0, 20.0, 4.0], "plate"), &boss).unwrap();
    (body, Point3::new(10.0, 13.0, 4.0))
}

#[test]
fn a_rolled_round_keeps_a_hole_beside_its_edge() {
    // The boss's foot is a closed chain the ball rolls round, filling 1.2. A hole of radius 0.4
    // down through the plate 0.8 out from the foot lies under the fill: kept, it is drilled on
    // up through the fill.
    let (bare, foot) = bossed();
    let through = Frame::from_axis(Point3::new(14.8, 10.0, -1.0), Vec3::Z).unwrap();
    let hole = cylinder(&through, 0.4, 8.0, "hole").unwrap();
    let body = difference(&bare, &hole).unwrap();
    let options = keeping(&[Point3::new(15.2, 10.0, 2.0)]);
    let e = edge(&body, foot);
    let got = fillet_with(
        &body,
        Edges::Ids(&[e]),
        Radius::Constant(1.2),
        &options,
        "f",
    )
    .unwrap();
    sound(&got);
    let round = fillet_edges(&bare, &[edge(&bare, foot)], 1.2, "f").unwrap();
    close(
        measure::volume(&got),
        measure::volume(&difference(&round, &hole).unwrap()),
    );
}

#[test]
fn a_feature_no_neighbour_closes_over_is_refused_by_the_setting_s_name() {
    // A hole down through the boss's foot itself, half in the boss and half out: taken out, the
    // boss's wall and the plate's top would each have to run on across the other.
    let (bare, foot) = bossed();
    let through = Frame::from_axis(Point3::new(14.0, 10.0, -1.0), Vec3::Z).unwrap();
    let body = difference(&bare, &cylinder(&through, 0.5, 12.0, "hole").unwrap()).unwrap();
    let options = keeping(&[Point3::new(13.5, 10.0, 7.0)]);
    let e = edge(&body, foot);
    let got = fillet_with(
        &body,
        Edges::Ids(&[e]),
        Radius::Constant(1.2),
        &options,
        "f",
    );
    assert!(
        matches!(&got, Err(Error::Unsupported(why)) if why.contains("keep")),
        "{got:?}"
    );
}
