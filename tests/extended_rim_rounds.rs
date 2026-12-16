//! Rounds made with `RimOther::Extend`: where a face the ball touches ends at a sharp edge bent
//! the other way within the ball's reach, the round is the plain one, made as if that face ran
//! on, less what lies past the face beyond the edge. A filling round so keeps out of a hole, and
//! a round that cuts keeps off what stands past the rim.
//!
//! Along a straight edge the plain round's section is the spandrel between two lines a right
//! angle apart and the circle of radius `r` touching both. Cut off `g` from one line, it holds
//! `∫₀ᵍ (r − √(r² − (r − d)²)) dd`, which with `u = r − d` is
//! `r·g − ½(r²·acos((r − g)/r) − (r − g)·√(r² − (r − g)²))`. Turned about an axis, the volume is
//! `π∮x² dz` round the meridian, as in `turned_rim_rides.rs`.

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

use springrep::{
    Error,
    blend::{
        CornerOther, Edges, FilletOptions, FilletSection, Measure, Radius, RimOther, fillet_edges,
        fillet_with,
    },
    boolean::{difference, union},
    check, codec,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::{block, cylinder, sphere, torus},
    profile::{NamedSegment, Profile, Segment},
    sweep::{extrude, revolve},
    topo::Brep,
};

fn boxed(lo: [f64; 3], hi: [f64; 3], name: &str) -> Brep {
    let corner = Frame::new(Vec3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = Vec3::new(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]);
    block(&corner, size, name).unwrap()
}

/// The solid turned from the meridian `pts`, about z.
fn turned(pts: &[(f64, f64)]) -> Brep {
    let pts: Vec<Vec2> = pts.iter().map(|&(x, z)| Vec2::new(x, z)).collect();
    let names: Vec<String> = (0..pts.len()).map(|i| format!("m{i}")).collect();
    let names: Vec<&str> = names.iter().map(String::as_str).collect();
    let xz = Frame::new(Vec3::ZERO, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    revolve(
        &Profile::polygon(&pts, &names),
        &xz,
        Vec3::ZERO,
        Vec3::Z,
        TAU,
        "d",
    )
    .unwrap()
}

fn extend() -> FilletOptions {
    FilletOptions::default().rim_other(RimOther::Extend)
}

/// The edge through `p` rounded by `r` with the face it rides off run on, checked.
fn extended(body: &Brep, p: Point3, r: f64) -> Brep {
    let (e, off) = measure::edge_at(body, p).unwrap();
    assert!(off <= 1e-9, "{off} from an edge");
    let out = fillet_with(body, Edges::Ids(&[e]), Radius::Constant(r), &extend(), "f").unwrap();
    let problems = check::check(&out);
    assert!(problems.is_empty(), "{:?}", problems.first());
    out
}

fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "{got:.12} against {want:.12}: off by {:e}",
        got - want
    );
}

/// The plain round's section within `g` of one of its two faces.
fn cut_section(r: f64, g: f64) -> f64 {
    let u = r - g;
    r * g - 0.5 * (r * r * (u / r).acos() - u * (r * r - u * u).sqrt())
}

/// `π∫x² dz` along a line.
fn line(a: (f64, f64), b: (f64, f64)) -> f64 {
    PI * (b.1 - a.1) * (a.0 * a.0 + a.0 * b.0 + b.0 * b.0) / 3.0
}

/// `π∫x² dz` along the arc of radius `r` about a centre `cx` from the axis, from `t0` to `t1`.
fn arc(cx: f64, r: f64, t0: f64, t1: f64) -> f64 {
    let f = |t: f64| {
        let (s, c) = t.sin_cos();
        r * (cx * cx * s + cx * r * (t + s * c) + r * r * (s - s * s * s / 3.0))
    };
    PI * (f(t1) - f(t0))
}

#[test]
fn a_filling_round_stops_at_the_front_of_a_ledge_narrower_than_the_radius() {
    // A ledge 10 × 30 × 4 with a wall standing `g` back from its front: the round of the wall's
    // foot reaches `r` out over the ledge's top run on, and the ledge's front cuts it at `g`.
    let (r, g) = (3.0, 2.0);
    let body = union(
        &boxed([0.0; 3], [10.0, 30.0, 4.0], "ledge"),
        &boxed([g, 5.0, 4.0], [g + 4.0, 25.0, 10.0], "wall"),
    )
    .unwrap();
    let out = extended(&body, Point3::new(g, 15.0, 4.0), r);
    close(measure::volume(&out), 1680.0 + 20.0 * cut_section(r, g));
    // The front rises with the round's end, and stays one face.
    let front = out
        .face_ids()
        .filter(|&f| {
            measure::face_samples(&out, f, 4)
                .iter()
                .all(|(p, _)| p.x.abs() <= 1e-9)
        })
        .count();
    assert_eq!(front, 1);
}

#[test]
fn a_cutting_round_stops_at_the_slab_a_low_step_stands_on() {
    // A step `g` high on a slab 12 × 30 × 6, its top's front edge rounded: the ball, inside the
    // step, touches its front run on below the slab's top, and the round takes nothing below it.
    let (r, g) = (3.0, 2.0);
    let top = 6.0 + g;
    let body = union(
        &boxed([0.0; 3], [12.0, 30.0, 6.0], "slab"),
        &boxed([0.0, 5.0, 6.0], [8.0, 25.0, top], "step"),
    )
    .unwrap();
    let out = extended(&body, Point3::new(8.0, 15.0, top), r);
    close(
        measure::volume(&out),
        2160.0 + 160.0 * g - 20.0 * cut_section(r, g),
    );
    // Nothing is cut into the slab, whose top takes the strip the step's front stood on.
    let below = out
        .vertex_ids()
        .map(|v| out.vertex(v).point)
        .filter(|p| p.z < 6.0 - 1e-9 && p.z > 1e-9)
        .count();
    assert_eq!(below, 0);
    assert_eq!(out.face_count(), body.face_count());
}

#[test]
fn turned_rounds_stop_at_the_face_past_the_rim() {
    let (r, g) = (3.0, 2.0);
    // A disc of radius 10, 4 thick, a boss `g` inside its rim standing to 10: the boss's foot
    // round, its ball's centre `r` out from the boss and `r` above the disc, cut by the disc's
    // side where that stands `zr` high on the ball.
    let disc = 10.0;
    let boss = disc - g;
    let body = turned(&[
        (0.0, 0.0),
        (disc, 0.0),
        (disc, 4.0),
        (boss, 4.0),
        (boss, 10.0),
        (0.0, 10.0),
    ]);
    let (cx, cz) = (boss + r, 4.0 + r);
    let zr = cz - (r * r - (disc - cx) * (disc - cx)).sqrt();
    let want = line((0.0, 0.0), (disc, 0.0))
        + line((disc, 0.0), (disc, zr))
        + arc(cx, r, (zr - cz).atan2(disc - cx), -PI)
        + line((boss, cz), (boss, 10.0))
        + line((boss, 10.0), (0.0, 10.0));
    let out = extended(&body, Point3::new(0.0, boss, 4.0), r);
    close(measure::volume(&out), want);

    // A disc of radius 12, 6 thick, a boss of radius 9 standing `g` on it, its top rim rounded:
    // the ball's centre `r` in from the boss's side and `r` under its top, the round cut by the
    // disc's top.
    let (disc, boss, top) = (12.0, 9.0, 6.0 + g);
    let body = turned(&[
        (0.0, 0.0),
        (disc, 0.0),
        (disc, 6.0),
        (boss, 6.0),
        (boss, top),
        (0.0, top),
    ]);
    let (cx, cz) = (boss - r, top - r);
    let want = line((0.0, 0.0), (disc, 0.0))
        + line((disc, 0.0), (disc, 6.0))
        + arc(cx, r, ((6.0 - cz) / r).asin(), FRAC_PI_2)
        + line((cx, top), (0.0, top));
    let out = extended(&body, Point3::new(0.0, boss, top), r);
    close(measure::volume(&out), want);
}

/// What a bore of radius `bore` along x, its axis `high` above the floor, holds of the plain
/// round of radius `r` along the foot of a wall square to it: at the height
/// `z = high − bore·cos θ` the bore is `2·bore·sin θ` wide and the round's section
/// `r − √(r² − (r − z)²)` deep, up to `z = r`. By Simpson's rule in `θ`, where the integrand is
/// smooth.
fn bore_in_round(r: f64, bore: f64, high: f64) -> f64 {
    let end = ((high - r) / bore).acos();
    let f = |t: f64| {
        let z = high - bore * t.cos();
        let deep = r - (r * r - (r - z) * (r - z)).max(0.0).sqrt();
        deep * 2.0 * bore * t.sin() * bore * t.sin()
    };
    let n = 4000;
    let h = end / n as f64;
    let sum: f64 = (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * f(i as f64 * h)
        })
        .sum();
    sum * h / 3.0
}

#[test]
fn rounds_keep_out_of_a_hole_and_off_a_rod_past_the_rim() {
    // A wall on a plate with a hole of radius 2.5 through it, 0.75 above the floor, and a block
    // with a rod of that size standing out of its side: the foot of the wall and the bottom edge
    // of the block's side, rounded 1.5. Each round is the plain one less the bore's part of it.
    let (r, bore, high) = (1.5, 2.5, 3.25);
    let rod = || {
        let along_x = Frame::new(Vec3::new(9.0, 6.0, high), Vec3::X, Vec3::Y).unwrap();
        cylinder(&along_x, bore, 8.0, "bore").unwrap()
    };
    let round = 12.0 * r * r * (1.0 - FRAC_PI_4) - bore_in_round(r, bore, high);
    let holed = difference(
        &union(
            &boxed([0.0, 0.0, -4.0], [24.0, 12.0, 0.0], "plate"),
            &boxed([12.0, 0.0, 0.0], [15.0, 12.0, 9.0], "wall"),
        )
        .unwrap(),
        &rod(),
    )
    .unwrap();
    let out = extended(&holed, Point3::new(12.0, 2.0, 0.0), r);
    close(measure::volume(&out), measure::volume(&holed) + round);
    // The round ends on the bore, where it is cut `√(r² − (r − 0.75)²)` out from the ball's centre.
    let lowest = Point3::new(10.5 + (r * r - 0.75 * 0.75).sqrt(), 6.0, 0.75);
    assert!(measure::edge_at(&out, lowest).unwrap().1 <= 1e-9);

    let rodded = union(&boxed([0.0; 3], [12.0, 12.0, 9.0], "block"), &rod()).unwrap();
    let out = extended(&rodded, Point3::new(12.0, 2.0, 0.0), r);
    close(measure::volume(&out), measure::volume(&rodded) - round);
    assert!(measure::edge_at(&out, lowest).unwrap().1 <= 1e-9);
}

#[test]
fn a_round_with_no_rim_in_reach_is_the_default_s() {
    let body = boxed([0.0; 3], [10.0; 3], "b");
    let (e, _) = measure::edge_at(&body, Point3::new(5.0, 0.0, 10.0)).unwrap();
    let got = fillet_with(
        &body,
        Edges::Ids(&[e]),
        Radius::Constant(1.0),
        &extend(),
        "f",
    );
    assert_eq!(
        codec::to_bytes(&[got.unwrap()]),
        codec::to_bytes(&[fillet_edges(&body, &[e], 1.0, "f").unwrap()])
    );
}

/// A room 8 high whose wall toward x is a cubic bulging out of the plane x = 10.
fn room() -> Brep {
    let q = Vec2::new;
    let plan = Profile::outline(vec![
        NamedSegment::line(q(0.0, 0.0), q(10.0, 0.0), "front"),
        NamedSegment::new(
            Segment::Bezier {
                ctrl: vec![
                    q(10.0, 0.0),
                    q(10.6, 10.0 / 3.0),
                    q(10.6, 20.0 / 3.0),
                    q(10.0, 10.0),
                ],
                weights: vec![1.0; 4],
            },
            "wall",
        ),
        NamedSegment::line(q(10.0, 10.0), q(0.0, 10.0), "back"),
        NamedSegment::line(q(0.0, 10.0), q(0.0, 0.0), "left"),
    ]);
    extrude(&plan, &Frame::WORLD, 8.0, "room").unwrap()
}

#[test]
fn a_rolled_round_past_a_rim_is_the_round_made_before_the_rim_was() {
    // A rod of radius 2 standing out of the room's curved wall, half the radius above the floor,
    // square to the wall and leaning: the wall's foot is the rolling ball's. Its round with the
    // wall run on is the bare room's round with the rod put back, and the tub, a block less the
    // room, fills as much as the room loses.
    let corner = Frame::new(Vec3::new(-2.0, -2.0, -3.0), Vec3::Z, Vec3::X).unwrap();
    let outer = block(&corner, Vec3::new(16.0, 14.0, 11.0), "tub").unwrap();
    let bare = room();
    // The foot under the middle of the wall's bulge.
    let foot = Point3::new(10.45, 5.0, 0.0);
    let (e, off) = measure::edge_at(&bare, foot).unwrap();
    assert!(off <= 1e-9);
    let round = fillet_edges(&bare, &[e], 1.0, "f").unwrap();
    for axis in [Vec3::X, Vec3::new(0.8, 0.5, -0.15)] {
        let axis = axis.unit().unwrap();
        let from = Frame::from_axis(Point3::new(10.45, 5.0, 2.5) - axis * 3.0, axis).unwrap();
        let rod = cylinder(&from, 2.0, 7.0, "bore").unwrap();
        let body = union(&bare, &rod).unwrap();
        let want = measure::volume(&union(&round, &rod).unwrap());
        let got = measure::volume(&extended(&body, foot, 1.0));
        assert!((got - want).abs() <= 1e-6, "{got} against {want}");
        let tub = difference(&outer, &body).unwrap();
        let filled = measure::volume(&extended(&tub, foot, 1.0)) - measure::volume(&tub);
        let taken = measure::volume(&body) - got;
        assert!((filled - taken).abs() <= 1e-6, "{filled} against {taken}");
    }
}

#[test]
fn a_round_keeps_off_a_ball_and_a_ring_sunk_in_its_face() {
    // A ball and a torus half sunk in a block's side, low enough for the round of the side's
    // bottom edge to reach their roots: the round is the bare block's with each put back.
    let block = boxed([0.0; 3], [10.0; 3], "b");
    let foot = Point3::new(10.0, 1.0, 0.0);
    let (e, _) = measure::edge_at(&block, foot).unwrap();
    let round = fillet_edges(&block, &[e], 1.0, "f").unwrap();
    let ball = sphere(
        &Frame::from_axis(Point3::new(10.0, 5.0, 1.2), Vec3::Z).unwrap(),
        1.0,
        "ball",
    )
    .unwrap();
    let ring = torus(
        &Frame::from_axis(Point3::new(10.0, 5.0, 2.2), Vec3::X).unwrap(),
        1.2,
        0.5,
        "ring",
    )
    .unwrap();
    for sunk in [ball, ring] {
        let body = union(&block, &sunk).unwrap();
        let want = measure::volume(&union(&round, &sunk).unwrap());
        close(measure::volume(&extended(&body, foot, 1.0)), want);
    }
}

/// A ledge 4 thick from `x0` to x = 14, 30 long, with a wall 4 × 20 standing on it 2 back from
/// x = 0: with `x0 = 0` its foot toward x has 2 of ledge before it, and with `x0 = −6` room for
/// any round here.
fn walled_ledge(x0: f64) -> Brep {
    union(
        &boxed([x0, 0.0, 0.0], [14.0, 30.0, 4.0], "ledge"),
        &boxed([2.0, 5.0, 4.0], [6.0, 25.0, 10.0], "wall"),
    )
    .unwrap()
}

/// `body` less everything at x < 0.
fn fronted(body: &Brep) -> Brep {
    difference(body, &boxed([-9.0, -1.0, -1.0], [0.0, 31.0, 11.0], "cut")).unwrap()
}

#[test]
fn rounds_that_meet_at_a_corner_stop_at_the_rim_together() {
    // The wall's foot toward the ledge's front with one or both of the feet beside it, with
    // both mitered and swept corners, and with an upright itself: each is the rounds
    // of the wide ledge, cut off at the narrow one's front.
    let front = Point3::new(2.0, 15.0, 4.0);
    let sets = [
        vec![front, Point3::new(4.0, 5.0, 4.0)],
        vec![
            front,
            Point3::new(4.0, 5.0, 4.0),
            Point3::new(4.0, 25.0, 4.0),
        ],
        vec![front, Point3::new(2.0, 5.0, 7.0)],
    ];
    for at in &sets {
        let edges = |b: &Brep| -> Vec<_> {
            at.iter()
                .map(|&p| {
                    let (e, off) = measure::edge_at(b, p).unwrap();
                    assert!(off <= 1e-9);
                    e
                })
                .collect()
        };
        let (narrow, wide) = (walled_ledge(0.0), walled_ledge(-6.0));
        for corner in [CornerOther::Miter, CornerOther::Sweep] {
            let make = |b: &Brep, opts: FilletOptions| {
                fillet_with(
                    b,
                    Edges::Ids(&edges(b)),
                    Radius::Constant(3.),
                    &opts.corner_other(corner),
                    "f",
                )
                .unwrap()
            };
            let want = fronted(&make(&wide, FilletOptions::default()));
            let got = make(&narrow, extend());
            assert!(check::check(&got).is_empty());
            close(measure::volume(&got), measure::volume(&want));
        }
    }
}

#[test]
fn other_sizes_and_sections_stop_at_the_rim() {
    // The same foot rounded at a radius that varies, by a radius of its own, and by a conic, a
    // curvature-continuous and a given section: each as on the wide ledge, cut off at the front.
    let foot = Point3::new(2.0, 15.0, 4.0);
    let varies = Radius::Variable {
        from: Point3::new(2.0, 5.0, 4.0),
        r_from: 2.5,
        r_to: 3.0,
    };
    let conic = FilletSection::Conic {
        rho: 0.5,
        measure: Measure::Straight,
    };
    let given = FilletSection::Given {
        ctrl: vec![Vec2::new(1.0, 0.0), Vec2::ZERO, Vec2::new(0.0, 1.0)],
        weights: vec![1.0, 0.8, 1.0],
    };
    let three = Radius::Constant(3.0);
    for (radius, section) in [
        (varies, FilletSection::Circular),
        (Radius::PerEdge(&[3.0]), FilletSection::Circular),
        (three, conic),
        (three, FilletSection::CurvatureContinuous { center: 2.5 }),
        (three, given),
    ] {
        let round = |b: &Brep, options: FilletOptions| {
            let (e, off) = measure::edge_at(b, foot).unwrap();
            assert!(off <= 1e-9);
            let options = options.section(section.clone());
            fillet_with(b, Edges::Ids(&[e]), radius, &options, "f").unwrap()
        };
        let want = fronted(&round(&walled_ledge(-6.0), FilletOptions::default()));
        let got = round(&walled_ledge(0.0), extend());
        assert!(check::check(&got).is_empty());
        close(measure::volume(&got), measure::volume(&want));
    }
}

#[test]
fn a_closed_rolled_round_stops_at_the_rim() {
    // An elliptic boss on a plate, 1 from the plate's side at its nearest: its foot is a closed
    // chain the ball rolls round. Rounded 1.6, as on a plate 6 wider, cut off at the side.
    let plate = |x0: f64| {
        let ellipse = Profile::outline(vec![NamedSegment::new(
            Segment::Ellipse {
                center: Vec2::new(5.0, 10.0),
                rotation: 0.0,
                major: 4.0,
                minor: 3.0,
                start: 0.0,
                sweep: TAU,
            },
            "side",
        )]);
        let on_top = Frame::new(Point3::new(0.0, 0.0, 4.0), Vec3::Z, Vec3::X).unwrap();
        let boss = extrude(&ellipse, &on_top, 6.0, "boss").unwrap();
        union(&boxed([x0, 0.0, 0.0], [20.0, 20.0, 4.0], "plate"), &boss).unwrap()
    };
    let foot = Point3::new(9.0, 10.0, 4.0);
    let wide = plate(-6.0);
    let (e, off) = measure::edge_at(&wide, foot).unwrap();
    assert!(off <= 1e-9);
    let want = difference(
        &fillet_edges(&wide, &[e], 1.6, "f").unwrap(),
        &boxed([-9.0, -1.0, -1.0], [0.0, 21.0, 11.0], "cut"),
    )
    .unwrap();
    let got = extended(&plate(0.0), foot, 1.6);
    close(measure::volume(&got), measure::volume(&want));
}

#[test]
fn another_round_past_the_face_beyond_a_rim_is_refused() {
    // The walled ledge on a base that runs on 6 past its front: the wall's foot, whose round is
    // cut off at the front, with the foot of the front itself, whose round lies past it, where
    // the body is put back as it was.
    let body = union(
        &walled_ledge(0.0),
        &boxed([-6.0, 0.0, -2.0], [14.0, 30.0, 0.0], "base"),
    )
    .unwrap();
    let ids: Vec<_> = [Point3::new(2.0, 15.0, 4.0), Point3::new(0.0, 15.0, 0.0)]
        .iter()
        .map(|&p| {
            let (e, off) = measure::edge_at(&body, p).unwrap();
            assert!(off <= 1e-9);
            e
        })
        .collect();
    let both = fillet_with(
        &body,
        Edges::Ids(&ids),
        Radius::Constant(3.0),
        &extend(),
        "f",
    );
    assert!(
        matches!(&both, Err(Error::Unsupported(why))
            if why.contains("rim_other") && why.contains("another round")),
        "{both:?}"
    );
    // One after the other, each is built: the wall's foot as on the ledge alone.
    let first = fillet_with(
        &body,
        Edges::Ids(&ids[..1]),
        Radius::Constant(3.0),
        &extend(),
        "f",
    )
    .unwrap();
    close(
        measure::volume(&first) - measure::volume(&body),
        20.0 * cut_section(3.0, 2.0),
    );
    let (e, off) = measure::edge_at(&first, Point3::new(0.0, 15.0, 0.0)).unwrap();
    assert!(off <= 1e-9);
    let second = fillet_edges(&first, &[e], 3.0, "g").unwrap();
    assert!(check::check(&second).is_empty());
}

#[test]
fn a_set_back_corner_s_rounds_keep_off_a_rod_past_the_rim() {
    // A block's corner rounded 1 and set back 2, with a rod of radius 1 standing out of the
    // side x = 10 half the radius under its top edge: the bare block's corner with the rod put
    // back.
    let block = boxed([0.0; 3], [10.0; 3], "b");
    let along_x = Frame::new(Point3::new(8.0, 4.0, 8.5), Vec3::X, Vec3::Y).unwrap();
    let rod = cylinder(&along_x, 1.0, 4.0, "rod").unwrap();
    let body = union(&block, &rod).unwrap();
    let corner = |b: &Brep, options: &FilletOptions| {
        let ids: Vec<_> = [
            Point3::new(10.0, 2.0, 10.0),
            Point3::new(2.0, 10.0, 10.0),
            Point3::new(10.0, 10.0, 2.0),
        ]
        .iter()
        .map(|&p| {
            let (e, off) = measure::edge_at(b, p).unwrap();
            assert!(off <= 1e-9);
            e
        })
        .collect();
        let size = Radius::Setback {
            radius: 1.0,
            setbacks: &[2.0, 2.0, 2.0],
        };
        fillet_with(b, Edges::Ids(&ids), size, options, "f").unwrap()
    };
    let want = union(&corner(&block, &FilletOptions::default()), &rod).unwrap();
    let got = corner(&body, &extend());
    assert!(check::check(&got).is_empty());
    close(measure::volume(&got), measure::volume(&want));
}

#[test]
fn a_rim_onto_a_spline_face_is_refused_by_the_setting_s_name() {
    // A spline prism standing out of a block's side, its foot within the round's reach: only a
    // plane, cylinder, cone, sphere or torus past the rim trims the round.
    let q = Vec2::new;
    let plan = Profile::outline(vec![
        NamedSegment::line(q(3.0, 3.0), q(7.0, 3.0), "top"),
        NamedSegment::new(
            Segment::Bezier {
                ctrl: vec![q(7.0, 3.0), q(6.0, 0.0), q(4.0, 0.0), q(3.0, 3.0)],
                weights: vec![1.0; 4],
            },
            "belly",
        ),
    ]);
    // The plan's x runs along the block's y and its y up, the prism standing out along x.
    let out_of_side = Frame::new(Point3::new(8.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let peg = extrude(&plan, &out_of_side, 4.0, "peg").unwrap();
    let body = union(&boxed([0.0; 3], [10.0; 3], "b"), &peg).unwrap();
    let (e, off) = measure::edge_at(&body, Point3::new(10.0, 1.0, 0.0)).unwrap();
    assert!(off <= 1e-9);
    let got = fillet_with(
        &body,
        Edges::Ids(&[e]),
        Radius::Constant(1.0),
        &extend(),
        "f",
    );
    assert!(
        matches!(&got, Err(Error::Unsupported(why)) if why.contains("rim_other")),
        "{got:?}"
    );
}
