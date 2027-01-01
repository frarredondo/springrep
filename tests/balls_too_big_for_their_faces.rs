//! Fillets whose ball must roll along a picked edge both of whose faces curve toward it tighter
//! than it does: inside cylinders, spheres or tori's tubes of smaller radii. No ball that large
//! touches either face from that side anywhere, so the input is past its limit and refused as
//! such. A ball that fits is not refused so, nor is one that may pivot round the edge touching its
//! other face, nor one whose chain only runs on beside earlier rounds smaller than it: those run
//! on round the new round at their own radii, as if the two calls had been made the other way
//! round.

use std::f64::consts::FRAC_PI_3;

use springrep::{
    Error,
    blend::fillet_edges,
    boolean::difference,
    check::check,
    math::{Frame, Vec2, Vec3},
    measure::{area, edge_at, volume},
    primitive::{block, cylinder},
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    sweep::extrude,
    topo::Brep,
};

/// The earlier rounds' radius.
const R: f64 = 2.0;

/// Radii past `R` by a hair, and by a tenth and more.
const PAST: [f64; 3] = [R * (1.0 + 1e-6), R * 1.1, R * 1.4];

fn at(p: [f64; 3]) -> Frame {
    Frame::new(Vec3::new(p[0], p[1], p[2]), Vec3::Z, Vec3::X).unwrap()
}

/// `body` with the edges through `points` rounded `R` in one call.
fn rounded(body: &Brep, points: &[[f64; 3]]) -> Brep {
    let edges: Vec<_> = points
        .iter()
        .map(|&p| edge_at(body, Vec3::new(p[0], p[1], p[2])).unwrap().0)
        .collect();
    fillet_edges(body, &edges, R, "first").unwrap()
}

/// Whether rounding the edge through `p` at `r` is refused as past its limit, with the reason.
fn refused_as_past(body: &Brep, p: [f64; 3], r: f64) -> Option<String> {
    let (e, _) = edge_at(body, Vec3::new(p[0], p[1], p[2])).unwrap();
    match fillet_edges(body, &[e], r, "second") {
        Err(Error::InvalidInput(why)) => Some(why),
        _ => None,
    }
}

/// The upright corner's round at `r` past `R`, up a box's or down a room's, by the closed form:
/// the earlier rounds taken out, the corner rounded `r` its whole height, and the earlier rounds
/// run on round it at `R`, a quarter torus of tube `R` and major radius `r − R` about it. Against
/// the box (0, 0, 0)–(20, 20, 10), its top edges at the corner rounded `R`, its volume loses the
/// upright's spandrel `10r²(1 − π/4)`, the two straight rounds' `(4 − π)(20 − r)` and the torus's
/// `(π/2)((4 − π)(r − R) + 4/3)`; the room gains them. Volume, then area: of the box, or of the
/// room (0, 0, 0)–(24, 24, 12) less (2, 2, 2)–(22, 22, 14), its floor's edges at the corner
/// rounded `R`.
fn redone(r: f64, room: bool) -> (f64, f64) {
    use std::f64::consts::PI;
    let taken = 10.0 * r * r * (1.0 - PI / 4.0)
        + (4.0 - PI) * 2.0 * (20.0 - r)
        + (PI / 2.0) * ((4.0 - PI) * (r - R) + 4.0 / 3.0);
    // The upright's round in place of its two strips, the straight rounds' and the torus's in
    // place of theirs, and what each round's end takes from the faces it ends on.
    let area = 10.0 * (PI * r / 2.0 - 2.0 * r)
        + 2.0 * (20.0 - r) * (PI - 4.0)
        + (PI / 2.0) * (PI * (r - R) + 4.0)
        - PI * (r - 1.0)
        - PI * r
        - 2.0 * (4.0 - PI);
    if room {
        (2912.0 + taken, 3104.0 + area)
    } else {
        (
            4000.0 - taken,
            1600.0 + area - 2.0 * r * r * (1.0 - PI / 4.0),
        )
    }
}

/// `body` with the edge through `p` rounded `r`, its volume and area against `redone`'s, and its
/// faces' names: the new round its own, the earlier rounds theirs.
fn assert_redone(body: &Brep, p: [f64; 3], r: f64, room: bool) {
    let (e, _) = edge_at(body, Vec3::new(p[0], p[1], p[2])).unwrap();
    let out = fillet_edges(body, &[e], r, "second").unwrap_or_else(|e| panic!("{r}: {e}"));
    assert!(check(&out).is_empty(), "{r}: {:?}", check(&out));
    let (v, a) = redone(r, room);
    assert!(
        (volume(&out) - v).abs() <= 1e-9 * v,
        "{r}: volume {} against {v}",
        volume(&out)
    );
    assert!(
        (area(&out) - a).abs() <= 1e-9 * a,
        "{r}: area {} against {a}",
        area(&out)
    );
    let named = |feature: &str| {
        out.face_ids()
            .filter(|&f| out.face(f).names.iter().any(|n| n.feature == feature))
            .count()
    };
    assert_eq!(named("second"), 1, "{r}");
    assert_eq!(named("first"), 3, "{r}");
}

/// Radii at or past `R` at which the earlier rounds are made again round the new one.
const REDONE: [f64; 5] = [R, R * (1.0 + 1e-6), 2.2, 2.5, 2.8];

/// The box rounded at r < R. Above z = h the centre follows
/// (R - d cos t, R - d cos t, h + d sin t), d = R - r. Its speed is d w,
/// w² = 1 + sin² t, and its outward normal in the plane x = y turns at
/// √2/w². The ball's contacts have normals (-cos t, 0, sin t) and
/// (0, -cos t, sin t), so the arc spans ±asin(cos t/√2) about that normal.
fn down_crease(r: f64) -> (f64, f64) {
    use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, SQRT_2};
    let (side, h, d) = (20., 10. - R, R - r);
    let spandrel = |s: f64| s * s * (1. - FRAC_PI_4);
    // The first two rounds remove two prisms, counted twice where they
    // overlap: at height h + R sin t the overlap is a square of side R(1-cos t).
    let volume = side * side * 10. - 2. * side * spandrel(R) + R.powi(3) * (5. / 3. - FRAC_PI_2);
    // Each cylinder has length side - R(1-cos t). The top strips share
    // one square and the far ends each lose one spandrel.
    let area =
        2. * side * (side + 20.) - 4. * side * R + R * R + 2. * R * ((side - R) * FRAC_PI_2 + R)
            - 2. * spandrel(R);

    // Simpson's rule in t and in the angle u around each half arc.
    const N: usize = 128;
    let weight = |i| match i {
        0 | N => 1.,
        _ if i % 2 == 0 => 2.,
        _ => 4.,
    };
    let dt = FRAC_PI_2 / N as f64;
    let (mut patch, mut flux) = (0., 0.);
    for i in 0..=N {
        let (sin, cos) = (i as f64 * dt).sin_cos();
        let w = (1. + sin * sin).sqrt();
        let du = (cos / SQRT_2).asin() / N as f64;
        for j in 0..=N {
            let k = (j as f64 * du).cos();
            let nz = SQRT_2 * sin / w * k;
            // The arc advances with the centre plus the turn of its normal.
            let da =
                r * (d * w + r * SQRT_2 / (w * w) * k) * 2. * weight(i) * weight(j) * dt * du / 9.;
            patch += da;
            flux += (d * sin + r * nz) * nz * da;
        }
    }
    // Each old cylinder loses a strip of width r cos t and area Rr.
    // Integrate (z-h)n_z over that strip: R²r ∫ sin² t cos t dt = R²r/3.
    // The closing face at h contributes nothing to this volume flux.
    (
        volume - h * spandrel(r) - 2. * R * R * r / 3. + flux,
        area + h * r * (FRAC_PI_2 - 2.) - spandrel(r) - 2. * R * r + patch,
    )
}

#[test]
fn a_smaller_ball_runs_between_both_rounds_until_they_meet_flush() {
    let b = block(&Frame::WORLD, Vec3::new(20., 20., 10.), "box").unwrap();
    let b = rounded(&b, &[[8., 0., 10.], [0., 8., 10.]]);
    let edge = edge_at(&b, Vec3::new(0., 0., 4.)).unwrap().0;
    for r in [1., R * (1. - 1e-6)] {
        let (v, a) = down_crease(r);
        let out = fillet_edges(&b, &[edge], r, "second").unwrap();
        assert!(check(&out).is_empty());
        assert!((volume(&out) - v).abs() < 1e-6);
        assert!((area(&out) - a).abs() < 1e-6);
    }
}

#[test]
fn a_smaller_ball_runs_down_the_crease_of_rounds_that_close_with_a_ball_elsewhere() {
    // The round along the top's edge y = 0 closes at its far end with the ball it shares with two
    // more rounds of that corner, x = 20, and so touches a third face without a crease there. The
    // near corner is as it was, and its upright's round takes what it took.
    let b = block(&Frame::WORLD, Vec3::new(20., 20., 10.), "box").unwrap();
    let near = rounded(&b, &[[8., 0., 10.], [0., 8., 10.]]);
    let far = [[8., 0., 10.], [0., 8., 10.], [20., 8., 10.], [20., 0., 4.]];
    let b = rounded(&b, &far);
    let edge = edge_at(&b, Vec3::new(0., 0., 4.)).unwrap().0;
    for r in [0.3, 1., 1.9] {
        let (v, a) = down_crease(r);
        let out = fillet_edges(&b, &[edge], r, "second").unwrap();
        assert!(check(&out).is_empty());
        assert!((volume(&b) - volume(&out) - (volume(&near) - v)).abs() < 1e-6);
        assert!((area(&b) - area(&out) - (area(&near) - a)).abs() < 1e-6);
    }
}

#[test]
fn smaller_balls_run_down_every_crease_round_a_rounded_top_at_once() {
    // Four chains, each blended in turn on what the last one left. An upright's round takes the
    // same at each corner. With the box's foot rounded too, each chain runs down a crease at both
    // of its ends, and takes twice what it does at one less the upright's round on a sharp foot.
    let b = block(&Frame::WORLD, Vec3::new(20., 20., 10.), "box").unwrap();
    let near = rounded(&b, &[[8., 0., 10.], [0., 8., 10.]]);
    let rim = |z: f64| [[8., 0., z], [8., 20., z], [0., 8., z], [20., 8., z]];
    let top = rounded(&b, &rim(10.));
    let both = rounded(&top, &rim(0.));
    let uprights = [[0., 0.], [20., 0.], [0., 20.], [20., 20.]];
    for (b, creases) in [(&top, 1.), (&both, 2.)] {
        let edges = uprights.map(|[x, y]| edge_at(b, Vec3::new(x, y, 5.)).unwrap().0);
        for r in [0.3, 1., 1.9] {
            let one = volume(&near) - down_crease(r).0;
            let sharp = 10. * r * r * (1. - std::f64::consts::FRAC_PI_4);
            let taken = 4. * (creases * one - (creases - 1.) * sharp);
            let out = fillet_edges(b, &edges, r, "second").unwrap();
            assert!(check(&out).is_empty());
            assert!((volume(b) - volume(&out) - taken).abs() < 1e-6);
        }
    }
}

#[test]
fn a_round_up_a_box_s_upright_larger_than_the_two_rounds_whose_crease_it_runs_on_runs_them_on_round_it()
 {
    // A box's two top edges at a corner rounded R meet in a crease, and the crease leaves the top
    // of the upright edge there straight on, so a round of the upright runs on along it. Past R
    // its ball cannot touch the two rounds from inside. But the crease was not picked: taken the
    // other way round, the upright's round of r stands the full height and the top edges' round
    // runs on round it, a quarter torus of tube R about it. Every round has its radius.
    let b = block(&Frame::WORLD, Vec3::new(20.0, 20.0, 10.0), "box").unwrap();
    let b = rounded(&b, &[[8.0, 0.0, 10.0], [0.0, 8.0, 10.0]]);
    for r in REDONE {
        assert_redone(&b, [0.0, 0.0, 4.0], r, false);
    }
    assert_eq!(refused_as_past(&b, [0.0, 0.0, 4.0], 0.9 * R), None);
}

#[test]
fn a_round_down_a_room_s_corner_larger_than_the_two_rounds_whose_crease_it_runs_on_runs_them_on_round_it()
 {
    // The concave twin: a room's floor rounded R along two walls at a corner, then the upright
    // corner between the walls. The floor's round runs on round the corner's, as on the box.
    let outer = block(&Frame::WORLD, Vec3::new(24.0, 24.0, 12.0), "outer").unwrap();
    let inner = block(&at([2.0, 2.0, 2.0]), Vec3::new(20.0, 20.0, 12.0), "room").unwrap();
    let room = difference(&outer, &inner).unwrap();
    let room = rounded(&room, &[[10.0, 2.0, 2.0], [2.0, 10.0, 2.0]]);
    for r in REDONE {
        assert_redone(&room, [2.0, 2.0, 8.0], r, true);
    }
    assert_eq!(refused_as_past(&room, [2.0, 2.0, 8.0], 0.9 * R), None);
}

#[test]
fn a_crowned_bar_s_side_rounds_on_round_a_smaller_end_round_are_not_past_a_limit() {
    // A bar along x, 14 long, its sides y = ±1.5 and its top the crown, the cylinder of radius 3
    // about the line y = 0, z = 2.5; the arc where the crown meets the end x = 14 rounded 0.8.
    // The crown's side edges run on straight into the edges between the sides and that round, so
    // a round of them rolls its ball on along the end's round, which curves toward the ball more
    // tightly than it does. But the side is flat: the ball may pivot there touching it, so no
    // radius is past a limit for that reason.
    let top = 2.5 + 6.75f64.sqrt();
    let seg = |s: Segment, n: &str| NamedSegment::new(s, n);
    let line = |a: [f64; 2], b: [f64; 2]| Segment::Line {
        a: Vec2::new(a[0], a[1]),
        b: Vec2::new(b[0], b[1]),
    };
    let crown = Segment::Arc {
        center: Vec2::new(0.0, 2.5),
        radius: 3.0,
        start: FRAC_PI_3,
        sweep: FRAC_PI_3,
    };
    let profile = Profile {
        loops: vec![ProfileLoop {
            segments: vec![
                seg(line([-1.5, 0.0], [1.5, 0.0]), "bottom"),
                seg(line([1.5, 0.0], [1.5, top]), "right"),
                seg(crown, "crown"),
                seg(line([-1.5, top], [-1.5, 0.0]), "left"),
            ],
        }],
    };
    let frame = Frame::new(Vec3::ZERO, Vec3::X, Vec3::Y).unwrap();
    let bar = extrude(&profile, &frame, 14.0, "bar").unwrap();
    let (end, _) = edge_at(&bar, Vec3::new(14.0, 0.0, 5.5)).unwrap();
    let bar = fillet_edges(&bar, &[end], 0.8, "end").unwrap();
    let sides: Vec<_> = [1.5, -1.5]
        .iter()
        .map(|&y| edge_at(&bar, Vec3::new(7.0, y, top)).unwrap().0)
        .collect();
    for r in [0.8 * (1.0 + 1e-5), 0.88, 1.12] {
        let out = fillet_edges(&bar, &sides, r, "sides");
        assert!(!matches!(out, Err(Error::InvalidInput(_))), "{r}: {out:?}");
    }
    assert!(fillet_edges(&bar, &sides, 0.4, "sides").is_ok());
}

#[test]
fn a_round_of_a_rod_s_end_wider_than_the_rod_is_past_its_limit() {
    // The rim where a rod of radius R meets its end: the ball stands inside the rod, touching its
    // side from inside, which only a ball of R or less can do.
    let rod = cylinder(&Frame::WORLD, R, 10.0, "rod").unwrap();
    for r in PAST {
        let why = refused_as_past(&rod, [R, 0.0, 10.0], r);
        assert!(why.is_some(), "{r}");
    }
    assert_eq!(refused_as_past(&rod, [R, 0.0, 10.0], 0.9 * R), None);
}

#[test]
fn a_round_of_the_crease_of_two_smaller_rounds_itself_is_past_its_limit() {
    // The box's two top edges at a corner rounded R meet in a crease, the quarter ellipse on the
    // plane x = y through (R − √2, R − √2, 10 − R + √2). Picking the crease itself, the round's
    // ball must touch both rounds' cylinders from inside, which only a ball of R or less can do.
    let b = block(&Frame::WORLD, Vec3::new(20.0, 20.0, 10.0), "box").unwrap();
    let b = rounded(&b, &[[8.0, 0.0, 10.0], [0.0, 8.0, 10.0]]);
    let s = 2.0f64.sqrt();
    let crease = [R - s, R - s, 10.0 - R + s];
    for r in PAST {
        let why = refused_as_past(&b, crease, r);
        assert!(
            why.as_ref().is_some_and(|m| m.contains("too large")),
            "{r}: {why:?}"
        );
    }
    assert_eq!(refused_as_past(&b, crease, 0.1 * R), None);
}
