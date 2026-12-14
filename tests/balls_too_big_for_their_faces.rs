//! Fillets whose ball must roll along a picked edge both of whose faces curve toward it tighter
//! than it does: inside cylinders, spheres or tori's tubes of smaller radii. No ball that large
//! touches either face from that side anywhere, so the input is past its limit and refused as
//! such. A ball that fits is not refused so, nor is one that may pivot round the edge touching its
//! other face, nor one whose chain only runs on beside earlier rounds smaller than it: those can
//! run on round the new round at their own radii, as if the two calls had been made the other
//! way round.

use std::f64::consts::FRAC_PI_3;

use springrep::{
    Error,
    blend::fillet_edges,
    boolean::difference,
    math::{Frame, Vec2, Vec3},
    measure::edge_at,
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

#[test]
fn a_round_up_a_box_s_upright_larger_than_the_two_rounds_whose_crease_it_runs_on_is_not_past_a_limit()
 {
    // A box's two top edges at a corner rounded R meet in a crease, and the crease leaves the top
    // of the upright edge there straight on, so a round of the upright runs on along it. Past R
    // its ball cannot touch the two rounds from inside. But the crease was not picked: taken the
    // other way round, the upright's round of r stands the full height and the top edges' round
    // runs on round it, a quarter torus of tube R about it. Every round has its radius, so no
    // radius is past a limit for that reason.
    let b = block(&Frame::WORLD, Vec3::new(20.0, 20.0, 10.0), "box").unwrap();
    let b = rounded(&b, &[[8.0, 0.0, 10.0], [0.0, 8.0, 10.0]]);
    for r in PAST {
        assert_eq!(refused_as_past(&b, [0.0, 0.0, 4.0], r), None, "{r}");
    }
    assert_eq!(refused_as_past(&b, [0.0, 0.0, 4.0], 0.9 * R), None);
}

#[test]
fn a_round_down_a_room_s_corner_larger_than_the_two_rounds_whose_crease_it_runs_on_is_not_past_a_limit()
 {
    // The concave twin: a room's floor rounded R along two walls at a corner, then the upright
    // corner between the walls. The floor's round can run on round the corner's, as on the box.
    let outer = block(&Frame::WORLD, Vec3::new(24.0, 24.0, 12.0), "outer").unwrap();
    let inner = block(&at([2.0, 2.0, 2.0]), Vec3::new(20.0, 20.0, 12.0), "room").unwrap();
    let room = difference(&outer, &inner).unwrap();
    let room = rounded(&room, &[[10.0, 2.0, 2.0], [2.0, 10.0, 2.0]]);
    for r in PAST {
        assert_eq!(refused_as_past(&room, [2.0, 2.0, 8.0], r), None, "{r}");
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
