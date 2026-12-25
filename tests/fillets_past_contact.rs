//! A fillet of both long edges of a flat face, by a ball too large for the two rounds to lie side
//! by side on it. Between two outside corners whose walls lean out, or two inside corners whose
//! walls lean back, the ball touches both walls past the face and leaves one round in its place.
//! Where the walls close in no ball fits. At a step the inside round is made first and the outside
//! one runs on over it, as at a corner. Every expected volume is the section's closed form.

use springrep::{
    Error,
    blend::{fillet_edges, fillet_radii},
    boolean,
    check::check,
    math::{Frame, Transform, Vec2, Vec3},
    measure::{edge_at, volume},
    pick::faces_named,
    primitive,
    profile::Profile,
    sweep::extrude,
    topo::{Brep, EdgeId},
};
use std::f64::consts::{FRAC_PI_4, PI};

const LENGTH: f64 = 10.0;

/// The bar of section `points`, the face from each point to the next named `s` and its index.
fn bar(points: &[(f64, f64)]) -> Brep {
    let points: Vec<Vec2> = points.iter().map(|&(x, y)| Vec2::new(x, y)).collect();
    let names: Vec<String> = (0..points.len()).map(|i| format!("s{i}")).collect();
    let names: Vec<&str> = names.iter().map(String::as_str).collect();
    let section = Profile::polygon(&points, &names);
    extrude(&section, &Frame::WORLD, LENGTH, "p").unwrap()
}

fn edge(body: &Brep, x: f64, y: f64, z: f64) -> EdgeId {
    let (edge, off) = edge_at(body, Vec3::new(x, y, z)).unwrap();
    assert!(off < 1e-9, "no edge at {x} {y} {z}");
    edge
}

/// The edges at the ends of a face from (-1, 0) to (1, 0).
fn both(body: &Brep) -> [EdgeId; 2] {
    [-1.0, 1.0].map(|x| edge(body, x, 0.0, LENGTH / 2.0))
}

#[track_caller]
fn adds(body: &Brep, out: &Brep, want: f64) {
    assert_eq!(check(out), []);
    let got = volume(out) - volume(body);
    assert!((got - want).abs() < 1e-8 * volume(body), "{got} {want}");
}

#[track_caller]
fn no_room(body: &Brep, edges: &[EdgeId], r: f64, why: &str) {
    match fillet_edges(body, edges, r, "f") {
        Err(Error::InvalidInput(said)) => assert!(said.contains(why), "{said}"),
        other => panic!("{r}: expected a refusal, got {:?}", other.map(|_| ())),
    }
}

#[track_caller]
fn unsupported(body: &Brep, edges: &[EdgeId], r: f64, why: &str) {
    match fillet_edges(body, edges, r, "f") {
        Err(Error::Unsupported(said)) => assert!(said.contains(why), "{said}"),
        other => panic!("{r}: expected a refusal, got {:?}", other.map(|_| ())),
    }
}

/// What a round takes off, or fills in, where a wall turns by `turn`.
fn spandrel(r: f64, turn: f64) -> f64 {
    r * r * ((turn / 2.0).tan() - turn / 2.0)
}

/// What one round over a face 2 wide takes off or fills in, the walls turning from the face by
/// `a` and `b`: the round of the corner the walls meet in, less the triangle over the face.
fn one_round(r: f64, a: f64, b: f64) -> f64 {
    spandrel(r, a + b) - 2.0 * a.sin() * b.sin() / (a + b).sin()
}

/// Walls 8 long that turn from the face by `a` and `b`, in degrees, below it.
fn ridge(a: f64, b: f64) -> Brep {
    let (a, b) = (a.to_radians(), b.to_radians());
    let left = (-1.0 - 8.0 * a.cos(), -8.0 * a.sin());
    let right = (1.0 + 8.0 * b.cos(), -8.0 * b.sin());
    bar(&[
        (-1.0, 0.0),
        (left.0, left.1),
        (left.0, -9.0),
        (right.0, -9.0),
        right,
        (1.0, 0.0),
    ])
}

/// The same walls above the face, in a block.
fn valley(a: f64, b: f64) -> Brep {
    let (a, b) = (a.to_radians(), b.to_radians());
    let left = -1.0 - 8.0 * a.cos() / a.sin();
    let right = 1.0 + 8.0 * b.cos() / b.sin();
    bar(&[
        (-30.0, -30.0),
        (30.0, -30.0),
        (30.0, 8.0),
        (right, 8.0),
        (1.0, 0.0),
        (-1.0, 0.0),
        (left, 8.0),
        (-30.0, 8.0),
    ])
}

/// The radius at which the two rounds touch on the face.
fn contact(a: f64, b: f64) -> f64 {
    2.0 / ((a / 2.0).to_radians().tan() + (b / 2.0).to_radians().tan())
}

#[test]
fn walls_that_close_in_leave_the_ball_no_room() {
    let body = bar(&[(-0.5, -4.0), (0.5, -4.0), (1.0, 0.0), (-1.0, 0.0)]);
    for r in [0.9, 1.1, 1.2, 3.0] {
        no_room(&body, &both(&body), r, "does not fit between faces");
    }
    let turn = PI - 8.0_f64.atan();
    let out = fillet_edges(&body, &both(&body), 0.85, "f").unwrap();
    adds(&body, &out, -2.0 * LENGTH * spandrel(0.85, turn));

    let body = bar(&[(-3.0, -4.0), (-1.0, -4.0), (1.0, 0.0), (-1.0, 0.0)]);
    no_room(&body, &both(&body), 1.2, "does not fit between faces");
}

#[test]
fn inside_corners_under_walls_that_close_in_leave_the_ball_no_room() {
    let body = valley(95.0, 95.0);
    for past in [1.01, 1.3, 2.0] {
        let r = past * contact(95.0, 95.0);
        no_room(&body, &both(&body), r, "does not fit between faces");
    }
}

#[test]
fn one_round_fills_a_valley_the_ball_does_not_reach_the_floor_of() {
    for (a, b) in [(45.0, 45.0), (60.0, 30.0), (100.0, 50.0)] {
        let body = valley(a, b);
        let [p, q] = both(&body);
        for past in [1.0001, 1.04, 1.5] {
            let r = past * contact(a, b);
            let want = LENGTH * one_round(r, a.to_radians(), b.to_radians());
            for edges in [[p, q], [q, p]] {
                adds(&body, &fillet_edges(&body, &edges, r, "f").unwrap(), want);
            }
        }
    }
    let body = valley(45.0, 45.0);
    let r = 6.0;
    let want = LENGTH * (r * r * (1.0 - FRAC_PI_4) - 1.0);
    adds(
        &body,
        &fillet_edges(&body, &both(&body), r, "f").unwrap(),
        want,
    );
}

/// A tread from (-1, 0) to (1, 0) between a riser and a falling wall that turn from it by `a` and
/// `b`, in degrees, each 14 long.
fn step(a: f64, b: f64) -> Brep {
    let (a, b) = (a.to_radians(), b.to_radians());
    let riser = (-1.0 - 14.0 * a.cos(), 14.0 * a.sin());
    let wall = (1.0 + 14.0 * b.cos(), -14.0 * b.sin());
    let left = -30.0;
    bar(&[
        (left, wall.1),
        wall,
        (1.0, 0.0),
        (-1.0, 0.0),
        riser,
        (left, riser.1),
    ])
}

/// What both rounds of a [`step`] add to its section. The inside ball touches the tread and the
/// riser. The outside one touches the falling wall and the inside round: its centre is `r` from the
/// wall and `2r` from the other's.
fn both_rounds(r: f64, a: f64, b: f64) -> f64 {
    let (a, b) = (a.to_radians(), b.to_radians());
    let c = Vec2::new(-1.0 + r * (a / 2.0).tan(), r);
    let (out, down) = (Vec2::new(b.sin(), b.cos()), Vec2::new(b.cos(), -b.sin()));
    let from = Vec2::new(1.0, 0.0) - out * r - c;
    let along = from.dot(down);
    let d = c + from + down * ((along * along - from.dot(from) + 4.0 * r * r).sqrt() - along);
    let riser = c - Vec2::new(a.sin(), a.cos()) * r;
    let wall = d + out * r;
    let meet = (c + d) * 0.5;
    let path = [riser, meet, wall, Vec2::new(1.0, 0.0), Vec2::new(-1.0, 0.0)];
    let under: f64 = (0..5).map(|i| path[(i + 1) % 5].cross(path[i]) / 2.0).sum();
    let bulge = |p: Vec2, q: Vec2| {
        let turn = 2.0 * ((q - p).norm() / (2.0 * r)).asin();
        r * r * (turn - turn.sin()) / 2.0
    };
    under - bulge(riser, meet) + bulge(meet, wall)
}

#[test]
fn a_step_rounds_its_inside_corner_first() {
    let body = step(45.0, 90.0);
    let [inside, outside] = both(&body);
    for r in [1.43, 1.5, 1.7] {
        let want = LENGTH * both_rounds(r, 45.0, 90.0);
        for edges in [[inside, outside], [outside, inside]] {
            adds(&body, &fillet_edges(&body, &edges, r, "f").unwrap(), want);
        }
        let radii = [(inside, r), (outside, r)];
        adds(&body, &fillet_radii(&body, &radii, "f").unwrap(), want);
    }
    // The inside round reaches the outside edge.
    unsupported(&body, &[inside, outside], 5.0, "p.s");
}

/// So it does where the outside corner's strip alone is wider than the tread, up to where the
/// inside round's own takes all of it.
#[test]
fn a_step_rounds_its_inside_corner_first_where_the_outside_round_passes_the_tread() {
    let scenes = [
        (45.0, 90.0),
        (30.0, 90.0),
        (45.0, 120.0),
        (90.0, 90.0),
        (60.0, 60.0),
    ];
    for (a, b) in scenes {
        let body = step(a, b);
        let most = 2.0 / (a / 2.0).to_radians().tan();
        let past = (b / 2.0).to_radians().tan();
        for r in [2.02 / past, 0.5 * (2.0 / past + most), 0.97 * most] {
            if 2.0 / past < r && r < most && r > 1.01 * contact(a, b) {
                let out = fillet_edges(&body, &both(&body), r, "f").unwrap();
                adds(&body, &out, LENGTH * both_rounds(r, a, b));
            }
        }
    }
}

/// The outside ball would touch the falling wall past its end: the input's fault, and said so.
#[test]
fn a_step_whose_falling_wall_is_too_short_is_invalid() {
    let body = bar(&[
        (-9.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
        (-1.0, 0.0),
        (-5.0, 4.0),
        (-9.0, 4.0),
    ]);
    no_room(&body, &both(&body), 1.5, "p.s1 and p.s2 run on");
}

/// Just past contact the step has its two rounds, which cannot be built yet: that is no fault of
/// the input. Another edge too long for its ball beside the same step is.
#[test]
fn a_step_that_cannot_be_built_is_not_invalid() {
    let body = step(45.0, 90.0);
    let r = 1.0001 * contact(45.0, 90.0);
    unsupported(&body, &both(&body), r, "p.s1 and p.s2 run on");

    let at = Frame::WORLD.translated(Vec3::new(-29.0, -14.0, 2.0));
    let foot = primitive::block(&at, Vec3::new(40.0, 1.0, 1.0), "foot").unwrap();
    let body = boolean::union(&body, &foot).unwrap();
    assert_eq!(check(&body), []);
    let [inside, outside] = both(&body);
    let (toe, off) = edge_at(&body, Vec3::new(11.0, -13.0, 2.5)).unwrap();
    assert!(off < 1e-9);
    no_room(&body, &[inside, outside, toe], 1.5, "");
}

/// Another inside corner rounded in the same call as a step, far enough off that neither changes
/// the other. The step's inside round just passes the end of its riser, and making it makes the
/// outside round as well.
#[test]
fn a_step_is_rounded_with_an_inside_corner_elsewhere() {
    let points = [
        (-1.5, 6.3),
        (-3.9, 0.5),
        (-6.8, -1.3),
        (-2.9, -1.0),
        (-6.3, -4.8),
        (0.0, -6.5),
    ];
    let body = bar(&points);
    let [far, inside, outside] =
        [1, 3, 4].map(|i: usize| edge(&body, points[i].0, points[i].1, 5.0));
    let r = 1.6;
    let added = |edges: &[EdgeId]| {
        let out = fillet_edges(&body, edges, r, "f").unwrap();
        volume(&out) - volume(&body)
    };
    let want = added(&[far]) + added(&[inside, outside]);
    adds(
        &body,
        &fillet_edges(&body, &[far, inside, outside], r, "f").unwrap(),
        want,
    );
}

/// A shelf two high over a floor, its edge cut off at 45° by 0.3. One round goes over the cut face,
/// and a little past half the shelf's height it reaches the one along the floor. The outside ball
/// still touches the wall between them, and the inside one touches the floor and the outside round.
#[test]
fn one_round_over_a_face_meets_the_round_of_an_inside_corner() {
    let cut = 0.3;
    let edges = [(0.0, -2.0), (0.0, -cut), (-cut, 0.0)];
    let mut points = vec![(-8.0, 0.0), (-8.0, -4.0), (8.0, -4.0), (8.0, -2.0)];
    points.extend(edges);
    let body = bar(&points);
    let edges = edges.map(|(x, y)| edge(&body, x, y, 5.0));
    for r in [0.9, 1.005, 1.2_f64] {
        // Past half the height the balls touch each other, their centres 2r apart.
        let x = if r < 1.0 {
            r
        } else {
            (4.0 * r * r - (2.0 * r - 2.0).powi(2)).sqrt() - r
        };
        let arc = |t: f64| (t * (r * r - t * t).sqrt() + r * r * (t / r).asin()) / 2.0;
        let meet = (x - r) / 2.0;
        let shelf = (2.0 - r) * (meet + r) + arc(meet + r);
        let floor = r * (x - meet) + arc(meet - x);
        let before = 2.0 * r - cut * cut / 2.0;
        let want = LENGTH * (shelf + floor - before);
        adds(&body, &fillet_edges(&body, &edges, r, "f").unwrap(), want);
    }
}

/// A bar six wide whose foot has a notch one deep across it. The balls of the two outside corners
/// roll on over the inside round, and past half the bar's width they would pass each other there.
#[test]
fn two_outside_rounds_do_not_pass_each_other_over_an_inside_one() {
    let body = bar(&[
        (-3.0, 0.0),
        (0.0, 1.0),
        (3.0, 0.0),
        (3.0, 12.0),
        (-3.0, 12.0),
    ]);
    let edges = [(-3.0, 0.0), (0.0, 1.0), (3.0, 0.0)].map(|(x, y)| edge(&body, x, y, 5.0));
    let r: f64 = 2.5;
    // The inside round's centre is on the middle line, r below both sides of the notch. An outside
    // one's is r from its wall and 2r from that.
    let c = 1.0 - r * 10.0_f64.sqrt() / 3.0;
    let x = r - 3.0;
    let d = c + (4.0 * r * r - x * x).sqrt();
    let arc = |t: f64| (t * (r * r - t * t).sqrt() + r * r * (t / r).asin()) / 2.0;
    let meet = x / 2.0;
    let outside = d * (meet + 3.0) - (arc(meet - x) - arc(-r));
    let inside = c * -meet - arc(meet);
    let notch = 1.5;
    let took = 2.0 * (outside + inside - notch);
    adds(
        &body,
        &fillet_edges(&body, &edges, r, "f").unwrap(),
        -LENGTH * took,
    );
    for r in [3.05, 3.5] {
        unsupported(&body, &edges, r, "p.s0");
    }
}

#[test]
fn one_round_takes_a_ridge_until_the_ball_passes_its_walls() {
    for (a, b) in [(60.0, 60.0), (45.0, 80.0)] {
        let body = ridge(a, b);
        for past in [1.0001, 1.3, 1.6] {
            let r = past * contact(a, b);
            let out = fillet_edges(&body, &both(&body), r, "f").unwrap();
            let want = -LENGTH * one_round(r, a.to_radians(), b.to_radians());
            adds(&body, &out, want);
            assert_eq!(faces_named(&out, "f.round").len(), 1);
        }
    }
    let body = bar(&[(-1.5, -4.0), (1.5, -4.0), (1.0, 0.0), (-1.0, 0.0)]);
    let turn = 8.0_f64.atan();
    let out = fillet_edges(&body, &both(&body), 1.5, "f").unwrap();
    adds(&body, &out, -LENGTH * one_round(1.5, turn, turn));
    for r in [1.52, 1.8] {
        no_room(&body, &both(&body), r, "past the end of face");
    }
}

/// The round goes in the face's place and no farther: a post that stands at the face's end, over
/// the walls, keeps its shape.
#[test]
fn a_round_over_a_ridge_leaves_what_stands_at_its_end() {
    let ridge = ridge(60.0, 60.0);
    let at = Frame::WORLD.translated(Vec3::new(-6.0, -9.0, LENGTH));
    let post = primitive::block(&at, Vec3::new(12.0, 12.0, 4.0), "post").unwrap();
    let body = boolean::union(&ridge, &post).unwrap();
    let r = 1.3 * contact(60.0, 60.0);
    let out = fillet_edges(&body, &both(&body), r, "f").unwrap();
    let turn = 60.0_f64.to_radians();
    adds(&body, &out, -LENGTH * one_round(r, turn, turn));
}

/// What stands past the ridge's end lower than its top, or narrower, or hangs clear over it, keeps
/// its shape too.
#[test]
fn a_round_over_a_ridge_leaves_what_stands_lower_past_its_end() {
    let turn = 60.0_f64.to_radians();
    let block = |x: f64, y: (f64, f64), z: f64, long: f64| {
        let at = Frame::WORLD.translated(Vec3::new(-x, y.0, z));
        primitive::block(&at, Vec3::new(2.0 * x, y.1 - y.0, long), "b").unwrap()
    };
    let ridge = ridge(60.0, 60.0);
    let mut bodies: Vec<(Brep, f64)> = [
        (1.2, (-9.0, -0.5), 2.25),
        (2.0, (-9.0, -1.0), 3.0),
        (2.4, (-9.0, -0.5), 3.0),
        (1.0, (-2.0, -0.5), 2.5),
        (0.3, (-0.6, -0.2), 4.5),
    ]
    .map(|(x, y, r)| {
        (
            boolean::union(&ridge, &block(x, y, LENGTH, 4.0)).unwrap(),
            r,
        )
    })
    .into();
    let mut lower = ridge.clone();
    lower.transform(&Transform::translation(Vec3::new(0.0, -0.5, LENGTH)));
    bodies.push((boolean::union(&ridge, &lower).unwrap(), 2.5));
    for (body, r) in bodies {
        assert_eq!(check(&body), []);
        let out = fillet_edges(&body, &both(&body), r, "f").unwrap();
        adds(&body, &out, -LENGTH * one_round(r, turn, turn));
    }

    // A bar held clear over the ridge, where the walls would meet.
    let bar = boolean::union(
        &block(0.2, (0.5, 0.8), -1.0, 12.0),
        &block(3.0, (-9.0, 0.8), -2.0, 1.0),
    );
    let handle = boolean::union(&bar.unwrap(), &block(3.0, (-9.0, -8.0), -1.5, 2.0)).unwrap();
    let body = boolean::union(&ridge, &handle).unwrap();
    unsupported(&body, &both(&body), 4.5, "in one round over face p.s5");
}

/// What stands beside the ridge or over it, clear of the ball and of where its walls would meet,
/// keeps its shape as well: a canopy on two pillars, and a low fin along each wall.
#[test]
fn a_round_over_a_ridge_leaves_what_stands_beside_and_over_it() {
    let turn = 60.0_f64.to_radians();
    let block = |x: (f64, f64), y: (f64, f64)| {
        let at = Frame::WORLD.translated(Vec3::new(x.0, y.0, 0.0));
        primitive::block(&at, Vec3::new(x.1 - x.0, y.1 - y.0, LENGTH), "b").unwrap()
    };
    let with = |blocks: &[Brep]| {
        let ridge = ridge(60.0, 60.0);
        let both = |a: Brep, b: &Brep| boolean::union(&a, b).unwrap();
        blocks.iter().fold(ridge, both)
    };
    let canopy = |inner: f64, y: (f64, f64)| {
        let (near, far) = (inner, inner + 1.0);
        with(&[
            block((-far, -near), (-9.0, y.1)),
            block((near, far), (-9.0, y.1)),
            block((-far, far), y),
        ])
    };
    let fins = with(&[
        block((-4.0, -3.6), (-9.0, -0.5)),
        block((3.6, 4.0), (-9.0, -0.5)),
    ]);
    let bodies = [
        (canopy(4.0, (2.0, 3.0)), vec![2.5, 3.0, 4.0]),
        (canopy(3.0, (2.0, 3.0)), vec![2.5, 3.0]),
        (canopy(4.0, (1.8, 2.8)), vec![3.5]),
        (canopy(4.0, (2.0, 2.5)), vec![3.0]),
        (fins, vec![2.5, 3.0]),
    ];
    for (body, radii) in bodies {
        assert_eq!(check(&body), []);
        for r in radii {
            let out = fillet_edges(&body, &both(&body), r, "f").unwrap();
            adds(&body, &out, -LENGTH * one_round(r, turn, turn));
        }
    }
}

/// A ledge along half of each wall, and the mouth of a pocket in a valley's wall: the round is
/// right while its ball touches the wall short of them, and refused where it would touch past.
#[test]
fn a_round_does_not_run_over_what_breaks_a_wall() {
    let turn = 60.0_f64.to_radians();
    let block = |y: f64, z: f64, high: f64, long: f64| {
        let at = Frame::WORLD.translated(Vec3::new(-9.0, y, z));
        primitive::block(&at, Vec3::new(18.0, high, long), "b").unwrap()
    };
    let ledge = block(-9.0, 5.0, 7.6, 5.0);
    let stepped = boolean::union(&ridge(60.0, 60.0), &ledge).unwrap();
    let pocket = block(1.4, 3.0, 2.0, 4.0);
    let pocketed = boolean::difference(&valley(60.0, 60.0), &pocket).unwrap();
    for (body, sign) in [(stepped, -1.0), (pocketed, 1.0)] {
        let want = sign * LENGTH * one_round(2.0, turn, turn);
        adds(
            &body,
            &fillet_edges(&body, &both(&body), 2.0, "f").unwrap(),
            want,
        );
        for r in [2.2, 3.0] {
            unsupported(&body, &both(&body), r, "runs over an edge of face p.s");
        }
    }
}

/// A wall that ends short on part of its length, one with a notch in its edge, and a boss on a
/// valley's wall: the wall's own outline breaks off before the ball touches it.
#[test]
fn a_round_does_not_run_over_a_walls_outline() {
    let block =
        |at: Vec3, size: Vec3| primitive::block(&Frame::WORLD.translated(at), size, "b").unwrap();
    let ridge = ridge(60.0, 60.0);
    let notch = block(Vec3::new(-9.0, -9.5, 4.0), Vec3::new(18.0, 7.5, 2.0));
    let notched = boolean::difference(&ridge, &notch).unwrap();
    // A slope across the foot, 1.1 below the top at one end and 7.7 at the other.
    let slope = [(-2.0, -0.2), (12.0, 9.0), (12.0, 20.0), (-2.0, 20.0)];
    let slope = slope.map(|(z, below)| Vec2::new(z, below));
    let across = Frame::new(Vec3::new(-9.0, 0.0, 0.0), Vec3::X, Vec3::Z).unwrap();
    let slope = extrude(
        &Profile::polygon(&slope, &["a", "b", "c", "d"]),
        &across,
        18.0,
        "w",
    );
    let tapered = boolean::difference(&ridge, &slope.unwrap()).unwrap();
    let boss = block(Vec3::new(1.5, 2.0, 4.0), Vec3::new(8.0, 2.0, 2.0));
    let bossed = boolean::union(&valley(60.0, 60.0), &boss).unwrap();
    for body in [notched, tapered, bossed] {
        assert_eq!(check(&body), []);
        unsupported(&body, &both(&body), 3.0, "runs over an edge of face p.s");
    }
}

/// Where the ridge's end leans out its walls run on past the end of the face between them, and so
/// does the round. A ledge there is in its way too.
#[test]
fn a_round_does_not_run_over_a_ledge_past_the_end_of_the_face() {
    // The end is at z = 8 on top and half the depth further on below.
    let across = Frame::new(Vec3::new(-9.0, 0.0, 0.0), Vec3::X, Vec3::Z).unwrap();
    let lean = [(8.0, 0.0), (4.0, -8.0), (30.0, -8.0), (30.0, 44.0)].map(|(z, d)| Vec2::new(z, d));
    let lean = extrude(
        &Profile::polygon(&lean, &["a", "b", "c", "d"]),
        &across,
        18.0,
        "w",
    );
    let long = boolean::difference(&ridge(60.0, 60.0), &lean.unwrap()).unwrap();
    let at = Frame::WORLD.translated(Vec3::new(1.2, -3.0, 8.1));
    let ledge = primitive::block(&at, Vec3::new(5.8, 1.5, 0.5), "b").unwrap();
    let body = boolean::union(&long, &ledge).unwrap();
    assert_eq!(check(&body), []);
    let edges = [-1.0, 1.0].map(|x| edge_at(&body, Vec3::new(x, 0.0, 4.0)).unwrap().0);
    unsupported(&body, &edges, 3.0, "runs over an edge of face p.s");
}

/// What a wedge on the right wall adds or takes: it starts at the corner where the picked edge ends
/// and widens down the wall, along `down` from there, `from` to `from + deep` out of the wall.
fn wedge(down: Vec3, out: Vec3, from: f64, deep: f64) -> Brep {
    let at = Vec3::new(1.0, 0.0, 0.0) + out * from;
    let frame = Frame::new(at, out, down).unwrap();
    let points = [(0.0, 0.0), (5.0, 0.0), (5.0, 6.0)].map(|(t, z)| {
        let on = frame.to_local(at + down * t + Vec3::new(0.0, 0.0, z));
        Vec2::new(on.x, on.y)
    });
    let points = Profile::polygon(&points, &["a", "b", "c"]);
    extrude(&points, &frame, deep, "w").unwrap()
}

/// A gusset on a ridge's wall and a notch in a valley's, each from the corner where a picked edge
/// ends: the round would cut into the one and hang over the other.
#[test]
fn a_round_does_not_run_over_what_starts_at_a_corner_of_the_face() {
    let (sin, cos) = 60.0_f64.to_radians().sin_cos();
    let (down, out) = (Vec3::new(cos, -sin, 0.0), Vec3::new(sin, cos, 0.0));
    let gusset = boolean::union(&ridge(60.0, 60.0), &wedge(down, out, 0.0, 0.5)).unwrap();
    let (up, out) = (Vec3::new(cos, sin, 0.0), Vec3::new(-sin, cos, 0.0));
    let notch = boolean::difference(&valley(60.0, 60.0), &wedge(up, out, -0.4, 0.8)).unwrap();
    for (body, wall) in [(gusset, "p.s4"), (notch, "p.s3")] {
        assert_eq!(check(&body), []);
        for r in [2.0, 3.0] {
            let why = format!("runs over an edge of face {wall}");
            unsupported(&body, &both(&body), r, &why);
        }
    }
}

/// A notch in a ridge's wall from the corner where a picked edge ends does not stop the round, as it
/// does not stop one edge's own: the round takes what the notch left.
#[test]
fn a_round_over_a_ridge_runs_on_over_a_notch_from_a_corner_of_the_face() {
    let (sin, cos) = 60.0_f64.to_radians().sin_cos();
    let (down, out) = (Vec3::new(cos, -sin, 0.0), Vec3::new(sin, cos, 0.0));
    let (ridge, wedge) = (ridge(60.0, 60.0), wedge(down, out, -0.4, 0.8));
    let notched = boolean::difference(&ridge, &wedge).unwrap();
    for r in [2.0, 2.5, 3.0] {
        let round = |body: &Brep| fillet_edges(body, &both(body), r, "f").unwrap();
        let want = boolean::difference(&round(&ridge), &wedge).unwrap();
        adds(&notched, &round(&notched), volume(&want) - volume(&notched));
    }
}

/// An opening inside a wall does not break its outline, and the round is made on over it, as one
/// over a single edge is: it takes off what the opening left of the same section.
#[test]
fn a_round_runs_on_over_an_opening_in_a_wall() {
    let (low, high, long) = (-3.5, -2.0, 4.0);
    let at = Frame::WORLD.translated(Vec3::new(-9.0, low, 3.0));
    let hole = primitive::block(&at, Vec3::new(18.0, high - low, long), "b").unwrap();
    let body = boolean::difference(&ridge(60.0, 60.0), &hole).unwrap();
    let r = 3.0;
    // The walls meet at y = √3 and the ball's centre is 2r below, touching them at half its radius
    // above that. The section of the opening the round would take lies above there.
    let centre = 3.0_f64.sqrt() - 2.0 * r;
    let touch = centre + r / 2.0;
    assert!(low < touch && touch < high);
    let wall = |y: f64| y - y * y / (2.0 * 3.0_f64.sqrt());
    let arc = |t: f64| (t * (r * r - t * t).sqrt() + r * r * (t / r).asin()) / 2.0;
    let opened = 2.0 * (wall(high) - wall(touch) - arc(high - centre) + arc(touch - centre));
    let turn = 60.0_f64.to_radians();
    let out = fillet_edges(&body, &both(&body), r, "f").unwrap();
    adds(
        &body,
        &out,
        long * opened - LENGTH * one_round(r, turn, turn),
    );
}

/// An edge along the end of a face that one round replaces is not left sharp in silence, and is
/// rounded where the round's end runs on from a wall's.
#[test]
fn an_edge_across_the_end_of_a_face_that_goes_is_not_dropped() {
    let body = ridge(60.0, 60.0);
    let r = 1.3 * contact(60.0, 60.0);
    let [p, q] = both(&body);
    let end = edge(&body, 0.0, 0.0, 0.0);
    unsupported(&body, &[p, q, end], r, "takes face p.s5 away");

    let (sin, cos) = 60.0_f64.to_radians().sin_cos();
    let wall = edge(&body, 1.0 + 4.0 * cos, -4.0 * sin, 0.0);
    let out = fillet_edges(&body, &[p, q, end, wall], r, "f").unwrap();
    let alone = fillet_edges(&body, &[p, q], r, "f").unwrap();
    assert_eq!(check(&out), []);
    assert!(volume(&out) < volume(&alone) - 1.0);
}

/// Three narrow faces side by side, on a bar's corner and on a hole's: a ball too large for each
/// leaves one round in place of all three.
#[test]
fn one_round_takes_neighbouring_faces() {
    // One corner of a square cut three times, each cut turned 22.5° from the last.
    let turn = PI / 8.0;
    let mut points = vec![(-10.0, -10.0), (10.0, -10.0), (10.0, 5.0)];
    let mut at = Vec2::new(10.0, 5.0);
    for i in 1..4 {
        let a = PI / 2.0 + f64::from(i) * turn;
        at = at + Vec2::new(a.cos(), a.sin());
        points.push((at.x, at.y));
    }
    points.push((-10.0, at.y));
    let bar = bar(&points);
    let at_corners = |body: &Brep| -> Vec<EdgeId> {
        let corners = points[2..6].iter();
        corners
            .map(|&(x, y)| edge(body, x, y, LENGTH / 2.0))
            .collect()
    };
    // The corner the two sides beside the cuts meet in, less what the cuts took.
    let cut: Vec<(f64, f64)> = std::iter::once((10.0, at.y))
        .chain(points[2..6].iter().copied())
        .collect();
    let took: f64 = (0..5)
        .map(|i| {
            let ((a, b), (c, d)) = (cut[i], cut[(i + 1) % 5]);
            (a * d - b * c) / 2.0
        })
        .sum::<f64>()
        .abs();
    let block = primitive::block(
        &Frame::WORLD.translated(Vec3::new(-15.0, -15.0, 0.0)),
        Vec3::new(30.0, 30.0, LENGTH),
        "b",
    )
    .unwrap();
    let hole = boolean::difference(&block, &bar).unwrap();
    for r in [4.0, 6.0] {
        let want = LENGTH * (spandrel(r, PI / 2.0) - took);
        adds(
            &bar,
            &fillet_edges(&bar, &at_corners(&bar), r, "f").unwrap(),
            -want,
        );
        adds(
            &hole,
            &fillet_edges(&hole, &at_corners(&hole), r, "f").unwrap(),
            want,
        );
    }
}

/// The walls of a valley over a plate too thin to hold the corner they meet in.
#[test]
fn a_valley_whose_walls_meet_past_the_body_is_refused() {
    let body = bar(&[
        (-9.0, -0.5),
        (9.0, -0.5),
        (9.0, 4.0),
        (5.0, 4.0),
        (1.0, 0.0),
        (-1.0, 0.0),
        (-5.0, 4.0),
        (-9.0, 4.0),
    ]);
    unsupported(&body, &both(&body), 2.5, "in one round over face p.s4");
}
