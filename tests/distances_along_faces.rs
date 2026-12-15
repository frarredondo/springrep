//! Chamfers and conic rounds whose distances are measured along the face, `Measure::AlongFace`:
//! in the plane square to the edge, the contact lies the distance along the face's trace from
//! the edge, where `Measure::Straight` takes it straight. On a plane the two are one.

use springrep::{
    Error, Result,
    blend::{
        ChamferOptions, ChamferSize, Edges, FilletOptions, FilletSection, Measure, Radius,
        chamfer_with, fillet_with,
    },
    boolean::{difference, intersection, union},
    check,
    math::{Frame, Point3, Vec3},
    measure,
    primitive::{block, cylinder, sphere, torus},
    topo::{Brep, EdgeId, FaceId},
};

fn boxed(lo: [f64; 3], hi: [f64; 3], name: &str) -> Brep {
    let corner = Frame::new(Vec3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = Vec3::new(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]);
    block(&corner, size, name).unwrap()
}

fn edge(b: &Brep, at: Point3) -> EdgeId {
    let (e, off) = measure::edge_at(b, at).unwrap();
    assert!(off <= 1e-9, "{off} from an edge");
    e
}

fn along_face() -> ChamferOptions {
    ChamferOptions::default().measure(Measure::AlongFace)
}

fn sound(b: &Brep) {
    let problems = check::check(b);
    assert!(problems.is_empty(), "{:?}", problems.first());
}

fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "{got:.12} against {want:.12}: off by {:e}",
        got - want
    );
}

/// The points along the edges of `b`'s faces named for `feature` that another face shares.
fn contacts(b: &Brep, feature: &str) -> Vec<Point3> {
    let named = |f: FaceId| b.face(f).names.iter().any(|n| n.feature == feature);
    let mut points = Vec::new();
    for e in b.edge_ids() {
        let faces: Vec<FaceId> = b.edge_uses(e).iter().map(|&c| b.coedge_face(c)).collect();
        let edge = b.edge(e);
        let Some(curve) = &edge.curve else { continue };
        if faces.iter().any(|&f| named(f)) && !faces.iter().all(|&f| named(f)) {
            let (t0, t1) = edge.range;
            points.extend((1..32).map(|i| curve.eval(t0 + (t1 - t0) * i as f64 / 32.0)));
        }
    }
    points
}

#[test]
fn a_d_shaft_s_chamfer_runs_its_distance_round_the_shaft() {
    // A shaft of radius 5 along z, 20 long, with a flat at x = 3: the edge at y = 4 between them,
    // chamfered 2. On the flat the contact lies 2 from the edge; on the shaft 2 round it, a
    // chord 2·5·sin(1/5). The section taken is the triangle on the edge and the two contacts
    // with the segment between the arc and its chord, 5²/2·(θ − sin θ) with θ = 2/5.
    let (rad, flat, d) = (5.0, 3.0, 2.0);
    let shaft = cylinder(&Frame::WORLD, rad, 20.0, "shaft").unwrap();
    let body = intersection(
        &shaft,
        &boxed([-6.0, -6.0, -1.0], [flat, 6.0, 21.0], "flat"),
    )
    .unwrap();
    let e = edge(&body, Point3::new(flat, 4.0, 10.0));
    let size = ChamferSize::Distance(d);
    let out = chamfer_with(&body, Edges::Ids(&[e]), size, &along_face(), "c").unwrap();
    sound(&out);
    let theta = d / rad;
    let from = (4.0f64).atan2(flat);
    let on_shaft = [rad * (from + theta).cos(), rad * (from + theta).sin()];
    let on_flat = [flat, 4.0 - d];
    let corner = [flat, 4.0];
    let triangle = 0.5
        * ((on_flat[0] - corner[0]) * (on_shaft[1] - corner[1])
            - (on_flat[1] - corner[1]) * (on_shaft[0] - corner[0]))
            .abs();
    let segment = 0.5 * rad * rad * (theta - theta.sin());
    close(
        measure::volume(&body) - measure::volume(&out),
        20.0 * (triangle + segment),
    );
    // Straight, the contact on the shaft is further round: the chord is the distance.
    let straight = chamfer_with(
        &body,
        Edges::Ids(&[e]),
        size,
        &ChamferOptions::default(),
        "c",
    );
    assert!(measure::volume(&straight.unwrap()) < measure::volume(&out) - 1e-4);
    // Two distances: 1 along the flat and 2 round the shaft, whichever face is the first.
    let first = measure::face_at(&body, Point3::new(flat, 0.0, 10.0))
        .unwrap()
        .0;
    let two = chamfer_with(
        &body,
        Edges::OnFace(&[e], first),
        ChamferSize::Two(1.0, d),
        &along_face(),
        "c",
    )
    .unwrap();
    sound(&two);
    close(
        measure::volume(&body) - measure::volume(&two),
        20.0 * (0.5 * triangle + segment),
    );
}

/// A ball of radius 10 with a post of radius 3 standing out of it along z to 14.
fn posted_ball() -> Brep {
    let ball = sphere(&Frame::WORLD, 10.0, "ball").unwrap();
    let up = Frame::from_axis(Point3::ZERO, Vec3::Z).unwrap();
    union(&ball, &cylinder(&up, 3.0, 14.0, "post").unwrap()).unwrap()
}

/// How far round the ball from the post's foot `p` lies, where it is on the ball.
fn round_ball(p: Point3) -> Option<f64> {
    let on_ball = (p.dist(Point3::ZERO) - 10.0).abs() <= 1e-7;
    on_ball.then(|| 10.0 * ((p.x.hypot(p.y) / 10.0).asin() - (0.3f64).asin()))
}

#[test]
fn a_chamfer_round_a_post_s_foot_runs_its_distance_over_the_ball() {
    // The post's foot is a circle on the ball, whose section through the axis is a great circle:
    // the chamfer of 1 leaves the ball 1 round it from the foot, and the post 1 up it.
    let body = posted_ball();
    let foot = Point3::new(3.0, 0.0, 91f64.sqrt());
    let e = edge(&body, foot);
    let size = ChamferSize::Distance(1.0);
    let out = chamfer_with(&body, Edges::Ids(&[e]), size, &along_face(), "c").unwrap();
    sound(&out);
    let (mut on_ball, mut on_post) = (0, 0);
    for p in contacts(&out, "c") {
        match round_ball(p) {
            Some(round) => {
                assert!((round - 1.0).abs() <= 1e-7, "{p:?}: {round}");
                on_ball += 1;
            }
            None => {
                assert!((p.x.hypot(p.y) - 3.0).abs() <= 1e-7, "{p:?}");
                assert!((p.z - foot.z - 1.0).abs() <= 1e-7, "{p:?}");
                on_post += 1;
            }
        }
    }
    assert!(on_ball >= 31 && on_post >= 31, "{on_ball} and {on_post}");
}

#[test]
fn a_conic_round_s_setback_runs_over_the_ball() {
    let body = posted_ball();
    let e = edge(&body, Point3::new(3.0, 0.0, 91f64.sqrt()));
    let round = |measure| -> Result<Brep> {
        let section = FilletSection::Conic { rho: 0.5, measure };
        let options = FilletOptions::default().section(section);
        fillet_with(
            &body,
            Edges::Ids(&[e]),
            Radius::Constant(1.0),
            &options,
            "f",
        )
    };
    let out = round(Measure::AlongFace).unwrap();
    sound(&out);
    let on_ball: Vec<f64> = contacts(&out, "f")
        .into_iter()
        .filter_map(round_ball)
        .collect();
    assert!(on_ball.len() >= 31);
    for round in on_ball {
        assert!((round - 1.0).abs() <= 1e-7, "{round}");
    }
    // Straight, it is the chord that is 1.
    let straight = round(Measure::Straight).unwrap();
    for round in contacts(&straight, "f").into_iter().filter_map(round_ball) {
        assert!((round - 20.0 * (0.05f64).asin()).abs() <= 1e-7, "{round}");
    }
}

/// A block whose top is the plane z = 8 − x/4 with a hole of radius 3 down through it, its rim
/// chamfered `on_slope` on the slope and `on_wall` on the hole's wall, along each face: the rim
/// is an ellipse, along which the bevel is swept in the planes square to it. In each, the
/// contact on the slope must lie `on_slope` straight from the rim, and the contact on the wall
/// `on_wall` along the curve the plane cuts the wall in.
fn swept_round_a_hole(on_slope: f64, on_wall: f64) {
    let lean = Vec3::new(0.25, 0.0, 1.0).unit().unwrap();
    let block = boxed([-10.0, -10.0, 0.0], [10.0, 10.0, 12.0], "b");
    let above = springrep::boolean::half_space(&block, Point3::new(0.0, 0.0, 8.0), lean).unwrap();
    let rod = cylinder(&Frame::WORLD, 3.0, 12.0, "rod").unwrap();
    let body = difference(&difference(&block, &above).unwrap(), &rod).unwrap();
    let rim = |a: f64| Point3::new(3.0 * a.cos(), 3.0 * a.sin(), 8.0 - 0.75 * a.cos());
    let along = |a: f64| {
        Vec3::new(-3.0 * a.sin(), 3.0 * a.cos(), 0.75 * a.sin())
            .unit()
            .unwrap()
    };
    let e = edge(&body, rim(1.0));
    let slope = measure::face_at(&body, Point3::new(6.0, 6.0, 6.5))
        .unwrap()
        .0;
    let out = if on_slope == on_wall {
        let size = ChamferSize::Distance(on_slope);
        chamfer_with(&body, Edges::Ids(&[e]), size, &along_face(), "c")
    } else {
        let size = ChamferSize::Two(on_slope, on_wall);
        chamfer_with(&body, Edges::OnFace(&[e], slope), size, &along_face(), "c")
    }
    .unwrap();
    sound(&out);
    // The rim's point whose square plane holds `p`: where `(p − rim)·along` changes sign, near
    // the point of the rim under or beside `p`.
    let abreast = |p: Point3| {
        let at = p.y.atan2(p.x);
        let (mut lo, mut hi) = (at - 0.5, at + 0.5);
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if (p - rim(mid)).dot(along(mid)) > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    };
    let (mut slope_points, mut wall_points) = (0, 0);
    for p in contacts(&out, "c") {
        let a = abreast(p);
        let (from, t) = (rim(a), along(a));
        if (p.x.hypot(p.y) - 3.0).abs() <= 1e-6 {
            // Along the curve the plane cuts the wall in: the points of it nearest even steps
            // of the chord from the rim to `p`, by Newton's steps onto the wall and the plane.
            let onto = |mut x: Point3| {
                for _ in 0..8 {
                    let g = [x.x * x.x + x.y * x.y - 9.0, (x - from).dot(t)];
                    let wall = Vec3::new(2.0 * x.x, 2.0 * x.y, 0.0);
                    let (aa, ab, bb) = (wall.dot(wall), wall.dot(t), t.dot(t));
                    let det = aa * bb - ab * ab;
                    let (u, v) = ((bb * g[0] - ab * g[1]) / det, (aa * g[1] - ab * g[0]) / det);
                    x = x - wall * u - t * v;
                }
                x
            };
            let n = 2000;
            let step = |i: usize| onto(from + (p - from) * (i as f64 / n as f64));
            let length: f64 = (0..n).map(|i| step(i).dist(step(i + 1))).sum();
            assert!((length - on_wall).abs() <= 1e-5, "{p:?}: {length}");
            wall_points += 1;
        } else {
            let off = p.dist(from);
            assert!((off - on_slope).abs() <= 1e-5, "{p:?}: {off}");
            slope_points += 1;
        }
    }
    assert!(
        slope_points >= 31 && wall_points >= 31,
        "{slope_points} and {wall_points}"
    );
}

#[test]
fn a_chamfer_swept_round_a_rod_through_a_slope_runs_its_distance_round_the_rod() {
    swept_round_a_hole(0.75, 0.75);
}

#[test]
fn a_swept_chamfer_of_two_distances_runs_each_along_its_own_face() {
    swept_round_a_hole(0.5, 0.9);
}

#[test]
fn a_chamfer_runs_its_distance_round_a_torus_s_tube() {
    // A drum of radius 6 through a torus of that radius and tube 2: where the drum's wall comes
    // out of the tube's top, a circle about the axis, the tube's section is its own circle. The
    // chamfer of ½ leaves the tube ½ round it, a quarter radian, and the drum ½ up it.
    let ring = torus(&Frame::WORLD, 6.0, 2.0, "ring").unwrap();
    let low = Frame::from_axis(Point3::new(0.0, 0.0, -5.0), Vec3::Z).unwrap();
    let body = union(&ring, &cylinder(&low, 6.0, 10.0, "drum").unwrap()).unwrap();
    let e = edge(&body, Point3::new(6.0, 0.0, 2.0));
    let size = ChamferSize::Distance(0.5);
    let out = chamfer_with(&body, Edges::Ids(&[e]), size, &along_face(), "c").unwrap();
    sound(&out);
    let (mut on_tube, mut on_drum) = (0, 0);
    for p in contacts(&out, "c") {
        let out_from_drum = p.x.hypot(p.y) - 6.0;
        if out_from_drum > 1e-6 {
            assert!((out_from_drum.hypot(p.z) - 2.0).abs() <= 1e-7, "{p:?}");
            let round = 2.0 * out_from_drum.atan2(p.z);
            assert!((round - 0.5).abs() <= 1e-7, "{p:?}: {round}");
            on_tube += 1;
        } else {
            assert!((p.z - 2.5).abs() <= 1e-7, "{p:?}");
            on_drum += 1;
        }
    }
    assert!(on_tube >= 31 && on_drum >= 31, "{on_tube} and {on_drum}");
}

#[test]
fn a_distance_and_an_angle_are_not_measured_along_a_face() {
    let body = boxed([0.0; 3], [10.0; 3], "b");
    let e = edge(&body, Point3::new(5.0, 0.0, 10.0));
    let first = measure::face_at(&body, Point3::new(5.0, 5.0, 10.0))
        .unwrap()
        .0;
    let size = ChamferSize::DistanceAngle {
        distance: 1.0,
        angle: 0.5,
    };
    let got = chamfer_with(&body, Edges::OnFace(&[e], first), size, &along_face(), "c");
    assert!(
        matches!(&got, Err(Error::Unsupported(why)) if why.contains("measure")),
        "{got:?}"
    );
}
