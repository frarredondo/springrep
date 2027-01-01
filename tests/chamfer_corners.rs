//! Three or more chamfers meeting at a corner, closed as asked. `Corner::Point` runs the bevels'
//! planes on to where they meet. `Corner::Flat` cuts them by the plane through the points where
//! the contact lines cross on the corner's faces; `Corner::Either` builds that corner too.
//!
//! In the cube of side `d` at a corner of three square faces, with `u`, `v`, `w` the distances
//! from the three faces, the bevels take or fill where `u + v < d`, `u + w < d` or `v + w < d`,
//! all of the cube but `d³/4`; the flat corner takes or fills where `u + v + w < 2d` besides,
//! all but `d³/6`.
//!
//! Beside a cylinder the corner is the same, with a cone for the bevel round the rim. In each half
//! plane through the cylinder's axis its side, the walls, the bevels and the flat are all straight
//! lines, so what they leave there is a convex polygon, whose moment about the axis is exact; the
//! volume is that moment's integral round the axis ([`turned`]).

use springrep::{
    Error, Result,
    blend::{ChamferOptions, ChamferSize, Corner, EdgeName, Edges, chamfer_with},
    boolean::{difference, half_space, intersection, union},
    check, codec,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::block,
    profile::{NamedSegment, Profile},
    sweep::extrude,
    topo::{Brep, EdgeId},
};
use std::f64::consts::{FRAC_PI_2, PI};

fn boxed(lo: [f64; 3], hi: [f64; 3], name: &str) -> Brep {
    let corner = Frame::new(Vec3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = Vec3::new(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]);
    block(&corner, size, name).unwrap()
}

fn edges_at(b: &Brep, points: &[Point3]) -> Vec<EdgeId> {
    points
        .iter()
        .map(|&p| {
            let (e, off) = measure::edge_at(b, p).unwrap();
            assert!(off <= 1e-9, "{off} from an edge");
            e
        })
        .collect()
}

fn bevelled(b: &Brep, edges: &[EdgeId], d: f64, corner: Corner) -> Result<Brep> {
    let options = ChamferOptions::default().corner(corner);
    chamfer_with(
        b,
        Edges::Ids(edges),
        ChamferSize::Distance(d),
        &options,
        "c",
    )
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

fn has_vertex(b: &Brep, p: Point3) -> bool {
    b.vertex_ids().any(|v| b.vertex(v).point.dist(p) <= 1e-9)
}

#[test]
fn a_cube_s_corners_close_at_a_point_or_flat() {
    // A cube of 10 with every edge bevelled 2: along each edge's middle 6 the bevel takes a
    // triangle of area 2, and each corner's cube of 2 loses all but 2 at a point, all but 4/3
    // flat.
    let cube = boxed([0.0; 3], [10.0; 3], "b");
    let all: Vec<EdgeId> = cube.edge_ids().collect();
    assert_eq!(all.len(), 12);
    let point = bevelled(&cube, &all, 2.0, Corner::Point).unwrap();
    sound(&point);
    close(
        measure::volume(&point),
        1000.0 - 12.0 * 6.0 * 2.0 - 8.0 * 6.0,
    );
    assert!(has_vertex(&point, Point3::new(9.0, 9.0, 9.0)));
    assert!(has_vertex(&point, Point3::new(1.0, 1.0, 1.0)));
    assert_eq!(point.face_count(), 6 + 12);

    let flat = bevelled(&cube, &all, 2.0, Corner::Flat).unwrap();
    sound(&flat);
    close(
        measure::volume(&flat),
        1000.0 - 12.0 * 6.0 * 2.0 - 8.0 * (8.0 - 4.0 / 3.0),
    );
    for p in [[8.0, 8.0, 10.0], [8.0, 10.0, 8.0], [10.0, 8.0, 8.0]] {
        assert!(has_vertex(&flat, Point3::new(p[0], p[1], p[2])));
    }
    assert!(!has_vertex(&flat, Point3::new(9.0, 9.0, 9.0)));
    assert_eq!(flat.face_count(), 6 + 12 + 8);
    // Left to the kernel, the corner is the flat one.
    let bytes = |corner| codec::to_bytes(&[bevelled(&cube, &all, 2.0, corner).unwrap()]);
    assert!(bytes(Corner::Either) == bytes(Corner::Flat));
}

fn half_cylinder(height: f64) -> Brep {
    use springrep::profile::NamedSegment;
    use std::f64::consts::{FRAC_PI_2, PI};

    let half = Profile::outline(vec![
        NamedSegment::arc(Vec2::ZERO, 10.0, -FRAC_PI_2, PI, "round"),
        NamedSegment::line(Vec2::new(0.0, 10.0), Vec2::new(0.0, -10.0), "flat"),
    ]);
    extrude(&half, &Frame::WORLD, height, "p").unwrap()
}

#[test]
fn three_chamfers_beside_a_round_wall_meet_at_a_point_or_flat() {
    let body = half_cylinder(10.0);
    let picks = [[10.0, 0.0, 10.0], [0.0, 0.0, 10.0], [0.0, 10.0, 5.0]]
        .map(|[x, y, z]| Point3::new(x, y, z));
    let edges = edges_at(&body, &picks);
    // At z = 9 + t the rim and straight bevels keep the disc of radius 10 − t from x = t.
    // The upright bevel joins (0, 9) to (√0.9975, 9.95), a unit chord from (0, 10).
    // The flat passes through that line at t = 0 and (1, √80) at t = 1.
    let m = 0.95 / 0.9975_f64.sqrt();
    for corner in [Corner::Point, Corner::Flat] {
        let b = bevelled(&body, &edges, 1.0, corner).unwrap();
        sound(&b);
        let fall = if corner == Corner::Flat {
            assert!(has_vertex(&b, Point3::new(1.0, 80f64.sqrt(), 10.0)));
            9.0 + m - 80f64.sqrt()
        } else {
            0.0
        };
        let area = |t: f64| {
            let (r, h) = (10.0 - t, 9.0 - fall * t);
            // Above y = 0 the line h + mx bounds the slice until it meets the circle at x.
            // Below it the whole circular segment stays.
            let x = (((1.0 + m * m) * r * r - h * h).sqrt() - m * h) / (1.0 + m * m);
            let x = x.max(t);
            let segment = |a: f64| (r * r * (a / r).acos() - a * (r * r - a * a).sqrt()) / 2.0;
            segment(t) + segment(x) + (x - t) * (h + m * (x + t) / 2.0)
        };
        let n = 8192;
        let top = (0..n)
            .map(|i| area((i as f64 + 0.5) / n as f64))
            .sum::<f64>()
            / n as f64;
        close(measure::volume(&b), 9.0 * area(0.0) + top);
    }
}

#[test]
fn a_flat_corner_takes_the_whole_tip_of_unequal_chamfers_on_a_rim() {
    let names = [
        ("p.round", "p.end"),
        ("p.end", "p.flat"),
        ("p.round", "p.flat"),
    ]
    .map(|(a, b)| EdgeName { a, b, exact: true });
    let b = chamfer_with(
        &half_cylinder(10.0),
        Edges::Names(&names),
        ChamferSize::Two(9.0, 0.1),
        &ChamferOptions::default().corner(Corner::Flat),
        "c",
    )
    .unwrap();
    sound(&b);
    assert_eq!(b.solid_ids().count(), 1);
}

#[test]
fn a_flat_corner_on_a_short_round_boss_spares_the_plate() {
    let plate = boxed([-5.0, -15.0, -5.0], [15.0, 15.0, 0.0], "plate");
    let body = union(&plate, &half_cylinder(1.0)).unwrap();
    let picks =
        [[10.0, 0.0, 1.0], [0.0, 0.0, 1.0], [0.0, 10.0, 0.5]].map(|[x, y, z]| Point3::new(x, y, z));
    let b = bevelled(&body, &edges_at(&body, &picks), 1.0, Corner::Flat).unwrap();
    sound(&b);
    close(
        measure::volume(&intersection(&b, &plate).unwrap()),
        20.0 * 30.0 * 5.0,
    );
}

#[test]
fn a_concave_corner_fills_to_a_point_or_flat() {
    // A cube of 10 less the cube of 5 in one corner: three concave edges 5 long meet at
    // (5, 5, 5). Bevelled 1, each fills a triangle of area ½ along its outer 4, and the corner's
    // unit cube fills by ¾ at a point, by ⅚ flat.
    let body = difference(
        &boxed([0.0; 3], [10.0; 3], "b"),
        &boxed([5.0; 3], [10.0; 3], "c"),
    )
    .unwrap();
    let three = edges_at(
        &body,
        &[
            Point3::new(8.0, 5.0, 5.0),
            Point3::new(5.0, 8.0, 5.0),
            Point3::new(5.0, 5.0, 8.0),
        ],
    );
    let point = bevelled(&body, &three, 1.0, Corner::Point).unwrap();
    sound(&point);
    close(measure::volume(&point), 875.0 + 3.0 * 4.0 * 0.5 + 0.75);
    assert!(has_vertex(&point, Point3::new(5.5, 5.5, 5.5)));
    let flat = bevelled(&body, &three, 1.0, Corner::Flat).unwrap();
    sound(&flat);
    close(measure::volume(&flat), 875.0 + 3.0 * 4.0 * 0.5 + 5.0 / 6.0);
    assert!(!has_vertex(&flat, Point3::new(5.5, 5.5, 5.5)));
}

/// A pyramid on the rectangle |x| ≤ 4, |y| ≤ 2 with its apex 3 above the middle, and the
/// outward normals of its four slanted sides.
fn pyramid() -> (Brep, [Vec3; 4]) {
    let normals = [
        Vec3::new(3.0, 0.0, 4.0),
        Vec3::new(0.0, 3.0, 2.0),
        Vec3::new(-3.0, 0.0, 4.0),
        Vec3::new(0.0, -3.0, 2.0),
    ]
    .map(|n| n.unit().unwrap());
    let apex = Point3::new(0.0, 0.0, 3.0);
    let mut body = boxed([-4.0, -2.0, 0.0], [4.0, 2.0, 4.0], "p");
    for n in normals {
        body = intersection(&body, &half_space(&body, apex, -n).unwrap()).unwrap();
    }
    (body, normals)
}

#[test]
fn four_chamfers_at_an_apex_meet_at_a_point_where_no_flat_closes_them() {
    // The four slanted edges of a pyramid on a rectangle, bevelled ½. Their contact lines cross
    // on the four sides at points of no one plane, so no flat closes them; run on, the bevels
    // take what lies past each of their planes: through the points ½ from the edge on its two
    // sides.
    let (body, normals) = pyramid();
    let apex = Point3::new(0.0, 0.0, 3.0);
    let d = 0.5;
    let feet = [[4.0, 2.0], [-4.0, 2.0], [-4.0, -2.0], [4.0, -2.0]];
    let slanted: Vec<Point3> = feet
        .iter()
        .map(|f| (apex + Vec3::new(f[0], f[1], 0.0)) * 0.5)
        .collect();
    let edges = edges_at(&body, &slanted);
    let mut want = body.clone();
    for (k, f) in feet.iter().enumerate() {
        let along = (Vec3::new(f[0], f[1], 0.0) - apex).unit().unwrap();
        // The two sides the edge lies between, and the way into each from the edge.
        let sides = [normals[k], normals[(k + 1) % 4]];
        let inward = |n: Vec3, other: Vec3| {
            let m = n.cross(along).unit().unwrap();
            if m.dot(other) < 0.0 { m } else { -m }
        };
        let a = apex + inward(sides[0], sides[1]) * d;
        let b = apex + inward(sides[1], sides[0]) * d;
        let mut out = along.cross(b - a).unit().unwrap();
        if out.dot(sides[0] + sides[1]) < 0.0 {
            out = -out;
        }
        want = intersection(&want, &half_space(&want, a, -out).unwrap()).unwrap();
    }
    let point = bevelled(&body, &edges, d, Corner::Point).unwrap();
    sound(&point);
    close(measure::volume(&point), measure::volume(&want));
    assert!(measure::volume(&point) < measure::volume(&body) - 0.1);
    for corner in [Corner::Flat, Corner::Either] {
        let refused = bevelled(&body, &edges, d, corner);
        assert!(matches!(refused, Err(Error::Unsupported(_))), "{refused:?}");
    }
}

#[test]
fn a_flat_corner_fits_an_upright_shorter_than_twice_the_setback() {
    // A 10 by 10 plate `h` thick, the edges of its top and uprights bevelled 1. The plane of a
    // flat corner meets an upright 2 down, past the end of a shorter one, but the corner's face
    // goes no further down than the upright's bevel starts, 1. One corner's three bevels take ½
    // from each edge past its cube of 1, and the flat corner takes ⅚ of the cube.
    let top = |x: f64, y: f64, h: f64| Point3::new(x, y, h);
    for h in [1.0, 1.1, 1.5, 1.99, 2.0, 3.0] {
        let plate = boxed([0.0; 3], [10.0, 10.0, h], "b");
        let mid = h / 2.0;
        let one = [top(5.0, 10.0, h), top(10.0, 5.0, h), top(10.0, 10.0, mid)];
        let got = bevelled(&plate, &edges_at(&plate, &one), 1.0, Corner::Flat).unwrap();
        sound(&got);
        close(
            measure::volume(&got),
            100.0 * h - 9.0 - (h - 1.0) / 2.0 - 5.0 / 6.0,
        );
        for p in [[9.0, 9.0, h], [9.0, 10.0, h - 1.0], [10.0, 9.0, h - 1.0]] {
            assert!(has_vertex(&got, Point3::new(p[0], p[1], p[2])), "{p:?}");
        }
        // Two corners share an edge, then all four round the top.
        let two = [&one[..], &[top(0.0, 5.0, h), top(0.0, 10.0, mid)]].concat();
        let got = bevelled(&plate, &edges_at(&plate, &two), 1.0, Corner::Flat).unwrap();
        sound(&got);
        close(
            measure::volume(&got),
            100.0 * h - 4.0 - 9.0 - (h - 1.0) - 5.0 / 3.0,
        );
        let four = [
            &two[..],
            &[top(5.0, 0.0, h), top(0.0, 0.0, mid), top(10.0, 0.0, mid)],
        ]
        .concat();
        let got = bevelled(&plate, &edges_at(&plate, &four), 1.0, Corner::Flat).unwrap();
        sound(&got);
        close(
            measure::volume(&got),
            100.0 * h - 16.0 - 2.0 * (h - 1.0) - 10.0 / 3.0,
        );
    }
}

#[test]
fn a_flat_corner_on_a_short_upright_builds_at_any_size() {
    // The plate as thick as the setback and half as thick again: what one corner takes goes as
    // the cube of the size.
    for s in [0.01, 0.1, 1.0, 20.0, 21.0, 30.0, 100.0] {
        for h in [1.0, 1.5] {
            let plate = boxed([0.0; 3], [10.0 * s, 10.0 * s, h * s], "b");
            let three = [[5.0, 10.0, h], [10.0, 5.0, h], [10.0, 10.0, h / 2.0]]
                .map(|p| Point3::new(p[0], p[1], p[2]) * s);
            let got = bevelled(&plate, &edges_at(&plate, &three), s, Corner::Flat).unwrap();
            sound(&got);
            let want = 100.0 * h - 9.0 - (h - 1.0) / 2.0 - 5.0 / 6.0;
            close(measure::volume(&got) / s.powi(3), want);
        }
    }
}

#[test]
fn a_flat_corner_is_refused_where_its_bevels_cross_past_an_upright() {
    // The plate is thinner than the setback, so the bevels' contact lines cross below it.
    for h in [0.5, 0.9, 0.999] {
        let plate = boxed([0.0; 3], [10.0, 10.0, h], "b");
        let three = [
            Point3::new(5.0, 10.0, h),
            Point3::new(10.0, 5.0, h),
            Point3::new(10.0, 10.0, h / 2.0),
        ];
        let refused = bevelled(&plate, &edges_at(&plate, &three), 1.0, Corner::Flat);
        assert!(
            matches!(&refused, Err(Error::Unsupported(why)) if why.contains("runs past the end")),
            "{refused:?}"
        );
    }
}

#[test]
fn a_flat_corner_on_a_short_upright_leaves_the_floor_and_the_opening() {
    // A boss 1½ high on a plate: the flat corner's plane runs into the plate, which keeps all it
    // has. A pocket 1½ deep: the plane runs out of the opening, and fills nothing past it.
    let (d, h) = (1.0, 1.5);
    let picks = |z: f64, rim: f64| {
        [
            Point3::new(10.0, 15.0, z),
            Point3::new(15.0, 10.0, z),
            Point3::new(15.0, 15.0, (z + rim) / 2.0),
        ]
    };
    let takes = 9.0 + (h - 1.0) / 2.0 + 5.0 / 6.0;
    let plate = boxed([0.0; 3], [20.0, 20.0, 5.0], "plate");
    let boss = boxed([5.0, 5.0, 5.0], [15.0, 15.0, 5.0 + h], "boss");
    let body = union(&plate, &boss).unwrap();
    let edges = edges_at(&body, &picks(5.0 + h, 5.0));
    let got = bevelled(&body, &edges, d, Corner::Flat).unwrap();
    sound(&got);
    close(measure::volume(&got), 2000.0 + 100.0 * h - takes);

    let hole = boxed([5.0, 5.0, 5.0 - h], [15.0, 15.0, 5.0], "hole");
    let body = difference(&plate, &hole).unwrap();
    let edges = edges_at(&body, &picks(5.0 - h, 5.0));
    let got = bevelled(&body, &edges, d, Corner::Flat).unwrap();
    sound(&got);
    close(measure::volume(&got), 2000.0 - 100.0 * h + takes);
}

#[test]
fn a_crossing_on_another_face_does_not_hold_a_flat_corner() {
    // A plate thinner than the setback, whose bevels cross below its two sides, on fins that stand
    // under it in those sides' planes, clear of the corner.
    for h in [0.9, 0.99] {
        let parts = [
            boxed([0.0; 3], [10.0, 10.0, h], "plate"),
            boxed([2.0, 2.0, -1.0], [8.0, 8.0, 0.0], "under"),
            boxed([0.0, 0.0, -1.0], [2.0, 2.0, -0.5], "bridge"),
            boxed([0.5, -0.5, -0.5], [1.5, 0.0, 0.0], "front"),
            boxed([-0.5, 0.5, -0.5], [0.0, 1.5, 0.0], "left"),
        ];
        let body = parts.into_iter().reduce(|a, b| union(&a, &b).unwrap());
        let body = body.unwrap();
        for p in [[1.0, 0.0, h - 1.0], [0.0, 1.0, h - 1.0]] {
            let (_, off) = measure::face_at(&body, Point3::new(p[0], p[1], p[2])).unwrap();
            assert!(off <= 1e-9, "{off} from the body");
        }
        let three = [[5.0, 0.0, h], [0.0, 5.0, h], [0.0, 0.0, h / 2.0]]
            .map(|p| Point3::new(p[0], p[1], p[2]));
        let refused = bevelled(&body, &edges_at(&body, &three), 1.0, Corner::Flat);
        assert!(
            matches!(&refused, Err(Error::Unsupported(why)) if why.contains("runs past the end")),
            "{refused:?}"
        );
    }
}

#[test]
fn a_flat_corner_beside_a_wall_leaves_it_where_another_runs_past_an_edge() {
    // Two posts on a plate, 1½ and 3 high, and a wall 0.2 from the higher one's corner, all in one
    // call: only the lower one's plane runs past its upright, and the wall is left whole.
    let parts = [
        boxed([0.0; 3], [40.0, 30.0, 5.0], "plate"),
        boxed([2.0, 5.0, 5.0], [12.0, 15.0, 6.5], "low"),
        boxed([25.0, 10.0, 5.0], [35.0, 20.0, 8.0], "high"),
        boxed([19.8, 7.0, 5.0], [24.8, 23.0, 13.0], "wall"),
    ];
    let body = parts.into_iter().reduce(|a, b| union(&a, &b).unwrap());
    let body = body.unwrap();
    let picks = [
        [7.0, 5.0, 6.5],
        [2.0, 10.0, 6.5],
        [2.0, 5.0, 5.75],
        [30.0, 10.0, 8.0],
        [25.0, 15.0, 8.0],
        [25.0, 10.0, 6.5],
    ]
    .map(|p| Point3::new(p[0], p[1], p[2]));
    let got = bevelled(&body, &edges_at(&body, &picks), 1.0, Corner::Flat).unwrap();
    sound(&got);
    let takes = |h: f64| 9.0 + (h - 1.0) / 2.0 + 5.0 / 6.0;
    close(
        measure::volume(&got),
        6000.0 + 150.0 + 300.0 + 640.0 - takes(1.5) - takes(3.0),
    );
}

/// What the convex `body` keeps of a corner at `p`, whose three edges leave along `along`, once
/// each is bevelled `d` and the corner closed flat: what lies short of the four planes.
fn flat_cut(body: &Brep, p: Point3, along: [Vec3; 3], d: f64) -> Brep {
    // On the face between two edges, the lines `d` in from each cross here.
    let cross = |i: usize, j: usize| {
        let sine = along[i].cross(along[j]).norm();
        p + (along[i] + along[j]) * (d / sine)
    };
    let at = [cross(1, 2), cross(2, 0), cross(0, 1)];
    let flat = (at[1] - at[0]).cross(at[2] - at[0]);
    let bevel = |k: usize| {
        let (a, b) = (at[(k + 1) % 3], at[(k + 2) % 3]);
        (a, along[k].cross(b - a))
    };
    let mut kept = body.clone();
    for (a, n) in [(at[0], flat), bevel(0), bevel(1), bevel(2)] {
        let n = n.unit().unwrap();
        let away = if (p - a).dot(n) > 0.0 { -n } else { n };
        kept = intersection(&kept, &half_space(&kept, a, away).unwrap()).unwrap();
    }
    kept
}

#[test]
fn a_flat_corner_at_a_slight_kink_keeps_to_its_corner() {
    // A wall's upright runs up 2 from a kink and down 4, leaning 0.3, so a pick of the upper
    // part and of the kink's edge takes the lower part too. The corner's plane stands almost
    // along the uprights and meets the upper one 10 up, and the lower bevel runs about as far
    // before it leaves it; the corner's face is within 0.6 of the kink. The wall stands alone,
    // hangs from a plate its top ends on, and is a pocket opening there, square and turned, from a
    // tenth of that size to thirty times it.
    let turned = Frame::new(
        Vec3::new(3.0, -2.0, 7.0),
        Vec3::new(1.0, 2.0, 2.0).unit().unwrap(),
        Vec3::new(2.0, 1.0, -2.0).unit().unwrap(),
    )
    .unwrap();
    for (frame, s) in [0.1, 1.0, 5.0, 30.0]
        .map(|s| [(Frame::WORLD, s), (turned, s)])
        .concat()
    {
        let d = 0.4 * s;
        let corners = [[0.0, 0.0], [0.3, -4.0], [5.0, -4.0], [5.0, 2.0], [0.0, 2.0]];
        let side = Profile::polygon(
            &corners.map(|[x, y]| Vec2::new(x, y) * s),
            &["lean", "foot", "back", "top", "front"],
        );
        let wall = extrude(&side, &frame, 10.0 * s, "wall").unwrap();
        let world = |x: f64, y: f64, z: f64| frame.to_world(Vec3::new(x, y, z) * s);
        let kink = world(0.0, 0.0, 10.0);
        let to = |p: Point3| (p - kink).unit().unwrap();
        let along = [
            to(world(0.0, 2.0, 10.0)),
            to(world(0.0, 0.0, 0.0)),
            to(world(0.3, -4.0, 10.0)),
        ];
        let takes = measure::volume(&wall) - measure::volume(&flat_cut(&wall, kink, along, d));
        assert!(takes > 0.5 * s.powi(3));
        let picks = [world(0.0, 1.0, 10.0), world(0.0, 0.0, 5.0)];
        let slab = |y: f64, name: &str| {
            let at = Frame::new(world(-10.0, y, -10.0), frame.z, frame.x).unwrap();
            block(&at, Vec3::new(30.0, 8.0, 30.0) * s, name).unwrap()
        };
        let hung = union(&wall, &slab(2.0, "plate")).unwrap();
        let pocket = difference(&slab(-6.0, "stock"), &wall).unwrap();
        for (body, sign) in [(&wall, -1.0), (&hung, -1.0), (&pocket, 1.0)] {
            let got = bevelled(body, &edges_at(body, &picks), d, Corner::Flat).unwrap();
            sound(&got);
            close(measure::volume(&got), measure::volume(body) + sign * takes);
            // Three bevels and the corner.
            assert_eq!(got.face_count(), body.face_count() + 4);
        }
    }
}

/// One side of a surface that every half plane through the z axis meets in a straight line: at the
/// angle `t` about it, `from ≤ t ≤ to`, the points at `r` and `z` with `a(t)·r + b·z ≤ c`. A plane
/// has the normal `(n.x, n.y, b)` and `a = n·(cos t, sin t)`; a cone or cylinder about the axis has
/// the one `a` all round.
#[derive(Clone, Copy)]
struct Side {
    n: Vec2,
    round: bool,
    b: f64,
    c: f64,
    from: f64,
    to: f64,
}

impl Side {
    fn plane(n: Vec3, on: Point3) -> Side {
        Side {
            n: Vec2::new(n.x, n.y),
            round: false,
            b: n.z,
            c: n.dot(on),
            from: f64::NEG_INFINITY,
            to: f64::INFINITY,
        }
    }

    /// The plane through three points, keeping the side `away` is not on.
    fn through(p: [Point3; 3], away: Point3) -> Side {
        let n = (p[1] - p[0]).cross(p[2] - p[0]).unit().unwrap();
        Side::plane(if n.dot(away - p[0]) > 0.0 { n } else { -n }, p[0])
    }

    fn round(a: f64, b: f64, c: f64) -> Side {
        Side {
            n: Vec2::new(a, 0.0),
            round: true,
            b,
            c,
            from: f64::NEG_INFINITY,
            to: f64::INFINITY,
        }
    }

    fn on_from(self, from: f64) -> Side {
        Side { from, ..self }
    }

    fn up_to(self, to: f64) -> Side {
        Side { to, ..self }
    }

    fn over(&self, p: Vec2, t: f64) -> f64 {
        let a = if self.round {
            self.n.x
        } else {
            self.n.x * t.cos() + self.n.y * t.sin()
        };
        a * p.x + self.b * p.y - self.c
    }

    fn off(&self, p: Point3) -> f64 {
        self.over(Vec2::new(p.x.hypot(p.y), p.z), p.y.atan2(p.x))
    }
}

/// `∬ r dr dz` over what the `sides` leave of `0 ≤ r ≤ 100`, `0 ≤ z ≤ h` at the angle `t`.
fn moment(sides: &[Side], h: f64, t: f64) -> f64 {
    let mut left = [[0.0, 0.0], [100.0, 0.0], [100.0, h], [0.0, h]]
        .map(|p| Vec2::new(p[0], p[1]))
        .to_vec();
    for s in sides.iter().filter(|s| s.from <= t && t <= s.to) {
        let mut kept = Vec::new();
        for (k, &p) in left.iter().enumerate() {
            let q = left[(k + 1) % left.len()];
            let (a, b) = (s.over(p, t), s.over(q, t));
            if a <= 0.0 {
                kept.push(p);
            }
            if a * b < 0.0 {
                kept.push(p + (q - p) * (a / (a - b)));
            }
        }
        left = kept;
    }
    let around = left.iter().zip(left.iter().cycle().skip(1));
    around.map(|(p, q)| p.cross(*q) * (p.x + q.x)).sum::<f64>() / 6.0
}

/// The volume the `sides` leave between the least and the greatest of the angles `at`: the
/// moments' integral by Gauss's rule of five points, halved until it settles. The angles are those
/// of the edges along the axis, where the moment turns sharply, which the rule cannot be trusted to
/// notice inside a piece; the pieces shorten toward each to miss none of the small faces there.
fn turned(sides: &[Side], h: f64, at: &[f64]) -> f64 {
    fn piece(f: &dyn Fn(f64) -> f64, a: f64, b: f64) -> f64 {
        let (x1, x2) = (0.538_469_310_105_683_1, 0.906_179_845_938_664);
        let (w1, w2) = (0.478_628_670_499_366_47, 0.236_926_885_056_189_08);
        let (m, r) = (0.5 * (a + b), 0.5 * (b - a));
        let two = |x: f64| f(m - r * x) + f(m + r * x);
        r * (128.0 / 225.0 * f(m) + w1 * two(x1) + w2 * two(x2))
    }
    fn settle(f: &dyn Fn(f64) -> f64, a: f64, b: f64, whole: f64, depth: usize) -> f64 {
        let m = 0.5 * (a + b);
        let (l, r) = (piece(f, a, m), piece(f, m, b));
        if depth == 0 || (l + r - whole).abs() <= 1e-13 {
            return l + r;
        }
        settle(f, a, m, l, depth - 1) + settle(f, m, b, r, depth - 1)
    }
    let f = |t: f64| moment(sides, h, t);
    let mut at = at.to_vec();
    at.sort_by(f64::total_cmp);
    let step = |k: i32| (f64::from(k) / 40.0).powi(2) * (3.0 - f64::from(k) / 20.0);
    let mut ends: Vec<f64> = Vec::new();
    for w in at.windows(2) {
        ends.extend((0..=40).map(|k| w[0] + (w[1] - w[0]) * step(k)));
    }
    ends.windows(2)
        .map(|w| settle(&f, w[0], w[1], piece(&f, w[0], w[1]), 30))
        .sum()
}

/// A prism 20 high whose upright at `(10, 0)` lies between the cylinder of radius 10 about the z
/// axis, `round`, and a wall that leaves it at the angle `lean` to the cylinder, `flat`; the
/// cylinder's inside, or its outside where `hollow`. The other walls stand clear of the corner. The
/// wall ends short of where it would come back out of the cylinder, but on a `wedge` of the inside,
/// whose other walls run to the axis, it carries on past it.
struct Beside {
    hollow: bool,
    lean: f64,
    wedge: bool,
}

/// The setbacks of a corner's three bevels: the rim's on the top and the cylinder, the top edge's
/// on the top and the wall, the upright's on the wall and the cylinder.
struct Setbacks {
    rim: [f64; 2],
    top: [f64; 2],
    upright: [f64; 2],
}

impl Setbacks {
    /// `[a, b]` or `[b, a]` for each edge, as `turned` says.
    fn new([a, b]: [f64; 2], turned: [bool; 3]) -> Setbacks {
        let [rim, top, upright] = turned.map(|t| if t { [b, a] } else { [a, b] });
        Setbacks { rim, top, upright }
    }
}

const HIGH: f64 = 20.0;
const RADIUS: f64 = 10.0;

impl Beside {
    fn new(hollow: bool, degrees: f64) -> Beside {
        Beside {
            hollow,
            lean: degrees.to_radians(),
            wedge: false,
        }
    }

    /// A wedge whose wall runs off the cylinder at the slight `kink`.
    fn wedge(kink: f64) -> Beside {
        Beside {
            hollow: false,
            lean: PI - kink,
            wedge: true,
        }
    }

    /// The way the wall leaves the corner.
    fn along(&self) -> Vec2 {
        let (sin, cos) = self.lean.sin_cos();
        Vec2::new(if self.hollow { sin } else { -sin }, cos)
    }

    /// The outline from the far end of the arc on round to the corner.
    fn points(&self) -> Vec<Vec2> {
        let corner = Vec2::new(RADIUS, 0.0);
        let round = |t: f64| Vec2::new(t.cos(), t.sin()) * RADIUS;
        if self.hollow {
            let far = round((PI - self.lean).min(100f64.to_radians()));
            vec![far, far * 4.0, corner + self.along() * 30.0, corner]
        } else if self.wedge {
            vec![round(1.2), Vec2::ZERO, corner + self.along() * 6.0, corner]
        } else {
            let chord = 2.0 * RADIUS * self.lean.sin();
            let end = corner + self.along() * (0.75 * chord);
            vec![round(self.lean), end, corner]
        }
    }

    fn prism(&self, frame: &Frame) -> Brep {
        let points = self.points();
        let far = points[0];
        let mut outline = vec![NamedSegment::arc(
            Vec2::ZERO,
            RADIUS,
            0.0,
            far.y.atan2(far.x),
            "round",
        )];
        let names = ["flat", "far", "side"];
        for (k, w) in points.windows(2).enumerate() {
            let name = names[points.len() - 2 - k];
            outline.push(NamedSegment::line(w[0], w[1], name));
        }
        if self.hollow {
            outline.reverse();
            outline.iter_mut().for_each(|s| s.segment.reverse());
        }
        extrude(&Profile::outline(outline), frame, HIGH, "p").unwrap()
    }

    /// The sides of its walls, the one at the corner first, and the angles of its uprights, which
    /// it lies between, or all round.
    fn sides(&self) -> (Vec<Side>, Vec<f64>) {
        let points = self.points();
        let turn = if self.hollow { -1.0 } else { 1.0 };
        let mut sides: Vec<Side> = points
            .windows(2)
            .map(|w| {
                let d = (w[1] - w[0]) * turn;
                let n = Vec3::new(d.y, -d.x, 0.0).unit().unwrap();
                Side::plane(n, Point3::new(w[0].x, w[0].y, 0.0))
            })
            .rev()
            .collect();
        let round = Side::round(turn, 0.0, turn * RADIUS);
        sides.push(if self.wedge {
            round.on_from(0.0)
        } else {
            round
        });
        let mut angles: Vec<f64> = points.iter().map(|p| p.y.atan2(p.x)).collect();
        if !self.hollow {
            angles.extend([-PI, PI]);
        }
        (sides, angles)
    }

    /// Where the contact lines cross: on the top, the wall and the cylinder. Where the two on the
    /// top do not, the point of the straight one nearest the axis stands in.
    fn crossings(&self, s: &Setbacks) -> [Point3; 3] {
        let u = self.along();
        let corner = Vec2::new(RADIUS, 0.0);
        // The wall's normal into the material, and the circle's radius where the rim's bevel
        // meets the top: the point `top[0]` in from the wall on it, the nearer of two.
        let inward = if self.hollow { u.perp() } else { -u.perp() };
        let r = RADIUS + if self.hollow { s.rim[0] } else { -s.rim[0] };
        let in_from = corner + inward * s.top[0];
        let (b, c) = (in_from.dot(u), in_from.dot(in_from) - r * r);
        let root = (b * b - c).max(0.0).sqrt();
        let near = [-b - root, -b + root].map(|t| in_from + u * t);
        let [p, q] = near.map(|p| (p - corner).norm());
        let top = if p < q { near[0] } else { near[1] };
        let wall = corner + u * s.upright[0];
        let t = 2.0 * (s.upright[1] / (2.0 * RADIUS)).asin();
        [
            Point3::new(top.x, top.y, HIGH),
            Point3::new(wall.x, wall.y, HIGH - s.top[1]),
            Point3::new(RADIUS * t.cos(), RADIUS * t.sin(), HIGH - s.rim[1]),
        ]
    }

    /// The sides the rim's, the top edge's and the upright's bevels leave, and the flat's. The rim's
    /// ends at the top edge's, short of a wall that comes back out of the cylinder. Past the corner
    /// the upright's plane and the flat's run on through the hollow and out of it.
    fn cuts(&self, s: &Setbacks) -> [Side; 4] {
        let turn = if self.hollow { -1.0 } else { 1.0 };
        let [top, wall, round] = self.crossings(s);
        let corner = Point3::new(RADIUS, 0.0, HIGH);
        let [a, b] = s.rim;
        let rim = Side::round(turn / a, 1.0 / b, turn * RADIUS / a + HIGH / b - 1.0);
        let u = self.along();
        let along = Vec3::new(u.x, u.y, 0.0);
        let end = |p: Point3| if self.hollow { p.y.atan2(p.x) } else { PI };
        let last = end(wall).max(end(round));
        let miter = top.y.atan2(top.x).min(0.0);
        [
            if self.wedge { rim.on_from(miter) } else { rim },
            Side::through([top, wall, wall + along], corner),
            Side::through([wall, round, wall + Vec3::Z], corner).up_to(last),
            Side::through([top, wall, round], corner).up_to(last.max(end(top))),
        ]
    }

    /// `frame`'s prism with the corner's three edges bevelled, or the pocket it leaves in a block
    /// around it, and what it was before.
    fn bevelled(
        &self,
        s: &Setbacks,
        corner: Corner,
        frame: &Frame,
        pocket: bool,
    ) -> (Brep, Result<Brep>) {
        let mut body = self.prism(frame);
        if pocket {
            let at = frame.translated((frame.x + frame.y) * -60.0);
            let stock = block(&at, Vec3::new(120.0, 120.0, HIGH + 5.0), "stock").unwrap();
            body = difference(&stock, &body).unwrap();
        }
        let [first, second] = s.rim;
        let pair = |setback: [f64; 2], a: &'static str, b: &'static str| {
            assert!(setback == s.rim || setback == [second, first]);
            let (a, b) = if setback == s.rim { (a, b) } else { (b, a) };
            EdgeName { a, b, exact: true }
        };
        let pairs = [
            pair(s.rim, "p.end", "p.round"),
            pair(s.top, "p.end", "p.flat"),
            pair(s.upright, "p.flat", "p.round"),
        ];
        let size = if first == second {
            ChamferSize::Distance(first)
        } else {
            ChamferSize::Two(first, second)
        };
        let options = ChamferOptions::default().corner(corner);
        let got = chamfer_with(&body, Edges::Names(&pairs), size, &options, "c");
        (body, got)
    }

    /// What the bevels take from the prism, and what the flat takes besides. Closed flat, the rim's
    /// bevel ends at the top edge's, and takes nothing further round behind the corner.
    fn takes(&self, s: &Setbacks) -> [f64; 2] {
        let (sides, mut angles) = self.sides();
        angles.extend(self.crossings(s).map(|p| p.y.atan2(p.x)));
        let [rim, top, upright, flat] = self.cuts(s);
        let whole = turned(&sides, HIGH, &angles);
        let left = turned(&[&sides[..], &[rim, top, upright]].concat(), HIGH, &angles);
        let miter = self.crossings(s)[0];
        let short = rim.on_from(miter.y.atan2(miter.x).min(0.0));
        let both = [&sides[..], &[short, top, upright, flat]].concat();
        [whole - left, left - turned(&both, HIGH, &angles)]
    }
}

fn flats(b: &Brep) -> usize {
    b.face_ids()
        .filter(|&f| b.face(f).names.iter().any(|n| n.to_string() == "c.corner"))
        .count()
}

#[test]
fn a_corner_beside_a_round_wall_closes_at_a_point_or_flat() {
    // The wall square to the cylinder, and leaning either way; the cylinder's inside and its
    // outside; one distance and two, each edge's either way round; standing in the frame and out
    // of it; and the pockets the prisms leave, which the bevels fill as they cut the prisms.
    let turned_frame = Frame::new(
        Vec3::new(3.0, -2.0, 7.0),
        Vec3::new(1.0, 2.0, 2.0).unit().unwrap(),
        Vec3::new(2.0, 1.0, -2.0).unit().unwrap(),
    )
    .unwrap();
    let sizes = [
        Setbacks::new([1.0, 1.0], [false; 3]),
        Setbacks::new([0.2, 0.2], [false; 3]),
        Setbacks::new([3.0, 3.0], [false; 3]),
        Setbacks::new([0.6, 1.2], [false, false, true]),
        Setbacks::new([1.2, 0.6], [false, true, false]),
    ];
    for hollow in [false, true] {
        for degrees in [75.0, 90.0, 115.0] {
            let beside = Beside::new(hollow, degrees);
            for (n, s) in sizes.iter().enumerate() {
                let [bevels, more] = beside.takes(s);
                assert!(bevels > 0.0 && more > 0.0);
                let frame = [Frame::WORLD, turned_frame][n % 2];
                for pocket in [false, true] {
                    let sign = if pocket { 1.0 } else { -1.0 };
                    let (body, point) = beside.bevelled(s, Corner::Point, &frame, pocket);
                    let point = point.unwrap();
                    sound(&point);
                    close(
                        measure::volume(&point),
                        measure::volume(&body) + sign * bevels,
                    );
                    // The three bevels, which meet at one vertex.
                    assert_eq!(point.face_count(), body.face_count() + 3);
                    let cuts = beside.cuts(s);
                    let on_all = |p: Point3| cuts[..3].iter().all(|c| c.off(p).abs() <= 1e-9);
                    let local = |b: &Brep| -> Vec<Point3> {
                        let points = b.vertex_ids().map(|v| b.vertex(v).point);
                        points.map(|p| frame.to_local(p)).collect()
                    };
                    assert_eq!(local(&point).into_iter().filter(|&p| on_all(p)).count(), 1);
                    assert_eq!(flats(&point), 0);

                    let (_, flat) = beside.bevelled(s, Corner::Flat, &frame, pocket);
                    let flat = flat.unwrap();
                    sound(&flat);
                    close(
                        measure::volume(&flat),
                        measure::volume(&body) + sign * (bevels + more),
                    );
                    assert_eq!(flat.face_count(), body.face_count() + 4);
                    assert_eq!(flats(&flat), 1);
                    assert!(!local(&flat).into_iter().any(on_all));
                    for p in beside.crossings(s) {
                        assert!(has_vertex(&flat, frame.to_world(p)), "{p:?}");
                    }
                }
            }
        }
    }
}

#[test]
fn a_flat_corner_beside_a_round_wall_is_refused_where_none_closes_it() {
    // A bevel can take the crossing of the other two's contact lines, as between planes where the
    // plane does not meet its edge; and where the cylinder bulges into a sharp corner, a bevel's
    // cone the straight line between two of the crossings. Neither leaves a face with the
    // three for corners, but the bevels run on to a point all the same.
    for (hollow, degrees, s, why) in [
        (
            false,
            150.0,
            Setbacks::new([0.2, 0.4], [false, true, false]),
            "crossing",
        ),
        (
            true,
            10.0,
            Setbacks::new([1.0, 1.0], [false; 3]),
            "do not close",
        ),
        (
            true,
            60.0,
            Setbacks::new([3.0, 6.0], [false, true, false]),
            "do not close",
        ),
    ] {
        let beside = Beside::new(hollow, degrees);
        for corner in [Corner::Flat, Corner::Either] {
            let (_, refused) = beside.bevelled(&s, corner, &Frame::WORLD, false);
            assert!(
                matches!(&refused, Err(Error::Unsupported(m)) if m.contains(why)),
                "{refused:?}"
            );
        }
        let (body, point) = beside.bevelled(&s, Corner::Point, &Frame::WORLD, false);
        let point = point.unwrap();
        sound(&point);
        let [bevels, _] = beside.takes(&s);
        close(measure::volume(&point), measure::volume(&body) - bevels);
    }
    // At 60° the wall stands 5 from the axis, and the line 3 in from it on the top 8, clear of the
    // circle of radius 7 that is 3 in from the rim. The bevels meet ½ below the top, and take all
    // of it.
    let s = Setbacks::new([3.0, 3.0], [false; 3]);
    let beside = Beside::new(false, 60.0);
    let (body, refused) = beside.bevelled(&s, Corner::Flat, &Frame::WORLD, false);
    assert!(
        matches!(&refused, Err(Error::Unsupported(m)) if m.contains("do not cross")),
        "{refused:?}"
    );
    let (_, point) = beside.bevelled(&s, Corner::Point, &Frame::WORLD, false);
    let point = point.unwrap();
    sound(&point);
    close(
        measure::volume(&point),
        measure::volume(&body) - beside.takes(&s)[0],
    );
}

#[test]
fn a_flat_corner_beside_a_round_wall_closes_where_a_bevel_runs_past_an_edge() {
    // The rim leaves the wall so slowly that its bevel, run on, would take the whole of the top
    // edge: at 170° the wall stands 10·cos 10° = 9.848 from the axis, and the cone of a bevel 0.2
    // wide 9.8. A wall that carries on past the cylinder, the cone would meet again there. The
    // bevels run on to a point, which is refused; closed flat they need not.
    let turned_frame = Frame::new(
        Vec3::new(-4.0, 1.0, 6.0),
        Vec3::new(2.0, -1.0, 2.0).unit().unwrap(),
        Vec3::new(1.0, 2.0, 0.0).unit().unwrap(),
    )
    .unwrap();
    let even = |d: f64| Setbacks::new([d, d], [false; 3]);
    let cases = [
        (Beside::new(false, 145.0), even(3.0)),
        (Beside::new(false, 170.0), even(0.2)),
        (Beside::new(false, 170.0), even(1.4)),
        (Beside::new(true, 145.0), even(2.0)),
        (Beside::new(true, 170.0), even(0.7)),
        (
            Beside::new(false, 160.0),
            Setbacks::new([0.6, 1.2], [true, true, false]),
        ),
        (
            Beside::new(true, 160.0),
            Setbacks::new([0.6, 1.2], [true, true, false]),
        ),
        (Beside::wedge(0.2), even(2.5)),
        (Beside::wedge(0.02), even(0.3)),
        (Beside::wedge(1e-3), even(1.0)),
        (Beside::wedge(5e-5), even(2.5)),
    ];
    for (n, (beside, s)) in cases.iter().enumerate() {
        let [bevels, more] = beside.takes(s);
        assert!(bevels > 0.0 && more > 0.0);
        let frame = [Frame::WORLD, turned_frame][n % 2];
        for pocket in [false, true] {
            let sign = if pocket { 1.0 } else { -1.0 };
            let (body, point) = beside.bevelled(s, Corner::Point, &frame, pocket);
            assert!(point.is_err(), "{point:?}");
            let (_, flat) = beside.bevelled(s, Corner::Flat, &frame, pocket);
            let flat = flat.unwrap();
            sound(&flat);
            close(
                measure::volume(&flat),
                measure::volume(&body) + sign * (bevels + more),
            );
            assert_eq!(flat.face_count(), body.face_count() + 4);
            assert_eq!(flats(&flat), 1);
            for p in beside.crossings(s) {
                assert!(has_vertex(&flat, frame.to_world(p)), "{p:?}");
            }
        }
    }
}

#[test]
fn a_flat_corner_beside_a_round_wall_closes_where_a_rim_s_bevel_reaches_a_crossing() {
    // Unequal setbacks, where the wall leaves the cylinder at a wide angle: behind the corner the
    // rim's cone, run on, bends toward the axis with the circle, and takes the crossing on the
    // wall. The plane that touches it at the corner does not, so a bevel that stops short of the
    // corner leaves the crossing, and the flat closes on it. To a point the cone takes it.
    let turned_frame = Frame::new(
        Vec3::new(-4.0, 1.0, 6.0),
        Vec3::new(2.0, -1.0, 2.0).unit().unwrap(),
        Vec3::new(1.0, 2.0, 0.0).unit().unwrap(),
    )
    .unwrap();
    let cases = [
        (130.0, [1.6, 6.4], [false, true, false]),
        (145.0, [1.6, 3.52], [false, true, false]),
        (150.0, [1.0, 1.9], [false, true, false]),
        (160.0, [0.6, 0.9], [false, true, false]),
        (166.0, [0.1, 0.25], [false, true, true]),
    ];
    for (n, (degrees, setback, turned)) in cases.into_iter().enumerate() {
        let beside = Beside::new(false, degrees);
        let s = Setbacks::new(setback, turned);
        // How far past the cone the crossing lies, and short of the plane, in setbacks.
        let [_, wall, _] = beside.crossings(&s);
        let [a, b] = s.rim;
        let short = (RADIUS - wall.x) / a + (HIGH - wall.z) / b - 1.0;
        assert!(beside.cuts(&s)[0].off(wall) > 0.01 && short > 0.004);
        let [bevels, more] = beside.takes(&s);
        let frame = [Frame::WORLD, turned_frame][n % 2];
        for pocket in [false, true] {
            let sign = if pocket { 1.0 } else { -1.0 };
            for (corner, takes) in [(Corner::Point, bevels), (Corner::Flat, bevels + more)] {
                let (body, got) = beside.bevelled(&s, corner, &frame, pocket);
                let got = got.unwrap();
                sound(&got);
                close(measure::volume(&got), measure::volume(&body) + sign * takes);
                let closed = corner == Corner::Flat;
                assert_eq!(flats(&got), usize::from(closed));
                assert_eq!(has_vertex(&got, frame.to_world(wall)), closed);
            }
        }
    }
}

#[test]
fn a_flat_corner_beside_a_round_wall_closes_at_a_tiny_setback() {
    // The bevels stop so near the crossings here that what clears them is a matter of the setback.
    for hollow in [false, true] {
        for degrees in [90.0, 130.0, 160.0, 168.5, 172.0] {
            for d in [0.002, 0.005, 0.01] {
                let beside = Beside::new(hollow, degrees);
                let s = Setbacks::new([d, d], [false; 3]);
                let (body, flat) = beside.bevelled(&s, Corner::Flat, &Frame::WORLD, false);
                let flat = flat.unwrap();
                sound(&flat);
                let [bevels, more] = beside.takes(&s);
                close(
                    measure::volume(&flat),
                    measure::volume(&body) - bevels - more,
                );
                assert_eq!(flats(&flat), 1);
                for p in beside.crossings(&s) {
                    assert!(has_vertex(&flat, p), "{p:?}");
                }
            }
        }
    }
}

#[test]
fn a_flat_corner_beside_a_round_wall_takes_nothing_past_a_short_edge() {
    // Each edge at the corner cut off just past the crossings, straight and slanted: the bevels
    // and the flat take from what is left what they take of it from the whole.
    let d = 0.5;
    let s = Setbacks::new([d, d], [false; 3]);
    let options = ChamferOptions::default();
    for beside in [
        Beside::new(true, 130.0),
        Beside::wedge(0.9),
        Beside::wedge(0.01),
    ] {
        let (whole, bevelled) = beside.bevelled(&s, Corner::Flat, &Frame::WORLD, false);
        let bevelled = bevelled.unwrap();
        let [top, wall, round] = beside.crossings(&s);
        let corner = Point3::new(RADIUS, 0.0, HIGH);
        let u = beside.along();
        let u = Vec3::new(u.x, u.y, 0.0);
        for more in [0.001, 0.1] {
            // The way out past each end, square to its edge, and a point on it.
            let long = (wall - corner).dot(u).max((top - corner).dot(u)) + more;
            let turn = round.y.atan2(round.x).max(top.y.atan2(top.x)) + more / RADIUS;
            let rim = Vec3::new(turn.cos(), turn.sin(), 0.0) * RADIUS;
            for (at, out, lean) in [
                (corner + u * long, u, Vec3::Z),
                (rim, Vec3::Z.cross(rim).unit().unwrap(), -Vec3::X),
                (Vec3::X * RADIUS + Vec3::Z * (HIGH - d - more), -Vec3::Z, u),
            ] {
                for lean in [Vec3::ZERO, lean * 0.01] {
                    let kept = -(out + lean);
                    // A slant can take in a crossing the straight cut only just clears.
                    if [top, wall, round]
                        .iter()
                        .any(|&p| (p - at).dot(kept) <= 1e-6)
                    {
                        continue;
                    }
                    let cut = |b: &Brep| intersection(b, &half_space(b, at, kept).unwrap());
                    let short = cut(&whole).unwrap();
                    let edges = [
                        ("p.end", "p.round"),
                        ("p.end", "p.flat"),
                        ("p.flat", "p.round"),
                    ]
                    .map(|(a, b)| EdgeName { a, b, exact: true });
                    let size = ChamferSize::Distance(d);
                    let got = chamfer_with(&short, Edges::Names(&edges), size, &options, "c");
                    let got = got.unwrap();
                    sound(&got);
                    close(
                        measure::volume(&got),
                        measure::volume(&cut(&bevelled).unwrap()),
                    );
                }
            }
        }
    }
}

#[test]
fn a_corner_set_back_by_an_angle_closes_as_asked() {
    // A block whose side wall leaves its front at 60°, each edge at their top corner bevelled 2
    // along the first face at 30° to it. The second distance is 2·tan 30° at the top's edges, which
    // are square, and by the rule of sines 2·sin 30°/sin 90° = 1 at the upright, so the upright is
    // cut apart from the two. The contact lines cross on the top on the bisector of the walls, 2
    // from each. What is left is the block on the kept side of each bevel's plane, and the flat's.
    let (angle, h) = (PI / 6.0, 10.0);
    let (sin, cos) = (PI / 3.0).sin_cos();
    let side = Vec3::new(cos, sin, 0.0);
    let corners = [
        (0.0, 0.0),
        (30.0, 0.0),
        (30.0, 20.0 * sin),
        (20.0 * cos, 20.0 * sin),
    ];
    let corners = corners.map(|(x, y)| Vec2::new(x, y));
    let outline = Profile::polygon(&corners, &["front", "right", "back", "side"]);
    let size = ChamferSize::DistanceAngle {
        distance: 2.0,
        angle,
    };
    let bevelled = |body: &Brep, edges: [(&str, &str); 3], size, corner| {
        let edges = edges.map(|(a, b)| EdgeName { a, b, exact: true });
        let options = ChamferOptions::default().corner(corner);
        chamfer_with(body, Edges::Names(&edges), size, &options, "c")
    };
    let edges = [
        ("p.end", "p.front"),
        ("p.end", "p.side"),
        ("p.front", "p.side"),
    ];
    let body = extrude(&outline, &Frame::WORLD, h, "p").unwrap();
    let low = h - 2.0 * angle.tan();
    let top = Point3::new(2.0 / (PI / 6.0).tan(), 2.0, h);
    let front = Point3::new(2.0, 0.0, low);
    let wall = side + Vec3::Z * low;
    let cut = |b: Brep, [p, q, r]: [Point3; 3]| {
        let n = (q - p).cross(r - p);
        let away = p - Vec3::Z * h;
        let n = if n.dot(away) < 0.0 { -n } else { n };
        intersection(&b, &half_space(&b, p, n).unwrap()).unwrap()
    };
    let planes = [
        [top, front, top + Vec3::X],
        [top, wall, top + side],
        [front, wall, front + Vec3::Z],
    ];
    let point = planes.into_iter().fold(body.clone(), cut);
    let flat = cut(point.clone(), [top, front, wall]);
    for (corner, want, closed) in [(Corner::Point, point, 0), (Corner::Flat, flat, 1)] {
        let got = bevelled(&body, edges, size, corner).unwrap();
        sound(&got);
        close(measure::volume(&got), measure::volume(&want));
        assert_eq!(got.face_count(), 6 + 3 + closed);
        assert_eq!(flats(&got), closed);
    }
    // On an upright 1.3 high the crossings still lie on the walls, but the flat's plane meets it
    // past its foot.
    let low = extrude(&outline, &Frame::WORLD, 1.3, "p").unwrap();
    let refused = bevelled(&low, edges, size, Corner::Flat);
    assert!(
        matches!(&refused, Err(Error::Unsupported(m)) if m.contains("past the end")),
        "{refused:?}"
    );

    // Beside a cylinder, from a wall through its axis: from 1 along the wall the upright's bevel
    // runs at the angle to where it meets the circle.
    let (sin, cos) = 0.6f64.sin_cos();
    let from = RADIUS - 1.0;
    let long = (from * from * cos * cos + RADIUS * RADIUS - from * from).sqrt() - from * cos;
    let end = Vec2::new(from + long * cos - RADIUS, long * sin);
    let square = [1.0, sin / cos];
    let s = Setbacks {
        rim: square,
        top: square,
        upright: [1.0, end.norm()],
    };
    let size = ChamferSize::DistanceAngle {
        distance: 1.0,
        angle: 0.6,
    };
    let edges = [
        ("p.end", "p.round"),
        ("p.end", "p.flat"),
        ("p.flat", "p.round"),
    ];
    let beside = Beside::new(false, 90.0);
    let body = beside.prism(&Frame::WORLD);
    let [bevels, more] = beside.takes(&s);
    for (corner, takes) in [(Corner::Point, bevels), (Corner::Flat, bevels + more)] {
        let got = bevelled(&body, edges, size, corner).unwrap();
        sound(&got);
        close(measure::volume(&got), measure::volume(&body) - takes);
    }
    // Where the rim leaves the wall slowly no plane closes them flat, and it is not a point instead.
    let body = Beside::new(false, 170.0).prism(&Frame::WORLD);
    assert!(bevelled(&body, edges, size, Corner::Point).is_ok());
    let refused = bevelled(&body, edges, size, Corner::Flat);
    assert!(
        matches!(&refused, Err(Error::Unsupported(m)) if m.contains("do not close")),
        "{refused:?}"
    );
}

/// Half a disc of radius 10 about the z axis, its flat side on the plane x = 0, `h` high from `z`.
fn half_disc(h: f64, z: f64) -> Brep {
    let outline = Profile::outline(vec![
        NamedSegment::arc(Vec2::ZERO, RADIUS, -FRAC_PI_2, PI, "round"),
        NamedSegment::line(Vec2::new(0.0, RADIUS), Vec2::new(0.0, -RADIUS), "flat"),
    ]);
    let at = Frame::WORLD.translated(Vec3::Z * z);
    extrude(&outline, &at, h, "p").unwrap()
}

/// What bevelling the half disc's top edges and the upright at `y = 10` by `d` takes, at a point
/// and flat; and with `all`, every edge of one `h` high.
fn half_disc_takes(h: f64, d: f64, all: bool) -> [f64; 2] {
    let (r, m) = (RADIUS, -Vec3::X);
    let mut sides = vec![Side::plane(m, Point3::ZERO), Side::round(1.0, 0.0, r)];
    // On the top the lines `d` in cross at `(d, √((r − d)² − d²))`; the chord `d` from the corner
    // on the cylinder ends at the angle `2·asin(d/2r)` from it.
    let y = ((r - d).powi(2) - d * d).sqrt();
    let turn = 2.0 * (d / (2.0 * r)).asin();
    let (sin, cos) = turn.sin_cos();
    let mut flat = Vec::new();
    for up in if all { vec![1.0, -1.0] } else { vec![1.0] } {
        let z = if up > 0.0 { h } else { 0.0 };
        sides.push(Side::round(1.0, up, r - d + up * z));
        let n = Vec3::new(-1.0, 0.0, up);
        sides.push(Side::plane(n, Point3::new(d, 0.0, z)));
        for side in if all { vec![1.0, -1.0] } else { vec![1.0] } {
            let at = |x: f64, y: f64, z: f64| Point3::new(x, side * y, z);
            let corner = at(0.0, r, z);
            let low = z - up * d;
            let three = [at(d, y, z), at(0.0, r - d, low), at(r * sin, r * cos, low)];
            flat.push(Side::through(three, corner));
            if up > 0.0 {
                let upright = [three[1], three[2], three[1] + Vec3::Z];
                sides.push(Side::through(upright, corner));
            }
        }
    }
    let end = FRAC_PI_2;
    let angles = [-end, turn - end, end - turn, end];
    let point = turned(&sides, h, &angles);
    sides.extend(flat);
    let whole = 0.5 * PI * r * r * h;
    [whole - point, whole - turned(&sides, h, &angles)]
}

#[test]
fn every_corner_of_a_half_disc_closes_at_a_point_or_flat() {
    // All six edges of a half disc, whose four corners are each other's mirror images, given in
    // either order.
    let disc = half_disc(10.0, 0.0);
    let mut all: Vec<EdgeId> = disc.edge_ids().collect();
    assert_eq!(all.len(), 6);
    for d in [0.01, 0.1, 1.0, 3.0] {
        let [point, flat] = half_disc_takes(10.0, d, true);
        for (corner, takes, closed) in [(Corner::Point, point, 0), (Corner::Flat, flat, 4)] {
            let got = bevelled(&disc, &all, d, corner).unwrap();
            sound(&got);
            close(measure::volume(&got), 500.0 * PI - takes);
            assert_eq!(got.face_count(), 4 + 6 + closed);
            assert_eq!(flats(&got), closed);
            all.reverse();
        }
        // Left to the kernel, the corner is the flat one.
        let bytes = |corner| codec::to_bytes(&[bevelled(&disc, &all, d, corner).unwrap()]);
        assert!(bytes(Corner::Either) == bytes(Corner::Flat));
    }
}

#[test]
fn a_flat_corner_on_a_short_upright_beside_a_round_wall_leaves_the_floor() {
    // Half discs on a plate, the bevels' contact lines on the upright's walls crossing just clear
    // of it: the flat's plane meets the upright below the plate's top, which keeps all it has.
    // Lower than the setback, the bevels run past the upright's end.
    let plate = boxed([-20.0, -20.0, 0.0], [20.0, 20.0, 5.0], "plate");
    let edges = |b: &Brep, h: f64| {
        let picks = [
            Point3::new(RADIUS, 0.0, 5.0 + h),
            Point3::new(0.0, 0.0, 5.0 + h),
            Point3::new(0.0, RADIUS, 5.0 + h / 2.0),
        ];
        edges_at(b, &picks)
    };
    for h in [1.001, 1.5, 2.0, 2.5] {
        let body = union(&plate, &half_disc(h, 5.0)).unwrap();
        let takes = half_disc_takes(h, 1.0, false);
        for (corner, takes) in [(Corner::Point, takes[0]), (Corner::Flat, takes[1])] {
            let got = bevelled(&body, &edges(&body, h), 1.0, corner).unwrap();
            sound(&got);
            close(measure::volume(&got), 8000.0 + 50.0 * PI * h - takes);
        }
    }
    let body = union(&plate, &half_disc(0.9, 5.0)).unwrap();
    for corner in [Corner::Point, Corner::Flat] {
        let refused = bevelled(&body, &edges(&body, 0.9), 1.0, corner);
        assert!(
            matches!(&refused, Err(Error::Unsupported(m)) if m.contains("runs past the end")),
            "{refused:?}"
        );
    }
}

#[test]
fn a_pointed_corner_beside_a_round_wall_runs_past_an_edge_only_into_air() {
    // The top's edge, 1.3 long from the corner, ends before the upright's bevel meets it, at a cut
    // that leaves nothing past it. The bevels take what they take of the whole prism on this side.
    let s = Setbacks::new([0.5, 0.5], [false; 3]);
    let beside = Beside::new(false, 130.0);
    let (whole, point) = beside.bevelled(&s, Corner::Point, &Frame::WORLD, false);
    let point = point.unwrap();
    let [top, wall, _] = beside.crossings(&s);
    let corner = Point3::new(RADIUS, 0.0, HIGH);
    let u = beside.along();
    let u = Vec3::new(u.x, u.y, 0.0);
    let long = (wall - corner).dot(u).max((top - corner).dot(u));
    for (more, lean) in [(0.001, 0.0), (0.05, 0.3), (0.05, -0.3)] {
        let kept = -(u + Vec3::Z * lean);
        let cut = |b: &Brep| {
            let side = half_space(b, corner + u * (long + more), kept).unwrap();
            intersection(b, &side).unwrap()
        };
        let edges = [
            ("p.end", "p.round"),
            ("p.end", "p.flat"),
            ("p.flat", "p.round"),
        ]
        .map(|(a, b)| EdgeName { a, b, exact: true });
        let got = chamfer_with(
            &cut(&whole),
            Edges::Names(&edges),
            ChamferSize::Distance(0.5),
            &ChamferOptions::default().corner(Corner::Point),
            "c",
        )
        .unwrap();
        sound(&got);
        close(measure::volume(&got), measure::volume(&cut(&point)));
    }
}

#[test]
fn a_seam_by_a_corner_beside_a_round_wall_changes_nothing() {
    // A rod cut through its axis at an angle to its seam, which splits the rim within the bevels'
    // reach of the corner, and further off.
    let rod = extrude(
        &Profile::circle(Vec2::ZERO, 2.0 * RADIUS),
        &Frame::WORLD,
        10.0,
        "p",
    )
    .unwrap();
    let takes = half_disc_takes(10.0, 1.0, false);
    for degrees in [0.5f64, 4.0, 8.0, 40.0] {
        let (sin, cos) = degrees.to_radians().sin_cos();
        // The corner stands `degrees` before the seam, and the disc's middle a quarter on.
        let body = half_space(&rod, Point3::ZERO, Vec3::new(sin, cos, 0.0)).unwrap();
        let body = intersection(&rod, &body).unwrap();
        let v = Vec3::new(cos, -sin, 0.0) * RADIUS;
        let near = degrees.to_radians() / 2.0;
        let rim = Vec3::new(near.cos(), -near.sin(), 0.0) * RADIUS;
        let picks = [
            rim + Vec3::Z * 10.0,
            Point3::new(0.0, 0.0, 10.0),
            v + Vec3::Z * 5.0,
        ];
        let edges = edges_at(&body, &picks);
        for (corner, takes) in [(Corner::Point, takes[0]), (Corner::Flat, takes[1])] {
            let got = bevelled(&body, &edges, 1.0, corner).unwrap();
            sound(&got);
            close(measure::volume(&got), 500.0 * PI - takes);
        }
    }
}

#[test]
fn a_corner_between_two_round_walls_closes_at_a_point_or_flat() {
    // A lens 10 high between two cylinders of radius 10 whose axes stand `c` either side of the y
    // axis, its top edges and one upright, at `(0, √(100 − c²))`, bevelled `d`. Every section
    // across z is a lens again, cut by planes along x: the upright's, and the flat's, which holds
    // the crossings on the two walls, mirror images. A lens of circles of radius `ρ` holds
    // `2∫(√(ρ² − y²) − c) dy`. A bevel's cone meets the other rim, a circle of 10 where it is one of
    // 10 − d, only where their axes stand further than `d` apart: nearer it takes the whole of that
    // rim, and does not run on to a point. The rims end at the lens's other upright, left sharp, or
    // at a wall along x that `halves` it.
    let (h, r) = (10.0, RADIUS);
    for (c, halves) in [
        (2.0f64, false),
        (6.0, false),
        (0.02, false),
        (0.4, false),
        (0.4, true),
        (3.0, true),
    ] {
        let y = (r * r - c * c).sqrt();
        let half = (y / c).atan();
        let lens = Profile::outline(vec![
            NamedSegment::arc(Vec2::new(-c, 0.0), r, -half, 2.0 * half, "right"),
            NamedSegment::arc(Vec2::new(c, 0.0), r, PI - half, 2.0 * half, "left"),
        ]);
        let mut lens = extrude(&lens, &Frame::WORLD, h, "p").unwrap();
        if halves {
            lens = half_space(&lens, Point3::ZERO, Vec3::Y)
                .and_then(|half| intersection(&lens, &half))
                .unwrap();
        }
        let x = (r * r - 1.0).sqrt() - c;
        let picks = [
            Point3::new(x, 1.0, h),
            Point3::new(-x, 1.0, h),
            Point3::new(0.0, y, h / 2.0),
        ];
        let edges = edges_at(&lens, &picks);
        for d in [0.2, 1.0] {
            // The bevels cross `d` along the chord of each wall, and on the top where circles of
            // `r − d` do.
            let side = half - 2.0 * (d / (2.0 * r)).asin();
            let (low, top) = (r * side.sin(), ((r - d).powi(2) - c * c).sqrt());
            let area = |z: f64, flat: bool| {
                let rho = r.min(r - d + h - z);
                let end = (rho * rho - c * c).sqrt();
                let mut to = end.min(low);
                if flat {
                    to = to.min(low + (top - low) * (z - (h - d)) / d);
                }
                let whole = |y: f64| {
                    0.5 * (y * (rho * rho - y * y).max(0.0).sqrt() + rho * rho * (y / rho).asin())
                        - c * y
                };
                2.0 * (whole(to) + if halves { 0.0 } else { whole(end) })
            };
            // By Gauss's rule of three points, over the bevels' height and below it.
            let sum = |flat: bool| {
                let n = 4000;
                let step = d / f64::from(n);
                let at = |k: i32, x: f64| h - d + step * (f64::from(k) + 0.5 + 0.5 * x);
                let x = 0.6f64.sqrt();
                let one = |k: i32| {
                    let ends = area(at(k, -x), flat) + area(at(k, x), flat);
                    step * (5.0 * ends + 8.0 * area(at(k, 0.0), flat)) / 18.0
                };
                (0..n).map(one).sum::<f64>() + (h - d) * area(0.0, false)
            };
            for (corner, flat) in [(Corner::Point, false), (Corner::Flat, true)] {
                let got = bevelled(&lens, &edges, d, corner);
                if 2.0 * c < d && !flat {
                    assert!(
                        matches!(&got, Err(Error::Unsupported(m)) if m.contains("runs past the end")),
                        "{got:?}"
                    );
                    continue;
                }
                let got = got.unwrap();
                sound(&got);
                close(measure::volume(&got), sum(flat));
                assert_eq!(flats(&got), usize::from(flat));
            }
        }
    }
}
