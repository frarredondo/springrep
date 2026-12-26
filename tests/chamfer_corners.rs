//! Three or more chamfers meeting at a corner, closed as asked. `Corner::Point` runs the bevels'
//! planes on to where they meet. `Corner::Flat` cuts them by the plane through the points where
//! the contact lines cross on the corner's faces; `Corner::Either` builds that corner too.
//!
//! In the cube of side `d` at a corner of three square faces, with `u`, `v`, `w` the distances
//! from the three faces, the bevels take or fill where `u + v < d`, `u + w < d` or `v + w < d`,
//! all of the cube but `d³/4`; the flat corner takes or fills where `u + v + w < 2d` besides,
//! all but `d³/6`.

use springrep::{
    Error, Result,
    blend::{ChamferOptions, ChamferSize, Corner, Edges, chamfer_with},
    boolean::{difference, half_space, intersection, union},
    check, codec,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::block,
    profile::Profile,
    sweep::extrude,
    topo::{Brep, EdgeId},
};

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
