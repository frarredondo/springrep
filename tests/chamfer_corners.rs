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
    boolean::{difference, half_space, intersection},
    check, codec,
    math::{Frame, Point3, Vec3},
    measure,
    primitive::block,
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
