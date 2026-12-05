//! Rounds along the rim of a pocket cut into a slab with a curved top, where two unlike walls meet
//! at a sharp corner: one a cubic stood along a leaning line, the other a spline surface that
//! leans and bulges. Each wall's round is rolled alone, run on past the corner, and cut at the
//! other's wall by that wall's own surface; what the two share behind both walls is taken with
//! them.

use springrep::{
    blend::fillet_edges,
    boolean::{difference, intersection},
    check,
    geom::{Curve, NurbsSurface},
    math::{Frame, Vec2, Vec3},
    measure,
    profile::{NamedSegment, Profile, Segment},
    sew::{Piece, Span, sew},
    sweep::extrude,
    topo::{Brep, EdgeId, FaceId},
};

const R: f64 = 0.2;

/// The slab: 20 along x and y, its top an arc across x that stands 5 high at its ends and 0.4
/// higher in the middle, run along y.
fn slab() -> Brep {
    let q = Vec2::new;
    // The arc through (0, 5), (10, 5.4) and (20, 5): about (10, 5.4 − r), r = (100 + 0.16) / 0.8.
    let r = (100.0 + 0.16) / 0.8;
    let half = (10.0f64 / r).asin();
    let across = Profile::outline(vec![
        NamedSegment::line(q(0.0, 0.0), q(20.0, 0.0), "bottom"),
        NamedSegment::line(q(20.0, 0.0), q(20.0, 5.0), "east"),
        NamedSegment::arc(
            q(10.0, 5.4 - r),
            r,
            std::f64::consts::FRAC_PI_2 - half,
            2.0 * half,
            "top",
        ),
        NamedSegment::line(q(0.0, 5.0), q(0.0, 0.0), "west"),
    ]);
    // The sketch's x along the world's x, its y the world's z, run along y from y = 20 to 0.
    let frame = Frame::new(Vec3::new(0.0, 20.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    extrude(&across, &frame, 20.0, "slab").unwrap()
}

/// The pocket's wall toward y: a bicubic patch about the plane y = 15 from x = 2 to 18 and
/// z = 1 to 7, leaning 0.12 in y for each unit of z and bulging 0.3 toward y in its middle.
fn north() -> NurbsSurface {
    let bezier = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let ctrl = (0..4)
        .flat_map(|i| {
            (0..4).map(move |j| {
                let (x, z) = (2.0 + 16.0 * i as f64 / 3.0, 1.0 + 2.0 * j as f64);
                let bulge = if (1..3).contains(&i) { 0.4 } else { 0.0 };
                Vec3::new(x, 15.0 + 0.12 * (z - 4.0) + bulge, z)
            })
        })
        .collect();
    NurbsSurface::new((3, 3), (bezier.clone(), bezier), (4, 4), ctrl, None).unwrap()
}

/// The solid from the patch `face` along `t` to the plane square to it through `base`: the patch,
/// a face ruled along `t` from each of its edges, and the flat face they bound.
fn under(face: &NurbsSurface, t: Vec3, base: Vec3, feature: &str) -> Brep {
    let ((u0, u1), (v0, v1)) = face.domain();
    let mut pieces = vec![Piece::whole(face.clone(), "face").unwrap()];
    let mut floor = Vec::new();
    for (along_v, at, from, to) in [
        (false, v0, u0, u1),
        (true, u1, v0, v1),
        (false, v1, u1, u0),
        (true, u0, v1, v0),
    ] {
        let edge = face.iso_curve(along_v, at);
        let poles = edge.control_points();
        let down: Vec<Vec3> = poles.iter().map(|&p| p + t * (base - p).dot(t)).collect();
        let n = poles.len();
        let ctrl = poles.iter().chain(&down).copied().collect();
        let side = NurbsSurface::new(
            (1, 3),
            (vec![0.0, 0.0, 1.0, 1.0], edge.knots().to_vec()),
            (2, n),
            ctrl,
            None,
        )
        .unwrap();
        floor.push(Span::new(
            Curve::Nurbs(Box::new(side.iso_curve(true, 1.0))),
            from,
            to,
        ));
        pieces.push(Piece::whole(side, "side").unwrap());
    }
    pieces.push(Piece::planar(vec![floor], "floor").unwrap());
    sew(&pieces, 0.0, feature).unwrap()
}

/// The slab with a pocket cut down through its top: in plan from (5, 5), its wall toward x a
/// cubic bulging 0.3 out of x = 15 and stood along a line that leans (0.1, 0.05) for each unit
/// of z, its wall toward y the patch [`north`]. The two meet at a sharp corner near (15, 15).
fn pocketed() -> Brep {
    let q = Vec2::new;
    let third = 12.0 / 3.0;
    let east = Segment::Bezier {
        ctrl: vec![
            q(15.0, 5.0),
            q(15.4, 5.0 + third),
            q(15.4, 17.0 - third),
            q(15.0, 17.0),
        ],
        weights: vec![1.0; 4],
    };
    let plan = Profile::outline(vec![
        NamedSegment::line(q(5.0, 5.0), q(15.0, 5.0), "south"),
        NamedSegment::new(east, "east"),
        NamedSegment::line(q(15.0, 17.0), q(5.0, 17.0), "far"),
        NamedSegment::line(q(5.0, 17.0), q(5.0, 5.0), "west"),
    ]);
    let lean = Vec3::new(0.1, 0.05, 1.0).unit().unwrap();
    let frame = Frame::new(Vec3::new(0.0, 0.0, 2.0), lean, Vec3::X).unwrap();
    let column = extrude(&plan, &frame, 6.0, "pocket").unwrap();
    let before = under(&north(), -Vec3::Y, Vec3::new(0.0, 2.0, 0.0), "north");
    difference(&slab(), &intersection(&column, &before).unwrap()).unwrap()
}

fn faces(b: &Brep, k: EdgeId) -> Vec<FaceId> {
    b.edge_uses(k).iter().map(|&u| b.coedge_face(u)).collect()
}

fn named(b: &Brep, f: FaceId, feature: &str, face: &str) -> bool {
    b.face(f)
        .names
        .iter()
        .any(|n| n.feature == feature && n.face == face)
}

/// How far `c` lies from face `f`'s surface.
fn off(b: &Brep, f: FaceId, c: Vec3) -> f64 {
    let s = &b.face(f).surface;
    let uv = s.project(c);
    s.eval(uv.x, uv.y).dist(c)
}

#[test]
fn rim_rounds_cross_past_a_sharp_corner_between_a_leaning_spline_wall_and_an_extruded_one() {
    let body = pocketed();
    assert!(
        check::check(&body).is_empty(),
        "{:?}",
        check::check(&body).first()
    );
    let find = |feature: &str, face: &str| {
        body.face_ids()
            .find(|&f| named(&body, f, feature, face))
            .expect("the face")
    };
    let (top, east, north) = (
        find("slab", "top"),
        find("pocket", "east"),
        find("north", "face"),
    );
    // The rim along the two walls: each edge between the top and one of them.
    let rim: Vec<EdgeId> = body
        .edge_ids()
        .filter(|&k| {
            let fs = faces(&body, k);
            fs.len() == 2 && fs.contains(&top) && (fs.contains(&east) || fs.contains(&north))
        })
        .collect();
    assert_eq!(rim.len(), 2);
    let out = fillet_edges(&body, &rim, R, "r").unwrap();
    assert!(
        check::check(&out).is_empty(),
        "{:?}",
        check::check(&out).first()
    );
    assert!(measure::volume(&out) < measure::volume(&body));
    // Every point of the rounds is a point of a ball of the radius that touches the top and one
    // wall or the other: its centre the radius in along the normal, the radius from the top's
    // surface and from a wall's.
    let mut seen = 0;
    for f in out.face_ids() {
        if !out.face(f).names.iter().any(|n| n.feature == "r") {
            continue;
        }
        for (p, n) in measure::face_samples(&out, f, 8) {
            let c = p - n * R;
            let (dt, de, dn) = (
                off(&body, top, c),
                off(&body, east, c),
                off(&body, north, c),
            );
            assert!((dt - R).abs() <= 1e-6, "centre {dt} from the top");
            assert!(
                (de - R).abs() <= 1e-6 || (dn - R).abs() <= 1e-6,
                "centre {de} and {dn} from the walls at {p:?}"
            );
            seen += 1;
        }
    }
    assert!(seen > 0);
}
