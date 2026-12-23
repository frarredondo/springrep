use std::f64::consts::{PI, TAU};

use super::*;
use crate::{
    boolean,
    geom::Surface,
    loft::{Section, loft},
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::{block, cone, cylinder, sphere, torus},
    profile::{NamedSegment, Profile, Segment},
    sheet,
};

fn v3(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn at(o: Point3, z: Vec3, x: Vec3) -> Frame {
    Frame::new(o, z, x).unwrap()
}

/// The flat sheet from `a` to `b`, swept by `along`.
fn wall(a: Point3, b: Point3, along: Vec3) -> Brep {
    let x = (b - a).unit().unwrap();
    let run = [NamedSegment::new(
        Segment::Line {
            a: Vec2::ZERO,
            b: Vec2::new(a.dist(b), 0.0),
        },
        "wall",
    )];
    let frame = at(a, along.unit().unwrap(), x);
    sheet::extrude(&run, &frame, along.norm(), "tool").unwrap()
}

/// A sheet on the plane through `o` square to `n`, reaching 100 past `o` every way.
fn plane(o: Point3, n: Vec3) -> Brep {
    let n = n.unit().unwrap();
    let x = n.any_perpendicular();
    let y = n.cross(x);
    wall(
        o - x * 100.0 - y * 100.0,
        o + x * 100.0 - y * 100.0,
        y * 200.0,
    )
}

fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-7 * want.abs().max(1.0),
        "{got} against {want}"
    );
}

/// The faces of `s` whose names are those of `like`, by area.
fn areas(s: &Brep, names: &BTreeSet<crate::topo::FaceName>) -> Vec<f64> {
    let mut out: Vec<f64> = (s.face_ids())
        .filter(|&f| s.face(f).names == *names)
        .map(|f| measure::face_area(s, f))
        .collect();
    out.sort_by(f64::total_cmp);
    out
}

/// The one face of `s` that `p` lies inside.
fn face_at(s: &Brep, p: Point3) -> FaceId {
    let on: Vec<FaceId> = (s.face_ids())
        .filter(|&f| {
            matches!(
                super::super::face_domain(s, f).locate(p),
                super::super::Where::Inside(_)
            )
        })
        .collect();
    assert_eq!(on.len(), 1, "faces at {p:?}: {on:?}");
    on[0]
}

/// The face of `s` at `p` split by `tool`: a checked solid of the same volume and area, with the
/// pieces of that face of the areas `want`, least first, and every other face as many as before.
fn split_at(s: &Brep, p: Point3, tool: &Brep, want: &[f64]) -> Brep {
    let f = face_at(s, p);
    let out = split(s, &[f], tool);
    assert!(check::check(&out).is_empty());
    close(measure::volume(&out), measure::volume(s));
    close(measure::area(&out), measure::area(s));
    let got = areas(&out, &s.face(f).names);
    assert_eq!(got.len(), want.len(), "{got:?}");
    for (g, w) in got.iter().zip(want) {
        close(*g, *w);
    }
    assert_eq!(out.face_count(), s.face_count() + want.len() - 1);
    out
}

/// The body of `faces` of `s` split by `tool`, its sources checked: one for each face, of the same
/// surface, side and names, whose pieces' areas sum to its own; every input face has some, and
/// each one not listed has one.
fn split(s: &Brep, faces: &[FaceId], tool: &Brep) -> Brep {
    let SplitFaces { body, sources } = split_faces(s, faces, tool).unwrap();
    assert_eq!(sources.len(), body.face_count());
    let mut sums = vec![(0, 0.0); s.face_count()];
    for (f, from) in body.face_ids().zip(&sources) {
        let (piece, whole) = (body.face(f), s.face(*from));
        assert_eq!(piece.surface, whole.surface);
        assert_eq!(
            (piece.reversed, &piece.names),
            (whole.reversed, &whole.names)
        );
        let sum = &mut sums[from.index()];
        *sum = (sum.0 + 1, sum.1 + measure::face_area(&body, f));
    }
    for (f, (count, area)) in s.face_ids().zip(sums) {
        assert!(
            count == 1 || count > 1 && faces.contains(&f),
            "{f:?}: {count}"
        );
        close(area, measure::face_area(s, f));
    }
    body
}

fn refused(s: &Brep, faces: &[FaceId], tool: &Brep) {
    let got = split_faces(s, faces, tool);
    assert!(matches!(got, Err(Error::InvalidInput(_))), "{got:?}");
}

/// 40 × 20 × 10 from (−20, 0, 0).
fn slab() -> Brep {
    let frame = at(v3(-20.0, 0.0, 0.0), Vec3::Z, Vec3::X);
    block(&frame, v3(40.0, 20.0, 10.0), "b").unwrap()
}

/// Radius 5 about the z axis from z = 0 to 10, its seam at +x.
fn rod() -> Brep {
    cylinder(&Frame::WORLD, 5.0, 10.0, "r").unwrap()
}

fn counts(s: &Brep) -> (usize, usize) {
    (s.vertex_ids().count(), s.edge_ids().count())
}

#[test]
fn a_plane_cuts_the_top_of_a_box_in_two() {
    let tool = plane(Vec3::ZERO, Vec3::X);
    let out = split_at(&slab(), v3(1.0, 1.0, 10.0), &tool, &[400.0, 400.0]);
    // Two corners more, and the box's twelve edges with two of them halved and the cut.
    assert_eq!(counts(&out), (10, 15));
    let cut: Vec<_> = (out.edge_ids())
        .map(|e| {
            let e = out.edge(e);
            (out.vertex(e.start).point, out.vertex(e.end).point)
        })
        .filter(|(a, b)| a.x.abs() < 1e-9 && b.x.abs() < 1e-9)
        .collect();
    let (a, b) = (v3(0.0, 0.0, 10.0), v3(0.0, 20.0, 10.0));
    assert_eq!(cut.len(), 1);
    assert!(
        cut.iter()
            .all(|&(p, q)| { p.dist(a).max(q.dist(b)) < 1e-9 || p.dist(b).max(q.dist(a)) < 1e-9 })
    );
}

#[test]
fn a_face_not_listed_is_left_whole() {
    // The plane x = 0 crosses the face at y = 0 as well.
    let (s, tool) = (slab(), plane(Vec3::ZERO, Vec3::X));
    let (top, front) = (
        face_at(&s, v3(1.0, 1.0, 10.0)),
        face_at(&s, v3(1.0, 0.0, 5.0)),
    );
    let names = &s.face(front).names;
    let out = split(&s, &[top], &tool);
    assert_eq!((out.face_count(), areas(&out, names).len()), (7, 1));
    close(areas(&out, names)[0], 400.0);
    // Listed too, it is cut as well. A face named twice is one face.
    let out = split(&s, &[top, front, top], &tool);
    assert!(check::check(&out).is_empty());
    assert_eq!((out.face_count(), counts(&out)), (8, (11, 17)));
    assert_eq!(areas(&out, names).len(), 2);
}

#[test]
fn a_closed_curve_inside_a_face_cuts_out_a_disc() {
    let s = block(&Frame::WORLD, v3(10.0, 10.0, 10.0), "b").unwrap();
    let ring = NamedSegment::new(
        Segment::Circle {
            center: Vec2::new(5.0, 5.0),
            radius: 3.0,
            ccw: true,
        },
        "ring",
    );
    let tool = sheet::extrude(&[ring], &Frame::WORLD, 20.0, "tool").unwrap();
    let want = [9.0 * PI, 100.0 - 9.0 * PI];
    let out = split_at(&s, v3(1.0, 1.0, 10.0), &tool, &want);
    assert_eq!(counts(&out), (9, 13));
    // A solid tool cuts as its faces do.
    let peg = cylinder(&at(v3(5.0, 5.0, 5.0), Vec3::Z, Vec3::X), 3.0, 20.0, "p").unwrap();
    split_at(&s, v3(1.0, 1.0, 10.0), &peg, &want);
}

#[test]
fn a_tool_standing_on_a_face_cuts_its_outline() {
    // The block's bottom lies on the slab's top; the wall's lower edge lies on it.
    let foot = at(v3(-3.0, 5.0, 10.0), Vec3::Z, Vec3::X);
    let post = block(&foot, v3(6.0, 7.0, 9.0), "p").unwrap();
    split_at(&slab(), v3(15.0, 1.0, 10.0), &post, &[42.0, 758.0]);
    let fence = wall(v3(5.0, 0.0, 10.0), v3(5.0, 20.0, 10.0), Vec3::Z * 4.0);
    split_at(&slab(), v3(15.0, 1.0, 10.0), &fence, &[300.0, 500.0]);
}

#[test]
fn a_tool_that_divides_no_listed_face_is_refused() {
    let s = slab();
    let top = face_at(&s, v3(1.0, 1.0, 10.0));
    let side = face_at(&s, v3(20.0, 5.0, 5.0));
    let tool = plane(Vec3::ZERO, Vec3::X);
    refused(&s, &[side], &tool);
    refused(&s, &[], &tool);
    refused(&s, &[top], &plane(v3(0.0, 0.0, 11.0), Vec3::Z));
    // The plane of the face itself bounds nothing inside it.
    refused(&s, &[top], &plane(v3(0.0, 0.0, 10.0), Vec3::Z));
    // A curve that ends inside the face, at one end and at both.
    for from in [-1.0, 5.0] {
        let short = wall(v3(0.0, from, 0.0), v3(0.0, 15.0, 0.0), Vec3::Z * 20.0);
        refused(&s, &[top], &short);
    }
    refused(&Brep::new(), &[], &tool);
    // A sheet's face is no face of a solid.
    let f = tool.face_ids().next().unwrap();
    refused(&tool, &[f], &plane(Vec3::ZERO, Vec3::Z));
}

#[test]
fn a_curve_that_ends_inside_leaves_no_trace_beside_one_that_divides() {
    // Two walls: x = 0 right across the top, and x = 5 from y = 0 to its middle.
    let mut tool = wall(v3(0.0, -1.0, 0.0), v3(0.0, 21.0, 0.0), Vec3::Z * 20.0);
    tool.append(&wall(
        v3(5.0, -1.0, 0.0),
        v3(5.0, 10.0, 0.0),
        Vec3::Z * 20.0,
    ));
    let out = split_at(&slab(), v3(1.0, 1.0, 10.0), &tool, &[400.0, 400.0]);
    assert_eq!(counts(&out), (10, 15));
}

#[test]
fn a_ring_is_divided_only_by_a_curve_through_both_sides() {
    // A 20 × 20 plate with a hole of radius 4 at its middle.
    let plate = block(
        &at(v3(-10.0, -10.0, 0.0), Vec3::Z, Vec3::X),
        v3(20.0, 20.0, 5.0),
        "b",
    );
    let bore = cylinder(&at(v3(0.0, 0.0, -1.0), Vec3::Z, Vec3::X), 4.0, 7.0, "h").unwrap();
    let s = boolean::difference(&plate.unwrap(), &bore).unwrap();
    let p = v3(9.0, 1.0, 5.0);
    // From the hole to the outside on one side alone: a bridge, with the face on both sides.
    let bridge = wall(v3(0.0, 0.0, 0.0), v3(0.0, 11.0, 0.0), Vec3::Z * 9.0);
    refused(&s, &[face_at(&s, p)], &bridge);
    let half = 200.0 - 8.0 * PI;
    split_at(&s, p, &plane(Vec3::ZERO, Vec3::Y), &[half, half]);
    split_at(&s, p, &plane(Vec3::ZERO, v3(1.0, 0.3, 0.0)), &[half, half]);
}

#[test]
fn a_cylinder_s_side_is_cut_round_and_along() {
    let s = rod();
    let p = v3(0.0, 5.0, 3.0);
    let half = [50.0 * PI; 2];
    let bands = split_at(&s, p, &plane(v3(0.0, 0.0, 5.0), Vec3::Z), &half);
    assert_eq!(counts(&bands), (3, 5));
    // Cut along by a plane through the axis, each half is one face wherever the seam is.
    for turn in [0.0, 0.4, 0.5 * PI, 2.0, PI] {
        let n = v3(-f64::sin(turn), f64::cos(turn), 0.0);
        let q = v3(-f64::sin(turn), f64::cos(turn), 0.6) * 5.0;
        let out = split_at(&s, q, &plane(Vec3::ZERO, n), &half);
        for f in out.face_ids() {
            let loops = &out.face(f).loops;
            assert_eq!(loops.len(), 1, "turned {turn}");
            let edges: BTreeSet<_> = (out.lp(loops[0]).coedges.iter())
                .map(|&c| out.coedge(c).edge)
                .collect();
            // No edge is used from both sides: the seam is gone, or a cut runs along it.
            assert_eq!(edges.len(), out.lp(loops[0]).coedges.len());
        }
    }
    // Aslant, the ellipse halves the side by symmetry about its centre.
    split_at(&s, p, &plane(v3(0.0, 0.0, 5.0), v3(0.3, 0.2, 1.0)), &half);
}

#[test]
fn one_line_along_a_cylinder_does_not_divide_it() {
    let s = rod();
    let side = face_at(&s, v3(0.0, 5.0, 3.0));
    for x in [-6.0, 6.0] {
        // At −x the wall meets the side away from its seam, at +x along it.
        let half = wall(v3(0.0, 0.0, -1.0), v3(x, 0.0, -1.0), Vec3::Z * 12.0);
        refused(&s, &[side], &half);
        // Beside a cut that does divide the side, only that one is made: a bar along y, over
        // |x| ≤ 3, cuts out a patch 2·asin(3/5) of the turn wide and 2 tall.
        let bar = block(
            &at(v3(-3.0, 0.0, 4.0), Vec3::Z, Vec3::X),
            v3(6.0, 9.0, 2.0),
            "bar",
        );
        let mut tool = bar.unwrap();
        let patch = 20.0 * f64::asin(0.6);
        let want = [patch, 100.0 * PI - patch];
        let alone = split_at(&s, v3(0.0, -5.0, 3.0), &tool, &want);
        tool.append(&half);
        let out = split_at(&s, v3(0.0, -5.0, 3.0), &tool, &want);
        assert_eq!(counts(&out), counts(&alone));
    }
}

#[test]
fn a_ball_is_cut_into_caps_wherever_its_seam_and_poles_are() {
    // A plane at height h cuts a cap of area 2πR(R − h), whichever way it faces.
    let s = sphere(&Frame::WORLD, 5.0, "b").unwrap();
    let f = s.face_ids().next().unwrap();
    let ways = [
        Vec3::Z,
        -Vec3::Z,
        Vec3::X,
        -Vec3::X,
        Vec3::Y,
        v3(1.0, 0.2, 0.1),
        v3(-0.4, 0.3, 1.0),
        v3(1.0, 1.0, 1.0),
    ];
    for n in ways {
        for h in [0.0, 2.0, 4.5] {
            let n = n.unit().unwrap();
            let out = split(&s, &[f], &plane(n * h, n));
            assert!(check::check(&out).is_empty());
            close(measure::volume(&out), 500.0 * PI / 3.0);
            let got = areas(&out, &s.face(f).names);
            assert_eq!(got.len(), 2, "{n:?} at {h}");
            close(got[0], 10.0 * PI * (5.0 - h));
            close(got[1], 10.0 * PI * (5.0 + h));
        }
    }
}

#[test]
fn a_cone_is_cut_through_its_apex_and_round() {
    // Radius 3 and height 4, so its side is 5 long: area 15π, a quarter of it above half way.
    let s = cone(&Frame::WORLD, 3.0, 0.0, 4.0, "c").unwrap();
    let side = PI * 15.0;
    for n in [Vec3::X, Vec3::Y, v3(1.0, 0.4, 0.0)] {
        let f = (s.face_ids())
            .find(|&f| matches!(s.face(f).surface, Surface::Cone(_)))
            .unwrap();
        let out = split(&s, &[f], &plane(Vec3::ZERO, n));
        assert!(check::check(&out).is_empty(), "{n:?}");
        let got = areas(&out, &s.face(f).names);
        assert_eq!(got.len(), 2);
        got.iter().for_each(|&a| close(a, 0.5 * side));
    }
    let q = v3(0.0, 1.5, 2.0);
    let f = (s.face_ids())
        .find(|&f| matches!(s.face(f).surface, Surface::Cone(_)))
        .unwrap();
    let out = split(&s, &[f], &plane(q, Vec3::Z));
    assert!(check::check(&out).is_empty());
    let got = areas(&out, &s.face(f).names);
    assert_eq!(got.len(), 2);
    close(got[0], 0.25 * side);
    close(got[1], 0.75 * side);
}

#[test]
fn a_torus_is_cut_both_ways_round() {
    // Radii 10 and 3.
    let s = torus(&Frame::WORLD, 10.0, 3.0, "t").unwrap();
    let f = s.face_ids().next().unwrap();
    let whole = TAU * 10.0 * TAU * 3.0;
    let cases = [
        plane(Vec3::ZERO, Vec3::Y),
        plane(Vec3::ZERO, v3(1.0, 0.7, 0.0)),
        plane(Vec3::ZERO, Vec3::Z),
    ];
    for tool in cases {
        let out = split(&s, &[f], &tool);
        assert!(check::check(&out).is_empty());
        let got = areas(&out, &s.face(f).names);
        assert_eq!(got.len(), 2);
        got.iter().for_each(|&a| close(a, 0.5 * whole));
    }
    // The upright cylinder of radius 10 parts the outer half from the inner. Pappus: a half
    // circle's centroid is 2r/π from the tube's middle.
    let level = [
        TAU * (10.0 - 6.0 / PI) * PI * 3.0,
        TAU * (10.0 + 6.0 / PI) * PI * 3.0,
    ];
    let tube = cylinder(&at(v3(0.0, 0.0, -9.0), Vec3::Z, Vec3::X), 10.0, 18.0, "t").unwrap();
    let out = split(&s, &[f], &tube);
    assert!(check::check(&out).is_empty());
    let got = areas(&out, &s.face(f).names);
    assert_eq!(got.len(), 2);
    close(got[0], level[0]);
    close(got[1], level[1]);
    // One circle round the tube opens the torus and divides nothing.
    let half = wall(v3(0.0, 0.0, -5.0), v3(0.0, 20.0, -5.0), Vec3::Z * 10.0);
    refused(&s, &[f], &half);
}

#[test]
fn a_hole_through_the_seam_is_one_piece() {
    // A square bar along x through the rod's side at its seam: over |y| ≤ 3 the patch is
    // 2·asin(3/5) of the turn wide and 2 tall.
    let s = rod();
    let frame = at(v3(0.0, -3.0, 4.0), Vec3::Z, Vec3::X);
    let bar = block(&frame, v3(20.0, 6.0, 2.0), "bar").unwrap();
    let patch = 2.0 * 5.0 * 2.0 * f64::asin(0.6);
    let out = split_at(&s, v3(0.0, 5.0, 3.0), &bar, &[patch, 100.0 * PI - patch]);
    let small = face_at(&out, v3(5.0, 0.0, 5.0));
    assert_eq!(out.face(small).loops.len(), 1);
}

#[test]
fn a_spline_wall_is_cut_through() {
    // A loft of equal circles is a cylinder of radius 4 and height 10 on a spline surface.
    let sections: Vec<Section> = [0.0, 4.0, 10.0]
        .iter()
        .map(|&z| {
            let f = at(v3(0.0, 0.0, z), Vec3::Z, Vec3::X);
            Section::new(Profile::circle(Vec2::ZERO, 8.0), f)
        })
        .collect();
    let s = loft(&sections, false, "l").unwrap();
    let wall = (s.face_ids())
        .find(|&f| !matches!(s.face(f).surface, Surface::Plane(_)))
        .unwrap();
    for (tool, least) in [
        (plane(v3(0.0, 0.0, 7.0), Vec3::Z), 24.0 * PI),
        (plane(Vec3::ZERO, v3(0.3, 1.0, 0.0)), 40.0 * PI),
    ] {
        let out = split(&s, &[wall], &tool);
        assert!(check::check(&out).is_empty());
        let got = areas(&out, &s.face(wall).names);
        assert_eq!(got.len(), 2);
        assert!((got[0] - least).abs() < 1e-5, "{} against {least}", got[0]);
        assert!((got[0] + got[1] - 80.0 * PI).abs() < 1e-5);
    }
}

#[test]
fn a_split_solid_splits_again_and_goes_through_a_boolean() {
    let once = split_at(
        &slab(),
        v3(1.0, 1.0, 10.0),
        &plane(Vec3::ZERO, Vec3::X),
        &[400.0, 400.0],
    );
    // Both halves of the top crossed by y = 10, one listed.
    let across = plane(v3(0.0, 10.0, 0.0), Vec3::Y);
    let f = face_at(&once, v3(1.0, 1.0, 10.0));
    let twice = split(&once, &[f], &across);
    assert!(check::check(&twice).is_empty());
    let got = areas(&twice, &once.face(f).names);
    assert_eq!(got.len(), 3);
    for (g, w) in got.iter().zip([200.0, 200.0, 400.0]) {
        close(*g, w);
    }
    // The boolean merges faces on one surface, so the drilled slab has its six and the bore.
    let bore = cylinder(&at(v3(0.0, 10.0, -1.0), Vec3::Z, Vec3::X), 2.0, 12.0, "h").unwrap();
    let drilled = boolean::difference(&twice, &bore).unwrap();
    assert_eq!(drilled.face_count(), 7);
    close(measure::volume(&drilled), 8000.0 - 40.0 * PI);
}

#[test]
fn solids_and_voids_keep_their_places() {
    // A box with a cubic void, and another box beside it.
    let cube = |x: f64, size: f64| {
        let frame = at(v3(x, -0.5 * size, -0.5 * size), Vec3::Z, Vec3::X);
        block(&frame, v3(size, size, size), "b").unwrap()
    };
    let mut s = boolean::difference(&cube(0.0, 10.0), &cube(3.0, 4.0)).unwrap();
    s.append(&cube(20.0, 10.0));
    let tool = plane(Vec3::ZERO, Vec3::Y);
    // The void's roof, and the second box's top.
    let roof = face_at(&s, v3(4.0, 1.0, 2.0));
    let top = face_at(&s, v3(22.0, 1.0, 5.0));
    for (faces, count) in [(vec![roof], 19), (vec![top], 19), (vec![top, roof], 20)] {
        let out = split(&s, &faces, &tool);
        assert!(check::check(&out).is_empty());
        assert_eq!(out.face_count(), count);
        let shells: Vec<_> = (out.solid_ids())
            .map(|i| (out.solid(i).shells.len(), out.solid(i).outer))
            .collect();
        assert_eq!(shells, [(2, 1), (1, 1)]);
        close(measure::volume(&out), 2000.0 - 64.0);
    }
}

#[test]
fn faces_away_from_the_cut_keep_their_memos() {
    let s = slab();
    let top = face_at(&s, v3(1.0, 1.0, 10.0));
    let bottom = face_at(&s, v3(1.0, 1.0, 0.0));
    let out = split(&s, &[top], &plane(Vec3::ZERO, Vec3::X));
    let same = face_at(&out, v3(1.0, 1.0, 0.0));
    assert_eq!(out.memo(same).id, s.memo(bottom).id);
    // The sides at y = 0 and y = 20 gain a corner; those at the ends are untouched.
    let end = face_at(&out, v3(20.0, 1.0, 1.0));
    assert_eq!(out.memo(end).id, s.memo(face_at(&s, v3(20.0, 1.0, 1.0))).id);
}

#[test]
fn a_canceled_split_says_so() {
    let ctx = Ctx::new();
    ctx.cancel();
    let s = slab();
    let top = face_at(&s, v3(1.0, 1.0, 10.0));
    let got = twins::split_faces(&ctx, &s, &[top], &plane(Vec3::ZERO, Vec3::X));
    assert_eq!(got, Err(Error::Canceled));
}

#[test]
fn sheets_that_cross_each_other_are_refused_as_one_tool() {
    let s = slab();
    let top = face_at(&s, v3(1.0, 1.0, 10.0));
    let (first, second) = (
        plane(Vec3::ZERO, Vec3::X),
        plane(v3(0.0, 10.0, 0.0), Vec3::Y),
    );
    let mut both = first.clone();
    both.append(&second);
    let Err(Error::InvalidInput(why)) = split_faces(&s, &[top], &both) else {
        panic!("crossing sheets were taken as a tool");
    };
    assert!(why.contains("not a sheet"), "{why}");
    // One after the other they give the four quarters.
    let once = split(&s, &[top], &first);
    let names = &s.face(top).names;
    let halves: Vec<FaceId> = (once.face_ids())
        .filter(|&f| once.face(f).names == *names)
        .collect();
    let out = split(&once, &halves, &second);
    assert!(check::check(&out).is_empty());
    let got = areas(&out, names);
    assert_eq!(got.len(), 4);
    got.iter().for_each(|&a| close(a, 200.0));
}

/// How many faces of the split body come from each face of `s`.
fn pieces(s: &Brep, split: &SplitFaces) -> Vec<usize> {
    let count = |f| split.sources.iter().filter(|&&g| g == f).count();
    s.face_ids().map(count).collect()
}

#[test]
fn sources_tell_pieces_of_faces_with_the_same_names_apart() {
    // The top in three strips, 5, 15 and 20 wide, then two of them cut across: all share names.
    let s = slab();
    let top = face_at(&s, v3(1.0, 1.0, 10.0));
    let mut tool = plane(v3(-15.0, 0.0, 0.0), Vec3::X);
    tool.append(&plane(Vec3::ZERO, Vec3::X));
    let once = split_faces(&s, &[top], &tool).unwrap();
    let mut want = vec![1; 6];
    want[top.index()] = 3;
    assert_eq!(pieces(&s, &once), want);
    let strip = |x: f64| face_at(&once.body, v3(x, 1.0, 10.0));
    let (a, b, c) = (strip(-18.0), strip(-10.0), strip(10.0));
    for f in [a, b, c] {
        assert_eq!(once.sources[f.index()], top);
    }
    let across = plane(v3(0.0, 5.0, 0.0), Vec3::Y);
    let twice = split_faces(&once.body, &[a, c], &across).unwrap();
    for (x, width, from) in [(-18.0, 5.0, a), (10.0, 20.0, c)] {
        for (y, depth) in [(1.0, 5.0), (9.0, 15.0)] {
            let f = face_at(&twice.body, v3(x, y, 10.0));
            assert_eq!(twice.sources[f.index()], from);
            close(measure::face_area(&twice.body, f), width * depth);
        }
    }
    assert_eq!(pieces(&once.body, &twice)[b.index()], 1);
}

#[test]
fn a_listed_face_the_tool_misses_is_whole_and_once_in_the_sources() {
    let s = slab();
    let (top, end) = (
        face_at(&s, v3(1.0, 1.0, 10.0)),
        face_at(&s, v3(20.0, 5.0, 5.0)),
    );
    let out = split_faces(&s, &[end, top], &plane(Vec3::ZERO, Vec3::X)).unwrap();
    let mut want = vec![1; 6];
    want[top.index()] = 2;
    assert_eq!(pieces(&s, &out), want);
    let whole = face_at(&out.body, v3(20.0, 5.0, 5.0));
    assert_eq!(out.sources[whole.index()], end);
    close(measure::face_area(&out.body, whole), 200.0);
}

#[test]
fn sources_run_through_several_solids_in_one_arena() {
    // Three equal cubes along x, every face of one named as its fellow of the others: the first
    // has no face listed, the second is cut, the third is listed and missed.
    let mut s = Brep::new();
    for x in [0.0, 20.0, 40.0] {
        let frame = at(v3(x, 0.0, 0.0), Vec3::Z, Vec3::X);
        s.append(&block(&frame, v3(10.0, 10.0, 10.0), "b").unwrap());
    }
    let tops = [5.0, 25.0, 45.0].map(|x| face_at(&s, v3(x, 1.0, 10.0)));
    let tool = plane(v3(23.0, 0.0, 0.0), Vec3::X);
    let out = split_faces(&s, &[tops[2], tops[1]], &tool).unwrap();
    let mut want = vec![1; 18];
    want[tops[1].index()] = 2;
    assert_eq!(pieces(&s, &out), want);
    for (x, from, area) in [
        (5.0, tops[0], 100.0),
        (21.0, tops[1], 30.0),
        (25.0, tops[1], 70.0),
        (45.0, tops[2], 100.0),
    ] {
        let f = face_at(&out.body, v3(x, 1.0, 10.0));
        assert_eq!(out.sources[f.index()], from);
        close(measure::face_area(&out.body, f), area);
    }
}
