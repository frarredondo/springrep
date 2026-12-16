//! A face may hold a point inside it, a `VERTEX_LOOP`, where another body touches it: a ball on
//! its race. On a face round an axis that point can lie on the face's seam, and its mesh must
//! then run through the point on both sides of the seam.
//!
//! The fixtures are written for springrep entity by entity from the ISO 10303-42 definitions,
//! with no CAD program. Each is a cylinder of radius 5 from z = 0 to 10, its side bounded by its
//! two circles, whose vertices are at +x, and no seam, holding a point at half height:
//! - `on`: the point at +x, on the line through the circles' vertices, where the side's seam goes.
//! - `off`: the point at −x.

use std::f64::consts::PI;

use springrep::{
    check,
    math::Point3,
    measure,
    mesh::{self, MeshOptions},
    step,
};

fn reads_and_meshes(text: &[u8], name: &str, x: f64) {
    let (r, h) = (5.0_f64, 10.0);
    let volume = PI * r * r * h;
    let area = 2.0 * PI * r * r + 2.0 * PI * r * h;
    let imp = step::read(text, name).unwrap();
    assert!(imp.rejected.is_empty(), "{name}: {:?}", imp.rejected);
    let b = imp.brep;
    assert_eq!(b.solid_ids().count(), 1, "{name}");
    assert!(
        check::check(&b).is_empty(),
        "{name}: {:?}",
        check::check(&b)
    );
    let (a, v) = measure::area_and_volume(&b);
    assert!((v - volume).abs() < 1e-9 * volume, "{name}: volume {v}");
    assert!((a - area).abs() < 1e-9 * area, "{name}: area {a}");
    let linear = 0.01;
    let m = mesh::tessellate(&b, &MeshOptions::within(linear))
        .unwrap_or_else(|e| panic!("{name}: {e}"));
    let s = b.solid_ids().next().unwrap();
    let rep = mesh::report(&b, &m, s);
    assert!(rep.watertight(), "{name}: {rep:?}");
    assert_eq!(rep.degenerate_triangles, 0, "{name}");
    // Every chord of the circles and the side lies within the deflection inside the cylinder,
    // and every mesh point on it, so the mesh holds the cylinder of radius r − deflection.
    let least = PI * (r - linear).powi(2) * h;
    let got = rep.volume.abs();
    assert!(got <= volume && got >= least, "{name}: mesh volume {got}");
    let held = [x, 0.0, 0.5 * h];
    let corner = m.triangles.iter().flatten().any(|&i| {
        let p = m.positions[i as usize];
        (p.x - held[0]).abs() + (p.y - held[1]).abs() + (p.z - held[2]).abs() <= 1e-12
    });
    assert!(corner, "{name}: no triangle has the held point as a corner");
}

#[test]
fn a_point_held_on_the_seam_meshes_through_the_point() {
    let text = include_bytes!("fixtures/vertex-loop-on-seam.step");
    reads_and_meshes(text, "vertex-loop-on-seam", 5.0);
}

#[test]
fn a_point_held_off_the_seam_meshes_through_the_point() {
    let text = include_bytes!("fixtures/vertex-loop-off-seam.step");
    reads_and_meshes(text, "vertex-loop-off-seam", -5.0);
}

#[test]
fn an_imported_cylindrical_sheet_keeps_its_area_when_turned_over() {
    use springrep::{geom::Surface, sheet, tol};

    let text = include_bytes!("fixtures/vertex-loop-off-seam.step");
    let body = step::read(text, "cylinder").unwrap().brep;
    let side = body
        .face_ids()
        .find(|&face| matches!(body.face(face).surface, Surface::Cylinder(_)))
        .unwrap();
    let side = sheet::from_faces(&body, &[side]).unwrap();
    let flipped = sheet::flipped(&side).unwrap();
    let (radius, height) = (5.0, 10.0);
    let area = 2.0 * PI * radius * height;
    assert!((measure::area(&flipped) - area).abs() <= 2.0 * PI * (radius + height) * tol::LINEAR);
}

/// The side of a frustum whose radius is 4 + z, as a sheet holding `points`.
fn frustum_holding(points: &[[f64; 3]]) -> springrep::topo::Brep {
    use springrep::{geom::Surface, math::Frame, primitive::cone, sheet};

    let frustum = cone(&Frame::WORLD, 4.0, 9.0, 5.0, "c").unwrap();
    let (mut bounds, mut entities) = (String::new(), String::new());
    for (k, [x, y, z]) in points.iter().enumerate() {
        let id = 901 + 4 * k;
        bounds += &format!("#{},", id + 3);
        entities += &format!(
            "\n#{id}=CARTESIAN_POINT('',({x:?},{y:?},{z:?}));\n#{}=VERTEX_POINT('',#{id});\n\
             #{}=VERTEX_LOOP('',#{});\n#{}=FACE_BOUND('',#{},.T.);",
            id + 1,
            id + 2,
            id + 1,
            id + 3,
            id + 2
        );
    }
    let text = step::write(&frustum, "cone")
        .unwrap()
        .replace(
            "ADVANCED_FACE('c.side',(",
            &format!("ADVANCED_FACE('c.side',({bounds}"),
        )
        .replace("DATA;", &format!("DATA;{entities}"));
    let body = step::read_part(text.as_bytes(), "in").unwrap();
    let side = body
        .face_ids()
        .find(|&f| matches!(body.face(f).surface, Surface::Cone(_)))
        .unwrap();
    sheet::from_faces(&body, &[side]).unwrap()
}

/// The points `b`'s vertex loops hold.
fn held(b: &springrep::topo::Brep) -> Vec<Point3> {
    b.loop_ids()
        .filter(|&lp| b.is_vertex_loop(lp))
        .map(|lp| {
            let edge = b.coedge(b.lp(lp).coedges[0]).edge;
            b.vertex(b.edge(edge).start).point
        })
        .collect()
}

/// The frustum's side `sheet` offset by `d`, which must hold one point, within the tolerance of
/// `want`.
fn offset_holds(sheet: &springrep::topo::Brep, d: f64, want: Point3) {
    let moved = springrep::sheet::offset(sheet, d, "o").unwrap();
    assert!(check::check_sheet(&moved).is_empty(), "{d}");
    let held = held(&moved);
    assert!(
        held.len() == 1 && held[0].dist(want) <= springrep::tol::LINEAR,
        "{d}: {held:?}"
    );
}

#[test]
fn a_point_held_on_a_cone_moves_with_its_offset() {
    // Its outward normal at (0, 6.5, 2.5) is (0, 1, −1)/√2.
    let side = frustum_holding(&[[0.0, 6.5, 2.5]]);
    for d in [-0.4, 0.4] {
        let s = d / 2.0_f64.sqrt();
        offset_holds(&side, d, Point3::new(0.0, 6.5 + s, 2.5 - s));
    }
}

#[test]
fn two_points_held_on_a_cone_meet_on_its_inward_offset() {
    // Two points 2e-7 apart at r = 6.5, turned about the axis: offset by −5 along the normal
    // (0, 1, −1)/√2, both lie at r = 6.5 − 5/√2, under 1e-7 apart, so they are one point.
    let turn = 2e-7_f64 / 6.5;
    let side = frustum_holding(&[[0.0, 6.5, 2.5], [-6.5 * turn.sin(), 6.5 * turn.cos(), 2.5]]);
    let s = 5.0 / 2.0_f64.sqrt();
    offset_holds(&side, -5.0, Point3::new(0.0, 6.5 - s, 2.5 + s));
}

#[test]
fn a_point_held_on_a_cones_seam_moves_with_its_offset() {
    // The side's seam runs up its +x generator, where the outward normal is (1, 0, −1)/√2.
    let side = frustum_holding(&[[6.5, 0.0, 2.5]]);
    for d in [-0.4, 0.4] {
        let s = d / 2.0_f64.sqrt();
        offset_holds(&side, d, Point3::new(6.5 + s, 0.0, 2.5 - s));
    }
}
