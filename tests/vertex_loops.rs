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
    check, measure,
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

#[test]
fn a_point_held_on_a_cone_moves_with_its_offset() {
    use springrep::{geom::Surface, math::Frame, primitive::cone, sheet, tol};

    // The side of a frustum whose radius is 4 + z, holding the point (0, 6.5, 2.5) on it, where
    // its outward normal is (0, 1, −1)/√2.
    let frustum = cone(&Frame::WORLD, 4.0, 9.0, 5.0, "c").unwrap();
    let text = step::write(&frustum, "cone")
        .unwrap()
        .replace("ADVANCED_FACE('c.side',(", "ADVANCED_FACE('c.side',(#904,")
        .replace(
            "DATA;",
            "DATA;
#901=CARTESIAN_POINT('',(0.,6.5,2.5));
#902=VERTEX_POINT('',#901);
#903=VERTEX_LOOP('',#902);
#904=FACE_BOUND('',#903,.T.);",
        );
    let body = step::read_part(text.as_bytes(), "in").unwrap();
    let side = body
        .face_ids()
        .find(|&f| matches!(body.face(f).surface, Surface::Cone(_)))
        .unwrap();
    let side = sheet::from_faces(&body, &[side]).unwrap();
    for d in [-0.4, 0.4] {
        let moved = sheet::offset(&side, d, "o").unwrap();
        assert!(check::check_sheet(&moved).is_empty(), "{d}");
        let held: Vec<_> = moved
            .loop_ids()
            .filter(|&lp| moved.is_vertex_loop(lp))
            .map(|lp| {
                let edge = moved.coedge(moved.lp(lp).coedges[0]).edge;
                moved.vertex(moved.edge(edge).start).point
            })
            .collect();
        let s = d / 2.0_f64.sqrt();
        let want = springrep::math::Point3::new(0.0, 6.5 + s, 2.5 - s);
        assert!(
            held.len() == 1 && held[0].dist(want) <= tol::LINEAR,
            "{d}: {held:?}"
        );
    }
}
