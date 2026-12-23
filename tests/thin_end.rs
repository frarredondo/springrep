use springrep::boolean::difference;
use springrep::math::{Frame, Vec3};
use springrep::mesh::{MeshOptions, tessellate};
use springrep::primitive::{block, cylinder};
use springrep::sweep::{Motion, solid};
use springrep::{check, measure};

#[test]
fn a_slot_with_two_thin_ends_keeps_its_area_and_meshes() {
    let (length, width, thickness, radius) = (20.0, 10.0, 4.0, 4.0);
    for (degrees, span) in [(10f64, 8.0), (10.0, 4.0), (20.0, 8.0)] {
        let (tilt, lean) = (degrees.to_radians(), 90.0000018f64);
        let step = Vec3::new(
            (90.0 - lean).to_radians().tan() / tilt.cos(),
            tilt.tan(),
            1.0,
        );
        let start = Vec3::new((length - span) / 2.0, 0.0, thickness / 2.0)
            - step * (thickness / 2.0 + 2.5 * radius);
        let end = Frame::new(start, Vec3::X, Vec3::Y).unwrap();
        let drum = cylinder(&end, radius, span, "drum").unwrap();
        let corner = Frame::new(Vec3::new(0.0, -width / 2.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let plate = block(&corner, Vec3::new(length, width, thickness), "plate").unwrap();
        let push = Motion::Slide(step * (thickness + 6.0 * radius));
        let slot = solid(&drum, &push, "slot").unwrap();
        let cut = difference(&plate, &slot).unwrap();
        assert!(check::check(&cut).is_empty());
        // Each level removes a rectangle and two half ellipses. The
        // end walls together sweep one ellipse in the normal section;
        // its perimeter differs from four radii by O(lean_cos² |ln lean_cos|).
        let opening = 2.0 * radius * span / tilt.cos()
            + std::f64::consts::PI * radius * radius * step.x.abs();
        let volume = thickness * (length * width - opening);
        let area = 2.0 * (length * width + thickness * (length + width) - opening)
            + (2.0 * span + 4.0 * radius) * step.norm() * thickness;
        assert!((measure::volume(&cut) / volume - 1.0).abs() < 1e-6);
        assert!(
            (measure::area(&cut) / area - 1.0).abs() < 1e-6,
            "{degrees} {span}: {} expected {area}",
            measure::area(&cut)
        );
        tessellate(&cut, &MeshOptions::new(1e-3, 0.1)).unwrap();
    }
}
