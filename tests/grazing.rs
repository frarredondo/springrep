//! Solids whose curved sides graze: they share a sliver far thinner than it is long, their sides
//! cross at a shallow angle, and where the sliver ends each solid's edges cross the other's.

use std::f64::consts::PI;

use springrep::{
    boolean::{difference, intersection, union},
    check,
    geom::BSpline,
    loft::{Section, loft},
    math::{Frame, Point3, Transform, Vec2, Vec3},
    measure,
    mesh::{self, MeshOptions},
    primitive,
    profile::{NamedSegment, Profile, Segment},
    step,
    sweep::extrude,
    topo::Brep,
};

/// One tooth of each of two spur gears in mesh, cut down to the 1.2 × 1 × 2 mm about where their
/// flanks touch: spline flanks that cross at a few ten-thousandths of a radian, each ending on
/// the same plane as the other.
fn teeth() -> (Brep, Brep) {
    let read = |bytes: &[u8], name: &str| {
        let import = step::read(bytes, name).unwrap();
        assert!(import.rejected.is_empty(), "{:?}", import.rejected);
        import.brep
    };
    (
        read(include_bytes!("fixtures/grazing-tooth-a.step"), "a"),
        read(include_bytes!("fixtures/grazing-tooth-b.step"), "b"),
    )
}

#[test]
fn two_flanks_that_graze_share_the_same_sliver_whichever_is_first() {
    // Where two edges cross at a shallow angle the crossing is found from each solid's edge, a
    // few tenths of a micron apart along the graze: it is one vertex, and every intersection
    // curve of the faces round it ends there.
    let (a, b) = teeth();
    let (one, other) = (intersection(&a, &b).unwrap(), intersection(&b, &a).unwrap());
    assert!(check::check(&one).is_empty() && check::check(&other).is_empty());
    let (v, w) = (measure::volume(&one), measure::volume(&other));
    // A lens about 2.4e-6 mm³: 0.4 mm³ and 0.7 mm³ of tooth sharing a few millionths.
    assert!((2.0e-6..3.0e-6).contains(&v), "{v}");
    assert!((v - w).abs() < 1e-3 * v, "{v} against {w}");
}

#[test]
fn a_thin_lens_between_parabolic_walls_keeps_both_edges_of_each_cap() {
    let wall = |s: f64, bottom: f64, top: f64| {
        let curve =
            BSpline::interpolate(&[Vec3::new(-s, s, 0.), Vec3::ZERO, Vec3::new(s, s, 0.)]).unwrap();
        let p = Profile::outline(vec![
            NamedSegment::new(
                Segment::Spline {
                    curve,
                    reversed: false,
                },
                "wall",
            ),
            NamedSegment::line(Vec2::new(s, s), Vec2::new(-s, s), "back"),
        ]);
        let f = Frame::WORLD.translated(Vec3::new(0., -s * 6.25e-8, bottom));
        extrude(&p, &f, top - bottom, "part").unwrap()
    };
    let lens = intersection(&wall(1., -1., 1.), &wall(-1., -2., 2.)).unwrap();
    // For |x| ≤ 0.00025, the gap is 1.25e-7 − 2x². The area is 2/3 of the maximum gap,
    // multiplied by the width.
    let area = 2. / 3. * 0.0005 * 1.25e-7;
    let v = measure::volume(&lens);
    assert!((v - 2. * area).abs() < 1e-6 * 2. * area, "{v}");

    let cap = primitive::cylinder(&Frame::WORLD, 0.5, 1., "cap").unwrap();
    let capped = union(&wall(1., -2., 0.), &cap).unwrap();
    let lens = intersection(&capped, &wall(-1., -1., 0.)).unwrap();
    let v = measure::volume(&lens);
    assert!((v - area).abs() < 1e-6 * area, "{v}");
}

#[test]
fn a_shaft_a_hair_off_its_bores_axis_shares_the_crescent_between_them() {
    // A shaft r 2 and a ring whose bore is r 2, 8 long, the bore's axis d off the shaft's: the
    // shaft stands out of the bore on one side by up to d, a crescent of area 2·r·d to first
    // order. The bore's seam lies along the side the shaft stands out least, d²/(2r) from the
    // shaft's surface, inside the tolerance once d is under half a micron: it bounds no material,
    // and the shaft is cut only where the two surfaces cross.
    let shaft = primitive::cylinder(
        &Frame::new(Vec3::new(0.0, 0.0, -5.0), Vec3::Z, Vec3::X).unwrap(),
        2.0,
        20.0,
        "shaft",
    )
    .unwrap();
    let outer = primitive::cylinder(&Frame::WORLD, 2.9, 8.0, "outer").unwrap();
    let bore = primitive::cylinder(
        &Frame::new(Vec3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap(),
        2.0,
        10.0,
        "bore",
    )
    .unwrap();
    let ring = difference(&outer, &bore).unwrap();
    for (d, tilt) in [(4e-4, 0.0), (1e-5, 0.0), (4e-4, 1.6e-5)] {
        let mut placed = ring.clone();
        placed.transform(&Transform::rotation(
            Point3::new(0.0, 0.0, 4.0),
            Vec3::X,
            tilt,
        ));
        placed.transform(&Transform::translation(Vec3::new(0.0, d, 0.0)));
        let shared = intersection(&shaft, &placed).unwrap_or_else(|e| panic!("{d} {tilt}: {e}"));
        assert!(check::check(&shared).is_empty(), "{d} {tilt}");
        // 2·r·d·8, less a d³ term far under the tolerance; a tilt this small changes it by
        // under a part in a million.
        let want = 2.0 * 2.0 * d * 8.0;
        let got = measure::volume(&shared);
        assert!(
            (got - want).abs() < 1e-5 * want,
            "{d} {tilt}: {got} against {want}"
        );
    }
}

#[test]
fn a_rib_a_hair_into_the_notch_it_stands_in_only_touches_it() {
    // A disc r 42.5, 16 thick, with a notch r 2 in its rim, its axis at r 43 round 225 degrees;
    // a rib r 1.95 stands in the notch, its axis at r 42.95 on the same line, so the two touch
    // along one line at r 41. The notch is set 3.16e-9 further out, as a rounded pose leaves it:
    // the rib reaches that far into the disc. Curvatures this close cross 1.4 um either side of
    // where they touch for so small an overlap, and the sliver between has no side; within the
    // tolerance the rib touches the notch, and they share nothing.
    let along = |r: f64| {
        let a = 1.25 * PI;
        Vec3::new(r * a.cos(), r * a.sin(), 0.0)
    };
    let out = Vec3::new(1.0, 1.0, 0.0).unit().unwrap();
    let disc = primitive::cylinder(
        &Frame::new(Vec3::ZERO, Vec3::Z, out).unwrap(),
        42.5,
        16.0,
        "disc",
    )
    .unwrap();
    let notch = primitive::cylinder(
        &Frame::new(along(43.0 + 3.16e-9) - Vec3::Z, Vec3::Z, -out).unwrap(),
        2.0,
        18.0,
        "notch",
    )
    .unwrap();
    let notched = difference(&disc, &notch).unwrap();
    let rib = primitive::cylinder(
        &Frame::new(along(42.95), Vec3::Z, -Vec3::X).unwrap(),
        1.95,
        20.0,
        "rib",
    )
    .unwrap();
    let shared = intersection(&notched, &rib).unwrap();
    assert!(check::check(&shared).is_empty());
    assert!(
        measure::volume(&shared).abs() < 1e-12,
        "{}",
        measure::volume(&shared)
    );
}

#[test]
fn a_press_fit_pin_a_hair_off_its_bores_axis_shares_the_ring_of_its_interference() {
    // A plate 4.7 thick bored r 3.95, and a pin r 4 pressed into it with its end flush with the
    // plate's face, chamfered 0.5 at 45 degrees, its axis 3e-7 off the bore's: more than the
    // tolerance, so not on one axis, and far less than anything a design means. The chamfer
    // crosses the bore in a curve that is a circle to the tolerance all round.
    let plate = primitive::block(
        &Frame::new(Vec3::new(-10.0, 0.0, -10.0), Vec3::Y, Vec3::Z).unwrap(),
        Vec3::new(20.0, 20.0, 4.7),
        "plate",
    )
    .unwrap();
    let bore = primitive::cylinder(
        &Frame::new(Vec3::new(0.0, -1.0, 0.0), Vec3::Y, Vec3::X).unwrap(),
        3.95,
        10.0,
        "bore",
    )
    .unwrap();
    let holed = difference(&plate, &bore).unwrap();
    let o = Vec3::new(3e-7, 0.0, 0.0);
    let chamfer = primitive::cone(
        &Frame::new(o, Vec3::Y, Vec3::X).unwrap(),
        3.5,
        4.0,
        0.5,
        "pin",
    )
    .unwrap();
    let shank = primitive::cylinder(
        &Frame::new(o + Vec3::new(0.0, 0.5, 0.0), Vec3::Y, Vec3::X).unwrap(),
        4.0,
        20.0,
        "pin",
    )
    .unwrap();
    let pin = union(&chamfer, &shank).unwrap();
    let shared = intersection(&holed, &pin).unwrap();
    assert!(check::check(&shared).is_empty());
    // The ring between r 3.95 and 4 over the 4.2 of shank in the plate, and over the chamfer the
    // ring between r 3.95 and its radius from y = 0.45 to 0.5: π·(4² − 3.95²)·4.2 plus the cone's
    // π·∫ (r(y)² − 3.95²) dy with r = 3.5 + y, from 0.45 to 0.5: π·0.05²·0.05/3... worked as
    // π·(0.05³/3 + 3.95·0.05²) = π·0.009917.
    let want = PI * (16.0 - 15.6025) * 4.2 + PI * (0.05f64.powi(3) / 3.0 + 3.95 * 0.0025);
    let got = measure::volume(&shared);
    assert!((got - want).abs() < 1e-6 * want, "{got} against {want}");
}

#[test]
fn an_insert_turned_a_hair_off_its_holes_axis_shares_the_crescent_between_them() {
    // A plate 8 thick bored r 2.9 with a chamfered mouth, and an insert r 2.9 in the bore, its end
    // at the chamfer's foot, its axis 5.2e-6 off the bore's across the seams and turned 2e-10 off
    // it, as a rounded pose leaves it. Parallel, the cylinders cross in two lines along both seams;
    // turned that hair, in curves running along each other the whole length.
    let plate = primitive::block(
        &Frame::new(Vec3::new(-10.0, 0.0, -10.0), Vec3::Y, Vec3::Z).unwrap(),
        Vec3::new(20.0, 20.0, 8.0),
        "plate",
    )
    .unwrap();
    let bore = primitive::cylinder(
        &Frame::new(Vec3::new(0.0, -1.0, 0.0), Vec3::Y, Vec3::X).unwrap(),
        2.9,
        10.0,
        "bore",
    )
    .unwrap();
    let mouth = primitive::cone(
        &Frame::new(Vec3::new(0.0, -0.5, 0.0), Vec3::Y, Vec3::X).unwrap(),
        3.9,
        2.9,
        1.0,
        "mouth",
    )
    .unwrap();
    let holed = difference(&difference(&plate, &bore).unwrap(), &mouth).unwrap();
    let d = 5.2e-6;
    for lift in [0.0, -4.2e-6, 0.3] {
        let insert = primitive::cylinder(
            &Frame::new(
                Vec3::new(0.0, 0.5 + lift, d),
                Vec3::new(2e-10, 1.0, 0.0),
                -Vec3::X,
            )
            .unwrap(),
            2.9,
            6.0,
            "insert",
        )
        .unwrap();
        let shared = intersection(&holed, &insert).unwrap_or_else(|e| panic!("{lift}: {e}"));
        assert!(check::check(&shared).is_empty(), "{lift}");
        // The crescent 2·r·d across, over the 6 of insert in the bore.
        let want = 2.0 * 2.9 * d * 6.0;
        let got = measure::volume(&shared);
        assert!(
            (got - want).abs() < 1e-3 * want,
            "{lift}: {got} against {want}"
        );
    }
}

#[test]
fn an_insert_a_hair_off_its_holes_axis_with_its_end_a_hair_into_the_chamfer_is_valid() {
    // The plate of the test above, and the insert 5.2e-6 off the bore's axis at 5° to x, its end
    // 4.2e-6 out of the bore into the chamfer, cut flat at z = 2. The insert's rim crosses the
    // chamfer at about 1e-6 rad, placed only to a tenth of a millimetre, and the cut's corner on
    // the rim lies 0.14 mm from it. On one axis, the insert only touches the bore.
    let plate = primitive::block(
        &Frame::new(Vec3::new(-10.0, 0.0, -10.0), Vec3::Y, Vec3::Z).unwrap(),
        Vec3::new(20.0, 20.0, 8.0),
        "plate",
    )
    .unwrap();
    let bore = primitive::cylinder(
        &Frame::new(Vec3::new(0.0, -1.0, 0.0), Vec3::Y, Vec3::X).unwrap(),
        2.9,
        10.0,
        "bore",
    )
    .unwrap();
    let mouth = primitive::cone(
        &Frame::new(Vec3::new(0.0, -0.5, 0.0), Vec3::Y, Vec3::X).unwrap(),
        3.9,
        2.9,
        1.0,
        "mouth",
    )
    .unwrap();
    let holed = difference(&difference(&plate, &bore).unwrap(), &mouth).unwrap();
    let below = primitive::block(
        &Frame::new(Vec3::new(-10.0, -1.0, -10.0), Vec3::Z, Vec3::X).unwrap(),
        Vec3::new(20.0, 12.0, 12.0),
        "below",
    )
    .unwrap();
    let d = 5.2e-6;
    let (s, c) = 5f64.to_radians().sin_cos();
    let insert = primitive::cylinder(
        &Frame::new(Vec3::new(d * c, 0.5 - 4.2e-6, d * s), Vec3::Y, -Vec3::X).unwrap(),
        2.9,
        6.0,
        "insert",
    )
    .unwrap();
    let insert = intersection(&insert, &below).unwrap();
    let shared = intersection(&holed, &insert).unwrap();
    assert!(check::check(&shared).is_empty());
    // At most the crescent 2·r·d across over the 6 of insert.
    let got = measure::volume(&shared);
    assert!(got.abs() <= 2.0 * 2.9 * d * 6.0, "{got}");
}

#[test]
fn a_plane_a_hair_off_parallel_to_a_holes_axis_cuts_it_in_two_lines() {
    // A plate 10 × 10 × 4 with a hole r 1.6 through it, its axis turned 5.7e-10 rad off z as a
    // rounded pose leaves it, cut at y = 5.5, through the hole 0.5 off its axis. The plane meets
    // the hole in an ellipse 2.8e9 mm long whose centre lies 1e9 mm away; across the plate it is
    // two lines to far under the tolerance.
    let plate = primitive::block(&Frame::WORLD, Vec3::new(10.0, 10.0, 4.0), "plate").unwrap();
    let tilt = 5.7e-10;
    let hole = primitive::cylinder(
        &Frame::new(
            Vec3::new(5.0, 5.0, -1.0),
            Vec3::new(0.0, tilt, 1.0),
            Vec3::X,
        )
        .unwrap(),
        1.6,
        6.0,
        "hole",
    )
    .unwrap();
    let holed = difference(&plate, &hole).unwrap();
    let below = primitive::block(
        &Frame::new(Vec3::new(-1.0, -1.0, -1.0), Vec3::Z, Vec3::X).unwrap(),
        Vec3::new(12.0, 6.5, 6.0),
        "below",
    )
    .unwrap();
    let cut = intersection(&holed, &below).unwrap();
    assert!(check::check(&cut).is_empty());
    // The plate's 10 × 5.5 × 4, less the hole's disc below y = 5.5 over the 4: the whole disc but
    // the segment beyond a chord 0.5 off its centre, r²·acos(d/r) − d·√(r² − d²).
    let (r, d): (f64, f64) = (1.6, 0.5);
    let segment = r * r * (d / r).acos() - d * (r * r - d * d).sqrt();
    let want = 220.0 - 4.0 * (PI * r * r - segment);
    let got = measure::volume(&cut);
    assert!((got - want).abs() < 1e-9 * want, "{got} against {want}");
}

/// A tooth of a bevel pinion, and the solid one of its flanks sweeps as the tooth turns in mesh
/// (both written by springrep): near one corner of the tooth the swept solid's sheet leaves the
/// flank almost tangent to it, so the curve where the two meet ends on the tooth's edge only to
/// within a graze's reach, a few microns, and bounds a sliver of the sheet with the edge.
fn tooth_and_flank_swept() -> (Brep, Brep) {
    let read = |bytes: &[u8], name: &str| {
        let import = step::read(bytes, name).unwrap();
        assert!(import.rejected.is_empty(), "{:?}", import.rejected);
        import.brep
    };
    (
        read(include_bytes!("fixtures/bevel-pinion-tooth.step"), "tooth"),
        read(
            include_bytes!("fixtures/bevel-pinion-flank-swept.step"),
            "swept",
        ),
    )
}

#[test]
fn a_sheet_leaving_a_flank_at_a_graze_keeps_the_sliver_between_its_cut_and_the_edge() {
    // The cut ends where it meets the edge at its vertex's place on the sheet: followed along its
    // curve to its end it would stand off that place, the cut would end where nothing else does,
    // and the sliver would be lost from both solids, leaving the edge used by one face.
    let (tooth, swept) = tooth_and_flank_swept();
    let (a, b) = (measure::volume(&tooth), measure::volume(&swept));
    let joined = [
        union(&tooth, &swept).unwrap(),
        union(&swept, &tooth).unwrap(),
    ];
    let shared = [
        intersection(&tooth, &swept).unwrap(),
        intersection(&swept, &tooth).unwrap(),
    ];
    for s in joined.iter().chain(&shared) {
        assert!(check::check(s).is_empty(), "{:?}", check::check(s));
    }
    let (u, i) = (measure::volume(&joined[0]), measure::volume(&shared[0]));
    // Whichever is first, and the two together by inclusion and exclusion.
    assert!((u - measure::volume(&joined[1])).abs() < 1e-9 * u);
    assert!((i - measure::volume(&shared[1])).abs() < 1e-9 * u);
    assert!(
        (u + i - (a + b)).abs() < 1e-9 * u,
        "{u} + {i} against {a} + {b}"
    );
    // The two overlap: the swept solid reaches back into the tooth near the flank.
    assert!(i > 1e-2 * b, "{i}");
}

/// The tooth united with what its flank sweeps, and the solid another of its faces sweeps (written
/// by springrep), whose sheet crosses the line along which the flank's swept sheet folds back on
/// itself: there the curve where the two sheets meet turns back too, a cusp, and the sheet that
/// folds holds the cusp at parameters found only loosely along the fold.
#[test]
fn a_curve_turning_back_where_a_swept_sheet_folds_ends_both_its_cuts_at_one_vertex() {
    // The trace stalls at the cusp from either side; each branch ends there, and the point is a
    // vertex of both. On the folded sheet the two cuts' images of it lie apart along the fold but
    // at one place on the sheet, one node of its arrangement. Without either, the cuts that end
    // there dangle and are dropped, and the edges along them are used by one face.
    let (tooth, flank) = tooth_and_flank_swept();
    let first = union(&tooth, &flank).unwrap();
    let import = step::read(
        include_bytes!("fixtures/bevel-pinion-face-swept.step"),
        "swept",
    )
    .unwrap();
    assert!(import.rejected.is_empty(), "{:?}", import.rejected);
    let swept = import.brep;
    let (a, b) = (measure::volume(&first), measure::volume(&swept));
    let joined = [
        union(&first, &swept).unwrap(),
        union(&swept, &first).unwrap(),
    ];
    let shared = [
        intersection(&first, &swept).unwrap(),
        intersection(&swept, &first).unwrap(),
    ];
    for s in joined.iter().chain(&shared) {
        assert!(check::check(s).is_empty(), "{:?}", check::check(s));
    }
    let (u, i) = (measure::volume(&joined[0]), measure::volume(&shared[0]));
    assert!((u - measure::volume(&joined[1])).abs() < 1e-9 * u);
    assert!((i - measure::volume(&shared[1])).abs() < 1e-9 * u);
    assert!(
        (u + i - (a + b)).abs() < 1e-9 * u,
        "{u} + {i} against {a} + {b}"
    );
    assert!(i > 1e-2 * b, "{i}");
}

#[test]
fn a_pin_whose_top_just_passes_a_lofts_run_on_still_cuts_its_side() {
    // A ruled loft from a circle of radius 10 at z = 0 to one of radius 8 at z = 10: a frustum,
    // whose side surface runs on a tenth of its height past each rim, to z = 11. A pin of
    // diameter 1.4 along x from x = −12 to −7, its axis at z = zc, has its top 10 µm past z = 11:
    // its intersection with the side's surface leaves that surface for 6.6 µm about y = 0 and
    // comes back, inside one step of a walk along it.
    let zc = 10.3 + 1e-5;
    let up = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let sections = [
        Section::new(Profile::circle(Vec2::ZERO, 20.0), up(0.0)),
        Section::new(Profile::circle(Vec2::ZERO, 16.0), up(10.0)),
    ];
    let frustum = loft(&sections, true, "frustum").unwrap();
    let along_x = Frame::new(Point3::new(-12.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let pin = extrude(
        &Profile::circle(Vec2::new(0.0, zc), 1.4),
        &along_x,
        5.0,
        "pin",
    )
    .unwrap();
    let cut = difference(&frustum, &pin).unwrap();
    assert!(check::check(&cut).is_empty());
    // The pin takes, below z = 10, from x = −√(ρ² − y²) on the side to x = −7, where
    // ρ = 10 − z/5. Across the pin at z = zc − 0.7·cos θ, its chord is |y| ≤ w = 0.7·sin θ, over
    // which ∫√(ρ² − y²) dy = w·√(ρ² − w²) + ρ²·asin(w/ρ); θ runs from 0 to where z = 10.
    let theta_top = ((zc - 10.0) / 0.7).acos();
    let slice = |theta: f64| {
        let z = zc - 0.7 * theta.cos();
        let w = 0.7 * theta.sin();
        let rho = 10.0 - z / 5.0;
        let chord = w * (rho * rho - w * w).sqrt() + rho * rho * (w / rho).asin() - 14.0 * w;
        chord * 0.7 * theta.sin()
    };
    let taken = simpson(slice, 0.0, theta_top);
    let want = PI * 10.0 / 3.0 * (100.0 + 80.0 + 64.0) - taken;
    let got = measure::volume(&cut);
    assert!((got - want).abs() < 1e-9 * want, "{got} vs {want}");
}

/// A block `high` high whose wall along y = 0 runs from x = −3.6 to 0 and leaves there into an
/// upright quarter round of `r`, `k` rad off tangent to it: outward, about a point inside the block,
/// or `inward`, about one before the wall, down to a foot 3 wide.
fn round_beside_a_wall(inward: bool, r: f64, k: f64, high: f64) -> Brep {
    let at = Vec2::new;
    let (sin, cos) = k.sin_cos();
    let (centre, side) = (-r * sin, r - r * sin);
    let line = NamedSegment::line;
    let quarter = PI / 2.0 - k;
    let outline = if inward {
        vec![
            line(at(-3.6, 0.0), at(0.0, 0.0), "wall"),
            NamedSegment::arc(at(centre, -r * cos), r, quarter, -quarter, "round"),
            line(at(side, -r * cos), at(side, -9.0), "side"),
            line(at(side, -9.0), at(side + 3.0, -9.0), "foot"),
            line(at(side + 3.0, -9.0), at(side + 3.0, 9.0), "right"),
            line(at(side + 3.0, 9.0), at(-3.6, 9.0), "back"),
            line(at(-3.6, 9.0), at(-3.6, 0.0), "left"),
        ]
    } else {
        vec![
            line(at(-3.6, 0.0), at(0.0, 0.0), "wall"),
            NamedSegment::arc(at(centre, r * cos), r, -quarter, quarter, "round"),
            line(at(side, r * cos), at(side, 9.0), "right"),
            line(at(side, 9.0), at(-3.6, 9.0), "back"),
            line(at(-3.6, 9.0), at(-3.6, 0.0), "left"),
        ]
    };
    extrude(&Profile::outline(outline), &Frame::WORLD, high, "block").unwrap()
}

/// Checks the union, difference and intersection of `block` and `tool`, whichever is first, as they
/// are and also turned where `turns` holds it, against the volume `shared` that they have in common;
/// and meshes what they give.
fn assert_share(block: &Brep, tool: &Brep, shared: f64, turns: &[bool], what: &str) {
    let (b, t) = (measure::volume(block), measure::volume(tool));
    let axis = Vec3::new(0.3, -0.5, 0.81).unit().unwrap();
    for &turned in turns {
        let [mut x, mut y] = [block.clone(), tool.clone()];
        if turned {
            let turn = Transform::rotation(Vec3::new(1.0, -2.0, 0.7), axis, 0.97);
            x.transform(&turn);
            y.transform(&turn);
        }
        for (got, want, op) in [
            (difference(&x, &y), b - shared, "block less tool"),
            (difference(&y, &x), t - shared, "tool less block"),
            (intersection(&x, &y), shared, "shared"),
            (intersection(&y, &x), shared, "shared, tool first"),
            (union(&x, &y), b + t - shared, "joined"),
            (union(&y, &x), b + t - shared, "joined, tool first"),
        ] {
            let got = got.unwrap_or_else(|e| panic!("{what}, turned {turned}, {op}: {e}"));
            let issues = check::check(&got);
            assert!(
                issues.is_empty(),
                "{what}, turned {turned}, {op}: {issues:?}"
            );
            let volume = measure::volume(&got);
            assert!(
                (volume - want).abs() < 1e-9 * (b + t),
                "{what}, turned {turned}, {op}: {volume} against {want}"
            );
            let meshed = mesh::tessellate(&got, &MeshOptions::new(0.02, 0.2))
                .unwrap_or_else(|e| panic!("{what}, turned {turned}, {op}, meshed: {e}"));
            for s in got.solid_ids() {
                let report = mesh::report(&got, &meshed, s);
                assert!(report.watertight(), "{what}, turned {turned}, {op}");
            }
        }
    }
}

/// Kinks at which a round of about 1 mm that leaves a wall runs from 5e-15 to 5e-9 mm past or short
/// of the plane of the wall: far within the tolerance, though the round crosses that plane again up
/// to 2e-4 mm from where it leaves it. And a round tangent to the wall.
const KINKS: [f64; 9] = [0.0, 1e-7, 1e-6, 1e-5, 1e-4, -1e-7, -1e-6, -1e-5, -1e-4];

/// The radii of the upright round and of the cylinder tangent to its wall: either the larger, of
/// one radius, and a rod so thin that it passes whole through the round.
const RADII: [(f64, f64); 5] = [
    (1.0, 3.0),
    (3.0, 1.0),
    (1.0, 1.0),
    (0.2, 2.5),
    (0.24, 0.075),
];

#[test]
fn a_groove_tangent_to_a_wall_runs_on_round_the_corner_past_a_slight_kink() {
    // The tool's quarter round of `big` about the line y = big, z = 4 touches the wall along z = 4
    // and takes all of the block below it. Where that line meets the upright edge between the wall
    // and its round, the two cylinders touch to within k²·r/2, and cross in two branches that pass
    // k·r to either side of where they are nearest: the edge crosses one of the branches, not the
    // point between the two.
    let at = Vec2::new;
    let along = Frame::new(Vec3::new(-20.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    for (r, big) in RADII {
        let outline = Profile::outline(vec![
            NamedSegment::arc(at(big, 4.0), big, PI, PI / 2.0, "round"),
            NamedSegment::line(at(big, 4.0 - big), at(big, -1.0), "in"),
            NamedSegment::line(at(big, -1.0), at(-6.0, -1.0), "below"),
            NamedSegment::line(at(-6.0, -1.0), at(-6.0, 4.0), "out"),
            NamedSegment::line(at(-6.0, 4.0), at(0.0, 4.0), "above"),
        ]);
        let tool = extrude(&outline, &along, 40.0, "tool").unwrap();
        for k in KINKS {
            // At y in from the wall the tool is 4 − √(big² − (big − y)²) high and the block runs
            // from x = −3.6 to the round, and past the round to its side. Over y = t² the roots at
            // y = 0 are smooth.
            let (sin, cos) = k.sin_cos();
            let slice = |t: f64| {
                let y = t * t;
                let high = 4.0 - (big * big - (big - y).powi(2)).max(0.0).sqrt();
                let round = (r * r - (r * cos - y).max(0.0).powi(2)).max(0.0).sqrt();
                (3.6 - r * sin + round) * high * 2.0 * t
            };
            let bend = (r * cos).min(big).sqrt();
            let shared = simpson(slice, 0.0, bend) + simpson(slice, bend, big.sqrt());
            let block = round_beside_a_wall(false, r, k, 8.0);
            assert_share(
                &block,
                &tool,
                shared,
                &[false, true],
                &format!("round {r}, tool {big}, kink {k}"),
            );
        }
    }
}

/// [`rod_through_a_wall`] with the block so high that the rod leaves it through its sides alone.
fn rod_along_a_wall(inward: bool, r: f64, big: f64, k: f64, angle: f64) -> (Brep, Brep, f64) {
    let (rise, run) = angle.sin_cos();
    let reach = (r + 3.0).max(3.6);
    let half = (reach * rise.abs() + big) / run + 1.0;
    rod_through_a_wall(inward, r, big, k, angle, half)
}

/// The block of [`round_beside_a_wall`], twice `half` high, and a rod of radius `big` that touches
/// its wall halfway up where the round leaves it, from the round's side, its axis parallel to the
/// wall and `angle` off square to the round's; and the volume the two share.
fn rod_through_a_wall(
    inward: bool,
    r: f64,
    big: f64,
    k: f64,
    angle: f64,
    half: f64,
) -> (Brep, Brep, f64) {
    let (rise, run) = angle.sin_cos();
    let block = round_beside_a_wall(inward, r, k, 2.0 * half);
    let axis = Vec3::new(run, 0.0, rise);
    let middle = Vec3::new(0.0, if inward { -big } else { big }, half);
    let from = Frame::new(middle - axis * 40.0, axis, Vec3::Y).unwrap();
    let rod = extrude(&Profile::circle(Vec2::ZERO, 2.0 * big), &from, 80.0, "rod").unwrap();
    // At y in from the wall, or out, the rod is 2·√(big² − (big − y)²) across, over the cosine of
    // its angle upright, and the block runs from x = −3.6 to the round or from the round to 3 past
    // the side. Over y = t² and y = 2·big − t² the roots at the rod's two ends are smooth.
    let (sin, cos) = k.sin_cos();
    let slice = |t: f64, y: f64| {
        let up = (big * big - (big - y).powi(2)).max(0.0).sqrt() / run;
        let round = (r * r - (r * cos - y).max(0.0).powi(2)).max(0.0).sqrt() - r * sin;
        let (x0, x1) = if inward {
            (round, r - r * sin + 3.0)
        } else {
            (-3.6, round)
        };
        // Where the rod's upper and lower sides pass the block's top or bottom, they stop there:
        // the integral along x of a side's height between the two is that of a parabola.
        let slope = rise / run;
        let side = |x: f64, up: f64| {
            let z = half + x * slope + up;
            let top = z.clamp(0.0, 2.0 * half);
            top * (z - 0.5 * top) / slope
        };
        let area = if slope == 0.0 {
            2.0 * up.min(half) * (x1 - x0)
        } else {
            side(x1, up) - side(x0, up) - side(x1, -up) + side(x0, -up)
        };
        area * 2.0 * t
    };
    let near = |t: f64| slice(t, t * t);
    let far = |t: f64| slice(t, 2.0 * big - t * t);
    let bend = r * cos;
    let (b0, b1) = (
        bend.min(big).sqrt(),
        (2.0 * big - bend).clamp(0.0, big).sqrt(),
    );
    let end = big.sqrt();
    let shared = simpson(near, 0.0, b0)
        + simpson(near, b0, end)
        + simpson(far, 0.0, b1)
        + simpson(far, b1, end);
    (block, rod, shared)
}

#[test]
fn a_rod_tangent_to_a_wall_runs_into_the_inward_round_past_a_slight_kink() {
    for (r, big) in RADII {
        for k in KINKS {
            let (block, rod, shared) = rod_along_a_wall(true, r, big, k, 0.0);
            let what = format!("round {r}, rod {big}, kink {k}");
            assert_share(&block, &rod, shared, &[false, true], &what);
        }
    }
}

#[test]
fn a_rod_at_an_angle_to_the_round_cuts_it_past_a_slight_kink() {
    // Outward from kinks of −1e-7 and −1e-6, and beside a round twice the rod's radius, the branches
    // where they cross to within the tolerance are held by the vertex on the edge between the wall
    // and its round, and where they pass each other they are not.
    for (r, big) in [(2.0, 1.0), (3.0, 3.0), (1.0, 3.0)] {
        for angle in [5.0, 20.0, -30.0] {
            for k in [-1e-7, -1e-6, -1e-5, 1e-6, 1e-5, 1e-3] {
                for (inward, turns) in [(false, &[false][..]), (true, &[false, true])] {
                    let (block, rod, shared) =
                        rod_along_a_wall(inward, r, big, k, f64::to_radians(angle));
                    let what = format!(
                        "inward {inward}, round {r}, rod {big}, kink {k}, at {angle} degrees"
                    );
                    assert_share(&block, &rod, shared, turns, &what);
                }
            }
        }
    }
}

#[test]
fn a_steep_rod_shares_its_part_of_a_block_past_a_slight_kink() {
    // The rod leaves the block, 8 high, through its top and bottom. Its line dips through the round,
    // and the branches are taken to cross within the dip: with vertices at the dip's two ends as
    // well, the faces round the block's corner above did not pair off.
    for (r, big) in [(3.0, 1.5), (3.0, 3.0)] {
        for angle in [45.0, 55.0, 60.0, 65.0, 70.0, -60.0] {
            for k in [1e-6, 1.5e-6, 2e-6, 3e-6] {
                let (block, rod, shared) =
                    rod_through_a_wall(false, r, big, k, f64::to_radians(angle), 4.0);
                let all = measure::volume(&block) + measure::volume(&rod);
                for got in [intersection(&block, &rod), intersection(&rod, &block)] {
                    let what = format!("round {r}, rod {big}, kink {k}, at {angle} degrees");
                    let got = got.unwrap_or_else(|e| panic!("{what}: {e}"));
                    assert!(check::check(&got).is_empty(), "{what}");
                    let volume = measure::volume(&got);
                    assert!(
                        (volume - shared).abs() < 1e-9 * all,
                        "{what}: {volume} against {shared}"
                    );
                }
            }
        }
    }
}

#[test]
fn a_waist_no_wider_than_the_vertex_at_it_meshes() {
    // The branches either side of the round's edge pass each other 2·k·r = 2.4e-7 mm apart, within
    // reach of the one vertex there, where their fits wobble across each other.
    let along = Frame::new(Vec3::new(-20.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let block = round_beside_a_wall(true, 1.5, 8e-8, 8.0);
    let circle = Profile::circle(Vec2::new(-4.8, 4.0), 9.6);
    let rod = extrude(&circle, &along, 40.0, "rod").unwrap();
    for got in [difference(&block, &rod), union(&block, &rod)] {
        let got = got.unwrap();
        for linear in [0.02, 0.004] {
            let meshed = mesh::tessellate(&got, &MeshOptions::within(linear)).unwrap();
            // The rod is higher than the block, and parts two of its corners from the rest.
            let mut volume = 0.0;
            for s in got.solid_ids() {
                let report = mesh::report(&got, &meshed, s);
                assert!(report.watertight(), "{linear}");
                volume += report.volume;
            }
            let want = measure::volume(&got);
            assert!(
                (volume / want - 1.0).abs() < 0.01,
                "{linear}: {volume} for {want}"
            );
        }
    }
}

/// Composite Simpson's rule over `[a, b]`.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    const N: usize = 2000;
    let h = (b - a) / N as f64;
    let inner: f64 = (1..N)
        .map(|i| f(a + h * i as f64) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (f(a) + f(b) + inner) * h / 3.0
}
