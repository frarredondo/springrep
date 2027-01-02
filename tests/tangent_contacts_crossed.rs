//! A plane tangent to a solid along an edge, whose face beyond the edge comes back through the
//! plane: the contact is no crossing, and the crossing must be found beside it and through it.

use springrep::{
    boolean::{difference, intersection},
    check,
    geom::BSpline,
    loft::{Section, loft},
    math::{Frame, Vec2, Vec3},
    measure::volume,
    profile::{NamedSegment, Profile, Segment},
    sweep::extrude,
    topo::Brep,
};

/// Under `z = x²·(x − c)`, `x` from -1 to 2 and down to z = -6, `c` running evenly from
/// `ends[0]` at y = -3 to `ends[1]` at y = 3. The top is two faces that meet along the y axis,
/// where both are tangent to the plane z = 0.
fn crest(ends: [f64; 2]) -> Brep {
    let sections: Vec<Section> = [-3.0, 3.0]
        .iter()
        .zip(ends)
        .map(|(&y, c)| {
            // Each cubic by its Bézier points: the blossom of x²·(x − c) at its ends.
            let arc = |x0: f64, x1: f64| {
                let poles = (0..4)
                    .map(|i| {
                        let t = [0, 1, 2].map(|k| if k < i { x1 } else { x0 });
                        let squares = (t[0] * t[1] + t[1] * t[2] + t[2] * t[0]) / 3.0;
                        let x = (t[0] + t[1] + t[2]) / 3.0;
                        Vec3::new(x, t[0] * t[1] * t[2] - c * squares, 0.0)
                    })
                    .collect();
                let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
                Segment::Spline {
                    curve: BSpline::new(3, knots, poles).unwrap(),
                    reversed: true,
                }
            };
            let line = |a: [f64; 2], b: [f64; 2]| Segment::Line {
                a: Vec2::new(a[0], a[1]),
                b: Vec2::new(b[0], b[1]),
            };
            let g = |x: f64| x * x * (x - c);
            let around = vec![
                NamedSegment::new(line([-1.0, -6.0], [2.0, -6.0]), "floor"),
                NamedSegment::new(line([2.0, -6.0], [2.0, g(2.0)]), "right"),
                NamedSegment::new(arc(0.0, 2.0), "crest"),
                NamedSegment::new(arc(-1.0, 0.0), "slope"),
                NamedSegment::new(line([-1.0, g(-1.0)], [-1.0, -6.0]), "left"),
            ];
            Section::new(
                Profile::outline(around),
                Frame::new(Vec3::new(0.0, y, 0.0), -Vec3::Y, Vec3::X).unwrap(),
            )
        })
        .collect();
    loft(&sections, true, "crest").unwrap()
}

fn above() -> Brep {
    let at = Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap();
    extrude(&Profile::rect(Vec2::ZERO, 20.0, 20.0), &at, 20.0, "above").unwrap()
}

/// The volume over z = 0, for `c` from `c0` to `c1` over 6 mm of y: across,
/// `∫ x²·(x − c) dx` from `c` to 2 is `4 − 8c/3 + c⁴/12`, `c` of either sign.
fn over([c0, c1]: [f64; 2]) -> f64 {
    let whole = |c: f64| 4.0 * c - 4.0 * c * c / 3.0 + c.powi(5) / 60.0;
    if c0 == c1 {
        6.0 * (4.0 - 8.0 * c0 / 3.0 + c0.powi(4) / 12.0)
    } else {
        6.0 * (whole(c1) - whole(c0)) / (c1 - c0)
    }
}

// The crossing runs beside the contact, straight or leaning, and never comes to it.
#[test]
fn a_plane_tangent_along_an_edge_still_cuts_the_face_where_it_crosses_it_elsewhere() {
    for ends in [[1.0, 1.0], [1.4, 0.6], [0.3, 1.1]] {
        let s = crest(ends);
        let want = over(ends);
        let off = difference(&s, &above()).unwrap();
        let top = intersection(&s, &above()).unwrap();
        for part in [&off, &top] {
            assert_eq!(check::check(part), vec![], "{ends:?}");
        }
        assert!(
            (volume(&top) - want).abs() < 1e-6 * want,
            "{ends:?}: {} {want}",
            volume(&top)
        );
        let kept = volume(&s) - want;
        assert!((volume(&off) - kept).abs() < 1e-6 * kept, "{ends:?}");
    }
}

// The crossing runs through the contact, at y = 2, from one of the two faces to the other.
#[test]
fn a_crossing_that_runs_through_the_contact_is_found_on_both_sides_of_it() {
    let ends = [1.25, -0.25];
    let s = crest(ends);
    let want = over(ends);
    let top = intersection(&s, &above()).unwrap();
    assert_eq!(check::check(&top), vec![]);
    assert!(
        (volume(&top) - want).abs() < 1e-6 * want,
        "{} {want}",
        volume(&top)
    );
}
