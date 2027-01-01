//! Rounds of a ball half as thick as the solid, or as the pocket it fills, where that is thickest:
//! it touches the two faces at opposite ends of a diameter, so the round turns by a half turn from
//! one to the other. Of the two halves of the ball between those contacts, the round is the one
//! toward the edge, whichever of the faces comes first and however the solid is placed.

use std::f64::consts::{FRAC_PI_2, FRAC_PI_3, PI, TAU};

use springrep::{
    Error,
    blend::fillet_edges,
    boolean::intersection,
    check::check,
    math::{Frame, Vec2, Vec3},
    measure::{area, edge_at, volume},
    primitive::block,
    profile::{NamedSegment, Profile},
    sweep::{Leg, along, extrude, revolve},
    tol,
    topo::Brep,
};

/// How far the middle of a section lies from the axis it is turned about.
const OUT: f64 = 3.0;

/// How long a straight body is.
const LONG: f64 = 5.0;

/// `b` valid, of `faces` faces and of the volume and area `want`. The two faces run parallel where
/// the solid is thickest, so where the ball rests along them is known only to the root of what its
/// radius rounds to, which stays within [`tol::LINEAR`].
fn assert_measures(b: &Brep, faces: usize, want: [f64; 2], what: &str) {
    assert!(check(b).is_empty(), "{what}: {:?}", check(b));
    assert_eq!(b.face_count(), faces, "{what}");
    for (got, want) in [volume(b), area(b)].into_iter().zip(want) {
        let close = tol::LINEAR * want.max(1.0);
        assert!((got - want).abs() <= close, "{what}: {got} against {want}");
    }
}

/// `body` with the edge through `p` rounded `r`.
fn round_at(body: &Brep, p: Vec3, r: f64) -> springrep::Result<Brep> {
    let (edge, off) = edge_at(body, p).unwrap();
    assert!(off <= 1e-9, "no edge at {p:?}, the nearest {off} away");
    fillet_edges(body, &[edge], r, "f")
}

/// A section symmetric about x = 0 and thickest there, 2 high: its boundary counter-clockwise from
/// its corner right of x = 0, and that corner.
struct Section {
    sides: Vec<NamedSegment>,
    corner: Vec2,
    /// Of its half left of x = 0: its area, its moment about x = 0, and its two sides' length
    /// and moment.
    half: [f64; 4],
}

/// Half a disc of radius 2 on its diameter.
fn half_disc() -> Section {
    let end = Vec2::new(2.0, 0.0);
    Section {
        sides: vec![
            NamedSegment::arc(Vec2::ZERO, 2.0, 0.0, PI, "over"),
            NamedSegment::line(-end, end, "under"),
        ],
        corner: end,
        // A quarter disc, and its arc and radius.
        half: [PI, -8.0 / 3.0, PI + 2.0, -4.0 - 2.0],
    }
}

/// What two discs of radius 2 share, their centres 2 apart: each arc a third of a turn.
fn lens() -> Section {
    let end = Vec2::new(3f64.sqrt(), 0.0);
    let arc = |y: f64, from: f64, name: &str| {
        NamedSegment::arc(Vec2::new(0.0, y), 2.0, from, 2.0 * FRAC_PI_3, name)
    };
    Section {
        sides: vec![
            arc(-1.0, FRAC_PI_3 / 2.0, "over"),
            arc(1.0, PI + FRAC_PI_3 / 2.0, "under"),
        ],
        corner: end,
        // ∫₀^√3 2(√(4 − x²) − 1) dx, the same of x times that, and ∫ ds and ∫ x ds along both.
        half: [
            4.0 * FRAC_PI_3 - 3f64.sqrt(),
            -5.0 / 3.0,
            4.0 * FRAC_PI_3,
            -4.0,
        ],
    }
}

/// The figures of [`Section::half`] with the half of the unit disc right of x = 0 beside it, and
/// its half circle.
fn rounded(s: &Section) -> [f64; 4] {
    let [a, m, l, k] = s.half;
    [a + FRAC_PI_2, m + 2.0 / 3.0, l + PI, k + 2.0]
}

fn placed(tilted: bool) -> Frame {
    if tilted {
        Frame::new(
            Vec3::new(12.3, -7.1, 101.7),
            Vec3::new(0.3, -0.5, 0.8).unit().unwrap(),
            Vec3::new(0.6, 0.7, 0.2).unit().unwrap(),
        )
        .unwrap()
    } else {
        Frame::WORLD
    }
}

/// Every way the tests lay a section out: its boundary from either side on, in place and tilted,
/// as a solid and as a pocket.
fn layouts() -> impl Iterator<Item = (usize, bool, bool)> {
    (0..8).map(|i| (i & 1, i & 2 != 0, i & 4 != 0))
}

#[test]
fn a_half_spindle_torus_rounds_alike_from_either_order_of_the_intersection_that_made_it() {
    // A circle of 2 about (1.5, 0) turned about x = 0, the part of it over z = 0. A ball of 1
    // touches z = 0 and the top of the tube on x = 1.5: left of that the section stays, right of
    // it the ball's half does.
    let h = 1.75f64.sqrt();
    let end = h.atan2(-1.5);
    let outline = Profile::outline(vec![
        NamedSegment::arc(Vec2::new(1.5, 0.0), 2.0, -end, 2.0 * end, "tube"),
        NamedSegment::line(Vec2::new(0.0, h), Vec2::new(0.0, -h), "axis"),
    ]);
    let upright = Frame::new(Vec3::ZERO, -Vec3::Y, Vec3::X).unwrap();
    let whole = revolve(&outline, &upright, Vec3::ZERO, Vec3::Z, TAU, "t").unwrap();
    let low = Frame::new(Vec3::new(-20.0, -20.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let above = block(&low, Vec3::new(40.0, 40.0, 10.0), "b").unwrap();
    // ∫₀^1.5 x√(4 − (x − 1.5)²) dx, and the half disc's area times how far its middle is out.
    let left = (1.75f64.powf(1.5) - 8.0) / 3.0 + 1.5 * (0.75 * h + 2.0 * 0.75f64.asin());
    let solid = TAU * (left + 0.75 * PI + 2.0 / 3.0);
    let skin = PI * 2.25
        + TAU * 2.0 * (1.5 * (end - FRAC_PI_2) + 2.0 * (end.sin() - 1.0))
        + TAU * (1.5 * PI + 2.0);
    for (order, body) in [
        ("whole, above", intersection(&whole, &above).unwrap()),
        ("above, whole", intersection(&above, &whole).unwrap()),
    ] {
        let rim = Vec3::new(3.5 * 1f64.cos(), 3.5 * 1f64.sin(), 0.0);
        let out = round_at(&body, rim, 1.0).unwrap_or_else(|e| panic!("{order}: {e}"));
        assert_measures(&out, 3, [solid, skin], order);
    }
}

#[test]
fn a_straight_edge_rounds_to_half_the_ball_on_a_solid_and_in_a_pocket() {
    for (name, s) in [("half disc", half_disc()), ("lens", lens())] {
        let [a, _, l, _] = rounded(&s);
        for (from, tilted, pocket) in layouts() {
            let at = placed(tilted);
            let mut sides = s.sides.clone();
            sides.rotate_left(from);
            let mut profile = Profile::outline(sides);
            let (mut faces, mut want) = (5, [LONG * a, LONG * l + 2.0 * a]);
            if pocket {
                profile = Profile::rect(Vec2::ZERO, 20.0, 20.0).with_holes(profile.loops);
                faces = 9;
                want = [LONG * (400.0 - a), LONG * (80.0 + l) + 2.0 * (400.0 - a)];
            }
            let body = extrude(&profile, &at, LONG, "t").unwrap();
            for side in [1.0, -1.0] {
                let what = format!("{name} from {from}, {tilted}, {pocket}, {side}");
                let p = at.to_world(Vec3::new(side * s.corner.x, s.corner.y, 2.0));
                let out = round_at(&body, p, 1.0).unwrap_or_else(|e| panic!("{what}: {e}"));
                assert_measures(&out, faces, want, &what);
            }
        }
    }
}

#[test]
fn a_ring_edge_rounds_to_half_the_ball_on_a_solid_and_in_a_groove() {
    for (name, s) in [("half disc", half_disc()), ("lens", lens())] {
        let [a, m, l, k] = rounded(&s);
        for (from, tilted, pocket) in layouts() {
            let at = placed(tilted);
            let mut sides = s.sides.clone();
            sides.rotate_left(from);
            let mut profile = Profile::outline(sides);
            if pocket {
                let around = Profile::rect(Vec2::new(2.0, 0.0), 9.0, 10.0);
                profile = around.with_holes(profile.loops);
            }
            // The section's plane holds the axis, `OUT` left of the section's middle.
            let axis = at.origin - at.x * OUT;
            let body = revolve(&profile, &at, axis, at.y, TAU, "t").unwrap();
            // Right of the middle the edge is the outer one, left of it the inner.
            for side in [1.0, -1.0] {
                let what = format!("{name} from {from}, {tilted}, {pocket}, {side}");
                let solid = TAU * (OUT * a + side * m);
                let skin = TAU * (OUT * l + side * k);
                // The groove's body runs from 0.5 to 9.5 out and 10 high.
                let (faces, want) = if pocket {
                    let ends = PI * (9.5 * 9.5 - 0.25);
                    let sheath = 2.0 * ends + TAU * 10.0 * 10.0;
                    (7, [10.0 * ends - solid, sheath + skin])
                } else {
                    (3, [solid, skin])
                };
                let out = OUT + side * s.corner.x;
                let p = axis + (at.x * 1f64.cos() + at.z * 1f64.sin()) * out + at.y * s.corner.y;
                let made = round_at(&body, p, 1.0).unwrap_or_else(|e| panic!("{what}: {e}"));
                assert_measures(&made, faces, want, &what);
            }
        }
    }
}

#[test]
fn a_ball_within_the_tolerance_of_half_the_thickness_is_the_half_round_and_a_larger_one_refused() {
    // Under half as thick by any amount the ball touches the half disc's floor `out` right of its
    // middle and the arc at `turn` round from there. Over it, by so little that it stands out of
    // the solid by no more than the tolerance, it is the ball at half the thickness.
    let s = half_disc();
    let body = extrude(&Profile::outline(s.sides), &Frame::WORLD, LONG, "t").unwrap();
    let edge = Vec3::new(s.corner.x, 0.0, 2.0);
    for by in [
        -0.1,
        -1e-3,
        -1e-6,
        -1e-9,
        -1e-12,
        0.0,
        1e-15,
        1e-12,
        1e-9,
        0.45 * tol::LINEAR,
    ] {
        let r = 1.0 + by;
        let fits = r.min(1.0);
        let out = (4.0 - 4.0 * fits).sqrt();
        let turn = fits.atan2(out);
        // Left of the middle, the floor's triangle to the ball's centre, the arc's sector left
        // and the ball's from contact to contact.
        let a = PI
            + 0.5 * out * fits
            + 2.0 * (FRAC_PI_2 - turn)
            + 0.5 * fits * fits * (FRAC_PI_2 + turn);
        let l = 2.0 + out + 2.0 * (PI - turn) + fits * (FRAC_PI_2 + turn);
        let made = round_at(&body, edge, r).unwrap_or_else(|e| panic!("{by}: {e}"));
        assert_measures(&made, 5, [LONG * a, LONG * l + 2.0 * a], &by.to_string());
    }
    for by in [2e-7, 1e-6, 1e-3, 0.1] {
        let made = round_at(&body, edge, 1.0 + by);
        assert!(
            matches!(made, Err(Error::InvalidInput(_))),
            "{by}: {:?}",
            made.map(|b| volume(&b))
        );
    }
}

#[test]
fn a_chain_of_a_straight_edge_a_bend_and_another_rounds_to_half_the_ball() {
    let s = half_disc();
    let [a, m, l, k] = rounded(&s);
    let profile = Profile::outline(s.sides);
    // Bent by a radian about an axis 6 to the right of the section's middle, then to its left.
    for way in [1.0, -1.0] {
        let bend = Leg::Arc {
            radius: 6.0,
            angle: 1.0,
            axis: Vec3::Y * way,
        };
        let legs = [Leg::Line { length: 3.0 }, bend, Leg::Line { length: 2.0 }];
        let body = along(&profile, &Frame::WORLD, &legs, "t").unwrap();
        let made = round_at(&body, Vec3::new(2.0, 0.0, 1.5), 1.0).unwrap();
        let run = |mean: f64, moment: f64| 5.0 * mean + 6.0 * mean - way * moment;
        let want = [run(a, m), run(l, k) + 2.0 * a];
        // The floor is one plane all along; the arc and the round are three faces each.
        assert_measures(&made, 9, want, &way.to_string());
    }
}

#[test]
fn both_edges_of_a_half_cylinder_rounded_in_turn_leave_the_rod_of_the_ball() {
    let s = half_disc();
    let body = extrude(&Profile::outline(s.sides), &Frame::WORLD, LONG, "t").unwrap();
    let one = round_at(&body, Vec3::new(2.0, 0.0, 2.0), 1.0).unwrap();
    let both = round_at(&one, Vec3::new(-2.0, 0.0, 2.0), 1.0).unwrap();
    assert_measures(&both, 3, [PI * LONG, TAU * LONG + TAU], "rod");
}
