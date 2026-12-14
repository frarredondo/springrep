use std::f64::consts::PI;

use super::charmap::CharMap;
use super::{Ctx, Span};
use crate::{
    math::{Frame, Vec3},
    primitive::block,
    sweep::solid::Motion,
};

// Two cones rolling on each other: turned by t about x and by t/2 about z, the body turns at t = 0
// about the line along (2, 0, 1), and a box whose ends are square to that line holds them in their
// own planes there. Each face's grazing curve at the end of the span stopping there is the limit
// of its curves just inside, read off cubic extrapolation from four places a thousandth apart.
#[test]
fn grazing_curves_run_on_to_a_span_end_where_faces_stand_still() {
    let g = Vec3::new(2.0, 0.0, 1.0).unit().unwrap();
    let d = Vec3::new(-1.0, 0.0, 2.0).unit().unwrap();
    let frame = Frame::new(g * 25.0 - d * 2.0 - Vec3::Y * 1.5, g, d).unwrap();
    let body = block(&frame, Vec3::new(4.0, 3.0, 10.0), "tooth").unwrap();
    let a = PI / 18.0;
    let motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: Vec3::ZERO,
            axis: Vec3::X,
            from: -a,
            to: a,
        }),
        Box::new(Motion::Turn {
            origin: Vec3::ZERO,
            axis: Vec3::Z,
            from: -a / 2.0,
            to: a / 2.0,
        }),
    );
    let span = Span {
        at: (0.0, 0.5),
        held: (false, true),
    };
    let ctx = Ctx::new(&crate::ctx::Ctx::NONE, &body, &motion, span, None).unwrap();
    let h = 1e-3;
    let mut checked = 0;
    for f in 0..ctx.faces.len() {
        if ctx.faces[f].still {
            continue;
        }
        for map in CharMap::of(&ctx, f).unwrap() {
            let (lo, hi) = map.range();
            let x = 0.5 * (lo + hi);
            let Some(end) = map.point(0.5, x) else {
                continue;
            };
            let at = |k: f64| map.point(0.5 - k * h, x).unwrap();
            let guess = at(1.0) * 4.0 - at(2.0) * 6.0 + at(3.0) * 4.0 - at(4.0);
            assert!(end.dist(guess) < 1e-9, "face {f}: {end:?} {guess:?}");
            checked += 1;
        }
    }
    assert!(checked >= 4, "{checked}");
}

// No candidate face produced by `Ctx::laterals` for the bevel tooth or tumbling torus/cube may
// hold a fold (normal turnover / cusp curve) inside its domain.
#[test]
fn no_moving_candidate_face_holds_a_fold_inside_it() {
    use crate::math::Point3;
    use crate::primitive::{block as make_block, torus};
    use crate::sweep::solid::moving::{held, stills};

    // 1. Bevel pinion tooth (two perpendicular turns).
    let outer = 15.0 * 5f64.sqrt();
    let r5 = 5f64.sqrt();
    let (g, d) = (
        Vec3::new(2.0 / r5, 0.0, 1.0 / r5),
        Vec3::new(-1.0 / r5, 0.0, 2.0 / r5),
    );
    let half = |u: f64| PI / 2.0 - u * 20f64.to_radians().tan();
    let section = |s: f64| {
        let k = s / outer;
        let pts = [
            crate::math::Vec2::new(-2.5 * k, -half(-2.5) * k),
            crate::math::Vec2::new(2.5 * k, -half(2.5) * k),
            crate::math::Vec2::new(2.5 * k, half(2.5) * k),
            crate::math::Vec2::new(-2.5 * k, half(-2.5) * k),
        ];
        let prof = crate::profile::Profile::polygon(&pts, &["f0", "f1", "f2", "f3"]);
        let plane = Frame::new(g * s, g, d).unwrap();
        crate::loft::Section::new(prof, plane)
    };
    let tooth = crate::loft::loft(
        &[section(outer - 12.0), section(outer + 2.0)],
        true,
        "tooth",
    )
    .unwrap();
    let bevel_motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: Point3::ZERO,
            axis: Vec3::X,
            from: -60f64.to_radians(),
            to: 60f64.to_radians(),
        }),
        Box::new(Motion::Turn {
            origin: Point3::ZERO,
            axis: Vec3::Z,
            from: -30f64.to_radians(),
            to: 30f64.to_radians(),
        }),
    );

    // 2. Tumbling torus (near-orthogonal turns).
    let ring = torus(
        &Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap(),
        2.0,
        0.3,
        "ring",
    )
    .unwrap();
    let torus_motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: Point3::new(0.0, 0.0, -1.0),
            axis: Vec3::X,
            from: 0.0,
            to: 1.0,
        }),
        Box::new(Motion::Turn {
            origin: Point3::new(0.0, 0.0, -1.0),
            axis: Vec3::new(0.0, 0.99, 0.141).unit().unwrap(),
            from: 0.0,
            to: 1.0,
        }),
    );

    // 3. Tumbling cube.
    let cube = make_block(
        &Frame::new(Point3::new(1.5, -0.6, -0.6), Vec3::X, Vec3::Y).unwrap(),
        Vec3::new(1.2, 1.2, 1.2),
        "cube",
    )
    .unwrap();
    let cube_motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: Point3::ZERO,
            axis: Vec3::Z,
            from: 0.0,
            to: 1.0,
        }),
        Box::new(Motion::Turn {
            origin: Point3::new(0.0, 0.0, 1.0),
            axis: Vec3::X,
            from: 0.0,
            to: 0.7,
        }),
    );

    // 4. Hypoid pinion tooth (skew-axis turns).
    let phi = (24.0 / (75.0 - 5.0 * r5)).asin();
    let mut hypoid_tooth = tooth.clone();
    hypoid_tooth.transform(&crate::math::Transform::rotation(
        Point3::ZERO,
        Vec3::Z,
        phi,
    ));
    let hypoid_motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: Point3::new(0.0, 12.0, 0.0),
            axis: Vec3::X,
            from: -70f64.to_radians(),
            to: 70f64.to_radians(),
        }),
        Box::new(Motion::Turn {
            origin: Point3::ZERO,
            axis: Vec3::Z,
            from: -70f64.to_radians() * 7.0 / 15.0,
            to: 70f64.to_radians() * 7.0 / 15.0,
        }),
    );

    let mut all_folded = Vec::new();
    for (label, body, motion) in [
        ("bevel_tooth", &tooth, &bevel_motion),
        ("hypoid_tooth", &hypoid_tooth, &hypoid_motion),
        ("tumbling_torus", &ring, &torus_motion),
        ("tumbling_cube", &cube, &cube_motion),
    ] {
        let mut stops = vec![0.0];
        stops.extend(stills(body, motion));
        stops.push(1.0);
        let last = stops.len() - 2;
        let held_at = |tau: f64| body.face_ids().any(|f| held(body, motion, f, tau));
        let ends = (held_at(0.0), held_at(1.0));
        for (i, w) in stops.windows(2).enumerate() {
            let span = Span {
                at: (w[0], w[1]),
                held: (i > 0 || ends.0, i < last || ends.1),
            };
            let mut ctx = Ctx::new(&crate::ctx::Ctx::NONE, body, motion, span, None).unwrap();
            ctx.laterals("test").unwrap();
            for (si, side) in ctx.sides.iter().enumerate() {
                if side.whole && side.folds {
                    let dom = crate::boolean::domain::Domain::new(
                        side.face.surface.clone(),
                        side.face.reversed,
                        side.face.loops.clone(),
                    );
                    all_folded.push((
                        label,
                        i,
                        si,
                        side.owner,
                        side.face.surface.kind(),
                        dom.lo,
                        dom.hi,
                    ));
                }
            }
        }
    }
    assert!(
        all_folded.is_empty(),
        "{} candidate whole faces still hold a fold: {all_folded:#?}",
        all_folded.len()
    );
}
