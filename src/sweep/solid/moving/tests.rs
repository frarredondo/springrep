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
fn crossed(turn: f64) -> (crate::topo::Brep, Motion) {
    let deg = |x: f64| x.to_radians();
    let frame = Frame::new(crate::math::Point3::new(3.0, 0.0, 2.0), Vec3::Z, Vec3::X).unwrap();
    let ring = crate::primitive::torus(&frame, 1.0, 0.22, "ring").unwrap();
    let (l, a, h) = (deg(45.0), deg(20.0), std::f64::consts::FRAC_1_SQRT_2);
    let motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: crate::math::Point3::new(2.0, 0.0, 0.0),
            axis: Vec3::Z,
            from: 0.7 * deg(-100.0),
            to: 0.7 * deg(100.0),
        }),
        Box::new(Motion::Turn {
            origin: crate::math::Point3::new(0.0, h * l.cos(), h * l.sin()),
            axis: Vec3::new(a.cos(), a.sin() * l.cos(), a.sin() * l.sin()),
            from: turn * deg(-100.0),
            to: turn * deg(100.0),
        }),
    );
    (ring, motion)
}

// The events of the fold search along a segment read the other way: the same roots at the
// mirrored places and the same signs in the reverse order.
fn reversed(events: &[super::roots::Event]) -> Vec<super::roots::Event> {
    use super::roots::Event;
    events
        .iter()
        .rev()
        .map(|e| match *e {
            Event::Root(s) => Event::Root(1.0 - s),
            sign => sign,
        })
        .collect()
}

fn same_events(a: &[super::roots::Event], b: &[super::roots::Event]) -> bool {
    use super::roots::Event;
    a.len() == b.len()
        && a.iter().zip(b).all(|(x, y)| match (x, y) {
            (Event::Root(x), Event::Root(y)) => (x - y).abs() < 1e-9,
            _ => x == y,
        })
}

// The two forms of the fold invariant, `G` of `F` and of `F̃` toward a held end, never take
// opposite proved signs over a piece of a segment: checked over 64 pieces of it.
fn forms_agree(map: &CharMap, q0: crate::math::Vec2, q1: crate::math::Vec2) -> bool {
    use super::roots::Bound;
    use crate::sweep::solid::funnel::iv::Iv;
    let g = super::roots::bounds_along(map, q0, q1);
    (0..64).all(|i| {
        let s = Iv::new(i as f64 / 64.0, (i + 1) as f64 / 64.0);
        let signs: Vec<bool> = g
            .over(s)
            .iter()
            .filter(|b| !b.v.holds_zero())
            .map(|b| b.v.lo > 0.0)
            .collect();
        signs.windows(2).all(|w| w[0] == w[1])
    })
}

// The rolling cones' box of `grazing_curves_run_on_to_a_span_end_where_faces_stand_still`, held
// at `τ = 0.5`, at the upper end of the span before it and the lower end of the span after: only
// the faces the motion holds in their own surfaces there read `F̃` toward that end, and their
// rates vanish all over them at it. Along sides of their planes from the held end into the span,
// read either way, the search finds the same roots and signs, its two forms never at odds.
#[test]
fn a_fold_search_toward_a_held_end_reads_alike_either_way_and_only_where_the_face_is_held() {
    use crate::math::Vec2;
    use crate::sweep::solid::funnel::iv::D;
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
    let mut checked = [0; 2];
    for (at, held, end) in [
        ((0.0, 0.5), (false, true), 1),
        ((0.5, 1.0), (true, false), 0),
    ] {
        let span = Span { at, held };
        let ctx = Ctx::new(&crate::ctx::Ctx::NONE, &body, &motion, span, None).unwrap();
        let tau_e = if end == 0 { at.0 } else { at.1 };
        let inside = if end == 0 { at.0 + 0.2 } else { at.1 - 0.2 };
        let mut unheld = 0;
        for f in 0..ctx.faces.len() {
            if ctx.faces[f].still {
                continue;
            }
            let holds = super::held(&body, &motion, ctx.faces[f].id, tau_e);
            for map in CharMap::of(&ctx, f).unwrap() {
                let ends = map.still_ends();
                assert_eq!(ends[1 - end], None, "face {f}");
                assert_eq!(ends[end], holds.then_some(tau_e), "face {f}");
                if !holds {
                    unheld += 1;
                    continue;
                }
                // Held: the rate vanishes over the face at the end, to rounding.
                let face = &ctx.faces[f];
                let surface = &face.surface;
                let tw = super::roots::Twist::of(&motion, D::constant(tau_e), Vec3::ZERO).unwrap();
                for i in 0..=4 {
                    for j in 0..=4 {
                        let u = face.dom.lo.x + (face.dom.hi.x - face.dom.lo.x) * i as f64 / 4.0;
                        let v = face.dom.lo.y + (face.dom.hi.y - face.dom.lo.y) * j as f64 / 4.0;
                        let p = super::roots::Patch::of(surface, D::constant(u), D::constant(v))
                            .unwrap();
                        let rate = super::roots::rates(&p, &tw, false).f.v;
                        assert!(
                            rate.lo.abs().max(rate.hi.abs()) < 1e-9,
                            "face {f}: {rate:?}"
                        );
                    }
                }
                let (lo, hi) = map.range();
                for k in 1..4 {
                    let y = lo + (hi - lo) * k as f64 / 4.0;
                    let (q0, q1) = (Vec2::new(tau_e, y), Vec2::new(inside, lo + (hi - lo) * 0.5));
                    if map.uv_at(q0).is_none() || map.uv_at(q1).is_none() {
                        continue;
                    }
                    let there = super::roots::on_segment(&map, q0, q1).unwrap();
                    let back = super::roots::on_segment(&map, q1, q0).unwrap();
                    assert!(same_events(&there, &reversed(&back)), "{there:?} {back:?}");
                    assert!(forms_agree(&map, q0, q1) && forms_agree(&map, q1, q0));
                    checked[end] += 1;
                }
            }
        }
        assert!(unheld > 0);
    }
    assert!(checked[0] >= 4 && checked[1] >= 4, "{checked:?}");
}

// The crossed ring turned the other way, over the span from `τ = 0.75` to `0.84`, short of where
// it grazes along a whole meridian: along the side of each torus plane at `0.75` the search finds
// each place where the cusp function changes sign, as a fine scan of it in floating point sees
// them, and no other; among them two close together that a sampled search reads as none.
#[test]
fn a_fold_search_along_the_reversed_crossing_finds_each_change_of_sign() {
    use super::roots::Event;
    use crate::math::Vec2;
    let (ring, motion) = crossed(-1.0);
    let span = Span {
        at: (0.75, 0.84),
        held: (false, false),
    };
    let ctx = Ctx::new(&crate::ctx::Ctx::NONE, &ring, &motion, span, None).unwrap();
    let mut most = 0;
    for f in 0..ctx.faces.len() {
        for map in CharMap::of(&ctx, f).unwrap() {
            let (lo, hi) = map.range();
            let (q0, q1) = (Vec2::new(0.75, lo), Vec2::new(0.75, hi));
            let events = super::roots::on_segment(&map, q0, q1).unwrap();
            let found: Vec<f64> = events
                .iter()
                .filter_map(|e| match e {
                    Event::Root(s) => Some(*s),
                    Event::Sign(_) => None,
                })
                .collect();
            let sheet = super::tails::Sheet::new(&map);
            let n = 1 << 14;
            let mut seen = Vec::new();
            let mut last: Option<f64> = None;
            for i in 0..=n {
                let s = i as f64 / n as f64;
                let Some((c, _)) = sheet.cusp(q0.lerp(q1, s)) else {
                    continue;
                };
                if let Some(l) = last
                    && (l < 0.0) != (c < 0.0)
                {
                    seen.push(s);
                }
                last = Some(c);
            }
            assert_eq!(found.len(), seen.len(), "{found:?} {seen:?}");
            for (a, b) in found.iter().zip(&seen) {
                assert!((a - b).abs() <= 1.0 / n as f64, "{found:?} {seen:?}");
            }
            most = most.max(found.len());
        }
    }
    assert!(most >= 4, "{most}");
}
