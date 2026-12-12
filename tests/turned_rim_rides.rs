//! A round on a turned part whose ball rides a rim all round: a disc with a boss on it, the boss's
//! foot rounded with the disc's ledge narrower than the radius, so the ball rides the disc's
//! rim; and the boss's top rim rounded with the boss lower than the radius, so the ball, inside
//! the solid, rides the boss's foot. Either way the round is a torus, the face it rides off goes
//! whole, and the face across the rim takes the round along the rim.
//!
//! Each result is turned from its meridian, lines and one arc, so its volume is `π∮x² dz` round
//! the meridian counter-clockwise: `(z₁ − z₀)(x₀² + x₀x₁ + x₁²)/3` along a line, and along the arc
//! `x = cx + r cos t`, `z = cz + r sin t` the difference of
//! `r(cx² sin t + cx·r(t + sin t cos t) + r²(sin t − sin³t/3))` between its ends. Each ledge is
//! taken well under the radius and a millionth under it, where the rim lies on the plain round's
//! ball within the tolerance but its strip runs past the rim by more.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use springrep::{
    blend::fillet_edges,
    check,
    geom::Surface,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    profile::Profile,
    sweep::revolve,
    topo::Brep,
};

/// The solid turned from the meridian `pts`, about z.
fn turned(pts: &[(f64, f64)]) -> Brep {
    let pts: Vec<Vec2> = pts.iter().map(|&(x, z)| Vec2::new(x, z)).collect();
    let names: Vec<String> = (0..pts.len()).map(|i| format!("m{i}")).collect();
    let names: Vec<&str> = names.iter().map(String::as_str).collect();
    let xz = Frame::new(Vec3::ZERO, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    revolve(
        &Profile::polygon(&pts, &names),
        &xz,
        Vec3::ZERO,
        Vec3::Z,
        TAU,
        "d",
    )
    .unwrap()
}

/// `π∫x² dz` along a line.
fn line(a: (f64, f64), b: (f64, f64)) -> f64 {
    PI * (b.1 - a.1) * (a.0 * a.0 + a.0 * b.0 + b.0 * b.0) / 3.0
}

/// `π∫x² dz` along the arc of radius `r` about a centre `cx` from the axis, from angle `t0` to `t1`.
fn arc(cx: f64, r: f64, t0: f64, t1: f64) -> f64 {
    let f = |t: f64| {
        let (s, c) = t.sin_cos();
        r * (cx * cx * s + cx * r * (t + s * c) + r * r * (s - s * s * s / 3.0))
    };
    PI * (f(t1) - f(t0))
}

/// The round of the edge through `p`, which must be one torus, and its volume.
fn round(body: &Brep, p: Point3, r: f64) -> f64 {
    let (e, _) = measure::edge_at(body, p).unwrap();
    let out = fillet_edges(body, &[e], r, "f").unwrap();
    assert!(check::check(&out).is_empty());
    let tori = out
        .face_ids()
        .filter(|&f| matches!(out.face(f).surface, Surface::Torus(_)))
        .count();
    assert_eq!(tori, 1);
    measure::volume(&out)
}

fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{got:.12} against {want:.12}: off by {:e}",
        got - want
    );
}

#[test]
fn a_boss_s_foot_round_rides_the_rim_of_a_ledge_narrower_than_the_radius() {
    // A disc of radius 10, 4 thick, a boss `g` inside its rim standing to 10. The ball touches
    // the boss, its centre `r` out from it, and passes through the rim, `h = √(r² − (r − g)²)` up.
    let (disc, r) = (10.0, 2.0);
    for g in [1.2, r * (1.0 - 1e-6)] {
        let boss = disc - g;
        let body = turned(&[
            (0.0, 0.0),
            (disc, 0.0),
            (disc, 4.0),
            (boss, 4.0),
            (boss, 10.0),
            (0.0, 10.0),
        ]);
        let h = (r * r - (r - g) * (r - g)).sqrt();
        let (cx, cz) = (boss + r, 4.0 + h);
        // From the rim, back round the ball's underside to where it touches the boss.
        let t0 = (4.0 - cz).atan2(disc - cx);
        let want = line((0.0, 0.0), (disc, 0.0))
            + line((disc, 0.0), (disc, 4.0))
            + arc(cx, r, t0, -PI)
            + line((boss, cz), (boss, 10.0))
            + line((boss, 10.0), (0.0, 10.0));
        close(round(&body, Point3::new(0.0, boss, 4.0), r), want);
    }
}

#[test]
fn a_boss_s_top_round_rides_its_foot_where_it_is_lower_than_the_radius() {
    // A disc of radius 12, 6 thick, a boss of radius 9 standing `g` on it, its top rim rounded
    // with the ball inside: its centre `r` under the top, and passing through the boss's foot,
    // `h = √(r² − (r − g)²)` in from the boss's side.
    let (disc, boss, r) = (12.0, 9.0, 1.6);
    for g in [0.6, r * (1.0 - 1e-6)] {
        let top = 6.0 + g;
        let body = turned(&[
            (0.0, 0.0),
            (disc, 0.0),
            (disc, 6.0),
            (boss, 6.0),
            (boss, top),
            (0.0, top),
        ]);
        let h = (r * r - (r - g) * (r - g)).sqrt();
        let (cx, cz) = (boss - h, top - r);
        // From the foot, up round the ball to where it touches the top.
        let t0 = (6.0 - cz).atan2(boss - cx);
        let want = line((0.0, 0.0), (disc, 0.0))
            + line((disc, 0.0), (disc, 6.0))
            + line((disc, 6.0), (boss, 6.0))
            + arc(cx, r, t0, FRAC_PI_2)
            + line((cx, top), (0.0, top));
        close(round(&body, Point3::new(0.0, boss, top), r), want);
    }
}
