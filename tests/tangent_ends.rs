//! A fillet whose edge runs on tangentially into a rounded edge: a lug's root, or a step's rim,
//! along a straight wall that a waist of the plate leaves along its tangent. The waist's cylinder
//! touches the fillet's end section along the wall, so it takes in the whole section at the
//! vertex: the fillet stops there and the waist, carried on past its face, cuts it back. A round
//! that runs round the waist the other way, onto a wall the waist leaves along its tangent, stops
//! there the same way, cut back by that wall's plane. Each result is measured against a volume
//! and an area worked from its sections. A round whose faces become tangent where its edge ends
//! narrows to nothing there and dies out on that point: along two crossed cylinders that touch
//! there, and down the curve where a waist meets a lug's root.

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use springrep::{
    blend::{
        CornerOther, EdgeName, Edges, FilletOptions, Radius, fillet, fillet_edges, fillet_named,
        fillet_with,
    },
    boolean::{difference, union},
    check,
    geom::Surface,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    mesh::{self, MeshOptions},
    profile::{NamedSegment, Profile},
    step,
    sweep::extrude,
    topo::Brep,
};

/// The fillet's radius, the waists' radius, and half the length of the edge between them.
const R: f64 = 2.0;
const WAIST: f64 = 5.0;
const HALF: f64 = 15.0;

fn up(z: f64) -> Frame {
    Frame::new(Vec3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

fn line(a: (f64, f64), b: (f64, f64), name: &str) -> NamedSegment {
    NamedSegment::line(Vec2::new(a.0, a.1), Vec2::new(b.0, b.1), name)
}

/// A plate 10 thick from z = `z`: an end on x in [−30, 0], y in [−20, 20], and a bridge on to
/// x = 40 for |y| ≤ 10, its two reflex corners rounded by the waists about (5, ±15). Each waist
/// leaves the end's inner side x = 0 along its tangent at y = ±15.
fn plate(z: f64) -> Brep {
    let profile = Profile::outline(vec![
        line((-30.0, -20.0), (0.0, -20.0), "side"),
        line((0.0, -20.0), (0.0, -HALF), "inner"),
        NamedSegment::arc(Vec2::new(WAIST, -HALF), WAIST, PI, -FRAC_PI_2, "waist"),
        line((WAIST, -10.0), (40.0, -10.0), "front"),
        line((40.0, -10.0), (40.0, 10.0), "tip"),
        line((40.0, 10.0), (WAIST, 10.0), "back"),
        NamedSegment::arc(
            Vec2::new(WAIST, HALF),
            WAIST,
            -FRAC_PI_2,
            -FRAC_PI_2,
            "waist",
        ),
        line((0.0, HALF), (0.0, 20.0), "inner"),
        line((0.0, 20.0), (-30.0, 20.0), "side"),
        line((-30.0, 20.0), (-30.0, -20.0), "side"),
    ]);
    extrude(&profile, &up(z), 10.0, "plate").unwrap()
}

/// The end's footprint, x in [−30, 0] and y in [−20, 20], its side x = 0 named `inner`, 10 tall
/// from z = `z`.
fn end_block(z: f64, id: &str) -> Brep {
    let profile = Profile::outline(vec![
        line((-30.0, -20.0), (0.0, -20.0), "side"),
        line((0.0, -20.0), (0.0, 20.0), "inner"),
        line((0.0, 20.0), (-30.0, 20.0), "side"),
        line((-30.0, 20.0), (-30.0, -20.0), "side"),
    ]);
    extrude(&profile, &up(z), 10.0, id).unwrap()
}

/// The plate on z in [0, 10] with a lug under its end, z in [−10, 0]: the lug's inner side meets
/// the plate's underside in a concave edge from y = −15 to 15.
fn lugged() -> Brep {
    union(&plate(0.0), &end_block(-10.0, "lug")).unwrap()
}

/// The plate on z in [0, 10] with its end cut down to z = 5: the step's wall x = 0 meets the
/// bridge's top in a convex edge from y = −15 to 15.
fn stepped() -> Brep {
    difference(&plate(0.0), &end_block(5.0, "step")).unwrap()
}

/// The composite Simpson's rule for `f` over [a, b] in `n` (even) steps (Davis and Rabinowitz,
/// Methods of Numerical Integration, 2nd ed., 1984).
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let h = (b - a) / n as f64;
    let inner: f64 = (1..n)
        .map(|i| [2.0, 4.0][i % 2] * f(a + h * i as f64))
        .sum();
    (f(a) + inner + f(b)) * h / 3.0
}

/// What the fillet adds or takes away; how it changes the area but for the waists; and the patch
/// of each waist its end lies on.
///
/// In the section square to the edge, `x` from the wall and the depth from the other face, the
/// fillet's spandrel at `x` in [0, R] is `w(x) = R − √(x(2R − x))` deep. Along the edge, a point
/// `x` from the wall lies inside a waist's cylinder within `√(x(2·WAIST − x))` of either end, so
/// the length kept is `L(x) = 2·HALF − 2√(x(2·WAIST − x))`. The volume is ∫ w·L dx over [0, R].
/// The area loses the strip `R × 2·HALF` on the wall and ∫ L dx on the face, and gains the
/// fillet's face, `R·∫ L dψ` along its arc. On each waist, the patch past the face it bounds,
/// `WAIST·∫ w dφ` round the waist from its tangent line to where it meets the fillet's contact,
/// is the fillet's end: a fillet that adds material adds the patch to the waist, and one that
/// takes material away takes it from the waist.
///
/// The fillet meets each waist on a curve the kernel holds to its tolerance, not in closed form,
/// so the results are good to that.
///
/// Every integral is taken over an angle, on which its integrand is smooth: along the fillet's
/// arc `x = R(1 − cos ψ)`, so `√x = √(2R)·sin(ψ/2)` and `√(x(2R − x)) = R·sin ψ`; round the waist
/// `x = WAIST(1 − cos φ)`, so `√x = √(2·WAIST)·sin(φ/2)`.
fn expected() -> (f64, f64, f64) {
    let length = |x: f64, sqrt_x: f64| 2.0 * HALF - 2.0 * sqrt_x * (2.0 * WAIST - x).sqrt();
    let on_arc = |psi: f64| {
        let x = R * (1.0 - psi.cos());
        let sqrt_x = (2.0 * R).sqrt() * (psi / 2.0).sin();
        (x, sqrt_x, R - R * psi.sin(), R * psi.sin())
    };
    let n = 2000;
    // ∫ w·L dx with dx = R·sin ψ dψ, and ∫ L dx likewise
    let volume = simpson(
        |psi| {
            let (x, sx, w, dx) = on_arc(psi);
            w * length(x, sx) * dx
        },
        0.0,
        FRAC_PI_2,
        n,
    );
    let face = simpson(
        |psi| {
            let (x, sx, _, dx) = on_arc(psi);
            length(x, sx) * dx
        },
        0.0,
        FRAC_PI_2,
        n,
    );
    let round = R * simpson(
        |psi| {
            let (x, sx, _, _) = on_arc(psi);
            length(x, sx)
        },
        0.0,
        FRAC_PI_2,
        n,
    );
    let reach = (1.0 - R / WAIST).acos();
    let patch = WAIST
        * simpson(
            |phi| {
                let x = WAIST * (1.0 - phi.cos());
                let sqrt_x = (2.0 * WAIST).sqrt() * (phi / 2.0).sin();
                R - sqrt_x * (2.0 * R - x).max(0.0).sqrt()
            },
            0.0,
            reach,
            n,
        );
    (volume, round - R * 2.0 * HALF - face, patch)
}

/// Whether the result is valid and closed.
fn sound(b: &Brep) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{issues:?}");
    let m = mesh::tessellate(b, &MeshOptions::new(0.05, 0.3)).unwrap();
    for s in b.solid_ids() {
        assert!(mesh::report(b, &m, s).watertight());
    }
}

/// The relative error of `got` against `want`, printed, and held under `rel`.
fn near(what: &str, got: f64, want: f64, rel: f64) {
    let err = (got - want).abs() / want.abs();
    println!("{what}: {got} against {want}, relative error {err:.1e}");
    assert!(err < rel, "{what}: {got} against {want}");
}

/// The lowest vertex of any face on a cylinder of the waists' radius: how far a waist runs down.
fn waist_floor(b: &Brep) -> f64 {
    let mut low = f64::INFINITY;
    for f in b.face_ids() {
        let Surface::Cylinder(c) = &b.face(f).surface else {
            continue;
        };
        if (c.radius - WAIST).abs() > 1e-9 {
            continue;
        }
        for &lp in &b.face(f).loops {
            for &c in &b.lp(lp).coedges {
                low = low.min(b.vertex(b.coedge_start(c)).point.z);
            }
        }
    }
    low
}

#[test]
fn a_lug_root_fillet_ending_where_the_plate_s_waists_leave_its_side_is_cut_off_by_them() {
    // The lug's root, R 2, runs along x = 0 from y = −15 to 15, where the plate's underside
    // narrows to nothing between the root and each waist. The waists, carried down past the
    // underside, cut the fillet off: they run down to its contact on the lug, 2 below.
    let body = lugged();
    let (volume, area, patch) = expected();
    let root = [EdgeName {
        a: "lug.inner",
        b: "plate.start",
        exact: true,
    }];
    let named = fillet_named(&body, &root, R, "root").unwrap();
    let plain = fillet(&body, &[("lug.inner", "plate.start")], R, "root").unwrap();
    for b in [&named, &plain] {
        sound(b);
        near(
            "volume added",
            measure::volume(b) - measure::volume(&body),
            volume,
            1e-8,
        );
        near(
            "area gained",
            measure::area(b) - measure::area(&body),
            area + 2.0 * patch,
            1e-8,
        );
        assert_eq!(b.face_count(), body.face_count() + 1);
        assert_eq!(b.name_counts().get("root.round_0").copied(), Some(1));
        near("waists' foot", waist_floor(b), -R, 1e-6);
    }
}

#[test]
fn a_step_s_rim_round_ending_where_the_waists_leave_its_wall_dies_into_them() {
    // The convex twin: the plate's end cut down to z = 5 leaves a step whose wall x = 0 meets
    // the bridge's top at z = 10 from y = −15 to 15. Its round, R 2, takes away what the root
    // fillet adds, mirrored: it dies into the waists, and their top edges dip down to its
    // contact on the wall.
    let body = stepped();
    let (volume, area, patch) = expected();
    let (rim, d) = measure::edge_at(&body, Point3::new(0.0, 0.0, 10.0)).unwrap();
    assert!(d < 1e-9);
    let b = fillet_edges(&body, &[rim], R, "rim").unwrap();
    sound(&b);
    near(
        "volume taken",
        measure::volume(&body) - measure::volume(&b),
        volume,
        1e-8,
    );
    near(
        "area gained",
        measure::area(&b) - measure::area(&body),
        area - 2.0 * patch,
        1e-8,
    );
    assert_eq!(b.face_count(), body.face_count() + 1);
    assert_eq!(b.name_counts().get("rim.round_0").copied(), Some(1));
}

/// A lug under the plate's end on its back half only, x in [−30, 0] and y in [10, 20], 10 tall
/// from z = −10: its side y = 10, `cut`, lies on the plane of the bridge's back, so its inner side
/// x = 0 meets the plate's underside only under the waist, from y = 10 to 15.
fn half_lugged() -> Brep {
    let profile = Profile::outline(vec![
        line((-30.0, 10.0), (0.0, 10.0), "cut"),
        line((0.0, 10.0), (0.0, 20.0), "inner"),
        line((0.0, 20.0), (-30.0, 20.0), "side"),
        line((-30.0, 20.0), (-30.0, 10.0), "side"),
    ]);
    let lug = extrude(&profile, &up(-10.0), 10.0, "lug").unwrap();
    union(&plate(0.0), &lug).unwrap()
}

#[test]
fn a_sewn_miter_and_a_distant_root_cut_by_a_waist_can_share_a_call() {
    let profile = Profile::outline(vec![
        NamedSegment::arc(Vec2::new(20., 0.), 5., 0., PI, "arc"),
        line((15., 0.), (25., 0.), "back"),
    ]);
    let post = extrude(&profile, &up(-10.), 10., "post").unwrap();
    let b = union(&half_lugged(), &post).unwrap();
    let names = ["post.arc", "post.back", "lug.inner"].map(|a| EdgeName {
        a,
        b: "plate.start",
        exact: true,
    });
    let first = fillet_named(&b, &names[..2], R, "first").unwrap();
    let separate = fillet_named(&first, &names[2..], R, "second").unwrap();
    let together = fillet_named(&b, &names, R, "root").unwrap();
    sound(&together);
    near(
        "volume",
        measure::volume(&together),
        measure::volume(&separate),
        1e-9,
    );
    near(
        "area",
        measure::area(&together),
        measure::area(&separate),
        1e-9,
    );
}

#[test]
fn a_lug_root_fillet_lying_wholly_under_the_waist_is_cut_off_by_it() {
    // The lug's roots, R 2: along its side y = 10 from x = −30 to 0, and along its inner side
    // x = 0 from y = 10 to 15, where the plate's underside narrows to nothing between the root
    // and the waist. The two meet round the lug's corner, the ball swinging round its upright
    // edge in the air, each root ending on the plane through the edge square to it. The
    // inner root lies wholly past the plane of the back, which the waist is tangent to, so the
    // waist is a round of the corner between the back and the lug's inner side; no root runs out
    // to its end there, and the inner root is cut off by the waist as the whole lug's is.
    let body = half_lugged();
    let roots = [("lug.cut", "plate.start"), ("lug.inner", "plate.start")];
    let named: Vec<EdgeName> = roots
        .iter()
        .map(|&(a, b)| EdgeName { a, b, exact: true })
        .collect();
    // In the section square to a root, `x` from the wall: its spandrel is w(x) = R − √(x(2R − x))
    // deep. The side's root is 30 long and its section (1 − π/4)·R². The swing turns that section
    // a quarter turn about the lug's upright edge: by Pappus, π/2 times its first moment about the
    // edge, ∫ x·w dx over [0, R] with x = R(1 − cos ψ), R³(5/6 − π/4). Its patch is the quarter
    // arc of the section's round, πR/2 long with its centroid R − 2R/π from the edge, turned the
    // same: R²(π²/4 − π/2); under it the underside loses the quarter disc of radius R its contacts
    // sweep. The inner root keeps L(x) = WAIST − √(x(2·WAIST − x)) of its length, as in
    // `expected`, and adds its patch to the waist.
    let section = (1.0 - PI / 4.0) * R * R;
    let moment = R.powi(3) * (5.0 / 6.0 - PI / 4.0);
    let on_arc = |psi: f64| {
        let x = R * (1.0 - psi.cos());
        let sqrt_x = (2.0 * R).sqrt() * (psi / 2.0).sin();
        let length = WAIST - sqrt_x * (2.0 * WAIST - x).sqrt();
        (length, R - R * psi.sin(), R * psi.sin())
    };
    let n = 2000;
    let inner = simpson(
        |psi| {
            let (l, w, dx) = on_arc(psi);
            w * l * dx
        },
        0.0,
        FRAC_PI_2,
        n,
    );
    let face = simpson(
        |psi| {
            let (l, _, dx) = on_arc(psi);
            l * dx
        },
        0.0,
        FRAC_PI_2,
        n,
    );
    let round = R * simpson(|psi| on_arc(psi).0, 0.0, FRAC_PI_2, n);
    let (_, _, patch) = expected();
    let volume = 30.0 * section + inner + FRAC_PI_2 * moment;
    // The side's round, its strips on the lug and the underside, and its end on the plate's side
    // x = −30; the corner's patch and the quarter disc of underside under it; the inner root's
    // round and strips; and the waist's patch.
    let area = 30.0 * (FRAC_PI_2 * R - 2.0 * R) + section + R * R * (PI * PI / 4.0 - FRAC_PI_2)
        - FRAC_PI_4 * R * R
        + round
        - R * WAIST
        - face
        + patch;
    // At a miter the quarter disk at each height becomes a square. The
    // two cylinders gain twice the integral of the width along the arc,
    // and the underside loses the square instead of the quarter disk.
    let miter_volume = 30. * section + inner + 2. * moment;
    let miter_area =
        30. * (FRAC_PI_2 * R - 2. * R) + section + R * R * (PI - 3.) + round - R * WAIST - face
            + patch;
    let ids = [Point3::new(-15., 10., 0.), Point3::new(0., 12., 0.)]
        .map(|p| measure::edge_at(&body, p).unwrap().0);
    for b in [
        fillet_named(&body, &named, R, "root").unwrap(),
        fillet_edges(&body, &ids, R, "root").unwrap(),
    ] {
        sound(&b);
        near(
            "miter volume",
            measure::volume(&b) - measure::volume(&body),
            miter_volume,
            1e-8,
        );
        near(
            "miter area",
            measure::area(&b) - measure::area(&body),
            miter_area,
            1e-8,
        );
        assert_eq!(b.name_counts().get("root.round_1").copied(), Some(1));
        near("waist's foot", waist_floor(&b), -R, 1e-6);
    }
    let options = FilletOptions::default().corner_other(CornerOther::Sweep);
    let b = fillet_with(
        &body,
        Edges::Names(&named),
        Radius::Constant(R),
        &options,
        "root",
    )
    .unwrap();
    sound(&b);
    near(
        "volume added",
        measure::volume(&b) - measure::volume(&body),
        volume,
        1e-8,
    );
    near(
        "area gained",
        measure::area(&b) - measure::area(&body),
        area,
        1e-8,
    );
    // The inner root's round, and the corner's patch, which carries both roots' names.
    assert_eq!(b.name_counts().get("root.round_1").copied(), Some(2));
    near("waist's foot", waist_floor(&b), -R, 1e-6);
}

#[test]
fn a_round_running_round_the_waist_onto_the_lug_s_inner_side_is_cut_off_by_it() {
    // The bridge's back, y = 10, meets the underside in a convex edge from x = 40 to the waist,
    // whose own edge runs on round it to (0, 15) and there leaves the lug's inner side x = 0
    // along its tangent. Its round, r 1.5, runs round the waist and stops there: the lug's side,
    // carried up past the underside into the plate's end, cuts it off.
    let r = 1.5;
    let body = half_lugged();
    let (back, d) = measure::edge_at(&body, Point3::new(20.0, 10.0, 0.0)).unwrap();
    assert!(d < 1e-9);
    // Along the back, from x = 5 to 40, the round's spandrel, (1 − π/4)·r², is taken away, and
    // its end on the tip x = 40 with it. Round the waist, the point `u` out from its edge at
    // ρ = WAIST + u from its axis lies past the plane x = 0 beyond the turn asin(WAIST/ρ) from
    // the back; with ρ = WAIST·sec β that turn is π/2 − β. The spandrel is w(u) = r − √(u(2r − u))
    // deep at `u`, so the ring takes away ∫ ρ·(π/2 − β)·w dρ. The underside loses ∫ ρ·(π/2 − β)
    // dρ, the waist WAIST·(π/2)·r, and the back r on each of its faces; the round gains, at the
    // point θ round its arc, `u` = r(1 − cos θ), r·ρ·(π/2 − β) dθ, and the lug's side gains the
    // section the plane cuts, ∫ w(WAIST·sec β − WAIST)·WAIST·sec²β dβ along y.
    let spandrel = (1.0 - PI / 4.0) * r * r;
    let reach = (WAIST / (WAIST + r)).acos();
    let w = |sqrt_u: f64, u: f64| r - sqrt_u * (2.0 * r - u).max(0.0).sqrt();
    // in β: u = WAIST(sec β − 1), √u = √(2·WAIST)·sin(β/2)/√cos β, dρ = WAIST·sec β·tan β dβ
    let in_beta = |b: f64| {
        let u = WAIST * (1.0 / b.cos() - 1.0);
        let sqrt_u = (2.0 * WAIST).sqrt() * (b / 2.0).sin() / b.cos().sqrt();
        let rho = WAIST / b.cos();
        (u, sqrt_u, rho, WAIST * b.tan() / b.cos())
    };
    let n = 2000;
    let ring = simpson(
        |b| {
            let (u, su, rho, d) = in_beta(b);
            rho * (FRAC_PI_2 - b) * w(su, u) * d
        },
        0.0,
        reach,
        n,
    );
    let underside = simpson(
        |b| {
            let (_, _, rho, d) = in_beta(b);
            rho * (FRAC_PI_2 - b) * d
        },
        0.0,
        reach,
        n,
    );
    let cap = simpson(
        |b| {
            let (u, su, _, _) = in_beta(b);
            w(su, u) * WAIST / (b.cos() * b.cos())
        },
        0.0,
        reach,
        n,
    );
    // in θ: √u = √(2r)·sin(θ/2), and β = atan(√(u(2·WAIST + u))/WAIST)
    let round = simpson(
        |t| {
            let u = r * (1.0 - t.cos());
            let sqrt_u = (2.0 * r).sqrt() * (t / 2.0).sin();
            let b = (sqrt_u * (2.0 * WAIST + u).sqrt()).atan2(WAIST);
            r * (WAIST + u) * (FRAC_PI_2 - b)
        },
        0.0,
        FRAC_PI_2,
        n,
    );
    let straight = 40.0 - WAIST;
    let volume = straight * spandrel + ring;
    let area =
        straight * (FRAC_PI_2 * r - 2.0 * r) - spandrel + round - WAIST * FRAC_PI_2 * r - underside
            + cap;
    let b = fillet_edges(&body, &[back], r, "rim").unwrap();
    sound(&b);
    near(
        "volume taken",
        measure::volume(&body) - measure::volume(&b),
        volume,
        1e-8,
    );
    near(
        "area gained",
        measure::area(&b) - measure::area(&body),
        area,
        1e-8,
    );
}

/// The root of `f` between `lo` and `hi`, where it changes sign, by bisection.
fn bisect(f: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
    let below = f(lo) < 0.0;
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if (f(mid) < 0.0) == below {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// What the round of radius R along [`half_lugged`]'s back takes away once its roots are
/// filleted, R too: along the back, round the waist, over the patch the roots' ball left swinging
/// round the lug's upright edge, and down the curve where the waist meets the inner root, to
/// (0, 15, −2), where it dies out.
///
/// Along the back, from the tip x = 40 to the waist, it takes the spandrel (1 − π/4)R². Round the
/// waist, on the underside, every half plane through the waist's axis holds the same spandrel,
/// the square [WAIST, ρ] × [0, R] in distance from the axis and height, ρ = WAIST + R, less the
/// quarter disc about (ρ, R): by Pappus's theorem it takes ∫ (distance) dA, R²(WAIST + R/2) −
/// (π/4)R²(ρ − 4R/(3π)), per unit of the angle turned. The patch is the horn torus about the
/// upright line through (0, b), b = HALF − WAIST, its tube's circle of radius R at z = −R, and
/// it meets the underside along the quarter circle of radius R about (0, b). The contact on the
/// underside reaches that circle where it is R from (0, b) and ρ from the waist's axis:
/// x + (y − b) = e, e = (R² + 2·WAIST² − ρ²)/(2·WAIST), so x = (e + √(2R² − e²))/2, at the turn
/// asin((WAIST − x)/ρ) from the back. A little short of that turn the half plane already cuts
/// the patch, between the waist and the contact, where the circle bulges across it: there the
/// spandrel runs down to the patch, `R − √(R² − (R − d)²)` below the underside at `d` from
/// (0, b), and that is added, ∫∫ (distance)·(depth), over the chord and the turn.
///
/// From there the ball touches the waist and the patch, its center ρ from the waist's axis and
/// q = 2R from the tube's circle: at ϱ from the upright line and the angle φ round it from the
/// lug's side, c = (ϱ cos φ, b − ϱ sin φ, −R + q cos α) with ϱ = R − q sin α, and the waist
/// gives sin φ − cos φ = (ρ² − 2·WAIST² − ϱ²)/(2·WAIST·ϱ) = √2·F, φ = π/4 + asin F. It runs
/// from α = 0 to the seam φ = 0 between the patch and the root, ϱ = WAIST − √(ρ² − WAIST²).
/// The center turns ever faster about the upright line as ϱ falls, so the stretch is taken in
/// ln ϱ. From the seam on the ball touches the waist and the root, its center on the cylinders
/// of radius ρ about the waist's axis and q about the root's:
/// c(α) = (R − q sin α, 15 − √(ρ² − (c_x − WAIST)²), −R + q cos α), α on to π/2, where the two
/// offset cylinders touch R behind (0, 15, −2).
///
/// As in [`crossed_round`], the round along both is the pipe of radius R about c, and it takes
/// ∫ (S − κ·M) dσ: S the section in the plane square to c between the ball's arc, the traces
/// there of the faces under the ball, from its contact to the chain, and the trace of the waist,
/// and M its first moment about c, by Green's theorem round it. Under the ball the plane cuts
/// the patch, (ϱ' cos φ, b − ϱ' sin φ, −R + R cos β) with ϱ' = R − R sin β, β found from the plane
/// at each φ; then the underside, in a straight line from where the patch ends on it; or the
/// root, (R − R sin β, y, −R + R cos β), y found from the plane, from the seam, and the underside
/// after it. The waist's trace is (WAIST + WAIST cos θ, 15 + WAIST sin θ, z), z found from the
/// plane, and the corner is where the plane meets the chain, on the waist's curve with the
/// underside or with the root, found by bisection. At α = 0 the plane is upright and the waist's
/// trace the upright line through its contact.
fn lug_back_round() -> f64 {
    let (r, w, h) = (R, WAIST, HALF);
    let (rho, q, b) = (w + r, 2.0 * R, HALF - WAIST);
    let n = 200;
    let straight = (40.0 - w) * (1.0 - PI / 4.0) * r * r;
    let e = (r * r + 2.0 * w * w - rho * rho) / (2.0 * w);
    let reached = 0.5 * (e + (2.0 * r * r - e * e).sqrt());
    let turn = ((w - reached) / rho).asin();
    let ring = (r * r * (w + r / 2.0) - PI / 4.0 * r * r * (rho - 4.0 * r / (3.0 * PI))) * turn;
    // The half plane at the turn θ runs along (−sin θ, −cos θ) from the waist's axis, passing
    // √(2·WAIST² − a²) from (0, b) at the distance a = WAIST(sin θ + cos θ) along it.
    let dip = simpson(
        |th| {
            let along = w * (th.sin() + th.cos());
            let off2 = 2.0 * w * w - along * along;
            if off2 >= r * r {
                return 0.0;
            }
            let half = (r * r - off2).sqrt();
            simpson(
                |s| {
                    let d = (off2 + (s - along) * (s - along)).sqrt();
                    s * (r - (r * r - (r - d) * (r - d)).max(0.0).sqrt())
                },
                along - half,
                (along + half).min(rho),
                n,
            )
        },
        FRAC_PI_4 - (r / (w * 2f64.sqrt())).asin(),
        turn,
        n,
    );
    // The bottom the ball rolls on, under the chain: the root for x < R, the underside beyond.
    let waist_y = |x: f64| h - (w * w - (x - w) * (x - w)).sqrt();
    let chain = |x: f64| {
        let z = if x < r {
            -r + (r * r - (r - x) * (r - x)).sqrt()
        } else {
            0.0
        };
        Vec3::new(x, waist_y(x), z)
    };
    // speed·(S − κ·M) at the center `c` with its derivatives `d1` and `d2`, the ball's contact
    // under it `pr`: on the patch at the angle `on_patch` round it, or else on the root at the
    // angle `a` round that.
    let section = |a: f64, c: Vec3, d1: Vec3, d2: Vec3, pr: Vec3, on_patch: Option<f64>| -> f64 {
        let speed = d1.norm();
        let t = d1 / speed;
        let kappa = (d2 - t * d2.dot(t)) / (speed * speed);
        let on_waist = Vec3::new(w, h, c.z);
        let pw = on_waist + (c - on_waist) * (w / rho);
        let (m0, m1) = ((pw - c) / r, (pr - c) / r);
        let dphi = m0.cross(m1).norm().atan2(m0.dot(m1));
        let u = (m1 - m0 * m0.dot(m1)).unit().unwrap();
        let e1 = kappa.unit().unwrap();
        let e2 = t.cross(e1);
        let plane = |p: Vec3| t.dot(p - c);
        // ½∮(X dY − Y dX) and ½∮X² dY along a piece of the section's boundary, X along κ.
        let green = |path: &dyn Fn(f64) -> (Vec3, Vec3), from: f64, to: f64| -> [f64; 2] {
            let part = |moment: bool| {
                simpson(
                    |x| {
                        let (p, dp) = path(x);
                        let (a, b) = ((p - c).dot(e1), (p - c).dot(e2));
                        let (da, db) = (dp.dot(e1), dp.dot(e2));
                        if moment {
                            0.5 * a * a * db
                        } else {
                            0.5 * (a * db - b * da)
                        }
                    },
                    from,
                    to,
                    n,
                )
            };
            [part(false), part(true)]
        };
        let arc = |f: f64| {
            let (sf, cf) = f.sin_cos();
            (c + (m0 * cf + u * sf) * r, (u * cf - m0 * sf) * r)
        };
        let root = |be: f64| {
            let (sb, cb) = be.sin_cos();
            let (x, z) = (R - R * sb, -R + R * cb);
            let (dx, dz) = (-R * cb, -R * sb);
            let y = c.y - (t.x * (x - c.x) + t.z * (z - c.z)) / t.y;
            let dy = -(t.x * dx + t.z * dz) / t.y;
            (Vec3::new(x, y, z), Vec3::new(dx, dy, dz))
        };
        // The plane holds the patch's point at φ and β where
        // ϱ'(β)·(t_x cos φ − t_y sin φ) + t_z·z(β) = t·c − b·t_y: with H = t_x cos φ − t_y sin φ,
        // t_z cos β − H sin β = (t·c − b·t_y)/R − H + t_z, and β is the root on the patch
        // nearer its top.
        let level = t.dot(c) - b * t.y;
        let beta = |phi: f64| {
            let hc = t.x * phi.cos() - t.y * phi.sin();
            let lag = hc.atan2(t.z);
            let reach = ((level / r - hc + t.z) / hc.hypot(t.z))
                .clamp(-1.0, 1.0)
                .acos();
            let on = |be: f64| (be + PI).rem_euclid(2.0 * PI) - PI;
            let (b0, b1) = (on(reach - lag), on(-reach - lag));
            let fits = |be: f64| (-1e-9..=FRAC_PI_2 + 1e-9).contains(&be);
            match (fits(b0), fits(b1)) {
                (true, true) => b0.min(b1),
                (true, false) => b0,
                (false, true) => b1,
                (false, false) => {
                    if b0.abs() < b1.abs() {
                        b0
                    } else {
                        b1
                    }
                }
            }
        };
        let patch = |phi: f64| {
            let be = beta(phi);
            let (sp, cp) = phi.sin_cos();
            let (sb, cb) = be.sin_cos();
            let (far, z) = (R - R * sb, -R + R * cb);
            // β turns with φ as the plane's equation stays level.
            let by_phi = far * (-t.x * sp - t.y * cp);
            let by_beta = -R * cb * (t.x * cp - t.y * sp) - t.z * R * sb;
            let dbe = -by_phi / by_beta;
            let (dfar, dz) = (-R * cb * dbe, -R * sb * dbe);
            (
                Vec3::new(far * cp, b - far * sp, z),
                Vec3::new(dfar * cp - far * sp, -dfar * sp - far * cp, dz),
            )
        };
        let corner = chain(bisect(|x| plane(chain(x)), 1e-9, w));
        let to_corner = |from: Vec3| move |s: f64| (from + (corner - from) * s, corner - from);
        let mut pieces = vec![green(&arc, 0.0, dphi)];
        match on_patch {
            Some(phi) => {
                // Where the patch's trace comes up to the underside, β = 0:
                // cos(φ + ψ) = (t·c − b·t_y)/(R·|t_xy|), ψ the plane's own turn; the nearest
                // such φ short of the contact's, if any lies on the patch. Otherwise the trace
                // runs on to the seam.
                let turned = t.y.atan2(t.x);
                let cosine = level / (r * t.x.hypot(t.y));
                let mut out: Option<f64> = None;
                if cosine.abs() <= 1.0 {
                    for sign in [1.0, -1.0] {
                        for k in [-1.0, 0.0, 1.0] {
                            let at = sign * cosine.acos() - turned + 2.0 * PI * k;
                            if at >= 0.0 && at < phi - 1e-9 && out.is_none_or(|o| at > o) {
                                out = Some(at);
                            }
                        }
                    }
                }
                match out {
                    Some(at) => {
                        pieces.push(green(&patch, phi, at));
                        let from = Vec3::new(r * at.cos(), b - r * at.sin(), 0.0);
                        pieces.push(green(&to_corner(from), 0.0, 1.0));
                    }
                    None => {
                        pieces.push(green(&patch, phi, 0.0));
                        let seam = beta(0.0);
                        if corner.x < r {
                            pieces.push(green(&root, seam, ((r - corner.x) / r).asin()));
                        } else {
                            pieces.push(green(&root, seam, 0.0));
                            pieces.push(green(&to_corner(root(0.0).0), 0.0, 1.0));
                        }
                    }
                }
            }
            None => pieces.push(green(&root, a, ((r - corner.x) / r).asin())),
        }
        let around = |p: Vec3| (p.y - h).atan2(p.x - w);
        if t.z == 0.0 {
            let upright = |z: f64| (Vec3::new(pw.x, pw.y, z), Vec3::Z);
            pieces.push(green(&upright, corner.z, pw.z));
        } else {
            let waist = |th: f64| {
                let (st, ct) = th.sin_cos();
                let (x, y) = (w + w * ct, h + w * st);
                let (dx, dy) = (-w * st, w * ct);
                let z = c.z + (t.x * (c.x - x) + t.y * (c.y - y)) / t.z;
                let dz = -(t.x * dx + t.y * dy) / t.z;
                (Vec3::new(x, y, z), Vec3::new(dx, dy, dz))
            };
            let to = around(pw);
            let from = to + (around(corner) - to + PI).rem_euclid(2.0 * PI) - PI;
            pieces.push(green(&waist, from, to));
        }
        let [s, m] = pieces
            .iter()
            .fold([0.0, 0.0], |acc, x| [acc[0] + x[0], acc[1] + x[1]]);
        speed * (s.abs() - kappa.norm() * m * s.signum())
    };
    // On the patch, in v = ln ϱ: α = asin((R − ϱ)/q), dα = −ϱ/(q cos α) dv. With
    // N = ρ² − 2·WAIST², F = (N − ϱ²)/(2√2·WAIST·ϱ), F' = −(ϱ² + N)/(2√2·WAIST·ϱ²) and
    // F'' = N/(√2·WAIST·ϱ³) by ϱ.
    let level = rho * rho - 2.0 * w * w;
    let seam = w - (w * w + level).sqrt();
    let on_patch = simpson(
        |v| {
            let far = v.exp();
            let a = ((R - far) / q).asin();
            let (s, co) = a.sin_cos();
            let (d_far, dd_far) = (-q * co, q * s);
            let root2 = 2f64.sqrt();
            let f = (level - far * far) / (2.0 * root2 * w * far);
            let df = -(far * far + level) / (2.0 * root2 * w * far * far);
            let ddf = level / (root2 * w * far.powi(3));
            let g = (1.0 - f * f).sqrt();
            let phi = FRAC_PI_4 + f.asin();
            let (by_far, by_far2) = (df / g, ddf / g + f * df * df / g.powi(3));
            let d_phi = by_far * d_far;
            let dd_phi = by_far2 * d_far * d_far + by_far * dd_far;
            let (sp, cp) = phi.sin_cos();
            let c = Vec3::new(far * cp, b - far * sp, -R + q * co);
            let d1 = Vec3::new(
                d_far * cp - far * sp * d_phi,
                -d_far * sp - far * cp * d_phi,
                -q * s,
            );
            let d2 = Vec3::new(
                dd_far * cp
                    - 2.0 * d_far * sp * d_phi
                    - far * cp * d_phi * d_phi
                    - far * sp * dd_phi,
                -dd_far * sp - 2.0 * d_far * cp * d_phi + far * sp * d_phi * d_phi
                    - far * cp * dd_phi,
                -q * co,
            );
            let tube = Vec3::new(R * cp, b - R * sp, -R);
            let pr = tube + (c - tube) * (R / q);
            section(a, c, d1, d2, pr, Some(phi)) * far / (q * co)
        },
        seam.ln(),
        R.ln(),
        n,
    );
    // On the root: ρ² − (c_x − WAIST)² = 2q·sin²(π/4 − α/2)·(ρ + WAIST − R + q sin α), so c_y is
    // smooth to the end: c_y = 15 − √(2q)·g·f, g = sin(π/4 − α/2) and
    // f = √(ρ + WAIST − R + q sin α).
    let dying = simpson(
        |a| {
            if a == FRAC_PI_2 {
                return 0.0;
            }
            let (s, co) = a.sin_cos();
            let k = w + rho - R;
            let f = (k + q * s).sqrt();
            let df = q * co / (2.0 * f);
            let ddf = -q * s / (2.0 * f) - q * co * df / (2.0 * f * f);
            let g = (FRAC_PI_4 - a / 2.0).sin();
            let dg = -0.5 * (FRAC_PI_4 - a / 2.0).cos();
            let ddg = -0.25 * g;
            let m = (2.0 * q).sqrt();
            let c = Vec3::new(R - q * s, h - m * g * f, -R + q * co);
            let d1 = Vec3::new(-q * co, -m * (dg * f + g * df), -q * s);
            let d2 = Vec3::new(q * s, -m * (ddg * f + 2.0 * dg * df + g * ddf), -q * co);
            let on_root = Vec3::new(R, c.y, -R);
            let pr = on_root + (c - on_root) * (R / q);
            section(a, c, d1, d2, pr, None)
        },
        ((R - seam) / q).asin(),
        FRAC_PI_2,
        n,
    );
    straight + ring + dip + on_patch + dying
}

#[test]
fn a_round_whose_faces_become_tangent_where_its_chain_ends_dies_out_there() {
    // Named by their surfaces, the lug's roots pick the bridge's back as well, whose edge with
    // the underside lies on the plane of the lug's side y = 10, and the plate's inner side x = 0
    // in front, y from −20 to −15, whose edge with the underside lies on the plane of the lug's
    // inner side. The roots are filleted first. The back's round then runs on round the waist and
    // down the curve where the waist meets the inner root, to the root's contact on the lug at
    // (0, 15, −2), where the waist, the root and the lug's side all touch: there it dies out.
    // The front's runs round the other waist and along the front, apart from it.
    let body = half_lugged();
    let roots = [("lug.cut", "plate.start"), ("lug.inner", "plate.start")];
    let named: Vec<EdgeName> = roots
        .iter()
        .map(|&(a, b)| EdgeName { a, b, exact: true })
        .collect();
    let options = FilletOptions::default().corner_other(CornerOther::Sweep);
    let rooted = fillet_with(
        &body,
        Edges::Names(&named),
        Radius::Constant(R),
        &options,
        "root",
    )
    .unwrap();
    let edge = |p: Point3| {
        let (e, d) = measure::edge_at(&rooted, p).unwrap();
        assert!(d < 1e-9);
        e
    };
    let back = fillet_edges(&rooted, &[edge(Point3::new(20.0, 10.0, 0.0))], R, "rim").unwrap();
    sound(&back);
    let taken = |b: &Brep| measure::volume(&rooted) - measure::volume(b);
    let gained = |b: &Brep| measure::area(b) - measure::area(&rooted);
    near("back's volume taken", taken(&back), lug_back_round(), 1e-8);
    let front = fillet_edges(&rooted, &[edge(Point3::new(20.0, -10.0, 0.0))], R, "rim").unwrap();
    sound(&front);
    // Picking by surface makes both, apart, after the roots.
    let all = roots.map(|(a, b)| EdgeName { a, b, exact: false });
    let plain = fillet_with(
        &body,
        Edges::Names(&all),
        Radius::Constant(R),
        &options,
        "root",
    )
    .unwrap();
    sound(&plain);
    near(
        "volume taken",
        taken(&plain),
        taken(&back) + taken(&front),
        1e-9,
    );
    near(
        "area gained",
        gained(&plain),
        gained(&back) + gained(&front),
        1e-9,
    );
    // Written and read back, it is the same solid.
    let text = step::write(&plain, "lug").unwrap();
    let read = step::read_part(text.as_bytes(), "lug").unwrap();
    sound(&read);
    near(
        "volume read",
        measure::volume(&read),
        measure::volume(&plain),
        1e-9,
    );
    near(
        "area read",
        measure::area(&read),
        measure::area(&plain),
        1e-9,
    );
}

/// The radius of the two crossed cylinders of [`crossed`].
const CROSSED: f64 = 5.0;

/// A block x in [−6, 5], y in [−12, 6], z in [−6, 12] that keeps, past the plane x = 0, only
/// what lies outside two cylinders of radius 5 standing on that plane: `w` about the line
/// x = 5, y = 0 along z, kept on its side y < 0, and `t` about the line x = 5, z = 0 along y,
/// kept on its side z > 0. Each touches the plane x = 0 along a line, the two lines crossing at
/// the origin, where both cylinders and the plane are tangent. The cylinders, of one radius,
/// cross square to each other in a quarter of an ellipse in the plane y = −z, a convex edge
/// from the origin to (5, −5, 5) on the block's end x = 5.
fn crossed() -> Brep {
    let a = CROSSED;
    let frame = |o: Vec3, z: Vec3| Frame::new(o, z, Vec3::X).unwrap();
    let block = extrude(
        &Profile::outline(vec![
            line((-6.0, -12.0), (a, -12.0), "side"),
            line((a, -12.0), (a, 6.0), "end"),
            line((a, 6.0), (-6.0, 6.0), "side"),
            line((-6.0, 6.0), (-6.0, -12.0), "side"),
        ]),
        &frame(Vec3::new(0.0, 0.0, -6.0), Vec3::Z),
        18.0,
        "block",
    )
    .unwrap();
    // y > −√(2ax − x²) past x = 0, drawn in x and y and carried along z.
    let w = extrude(
        &Profile::outline(vec![
            NamedSegment::arc(Vec2::new(a, 0.0), a, PI, PI, "w"),
            line((2.0 * a, 0.0), (2.0 * a, 8.0), "cut"),
            line((2.0 * a, 8.0), (0.0, 8.0), "cut"),
            line((0.0, 8.0), (0.0, 0.0), "cut"),
        ]),
        &frame(Vec3::new(0.0, 0.0, -8.0), Vec3::Z),
        22.0,
        "w",
    )
    .unwrap();
    // z < √(2ax − x²) past x = 0, drawn in x and z and carried along y.
    let t = extrude(
        &Profile::outline(vec![
            NamedSegment::arc(Vec2::new(a, 0.0), a, PI, -PI, "t"),
            line((2.0 * a, 0.0), (2.0 * a, -8.0), "cut"),
            line((2.0 * a, -8.0), (0.0, -8.0), "cut"),
            line((0.0, -8.0), (0.0, 0.0), "cut"),
        ]),
        &frame(Vec3::new(0.0, 8.0, 0.0), -Vec3::Y),
        22.0,
        "t",
    )
    .unwrap();
    difference(&difference(&block, &w).unwrap(), &t).unwrap()
}

/// The volume the round of radius `r` along [`crossed`]'s edge takes away, and the area of its
/// face.
///
/// The ball's centres run where the cylinders of radius ρ = a + r about the same axes meet: the
/// quarter ellipse c(ψ) = (a + ρ cos ψ, ρ sin ψ, −ρ sin ψ), ψ from π, r behind the origin where
/// the two faces touch, to 3π/2, on the end x = a. The ball touches `w` along
/// m₀ = (−cos ψ, −sin ψ, 0) from its centre and `t` along m₁ = (−cos ψ, 0, sin ψ), both square
/// to c′, so the round is the pipe of radius r about c, its section the arc from m₀ to m₁ in the
/// plane square to c, whose angle closes to nothing at ψ = π. With σ the length along c and κ
/// its curvature vector, the pipe's area element is r(1 − r κ·m) dφ dσ, and a point q of the
/// plane square to c sweeps (1 − κ·(q − c)) dA dσ (the tube formula; Gray, Tubes, 2nd ed.,
/// 2004). So the face's area is ∫ r(Δφ − r κ·∫m dφ) dσ, ∫m dφ over the arc being
/// sin Δφ m₀ + (1 − cos Δφ) u, u the unit in the arc's plane square to m₀ toward m₁; and the
/// volume is ∫ (S − κ·M) dσ, S the area of the section between the arc and the cylinders'
/// traces in the plane and M its first moment about c, each by Green's theorem round it.
///
/// On `w`, x = a + a cos θ and y = a sin θ, and its trace in the plane at ψ is
/// z = a sin(θ − ψ)/cos ψ − ρ sin ψ, from the contact at θ = ψ to the edge, where it meets `t`,
/// z = −a sin θ. `t`'s trace is `w`'s mirrored in the plane y = −z, (x, y, z) to (x, −z, −y),
/// which carries the pipe to itself. At ψ = 3π/2 the plane is the end x = a and the section the
/// square of side r less its quarter disc, its moment toward the curvature (√2/6)r³ with
/// |κ| = √2/ρ there.
fn crossed_round(r: f64) -> (f64, f64) {
    let a = CROSSED;
    let rho = a + r;
    let n = 200;
    // The centre, the speed of c in ψ, the unit tangent, κ, contact 0's direction, the unit
    // toward contact 1's square to it, and the arc's angle.
    let at = |p: f64| {
        let (s, c) = p.sin_cos();
        let centre = Vec3::new(a + rho * c, rho * s, -rho * s);
        let d1 = Vec3::new(-s, c, -c) * rho;
        let d2 = Vec3::new(-c, -s, s) * rho;
        let g = d1.norm();
        let tangent = d1 / g;
        let kappa = (d2 - tangent * d2.dot(tangent)) / (g * g);
        let m0 = Vec3::new(-c, -s, 0.0);
        let m1 = Vec3::new(-c, 0.0, s);
        let dphi = m0.cross(m1).norm().atan2(m0.dot(m1));
        let u = (m1 - m0 * m0.dot(m1)).unit().unwrap();
        (centre, g, tangent, kappa, m0, u, dphi)
    };
    let area = simpson(
        |p| {
            if p == PI {
                return 0.0;
            }
            let (_, g, _, kappa, m0, u, dphi) = at(p);
            let swept = m0 * dphi.sin() + u * (1.0 - dphi.cos());
            r * (dphi - r * kappa.dot(swept)) * g
        },
        PI,
        1.5 * PI,
        n,
    );
    let volume = simpson(
        |p| {
            if p == PI {
                return 0.0;
            }
            if p == 1.5 * PI {
                return rho * (1.0 - PI / 4.0) * r * r - r.powi(3) / 3.0;
            }
            let (centre, g, tangent, kappa, m0, u, dphi) = at(p);
            let (s, c) = p.sin_cos();
            let e1 = kappa.unit().unwrap();
            let e2 = tangent.cross(e1);
            // θ − ψ where `w`'s trace meets the edge, by Newton's method on
            // 2a cos ψ sin θ − a sin ψ cos θ = ρ sin ψ cos ψ.
            let mut d = 0.0f64;
            for _ in 0..50 {
                let th = p + d;
                let f = 2.0 * a * c * th.sin() - a * s * th.cos() - rho * s * c;
                let df = 2.0 * a * c * th.cos() + a * s * th.sin();
                d -= f / df;
            }
            // `w`'s trace at t in [0, 1] from its contact to the edge, and its rate in t.
            let on_w = |t: f64| {
                let th = p + t * d;
                (
                    Vec3::new(
                        a + a * th.cos(),
                        a * th.sin(),
                        a * (t * d).sin() / c - rho * s,
                    ),
                    Vec3::new(-a * th.sin(), a * th.cos(), a * (t * d).cos() / c) * d,
                )
            };
            let mirror = |v: Vec3| Vec3::new(v.x, -v.z, -v.y);
            // ½∮(X dY − Y dX) and ½∮X² dY along a piece of the section's boundary, X along κ.
            let green = |path: &dyn Fn(f64) -> (Vec3, Vec3), to: f64| -> (f64, f64) {
                let part = |moment: bool| {
                    simpson(
                        |t| {
                            let (q, dq) = path(t);
                            let (x, y) = ((q - centre).dot(e1), (q - centre).dot(e2));
                            let (dx, dy) = (dq.dot(e1), dq.dot(e2));
                            if moment {
                                0.5 * x * x * dy
                            } else {
                                0.5 * (x * dy - y * dx)
                            }
                        },
                        0.0,
                        to,
                        n,
                    )
                };
                (part(false), part(true))
            };
            let arc = |f: f64| {
                let (sf, cf) = f.sin_cos();
                (centre + (m0 * cf + u * sf) * r, (u * cf - m0 * sf) * r)
            };
            let to_t = |t: f64| {
                let (q, dq) = on_w(t);
                (mirror(q), mirror(dq))
            };
            let back_w = |t: f64| {
                let (q, dq) = on_w(1.0 - t);
                (q, -dq)
            };
            // The arc from `w`'s contact to `t`'s, `t`'s trace to the edge, and `w`'s back.
            let (sa, sm) = [green(&arc, dphi), green(&to_t, 1.0), green(&back_w, 1.0)]
                .iter()
                .fold((0.0, 0.0), |acc, x| (acc.0 + x.0, acc.1 + x.1));
            g * (sa.abs() - kappa.norm() * sm * sa.signum())
        },
        PI,
        1.5 * PI,
        n,
    );
    (volume, area)
}

#[test]
fn a_round_whose_faces_become_tangent_where_its_edge_ends_dies_out_there() {
    // The cylinders' edge runs from the block's end down to the origin, where the cylinders and
    // the plane x = 0 are all tangent: the round, r 2, narrows there to that point, its face
    // closing on it, and touches the plane only there. Each cylinder loses the strip between the
    // edge and the round's contact, r|sin θ| wide on `w` at x = a + a cos θ (the contact lies
    // ρ|sin θ| from the plane z = 0, the edge a|sin θ|): a·r each. The end loses the section
    // there, (1 − π/4)r².
    let r = 2.0;
    let a = CROSSED;
    let body = crossed();
    let (s, c) = (1.25 * PI).sin_cos();
    let (edge, d) = measure::edge_at(&body, Point3::new(a + a * c, a * s, -a * s)).unwrap();
    assert!(d < 1e-9);
    let (volume, round) = crossed_round(r);
    let area = round - 2.0 * a * r - (1.0 - PI / 4.0) * r * r;
    let b = fillet_edges(&body, &[edge], r, "round").unwrap();
    sound(&b);
    near(
        "volume taken",
        measure::volume(&body) - measure::volume(&b),
        volume,
        1e-8,
    );
    near(
        "area gained",
        measure::area(&b) - measure::area(&body),
        area,
        1e-8,
    );
    // The round's face closes on the origin, a pole of its surface, which stays a vertex of the
    // solid: its contacts end there.
    let poles: Vec<_> = b
        .edge_ids()
        .filter(|&e| b.edge(e).is_degenerate())
        .collect();
    assert_eq!(poles.len(), 1);
    assert!(b.vertex(b.edge(poles[0]).start).point.norm() < 1e-12);
    assert_eq!(b.face_count(), body.face_count() + 1);
    assert_eq!(b.name_counts().get("round.round_0").copied(), Some(1));
    // Written and read back, it is the same solid.
    let text = step::write(&b, "crossed").unwrap();
    let read = step::read_part(text.as_bytes(), "crossed").unwrap();
    sound(&read);
    near(
        "volume read",
        measure::volume(&read),
        measure::volume(&b),
        1e-9,
    );
    near("area read", measure::area(&read), measure::area(&b), 1e-9);
}
