//! A sphere, and a plane, across a torus's tube and tangent to it at a point where they cross: the
//! intersection is a figure of eight whose two lobes meet at that point and turn back where a
//! meridian of the torus is tangent to the other surface. The volumes come from level cuts.

use std::f64::consts::{FRAC_PI_2, PI};

use springrep::{
    boolean::{difference, intersection, union},
    check::check,
    math::{Frame, Vec3},
    measure,
    primitive::{block, sphere, torus},
    step,
    topo::Brep,
};

/// The area two discs of radii `a` and `b` share, their centres `d` apart.
fn discs_share(a: f64, b: f64, d: f64) -> f64 {
    if d >= a + b {
        return 0.0;
    }
    if d <= (a - b).abs() {
        return PI * a.min(b).powi(2);
    }
    let cap = |r: f64, x: f64| r * r * (x / r).clamp(-1.0, 1.0).acos() - x * (r * r - x * x).sqrt();
    let x = (d * d + a * a - b * b) / (2.0 * d);
    cap(a, x) + cap(b, d - x)
}

/// What a torus about z shares with a solid whose cut at height `z` shares the area
/// `shared(z, ρ)` with the disc of radius `ρ` about z. The torus cut there is the ring between
/// the radii `major ± √(minor² − z²)`; `z = minor·sin t` makes the integrand smooth at the ends.
fn ring_share(major: f64, minor: f64, shared: impl Fn(f64, f64) -> f64) -> f64 {
    let n = 20_000;
    let h = PI / f64::from(n);
    (0..n)
        .map(|i| {
            let (s, c) = (-FRAC_PI_2 + h * (f64::from(i) + 0.5)).sin_cos();
            let (z, w) = (minor * s, minor * c);
            (shared(z, major + w) - shared(z, major - w)) * w * h
        })
        .sum()
}

/// Every boolean of `a` and `b`, which share the volume `common`, is valid and has the volume that
/// follows from it.
fn assert_booleans(what: &str, a: &Brep, b: &Brep, common: f64) {
    let (va, vb) = (measure::volume(a), measure::volume(b));
    for (op, out, want) in [
        ("a ∩ b", intersection(a, b), common),
        ("b ∩ a", intersection(b, a), common),
        ("a ∪ b", union(a, b), va + vb - common),
        ("a ∖ b", difference(a, b), va - common),
        ("b ∖ a", difference(b, a), vb - common),
    ] {
        let out = out.unwrap_or_else(|e| panic!("{what}, {op}: {e}"));
        assert_eq!(check(&out), [], "{what}, {op}");
        let got = measure::volume(&out);
        assert!(
            (got - want).abs() <= 1e-6 * (va + vb),
            "{what}, {op}: {got} {want}"
        );
    }
}

/// Placements: the world's, and turned ones off the origin.
fn placements() -> [Frame; 3] {
    [
        Frame::WORLD,
        Frame::from_axis(Vec3::new(4.0, -2.0, -8.0), Vec3::Y).unwrap(),
        Frame::from_axis(Vec3::new(-3.1, 7.3, 0.4), Vec3::new(0.3, -0.7, 0.55)).unwrap(),
    ]
}

/// The sphere's radius is `minor + d` and its centre `d` from the tube's centre line, so it touches
/// the tube at the point of the tube's circle away from its centre. The tube is curved more along
/// that circle than the sphere and less along the torus's parallel, so they cross.
#[test]
fn a_sphere_tangent_to_a_torus_it_crosses_cuts_it_in_two_lobes() {
    for [major, minor, d] in [
        [4.0, 2.0, 1.0],
        [8.0, 4.0, 2.0],
        [3.0, 2.0, 1.0],
        [8.0, 2.0, 0.5],
        [6.0, 1.0, 0.25],
        [6.0, 2.0, 1.0],
        [60.0, 17.0, 8.0],
    ] {
        // The sphere's centre in the mid-plane, touching the inner equator, and `lift` round the
        // tube from it.
        for lift in [0.0_f64, 0.4, -1.1] {
            let (off, up) = (major + d * lift.cos(), d * lift.sin());
            let big = minor + d;
            let common = ring_share(major, minor, |z, rho| {
                let q = big * big - (z - up) * (z - up);
                discs_share(rho, q.max(0.0).sqrt(), off)
            });
            for (k, f) in placements().iter().enumerate() {
                let ring = torus(f, major, minor, "ring").unwrap();
                let centre = f.origin + f.x * off + f.z * up;
                // The sphere's pole away from the node, and on it.
                let node = f.x * -lift.cos() - f.z * lift.sin();
                let at = Frame::from_axis(centre, if k == 1 { node } else { f.z }).unwrap();
                let ball = sphere(&at, big, "ball").unwrap();
                let what = format!("{major} {minor} {d}, lift {lift}, placement {k}");
                assert_booleans(&what, &ball, &ring, common);
            }
        }
    }
}

/// A block's side tangent to the torus at its inner equator, cutting the tube in a figure of eight
/// too: the segment of a disc of radius `ρ` past the side is what the block shares with it.
#[test]
fn a_block_whose_side_is_tangent_to_a_torus_inside_cuts_it_in_two_lobes() {
    for [major, minor] in [[4.0, 2.0], [3.0, 2.0], [8.0, 2.0], [5.0, 3.0], [6.0, 1.0]] {
        let x = major - minor;
        let common = ring_share(major, minor, |_, rho: f64| {
            if rho <= x {
                return 0.0;
            }
            rho * rho * (x / rho).acos() - x * (rho * rho - x * x).sqrt()
        });
        for (k, f) in placements().iter().enumerate() {
            let ring = torus(f, major, minor, "ring").unwrap();
            let corner = f.origin + f.x * x - f.y * 20.0 - f.z * 10.0;
            let at = Frame::new(corner, f.z, f.x).unwrap();
            let bar = block(&at, Vec3::new(20.0, 40.0, 20.0), "bar").unwrap();
            assert_booleans(
                &format!("{major} {minor}, placement {k}"),
                &bar,
                &ring,
                common,
            );
        }
    }
}

#[test]
fn what_a_sphere_leaves_of_a_torus_it_is_tangent_to_goes_through_step() {
    let f = placements()[2];
    let ring = torus(&f, 8.0, 4.0, "ring").unwrap();
    let at = Frame::from_axis(f.origin + f.x * 10.0, f.z).unwrap();
    let ball = sphere(&at, 6.0, "ball").unwrap();
    for out in [difference(&ring, &ball), intersection(&ring, &ball)] {
        let out = out.unwrap();
        let text = step::write(&out, "part").unwrap();
        let back = step::read_part(text.as_bytes(), "part").unwrap();
        assert_eq!(check(&back), []);
        let (v, w) = (measure::volume(&out), measure::volume(&back));
        assert!((v - w).abs() <= 1e-6 * v, "{v} {w}");
    }
}
