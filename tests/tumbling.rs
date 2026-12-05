//! Sweeps of solids under a motion whose velocity changes over the body: two turns about skew
//! axes, so the body tumbles as it goes round.

use std::f64::consts::PI;

use springrep::{
    boolean::{intersection, union},
    check,
    geom::Surface,
    math::{Frame, Point3, Vec3},
    measure,
    primitive::torus,
    step,
    sweep::{Motion, solid},
    topo::Brep,
};

/// A ring of major radius 1 tumbling: turned by `rate` times the angle about the z axis through
/// (2, 0, 0), then by minus the angle about an axis through (0, h·cos λ, h·sin λ) leaning `tilt`
/// off x in the plane at `lean` λ, for the angle from `from` to `to` degrees.
struct Tumble {
    centre: Vec3,
    minor: f64,
    rate: f64,
    lean: f64,
    tilt: f64,
    h: f64,
}

/// A thin ring turning as fast about z as it tumbles about an axis a degree off square to it.
const SQUARE: Tumble = Tumble {
    centre: Vec3::new(2.02, 0.0, 1.0),
    minor: 0.08,
    rate: 1.01,
    lean: 1.0,
    tilt: 89.0,
    h: 0.0,
};

impl Tumble {
    fn motion(&self, from: f64, to: f64) -> Motion {
        let (lean, tilt, h) = (self.lean.to_radians(), self.tilt.to_radians(), self.h);
        let (from, to) = (from.to_radians(), to.to_radians());
        Motion::Then(
            Box::new(Motion::Turn {
                origin: Point3::new(2.0, 0.0, 0.0),
                axis: Vec3::Z,
                from: self.rate * from,
                to: self.rate * to,
            }),
            Box::new(Motion::Turn {
                origin: Point3::new(0.0, h * lean.cos(), h * lean.sin()),
                axis: Vec3::new(tilt.cos(), tilt.sin() * lean.cos(), tilt.sin() * lean.sin()),
                from: -from,
                to: -to,
            }),
        )
    }

    fn ring(&self) -> Brep {
        torus(
            &Frame::WORLD.translated(self.centre),
            1.0,
            self.minor,
            "ring",
        )
        .unwrap()
    }

    /// The ring's volume, 2π²·R·r².
    fn ring_volume(&self) -> f64 {
        2.0 * PI * PI * self.minor * self.minor
    }

    fn sweep(&self, from: f64, to: f64, what: &str) -> Brep {
        let b = solid(&self.ring(), &self.motion(from, to), "tumble").unwrap();
        valid(&b, what);
        b
    }

    /// The sweeps over the two halves of a whole tumble. Each ends, or starts, with the ring where
    /// the halves meet, so their boundaries there are the two sides of the ring's grazing curve,
    /// and the envelopes either side meet along it tangent to each other, as one surface.
    fn halves(&self) -> (Brep, Brep) {
        (
            self.sweep(-180.0, 0.0, "first half"),
            self.sweep(0.0, 180.0, "second half"),
        )
    }
}

fn valid(b: &Brep, what: &str) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{what}: {issues:?}");
}

// The halves of a thin ring's tumble about nearly square axes. Each ends, or starts, with the ring
// where they meet, and their envelopes continue each other there, tangent along the ring's grazing
// curve; they cross elsewhere at a shallow angle, across the seams of their parameters, and an edge
// of one pierces the other a few hundredths of a micrometre from an edge of the other's. Both hold
// the ring where they meet, so their union holds each and no more than both less the ring; and
// their union and intersection together measure what the halves do, to the fit of their faces,
// each fitted to a tenth of the tolerance.
#[test]
fn halves_of_a_ring_tumbling_about_nearly_square_axes_unite() {
    let (a, b) = SQUARE.halves();
    let u = union(&a, &b).unwrap();
    valid(&u, "union");
    let i = intersection(&a, &b).unwrap();
    valid(&i, "intersection");
    let (va, vb, vu, vi) = (
        measure::volume(&a),
        measure::volume(&b),
        measure::volume(&u),
        measure::volume(&i),
    );
    assert!(
        vu >= va.max(vb) && vu <= va + vb - SQUARE.ring_volume(),
        "{vu} {va} {vb}"
    );
    let books = (vu + vi - va - vb).abs() / (va + vb);
    assert!(books <= 1e-8, "volume off by {books}");
    let (sa, sb, su, si) = (
        measure::area(&a),
        measure::area(&b),
        measure::area(&u),
        measure::area(&i),
    );
    let books = (su + si - sa - sb).abs() / (sa + sb);
    assert!(books <= 1e-8, "area off by {books}");
}

/// A ring of major radius 1 about (3, 0, 2) turned a quarter, or `rate`, as fast about the z axis
/// through (2, 0, 0) as the frame it is seen from turns about a line through (0, h cos λ, h sin λ).
fn tumbling(minor: f64, rate: f64, lean: f64, tilt: f64) -> Tumble {
    Tumble {
        centre: Vec3::new(3.0, 0.0, 2.0),
        minor,
        rate,
        lean,
        tilt,
        h: 0.5f64.sqrt(),
    }
}

/// No spline face of `b` has two knots closer than a billionth of its domain: a span of no
/// width, where two values of one place were taken for two, makes the patch run wild just off it.
fn knots_apart(b: &Brep, what: &str) {
    for f in b.face_ids() {
        let Surface::Nurbs(n) = &b.face(f).surface else {
            continue;
        };
        let ((u0, u1), (v0, v1)) = n.domain();
        let s = &b.face(f).surface;
        for (ks, w) in [
            (s.u_breakpoints(u0, u1), u1 - u0),
            (s.v_breakpoints(v0, v1), v1 - v0),
        ] {
            let mut all = vec![if w == u1 - u0 { u0 } else { v0 }];
            all.extend(ks);
            for k in all.windows(2) {
                assert!(k[1] - k[0] > 1e-9 * w, "{what}: face {f:?} has knots {k:?}");
            }
        }
    }
}

/// Each coedge of a spline face of `b` runs within its surface's domain, along each parameter that
/// does not close round, to a billionth of it: off its domain a B-spline surface is no surface, and
/// a reader finds the edge off its face. Each is read at 4096 even steps.
fn coedges_on_their_surfaces(b: &Brep, what: &str) {
    for f in b.face_ids() {
        let s = &b.face(f).surface;
        let Surface::Nurbs(n) = s else {
            continue;
        };
        let ((u0, u1), (v0, v1)) = n.domain();
        let (eu, ev) = (1e-9 * (u1 - u0), 1e-9 * (v1 - v0));
        for &lp in &b.face(f).loops {
            for &c in &b.lp(lp).coedges {
                let (t0, t1) = b.edge(b.coedge(c).edge).range;
                let ts: Vec<f64> = (0..=4096)
                    .map(|i| t0 + (t1 - t0) * i as f64 / 4096.0)
                    .collect();
                for (t, uv) in ts.iter().zip(b.coedge_uvs(c, &ts)) {
                    let out_u = s.u_period().is_none() && (uv.x < u0 - eu || uv.x > u1 + eu);
                    let out_v = s.v_period().is_none() && (uv.y < v0 - ev || uv.y > v1 + ev);
                    assert!(
                        !out_u && !out_v,
                        "{what}: coedge {c:?} of face {f:?} at {t} is at {uv:?}, off ({u0}, {u1}) \
                         by ({v0}, {v1})"
                    );
                }
            }
        }
    }
}

/// The sweep of `t` from `from` to `to` degrees: valid, its spline faces' knots apart and its
/// coedges on their surfaces, and read back from the STEP it writes whole, with nothing rejected
/// and nothing healed or held by local tolerances, to the volume and area it has.
fn tumbles_and_reads_back(t: &Tumble, from: f64, to: f64, what: &str) {
    let b = t.sweep(from, to, what);
    knots_apart(&b, what);
    coedges_on_their_surfaces(&b, what);
    let (area, volume) = (measure::area(&b), measure::volume(&b));
    let text = step::write(&b, "tumble").unwrap();
    let back = step::read(text.as_bytes(), "back").unwrap();
    assert!(back.rejected.is_empty(), "{what}: {:?}", back.rejected);
    // Its edges lie on its faces as it wrote them, though a walk along one from its middle cannot
    // reach a swallowtail at its end, where the sheet's map drops rank: nothing is healed.
    assert!(back.healed.is_empty(), "{what}: {:?}", back.healed);
    assert!(back.tolerant.is_empty(), "{what}: {:?}", back.tolerant);
    valid(&back.brep, what);
    let off = |got: f64, want: f64| (got - want).abs() / want;
    let v = off(measure::volume(&back.brep), volume);
    assert!(v <= 1e-8, "{what}: volume read back off by {v}");
    let a = off(measure::area(&back.brep), area);
    assert!(a <= 1e-8, "{what}: area read back off by {a}");
}

// The sheets these tumbles sweep fold over themselves: each has swallowtail points, where a double
// curve along which the sheet meets itself ends on a cusp edge. The sweep keeps the faces outside
// the double curve, cut along lines of constant x and τ through each swallowtail point, so that
// the point is a corner of every face round it. There the sheet's map drops rank, and a point
// near it found by projection runs off along the map's kernel: the faces' pcurves and their
// patches' knots come from the lines exactly, and a reader takes the file's pcurves where they
// lie on their edges' curves.
#[test]
fn a_torus_tumbling_over_its_fold_reads_back_whole() {
    tumbles_and_reads_back(&tumbling(0.5, 0.25, 45.0, 0.0), -75.0, 75.0, "plain");
}

#[test]
fn a_thin_torus_tumbling_over_its_fold_reads_back_whole() {
    tumbles_and_reads_back(&tumbling(0.015, 0.25, 45.0, 0.0), -75.0, 75.0, "thin");
}

#[test]
fn a_torus_tumbling_half_a_turn_about_a_leaning_axis_reads_back_whole() {
    tumbles_and_reads_back(&tumbling(0.16, 0.375, 30.0, 20.0), -90.0, 90.0, "half");
}
