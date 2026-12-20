//! Helical thread cuts: internal and external M4 grooves cut from a bored plate and a cylindrical
//! shank (#821). Expected volumes come from Cavalieri's principle and Green's theorem on the
//! clipped groove profile.

use std::f64::consts::{PI, TAU};

use springrep::{
    boolean::{difference, intersection},
    check,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::{block, cylinder},
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    sweep::{Helix, helix},
};

fn line(a: Vec2, b: Vec2, name: &str) -> NamedSegment {
    NamedSegment::new(Segment::Line { a, b }, name)
}

fn arc(p0: Vec2, p1: Vec2, center: Vec2, radius: f64, name: &str) -> NamedSegment {
    let a0 = (p0.y - center.y).atan2(p0.x - center.x);
    let a1 = (p1.y - center.y).atan2(p1.x - center.x);
    let mut sweep = (a1 - a0).rem_euclid(TAU);
    if sweep > PI {
        sweep -= TAU;
    }
    NamedSegment::new(
        Segment::Arc {
            center,
            radius,
            start: a0,
            sweep,
        },
        name,
    )
}

/// Builds the groove profile, its starting frame, its helix, its total sweep angle, and the
/// closed-form volume removed inside `0 <= z <= length` on the blank's side of `surface_r`.
fn groove(
    surface_r: f64,
    root_r: f64,
    pitch: f64,
    length: f64,
) -> (Profile, Frame, Helix, f64, f64) {
    let internal = root_r > surface_r;
    let sense = if internal { 1.0 } else { -1.0 };
    let flank = 30.0_f64.to_radians();
    let slope = flank.tan();
    let depth = (root_r - surface_r).abs();
    let half_mouth = (if internal { 0.375 } else { 0.4375 }) * pitch;
    let half_root = half_mouth - depth * slope;
    let overlap = (0.025 * pitch / (1.0 + slope)).min(surface_r * 0.1);
    let half_angle = (TAU / 4.0 + flank) * 0.5;
    let corner = (0.05 * pitch).min(half_root * 0.4).min(depth * 0.2);
    let tan_len = corner / half_angle.tan();
    let half_air = half_mouth + overlap * slope + tan_len;

    let first = -half_air - 0.1 * pitch;
    let total_angle = TAU * (length - 2.0 * first) / pitch;
    let theta0 = TAU * 0.173 + TAU * first / pitch;
    let radial = Vec3::new(theta0.cos(), theta0.sin(), 0.0);
    let frame = Frame::new(Point3::new(0.0, 0.0, first), radial.cross(Vec3::Z), radial).unwrap();

    let pt = |x: f64, z: f64| Vec2::new(surface_r + sense * x, z);
    let crest = -(corner / 30.0).min(overlap * 0.5);
    let crest_z = half_mouth - crest * slope;
    let (dx, dz) = (tan_len * flank.cos(), tan_len * flank.sin());
    let bisector = corner / half_angle.sin();
    let center = |v: Vec2, u1: Vec2, u2: Vec2| {
        let s = Vec2::new(u1.x + u2.x, u1.y + u2.y);
        let l = (s.x * s.x + s.y * s.y).sqrt();
        Vec2::new(v.x + s.x / l * bisector, v.y + s.y / l * bisector)
    };

    let mut segs = Vec::with_capacity(10);
    let add_side = |segs: &mut Vec<NamedSegment>, side: f64, rev: bool| {
        let air = pt(-overlap, side * (crest_z + tan_len));
        let cs = pt(crest, side * (crest_z + tan_len));
        let ce = pt(crest + dx, side * (crest_z - dz));
        let rs = pt(depth - dx, side * (half_root + dz));
        let re = pt(depth, side * (half_root - tan_len));
        let cc = center(
            pt(crest, side * crest_z),
            Vec2::new(0.0, side),
            Vec2::new(sense * flank.cos(), -side * flank.sin()),
        );
        let cr = center(
            pt(depth, side * half_root),
            Vec2::new(-sense * flank.cos(), side * flank.sin()),
            Vec2::new(0.0, -side),
        );
        if rev {
            segs.extend([
                arc(re, rs, cr, corner, "rr"),
                line(rs, ce, "fl"),
                arc(ce, cs, cc, corner, "cr"),
                line(cs, air, "ar"),
            ]);
        } else {
            segs.extend([
                line(air, cs, "ar"),
                arc(cs, ce, cc, corner, "cr"),
                line(ce, rs, "fl"),
                arc(rs, re, cr, corner, "rr"),
            ]);
        }
    };
    add_side(&mut segs, -1.0, false);
    segs.push(line(
        pt(depth, -(half_root - tan_len)),
        pt(depth, half_root - tan_len),
        "root",
    ));
    add_side(&mut segs, 1.0, true);
    segs.push(line(
        pt(-overlap, crest_z + tan_len),
        pt(-overlap, -(crest_z + tan_len)),
        "air",
    ));

    // Every horizontal slice z in [0, length] cuts the same groove profile rotated by 2π z / pitch,
    // so the removed volume is (length / pitch) · 2π ∫ r dr dz over the profile clipped to the
    // blank's side of r = surface_r, evaluated by Green's theorem ∮ (r² / 2) dz.
    let line_int =
        |p0: Vec2, p1: Vec2| (p1.y - p0.y) * (p0.x * p0.x + p0.x * p1.x + p1.x * p1.x) / 6.0;
    let arc_prim = |cr: f64, r: f64, a: f64| {
        let (s, c) = a.sin_cos();
        0.5 * r * (cr * cr * s + cr * r * (a + s * c) + r * r * (s - s * s * s / 3.0))
    };
    let arc_int = |c: Vec2, r: f64, p0: Vec2, p1: Vec2| {
        let a0 = (p0.y - c.y).atan2(p0.x - c.x);
        let a1 = (p1.y - c.y).atan2(p1.x - c.x);
        let mut sw = (a1 - a0).rem_euclid(TAU);
        if sw > PI {
            sw -= TAU;
        }
        arc_prim(c.x, r, a0 + sw) - arc_prim(c.x, r, a0)
    };
    let ce = pt(crest + dx, crest_z - dz);
    let rs = pt(depth - dx, half_root + dz);
    let re = pt(depth, half_root - tan_len);
    let cc = center(
        pt(crest, crest_z),
        Vec2::new(0.0, 1.0),
        Vec2::new(sense * flank.cos(), -flank.sin()),
    );
    let cr = center(
        pt(depth, half_root),
        Vec2::new(-sense * flank.cos(), flank.sin()),
        Vec2::new(0.0, -1.0),
    );
    let dz_cut = (corner * corner - (surface_r - cc.x).powi(2)).sqrt();
    let p_cut = Vec2::new(
        surface_r,
        if (cc.y - dz_cut - ce.y).abs() < (cc.y + dz_cut - ce.y).abs() {
            cc.y - dz_cut
        } else {
            cc.y + dz_cut
        },
    );
    let flip = |p: Vec2| Vec2::new(p.x, -p.y);
    let moment = (line_int(flip(re), re)
        + arc_int(cr, corner, re, rs)
        + line_int(rs, ce)
        + arc_int(cc, corner, ce, p_cut)
        + line_int(p_cut, flip(p_cut))
        + arc_int(flip(cc), corner, flip(p_cut), flip(ce))
        + line_int(flip(ce), flip(rs))
        + arc_int(flip(cr), corner, flip(rs), flip(re)))
    .abs();
    let removed = moment * TAU * (length / pitch);

    let profile = Profile {
        loops: vec![ProfileLoop { segments: segs }],
    }
    .normalized()
    .unwrap();
    let screw = Helix {
        origin: Point3::ZERO,
        axis: Vec3::Z,
        rise: pitch / TAU,
        sign: 1.0,
    };
    (profile, frame, screw, total_angle, removed)
}

fn check_cut(
    surface_r: f64,
    root_r: f64,
    pitch: f64,
    length: f64,
    want_faces: usize,
    want_edges: usize,
    want_vertices: usize,
) {
    let internal = root_r > surface_r;
    let (profile, frame, screw, total_angle, removed) = groove(surface_r, root_r, pitch, length);
    let swept = helix(&profile, &frame, &screw, total_angle, "th").unwrap();
    let limit = cylinder(&Frame::WORLD, surface_r.max(root_r) + pitch, length, "lim").unwrap();
    let clipped = intersection(&swept, &limit).unwrap();
    let (blank, blank_volume) = if internal {
        let plate = block(
            &Frame::new(Point3::new(-10.0, -10.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
            Vec3::new(20.0, 20.0, length),
            "plate",
        )
        .unwrap();
        let bore = cylinder(&Frame::WORLD, surface_r, length, "bore").unwrap();
        (
            difference(&plate, &bore).unwrap(),
            (20.0 * 20.0 - PI * surface_r * surface_r) * length,
        )
    } else {
        (
            cylinder(&Frame::WORLD, surface_r, length, "shank").unwrap(),
            PI * surface_r * surface_r * length,
        )
    };
    let out = difference(&blank, &clipped).unwrap();
    let issues = check::check(&out);
    assert!(issues.is_empty(), "{issues:?}");
    assert_eq!(out.face_count(), want_faces);
    assert_eq!(out.edge_ids().count(), want_edges);
    assert_eq!(out.vertex_ids().count(), want_vertices);
    let want_volume = blank_volume - removed;
    let got_volume = measure::volume(&out);
    assert!(
        (got_volume - want_volume).abs() <= 1e-8 * want_volume,
        "volume {got_volume} vs {want_volume}"
    );
}

#[test]
fn internal_and_external_m4_thread_cuts_keep_their_topology_and_closed_form_volumes() {
    let tan30 = 30.0_f64.to_radians().tan();
    let pitch = 0.7;
    let d_int = (0.375 * pitch - 0.20) / tan30;
    let d_ext = (0.4375 * pitch - 0.20) / tan30;
    check_cut(1.85, 1.85 + d_int, pitch, 10.0, 14, 134, 122);
    check_cut(1.80, 1.80 - d_ext, pitch, 16.0, 10, 124, 116);
}
