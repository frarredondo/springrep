//! A plane tangent to a solid along an edge, whose face beyond the edge comes back through the
//! plane: the contact is no crossing, and the crossing must be found beside it and through it.

use std::f64::consts::PI;

use springrep::{
    boolean::{difference, intersection},
    check,
    geom::{BSpline, Curve, NurbsSurface},
    loft::{Section, loft},
    math::{Frame, Vec2, Vec3},
    measure::volume,
    profile::{NamedSegment, Profile, Segment},
    sew::{Piece, Span, sew},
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

fn above(size: f64) -> Brep {
    let at = Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap();
    extrude(&Profile::rect(Vec2::ZERO, size, size), &at, size, "above").unwrap()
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
        let off = difference(&s, &above(20.0)).unwrap();
        let top = intersection(&s, &above(20.0)).unwrap();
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
    let top = intersection(&s, &above(20.0)).unwrap();
    assert_eq!(check::check(&top), vec![]);
    assert!(
        (volume(&top) - want).abs() < 1e-6 * want,
        "{} {want}",
        volume(&top)
    );
}

/// The island the face of [`shore`] rises out of the plane z = 0 in, `(u − c)² + (v − d)² < 1/16`.
struct Island {
    c: f64,
    d: f64,
}

const R: f64 = 0.25;

/// The solid under `z = u²·m(u, v)·(R² − (u − c)² − (v − d)²)` down to z = -400, over
/// `0 ≤ u ≤ 2` and `-3 ≤ v ≤ 3`, where `x = u + v²/10` and `y = v`, and `m` is over 0 but on
/// its left edge: `m` is given by its coefficients, `m[i][j]` of `uⁱvʲ`. The top is one
/// polynomial face, tangent to the plane z = 0 all along its left edge, the parabola u = 0, and
/// through it in the island alone.
fn shore(m: [[f64; 2]; 3], at: &Island) -> Brep {
    // The coefficients of z, of u⁰ to u⁶ and v⁰ to v³.
    let mut z = [[0.0; 4]; 7];
    let rise = [
        (0, 0, R * R - at.c * at.c - at.d * at.d),
        (1, 0, 2.0 * at.c),
        (2, 0, -1.0),
        (0, 1, 2.0 * at.d),
        (0, 2, -1.0),
    ];
    for (i, row) in m.iter().enumerate() {
        for (j, a) in row.iter().enumerate() {
            for (k, l, b) in rise {
                z[2 + i + k][j + l] += a * b;
            }
        }
    }
    // The Bernstein coefficients over [lo, hi] of each power up to the `n`th, as rows by the
    // control point: the blossom of `tᵏ` is the mean of the products of `k` of its arguments.
    let blossoms = |n: usize, lo: f64, hi: f64| -> Vec<Vec<f64>> {
        (0..=n)
            .map(|i| {
                let mut sums = vec![0.0; n + 1];
                sums[0] = 1.0;
                for r in 0..n {
                    let t = if r < i { hi } else { lo };
                    for k in (1..=r + 1).rev() {
                        sums[k] += sums[k - 1] * t;
                    }
                }
                let mut choose = 1.0;
                for (k, s) in sums.iter_mut().enumerate() {
                    *s /= choose;
                    choose *= (n - k) as f64 / (k + 1) as f64;
                }
                sums
            })
            .collect()
    };
    // The least degrees that hold them: a contact's noise follows the patch's own rounding.
    let least = |used: &dyn Fn(usize) -> bool, most: usize| (2..=most).rfind(|&k| used(k)).unwrap();
    let nu = least(&|k| z[k].iter().any(|&c| c != 0.0), 6);
    let nv = least(&|k| k == 2 || z.iter().any(|row| row[k] != 0.0), 3);
    let (us, vs) = (blossoms(nu, 0.0, 2.0), blossoms(nv, -3.0, 3.0));
    let mut net = Vec::new();
    for u in &us {
        for v in &vs {
            let height = z.iter().zip(u).flat_map(|(row, a)| {
                let terms = row.iter().zip(v);
                terms.map(move |(c, b)| c * a * b)
            });
            net.push(Vec3::new(u[1] + 0.1 * v[2], v[1], height.sum()));
        }
    }
    let knots = |n: usize| [vec![0.0; n + 1], vec![1.0; n + 1]].concat();
    let top = NurbsSurface::new(
        (nu, nv),
        (knots(nu), knots(nv)),
        (nu + 1, nv + 1),
        net,
        None,
    )
    .unwrap();
    let down = |p: Vec3| Vec3::new(p.x, p.y, -400.0);
    let line = |a: Vec3, b: Vec3| Span::line(a, b).unwrap();
    let mut pieces = Vec::new();
    let mut feet = Vec::new();
    // The sides along v, straight down from the top's: ruled.
    for (u, name) in [(0.0, "left"), (1.0, "right")] {
        let side = top.iso_curve(true, u);
        let net = side.control_points().iter().flat_map(|&p| [p, down(p)]);
        let knots = (side.knots().to_vec(), vec![0.0, 0.0, 1.0, 1.0]);
        let wall = NurbsSurface::new((nv, 1), knots, (nv + 1, 2), net.collect(), None).unwrap();
        feet.push(Curve::Nurbs(Box::new(wall.iso_curve(false, 1.0))));
        pieces.push(Piece::whole(wall, name).unwrap());
    }
    let corner = |u: f64, v: f64| top.eval(u, v);
    for (v, name) in [(0.0, "front"), (1.0, "back")] {
        let (a, b) = (corner(0.0, v), corner(1.0, v));
        let ring = vec![
            Span::new(Curve::Nurbs(Box::new(top.iso_curve(false, v))), 0.0, 1.0),
            line(b, down(b)),
            line(down(b), down(a)),
            line(down(a), a),
        ];
        pieces.push(Piece::planar(vec![ring], name).unwrap());
    }
    let ring = vec![
        line(down(corner(0.0, 0.0)), down(corner(1.0, 0.0))),
        Span::new(feet[1].clone(), 0.0, 1.0),
        line(down(corner(1.0, 1.0)), down(corner(0.0, 1.0))),
        Span::new(feet[0].clone(), 1.0, 0.0),
    ];
    pieces.push(Piece::planar(vec![ring], "floor").unwrap());
    pieces.push(Piece::whole(top, "top").unwrap());
    sew(&pieces, 0.0, "shore").unwrap()
}

// In some of these no curve fits the walk along the contact, which follows rounding. The island is
// a loop inside both faces, which no edge meets: dropped with that walk, the plane cut nothing, and
// the difference came back whole and the intersection empty, both passing `check`.
#[test]
fn a_loop_beside_a_contact_no_curve_fits_is_kept() {
    // `m` with its island: u², which touches the plane to the fourth order, and u + (3 − v)/4,
    // which comes to 0 at the contact's end.
    let fourth = [[0.0, 0.0], [0.0, 0.0], [1.0, 0.0]];
    let fading = [[0.75, -0.25], [1.0, 0.0], [0.0, 0.0]];
    let over = above(200.0);
    let mut cases = Vec::new();
    for (c, d) in [(1.5, 1.5), (1.2, -1.5), (1.5, -1.5), (1.2, 1.5), (1.4, 0.5)] {
        cases.push((fourth, Island { c, d }));
        cases.push((fading, Island { c, d }));
    }
    for (m, at) in cases {
        let s = shore(m, &at);
        assert_eq!(check::check(&s), vec![]);
        // Over the island with weight `R² − ρ²`, x turning into u at no change of area: the whole
        // weighs πR⁴/2, its second moment along u about the middle is πR⁶/12 and its fourth
        // πR⁸/32, and the odd ones are nil. They give the moments of uᵏ about 0.
        let (w0, w2, w4) = (
            PI * R.powi(4) / 2.0,
            PI * R.powi(6) / 12.0,
            PI * R.powi(8) / 32.0,
        );
        let c = at.c;
        let of_u = [
            c * c * w0 + w2,
            c.powi(3) * w0 + 3.0 * c * w2,
            c.powi(4) * w0 + 6.0 * c * c * w2 + w4,
        ];
        // u²·m, v being its middle value over the island wherever it stands alone.
        let want: f64 = (0..3).map(|i| (m[i][0] + m[i][1] * at.d) * of_u[i]).sum();
        let top = intersection(&s, &over).unwrap();
        let off = difference(&s, &over).unwrap();
        for part in [&off, &top] {
            assert_eq!(check::check(part), vec![], "{c}");
        }
        // The top face, with the island off it, and the island's floor.
        assert_eq!((top.face_count(), off.face_count()), (2, 7), "{c}");
        let got = volume(&top);
        assert!((got - want).abs() < 1e-5 * want, "{c}: {got} {want}");
        // The solid is far larger than the island, so the difference gives it less well.
        let gone = volume(&s) - volume(&off);
        assert!((gone - want).abs() < 1e-3 * want, "{c}: {gone} {want}");
    }
}
