//! Blends of an edge both of whose faces give way at one vertex to faces tangent to them. The next
//! edge runs straight on from it but shares neither face with it, as where a bar's top and side
//! start to fall away, or to rise, at one place along it. The chain runs on over the crease between
//! the two, and past that as from any other edge, whichever of its edges is picked.
//!
//! The volume a blend takes is integrated from its own definition. The top is `z = f(x)` and the
//! side `y = g(x)`, each a run of lines and arcs, and the blend's points `p(s, l)` are those of its
//! section at `x = s` along the bar, `l` from 0 on the top to 1 on the side. By the divergence
//! theorem for `(0, 0, z)`, it takes the flux through the strip of the top between the edge and
//! the blend, less the flux through the blend: the side and the bar's ends pass none.

use std::f64::consts::FRAC_PI_2;

use springrep::{
    Result,
    blend::{chamfer_edges, fillet_edges},
    boolean::{difference, intersection},
    check::check,
    math::{Frame, Vec2, Vec3},
    measure::{edge_at, volume},
    primitive::block,
    profile::{NamedSegment, Profile},
    sweep::extrude,
    topo::{Brep, EdgeId},
};

/// A line of a length, or an arc of a radius through an angle, falling where the radius is
/// positive and rising where it is not.
#[derive(Clone, Copy)]
enum Piece {
    Line(f64),
    Arc(f64, f64),
}
use Piece::{Arc, Line};

/// Pieces end to end from the origin along x, each tangent to the one before: where each starts,
/// and how steeply it falls there.
struct Path(Vec<(Vec2, f64, Piece)>);

fn down(a: f64) -> Vec2 {
    Vec2::new(a.cos(), -a.sin())
}

fn out(a: f64) -> Vec2 {
    Vec2::new(a.sin(), a.cos())
}

fn path(pieces: &[Piece]) -> Path {
    let (mut p, mut a) = (Vec2::ZERO, 0.0);
    let mut found = Vec::new();
    for &piece in pieces.iter().chain([&Line(0.0)]) {
        found.push((p, a, piece));
        match piece {
            Line(l) => p = p + down(a) * l,
            Arc(r, turn) => {
                let centre = p - out(a) * r;
                a += turn * r.signum();
                p = centre + out(a) * r;
            }
        }
    }
    Path(found)
}

impl Path {
    /// The point `r` inside the path at `x`: its height, and how steeply the path falls at its
    /// foot.
    fn inside(&self, x: f64, r: f64) -> (f64, f64) {
        let k = self.breaks(r).iter().rposition(|&b| b <= x).unwrap_or(0);
        let (p, a, piece) = self.0[k];
        match piece {
            Line(_) => (p.y - r * a.cos() - (x - p.x + r * a.sin()) * a.tan(), a),
            Arc(big, _) => {
                let centre = p - out(a) * big;
                let a = ((x - centre.x) / (big - r)).asin();
                (centre.y + (big - r) * a.cos(), a)
            }
        }
    }

    /// Where the points `r` inside the pieces' starts are.
    fn breaks(&self, r: f64) -> Vec<f64> {
        self.0.iter().map(|(p, a, _)| p.x - r * a.sin()).collect()
    }

    fn end(&self) -> Vec2 {
        self.0[self.0.len() - 1].0
    }

    /// What lies under the path, down to `-depth`.
    fn under(&self, depth: f64) -> Profile {
        let mut segments = Vec::new();
        for &(p, a, piece) in &self.0[..self.0.len() - 1] {
            segments.push(match piece {
                Line(l) => NamedSegment::line(p, p + down(a) * l, "path"),
                Arc(r, turn) => {
                    let from = if r > 0.0 {
                        FRAC_PI_2 - a
                    } else {
                        -FRAC_PI_2 - a
                    };
                    NamedSegment::arc(p - out(a) * r, r.abs(), from, -turn * r.signum(), "path")
                }
            });
        }
        let (a, b) = (self.end(), Vec2::new(self.end().x, -depth));
        let c = Vec2::new(0.0, -depth);
        segments.push(NamedSegment::line(a, b, "far"));
        segments.push(NamedSegment::line(b, c, "under"));
        segments.push(NamedSegment::line(c, Vec2::ZERO, "near"));
        Profile::outline(segments)
    }
}

/// The bar whose top follows `f` and side `g`, or the room round it, its walls where the bar's are.
fn bar(f: &Path, g: &Path, room: bool) -> Brep {
    let top = Frame::new(Vec3::new(0.0, 9.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    let side = Frame::new(Vec3::new(0.0, 0.0, -9.0), Vec3::Z, Vec3::X).unwrap();
    let top = extrude(&f.under(6.0), &top, 18.0, "top").unwrap();
    let side = extrude(&g.under(6.0), &side, 18.0, "side").unwrap();
    let bar = intersection(&top, &side).unwrap();
    if !room {
        return bar;
    }
    let hull = Frame::new(Vec3::new(0.0, -8.0, -8.0), Vec3::Z, Vec3::X).unwrap();
    let hull = block(&hull, Vec3::new(f.end().x, 14.0, 14.0), "hull").unwrap();
    difference(&hull, &bar).unwrap()
}

/// The fillet's point: on the ball `r` from both faces, on the shorter arc between its two feet.
fn ball(f: &Path, g: &Path, r: f64, s: f64, l: f64) -> Vec3 {
    let ((z, a), (y, b)) = (f.inside(s, r), g.inside(s, r));
    let (n, m) = (
        Vec3::new(a.sin(), 0.0, a.cos()),
        Vec3::new(b.sin(), b.cos(), 0.0),
    );
    let turn = n.dot(m).acos();
    let n = (n * ((1.0 - l) * turn).sin() + m * (l * turn).sin()) * (1.0 / turn.sin());
    Vec3::new(s, y, z) + n * r
}

/// The chamfer's point: on the line between the points of the two faces that lie `d` from the
/// edge's point at `s` in the plane square to the edge there.
fn bevel(f: &Path, g: &Path, d: f64, s: f64, l: f64) -> Vec3 {
    let slope = |p: &Path, x: f64| (p.inside(x, 0.0).0, -p.inside(x, 0.0).1.tan());
    // On the face at height `p`, the other face's height falling off by `w`, by Newton's method.
    let end = |p: &Path, q: &Path| {
        let ((h, dh), (_, dw)) = (slope(p, s), slope(q, s));
        let (mut x, mut w) = (s, -d);
        for _ in 0..8 {
            let (k, dk) = slope(p, x);
            let square = x - s + w * dw + (k - h) * dh;
            let far = (x - s).powi(2) + w * w + (k - h).powi(2) - d * d;
            let (a, b) = (1.0 + dk * dh, 2.0 * (x - s) + 2.0 * (k - h) * dk);
            let det = a * 2.0 * w - b * dw;
            x -= (square * 2.0 * w - far * dw) / det;
            w -= (a * far - b * square) / det;
        }
        (x, w, slope(p, x).0)
    };
    let ((x, w, z), (u, v, y)) = (end(f, g), end(g, f));
    let on_top = Vec3::new(x, slope(g, s).0 + w, z);
    on_top * (1.0 - l) + Vec3::new(u, y, slope(f, s).0 + v) * l
}

/// The integral of `f` from `a` to `b` by Gauss's three points on each of `n` even panels, all of
/// them off the panels' ends.
fn integral(a: f64, b: f64, n: usize, f: impl Fn(f64) -> f64) -> f64 {
    let h = (b - a) / n as f64;
    let at = 0.6f64.sqrt() / 2.0;
    (0..n)
        .map(|i| {
            let m = a + h * (i as f64 + 0.5);
            h * (5.0 * f(m - at * h) + 8.0 * f(m) + 5.0 * f(m + at * h)) / 18.0
        })
        .sum()
}

/// What the blend with points `p` takes, its sections breaking at `breaks`.
fn taken(g: &Path, mut breaks: Vec<f64>, p: impl Fn(f64, f64) -> Vec3) -> f64 {
    const H: f64 = 1e-4;
    breaks.sort_by(f64::total_cmp);
    let spans = breaks.windows(2).filter(|w| w[1] - w[0] > 1e-9);
    let along = |s: f64, l: f64| (p(s + H, l) - p(s - H, l)) * (0.5 / H);
    spans
        .map(|w| {
            integral(w[0], w[1], 60, |s| {
                let top = p(s, 0.0);
                let strip = top.z * (g.inside(top.x, 0.0).0 - top.y) * along(s, 0.0).x;
                let blend = integral(0.0, 1.0, 4, |l| {
                    let across = (p(s, l + H) - p(s, l - H)) * (0.5 / H);
                    p(s, l).z * along(s, l).cross(across).z
                });
                strip - blend
            })
        })
        .sum()
}

/// Bars whose top and side both turn at x = 3, and end level again or not at all.
fn bars() -> Vec<(&'static str, Path, Path)> {
    let falls = |r: f64, turn: f64| path(&[Line(3.0), Arc(r, turn), Arc(-r, turn), Line(1.0)]);
    let rises = |r: f64, turn: f64| path(&[Line(3.0), Arc(-r, turn), Arc(r, turn), Line(1.0)]);
    // The arcs of a fall of 0.5 about 2 and of one of 0.4 about `r` end level at one place.
    let like = 2.0 * 0.5f64.sin() / 0.4f64.sin();
    vec![
        ("both fall alike", falls(2.0, 0.5), falls(2.0, 0.5)),
        ("both rise alike", rises(2.0, 0.5), rises(2.0, 0.5)),
        ("one falls and one rises", falls(2.0, 0.5), rises(2.0, 0.5)),
        // The crease ends where the first of them turns back, on an edge that shares the other.
        ("each falls its own way", falls(2.0, 0.5), falls(like, 0.4)),
        ("each its own way", falls(like, 0.4), rises(2.0, 0.5)),
    ]
}

/// An edge of `b` through a point of the chain at each of `xs`.
fn chain(b: &Brep, f: &Path, g: &Path, xs: &[f64]) -> Vec<EdgeId> {
    let at = |&x: &f64| {
        let p = Vec3::new(x, g.inside(x, 0.0).0, f.inside(x, 0.0).0);
        let (edge, off) = edge_at(b, p).unwrap();
        assert!(off < 1e-9);
        edge
    };
    xs.iter().map(at).collect()
}

type Blend = fn(&Brep, &[EdgeId], f64, &str) -> Result<Brep>;

/// `blend` of `size` along each bar and round each room, picked by the edge before the crease, by
/// the crease and by the last edge, takes or adds `want`.
fn assert_takes(blend: Blend, size: f64, want: impl Fn(&Path, &Path) -> f64) {
    for (name, f, g) in bars() {
        let want = want(&f, &g);
        for room in [false, true] {
            let b = bar(&f, &g, room);
            for edge in chain(&b, &f, &g, &[1.5, 3.5, f.end().x - 0.5]) {
                let made = blend(&b, &[edge], size, "blend").unwrap();
                assert!(check(&made).is_empty(), "{name} {size}");
                let took = (volume(&b) - volume(&made)) * if room { -1.0 } else { 1.0 };
                assert!(
                    (took - want).abs() < 1e-6,
                    "{name} {size}: {took} not {want}"
                );
            }
        }
    }
}

#[test]
fn a_fillet_runs_on_where_both_of_its_faces_give_way_at_once() {
    for r in [0.3, 0.9] {
        assert_takes(fillet_edges, r, |f, g| {
            let breaks = [f.breaks(r), g.breaks(r)].concat();
            taken(g, breaks, |s, l| ball(f, g, r, s, l))
        });
    }
}

#[test]
fn a_chamfer_runs_on_where_both_of_its_faces_give_way_at_once() {
    for d in [0.3, 0.9] {
        assert_takes(chamfer_edges, d, |f, g| {
            let breaks = [f.breaks(0.0), g.breaks(0.0)].concat();
            taken(g, breaks, |s, l| bevel(f, g, d, s, l))
        });
    }
}
