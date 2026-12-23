//! The eaves of a wheelhouse: fillets where its leaning walls meet the underside of a tilted roof
//! whose outline's corners and rims are rounded, each wall nearer the rim than its fillet is
//! wide. The ball rolls on the rim's rounds, straight along the roof's sides and tori round its
//! corners. The house and the roof are those of a public-domain bench boat, by their planes and
//! outline. Each result is held to the ball that touches its wall and the rounded roof at every
//! point, and to a volume worked by hand from the planes square to the path the ball's centre
//! runs on.
//!
//! Then the house's upright corners, where two leaning walls meet, rounded smaller than the eaves:
//! from a deck up to the roof's underside, held to the prism of the round's section cut by those
//! planes, and up between eaves crossing past the corner, held to the balls it rolls.
use std::f64::consts::{PI, TAU};

use springrep::{
    blend::{fillet, fillet_edges},
    boolean::{half_space, intersection, union},
    check,
    geom::Surface,
    math::{Frame, Vec2, Vec3},
    measure,
    mesh::{self, MeshOptions},
    primitive::block,
    profile::{NamedSegment, Profile},
    sweep::extrude,
    topo::{Brep, EdgeId, FaceId, PCurve},
};

/// A corner of an outline, and the centre of the short arc on to the next corner where there is
/// one (else a line).
type Corner = ([f64; 2], Option<[f64; 2]>);

/// The roof's outline in its plane, its corners rounded to 1.4.
#[rustfmt::skip]
const EAVES: [Corner; 8] = [
    ([-5.288448, -7.284383], Some([-3.888448, -7.284383])), ([-3.969252, -8.68205], None),
    ([16.229302, -9.849796], Some([16.310106, -8.45213])), ([17.710106, -8.45213], None),
    ([17.710106, 8.45213], Some([16.310106, 8.45213])), ([16.229302, 9.849796], None),
    ([-3.969252, 8.68205], Some([-3.888448, 7.284383])), ([-5.288448, 7.284383], None)];
/// The sines and cosines of the leans: the wheelhouse's back 1.5°, its front 4.5°, the roof 5.5°.
const S15: f64 = 0.02618;
const C15: f64 = 0.99966;
const S45: f64 = 0.07846;
const C45: f64 = 0.99692;
const S55: f64 = 0.09585;
const C55: f64 = 0.99540;
/// The wheelhouse's planes, each a·x + b·y + c·z ≤ d on the solid's side: its back, front, floor,
/// sides and top.
#[rustfmt::skip]
const HOUSE: [[f64; 4]; 6] = [
    [-C15, 0., -S15, 6.7751], [C45, 0., -S45, 10.2992], [0., 0., -1., -8.],
    [-0.05545, 0.99812, -0.02618, 7.1525], [-0.05545, -0.99812, -0.02618, 7.1525], [0., 0., 1., 38.]];

/// The arc about `center` from `from` to `to`, anticlockwise if `ccw` and else clockwise.
fn arc_to(center: Vec2, from: Vec2, to: Vec2, ccw: bool, name: &str) -> NamedSegment {
    let angle = |p: Vec2| (p.y - center.y).atan2(p.x - center.x);
    let start = angle(from);
    let mut sweep = (angle(to) - start).rem_euclid(TAU);
    if !ccw {
        sweep -= TAU;
    }
    NamedSegment::arc(center, (from - center).norm(), start, sweep, name)
}

/// The closed outline through `corners`, each joined to the next by a line or by the short arc
/// about the centre it gives, the next segment starting where the arc ends.
fn outline(corners: &[Corner]) -> Vec<NamedSegment> {
    let v2 = |[x, y]: [f64; 2]| Vec2::new(x, y);
    let n = corners.len();
    let mut from = v2(corners[0].0);
    let mut out = Vec::new();
    for k in 0..n {
        let to = v2(corners[(k + 1) % n].0);
        match corners[k].1 {
            None => out.push(NamedSegment::line(from, to, "side")),
            Some(c) => {
                let c = v2(c);
                let turn = (from - c).x * (to - c).y - (from - c).y * (to - c).x;
                out.push(arc_to(c, from, to, turn > 0., "round"));
                from = c + (to - c) * ((from - c).norm() / (to - c).norm());
                continue;
            }
        }
        from = to;
    }
    out
}

/// The common part of the half-spaces a·x + b·y + c·z ≤ d and the box |x|, |y|, |z| ≤ 60.
fn convex(planes: &[[f64; 4]]) -> Brep {
    let at = Frame::new(Vec3::new(-60., -60., -60.), Vec3::Z, Vec3::X).unwrap();
    let mut body = block(&at, Vec3::new(120., 120., 120.), "house").unwrap();
    for &[a, b, c, d] in planes {
        let n = Vec3::new(a, b, c);
        let keep = half_space(&body, n * (d / n.dot(n)), -n).unwrap();
        body = intersection(&body, &keep).unwrap();
    }
    body
}

/// The wheelhouse under its roof, a slab 3 thick leaning 5.5°: with `rims`, the roof's lower rim
/// rounded 0.4 first.
fn wheelhouse(rims: bool) -> Brep {
    wheelhouse_rimmed(rims.then_some(RIM))
}

/// The wheelhouse under its roof, its lower rim rounded `rim` first where given.
fn wheelhouse_rimmed(rim: Option<f64>) -> Brep {
    let n = Vec3::new(-S55, 0., C55);
    let plane = Frame::new(n * 35.7974, n, Vec3::new(C55, 0., S55)).unwrap();
    let roof = extrude(&Profile::outline(outline(&EAVES)), &plane, 3., "roof").unwrap();
    let roof = match rim {
        Some(r) => fillet(&roof, &RIMS, r, "rim").unwrap(),
        None => roof,
    };
    union(&convex(&HOUSE), &roof).unwrap()
}
/// The roof's lower rim: its underside against its straight sides and its rounded corners.
const RIMS: [(&str, &str); 2] = [("roof.start", "roof.side"), ("roof.start", "roof.round")];

/// The edges where the roof's underside meets a wall of the house: back, front and the two sides.
fn eave_edges(body: &Brep) -> Vec<EdgeId> {
    let under = springrep::pick::faces_named(body, "roof.start");
    let roofish = |f| {
        body.face(f)
            .names
            .iter()
            .any(|n| n.feature == "roof" || n.feature == "rim")
    };
    let mut edges = Vec::new();
    for id in body.edge_ids() {
        let uses: Vec<_> = body
            .coedge_ids()
            .filter(|&c| body.coedge(c).edge == id)
            .collect();
        let [cf, cg] = uses[..] else { continue };
        let (f, g) = (body.coedge_face(cf), body.coedge_face(cg));
        if (under.contains(&f) && !roofish(g)) || (under.contains(&g) && !roofish(f)) {
            edges.push(id);
        }
    }
    edges
}

/// The eaves' radius.
const R: f64 = 0.75;
/// The radius of the round on the roof's rim.
const RIM: f64 = 0.4;

/// The roof's frame: its underside's plane, x up the slope, z into the roof.
fn roof_frame() -> Frame {
    let n = Vec3::new(-S55, 0., C55);
    Frame::new(n * 35.7974, n, Vec3::new(C55, 0., S55)).unwrap()
}

/// The centres of the roof outline's corner arcs: the outline is the quadrilateral through them
/// grown by the arcs' radius, 1.4.
fn corners() -> [Vec2; 4] {
    [1, 3, 5, 7].map(|k| {
        let [x, y] = EAVES[(k + 7) % 8].1.expect("an arc's centre");
        Vec2::new(x, y)
    })
}

/// How far `p` lies outside the roof with its rims rounded, and which part of it is nearest: the
/// flat underside (0), or the round along side `1 + i` or about corner `5 + i` of the outline.
/// The rounded roof is every point within `RIM` of its core, the outline shrunk by `RIM` and
/// lifted `RIM` off the underside: the quadrilateral of arc centres grown by 1.4 − `RIM`.
fn off_roof(p: Vec3) -> (f64, usize) {
    let l = roof_frame().to_local(p);
    let q = corners();
    let at = Vec2::new(l.x, l.y);
    // The nearest point of the quadrilateral, if `at` lies outside it.
    let mut out: Option<(f64, usize)> = None;
    let mut inside = true;
    for i in 0..4 {
        let (a, b) = (q[i], q[(i + 1) % 4]);
        let along = (b - a) * (1.0 / (b - a).norm());
        if (at - a).cross(along) * (q[(i + 2) % 4] - a).cross(along) < 0.0 {
            inside = false;
        }
        let t = (at - a).dot(along);
        let (d, part) = if t <= 0.0 {
            ((at - a).norm(), 5 + i)
        } else if t >= (b - a).norm() {
            ((at - b).norm(), 5 + (i + 1) % 4)
        } else {
            ((at - a).cross(along).abs(), 1 + i)
        };
        if out.is_none_or(|o| d < o.0) {
            out = Some((d, part));
        }
    }
    let (flat, part) = out.expect("four sides");
    let flat = if inside {
        0.0
    } else {
        (flat - (1.4 - RIM)).max(0.0)
    };
    let below = (RIM - l.z).max(0.0);
    (below.hypot(flat) - RIM, if flat > 0.0 { part } else { 0 })
}

/// Wall `k` of the wheelhouse (0 the back, 1 the front, 3 and 4 the sides): its unit normal out
/// of the house and its distance from the origin.
fn wall(k: usize) -> (Vec3, f64) {
    let [a, b, c, d] = HOUSE[k];
    let n = Vec3::new(a, b, c);
    (n * (1.0 / n.norm()), d / n.norm())
}

/// The `n` nodes and weights of Gauss–Legendre quadrature on [−1, 1], each node by Newton steps
/// on the Legendre polynomial from the usual cosine estimate (Abramowitz and Stegun 1964, 25.4.29).
fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let mut x = (std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
            let mut dp = 1.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let k = k as f64;
                    (p0, p1) = (p1, ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k);
                }
                dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
                let step = p1 / dp;
                x -= step;
                if step.abs() <= 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// Where `kind` changes between `lo` and `hi`, whose kinds are `at_lo` and `at_hi`: every change
/// halving finds, each to within 1e-12.
fn changes<K: PartialEq>(
    kind: &impl Fn(f64) -> K,
    (lo, at_lo): (f64, K),
    (hi, at_hi): (f64, K),
    out: &mut Vec<f64>,
) {
    if at_lo == at_hi {
        return;
    }
    let mid = 0.5 * (lo + hi);
    if hi - lo <= 1e-12 {
        out.push(mid);
        return;
    }
    let at_mid = kind(mid);
    if at_mid == at_lo {
        changes(kind, (mid, at_mid), (hi, at_hi), out);
    } else if at_mid == at_hi {
        changes(kind, (lo, at_lo), (mid, at_mid), out);
    } else {
        changes(kind, (lo, at_lo), (mid, kind(mid)), out);
        changes(kind, (mid, at_mid), (hi, at_hi), out);
    }
}

/// `∫ f` over [`a`, `b`] cut wherever `kind` changes, looked for between each of `steps` even
/// steps, each piece by `rule` on `panels` panels: `f` is smooth where `kind` is constant.
fn pieced<K: PartialEq>(
    (a, b): (f64, f64),
    steps: usize,
    panels: usize,
    rule: &[(f64, f64)],
    kind: impl Fn(f64) -> K,
    f: impl Fn(f64) -> f64,
) -> f64 {
    let at = |m: usize| a + (b - a) * m as f64 / steps as f64;
    let mut cuts = vec![a];
    for m in 0..steps {
        changes(
            &kind,
            (at(m), kind(at(m))),
            (at(m + 1), kind(at(m + 1))),
            &mut cuts,
        );
    }
    cuts.push(b);
    let mut sum = 0.0;
    for w in cuts.windows(2) {
        let h = (w[1] - w[0]) / panels as f64;
        for p in 0..panels {
            let mid = w[0] + h * (p as f64 + 0.5);
            sum += rule
                .iter()
                .map(|&(x, wt)| 0.5 * h * wt * f(mid + 0.5 * h * x))
                .sum::<f64>();
        }
    }
    sum
}

/// The path the centre of the ball of `R` runs on beside wall `k`: `R` off the wall's plane and
/// `R` off the rounded roof. With `e` along the eave and `m` down the wall, the centre over `t`
/// is `o + e·t + m·λ(t)`, λ where the roof lies `R` off, found by halving.
struct Path {
    o: Vec3,
    e: Vec3,
    m: Vec3,
}

impl Path {
    fn of(k: usize) -> Path {
        let (n, d) = wall(k);
        let up = roof_frame().z;
        let e = n.cross(up).unit().unwrap();
        let m = n.cross(e);
        let m = if m.dot(up) < 0.0 { m } else { -m };
        // A point of the plane `R` off the wall.
        Path {
            o: n * (d + R),
            e,
            m,
        }
    }

    /// The centre over `t`, or none where the roof does not reach over the wall there.
    fn at(&self, t: f64) -> Option<Vec3> {
        let p = |l: f64| self.o + self.e * (t - self.o.dot(self.e)) + self.m * l;
        // From the underside's level down to well under it.
        let roof = roof_frame();
        let level = -roof.to_local(p(0.0)).z / self.m.dot(roof.z);
        let (mut lo, mut hi) = (level, level + 4.0 * R);
        if off_roof(p(lo)).0 >= R {
            return None;
        }
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if off_roof(p(mid)).0 < R {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Some(p(0.5 * (lo + hi)))
    }
}

/// What bounds a ray from the ball's centre: the ball, the wall, the roof's part `.0`, or the
/// plane of a wall the eave ends on.
#[derive(Clone, Copy, PartialEq)]
enum Bound {
    Ball,
    Wall,
    Roof(usize),
    End,
}

/// The volume the fillet adds beside wall `k`, between the planes of the walls `ends` it ends on:
/// what lies between the wall, the roof and the ball's sweep.
///
/// The ball's contacts are its centre's feet on the wall and the roof, both square to the path
/// the centre runs on, so the plane square to the path at each centre `c` holds the ball's arc
/// between them, and those planes fill the added volume once over. In the plane at `c`, with `b`
/// the unit direction to the wall and `m` the path's unit normal in its own plane (the path lies
/// in the plane `R` from the wall), the added material is the points `c + ρ(b cos θ + m sin θ)`
/// for `θ` from the wall's contact to the roof's and `ρ` from `R` out to the wall or the roof,
/// kept on the house's side of each end's plane. The path's curvature `κ` towards `m` spreads the
/// planes by `1 − κρ sin θ`, so the volume is `∫ |c′| ∫ ∫ (1 − κρ sin θ) ρ dρ dθ dt`: in `ρ` in
/// closed form, in `θ` and `t` by Gauss–Legendre quadrature on pieces cut wherever what bounds
/// the ray changes.
fn added_volume(k: usize, ends: [usize; 2], span: (f64, f64)) -> f64 {
    let rule = gauss_legendre(8);
    let path = Path::of(k);
    let (n, _) = wall(k);
    let b = -n;
    let h = 1e-4;
    // The plane square to the path at `t`: the centre, the path's normal, speed and curvature,
    // and the angle of the roof's contact.
    let plane = |t: f64| -> Option<(Vec3, Vec3, f64, f64, f64, usize)> {
        let (c0, c, c1) = (path.at(t - h)?, path.at(t)?, path.at(t + h)?);
        let (d1, d2) = ((c1 - c0) * (0.5 / h), (c1 - c * 2.0 + c0) * (1.0 / (h * h)));
        let speed = d1.norm();
        let m = b.cross(d1 * (1.0 / speed));
        let m = if m.dot(roof_frame().z) < 0.0 { -m } else { m };
        // Towards the roof: against the gradient of the distance from it.
        let g = |v: Vec3| (off_roof(c + v * 1e-6).0 - off_roof(c - v * 1e-6).0) / 2e-6;
        let to_roof = -Vec3::new(g(Vec3::X), g(Vec3::Y), g(Vec3::Z));
        let last = to_roof.dot(m).atan2(to_roof.dot(b));
        Some((
            c,
            m,
            speed,
            d2.dot(m) / (speed * speed),
            last,
            off_roof(c).1,
        ))
    };
    let ray = |c: Vec3, m: Vec3, theta: f64| -> ((f64, Bound), (f64, Bound)) {
        let d = b * theta.cos() + m * theta.sin();
        let mut far = (R / theta.cos().max(1e-300), Bound::Wall);
        // The roof, where the ray reaches it before the wall.
        let off = |rho: f64| off_roof(c + d * rho);
        if off(far.0).0 < 0.0 {
            let (mut lo, mut hi) = (R, far.0);
            for _ in 0..48 {
                let mid = 0.5 * (lo + hi);
                if off(mid).0 > 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            far = (0.5 * (lo + hi), Bound::Roof(off(hi).1));
        }
        let mut near = (R, Bound::Ball);
        for e in ends {
            let (ne, de) = wall(e);
            // Kept where ne·p ≤ de.
            let (rate, at) = (ne.dot(d), de - ne.dot(c));
            if rate.abs() < 1e-300 {
                if at < 0.0 {
                    far = (0.0, Bound::End);
                }
            } else if rate > 0.0 {
                if at / rate < far.0 {
                    far = (at / rate, Bound::End);
                }
            } else if at / rate > near.0 {
                near = (at / rate, Bound::End);
            }
        }
        (near, far)
    };
    const STEPS: usize = 48;
    let slice = |t: f64| -> f64 {
        let Some((c, m, speed, curvature, last, _)) = plane(t) else {
            return 0.0;
        };
        let across = |theta: f64| {
            let ((lo, _), (hi, _)) = ray(c, m, theta);
            if hi <= lo {
                return 0.0;
            }
            let part = |rho: f64| rho * rho / 2.0 - curvature * theta.sin() * rho.powi(3) / 3.0;
            part(hi) - part(lo)
        };
        let kind = |theta: f64| {
            let (near, far) = ray(c, m, theta);
            (near.1, far.1, far.0 > near.0)
        };
        speed * pieced((0.0, last), STEPS, 2, &rule, kind, across)
    };
    let bounds = |t: f64| {
        let Some((c, m, .., last, part)) = plane(t) else {
            return (Vec::new(), 0);
        };
        let mut all: Vec<_> = (0..=STEPS)
            .map(|i| {
                let (near, far) = ray(c, m, last * i as f64 / STEPS as f64);
                (near.1, far.1, far.0 > near.0)
            })
            .collect();
        all.dedup();
        (all, part)
    };
    pieced(span, 60, 6, &rule, bounds, slice)
}

/// The path of the ball's centre beside wall `k`, tabulated on even steps `h` from `t0` with its
/// derivative and the angle of the roof's contact from the wall's in the plane square to it, and
/// read between steps off the cubic Hermite interpolant (de Boor, A Practical Guide to Splines,
/// 1978, chapter IV), the angle linearly: where the roof does not reach, none.
struct Tabled {
    /// The wall's unit outward normal and distance from the origin, and the path's direction.
    wall: (Vec3, f64),
    e: Vec3,
    t0: f64,
    h: f64,
    at: Vec<Option<(Vec3, Vec3, f64)>>,
}

impl Tabled {
    fn of(k: usize, (lo, hi): (f64, f64), h: f64) -> Tabled {
        let path = Path::of(k);
        let (n, _) = wall(k);
        let step = 1e-5;
        let count = ((hi - lo) / h).ceil() as usize + 1;
        let at = (0..count)
            .map(|i| {
                let t = lo + h * i as f64;
                let (a, c, b) = (path.at(t - step)?, path.at(t)?, path.at(t + step)?);
                let d = (b - a) * (0.5 / step);
                let m = (-n).cross(d.unit().unwrap());
                let m = if m.dot(roof_frame().z) < 0.0 { -m } else { m };
                let g = |v: Vec3| (off_roof(c + v * 1e-6).0 - off_roof(c - v * 1e-6).0) / 2e-6;
                let to_roof = -Vec3::new(g(Vec3::X), g(Vec3::Y), g(Vec3::Z));
                Some((c, d, to_roof.dot(m).atan2(to_roof.dot(-n))))
            })
            .collect();
        Tabled {
            wall: wall(k),
            e: path.e,
            t0: lo,
            h,
            at,
        }
    }

    /// The point, first and second derivatives and the roof's contact's angle at `t`.
    fn eval(&self, t: f64) -> Option<(Vec3, Vec3, Vec3, f64)> {
        let x = (t - self.t0) / self.h;
        let i = x.floor();
        if i < 0.0 || i as usize + 1 >= self.at.len() {
            return None;
        }
        let i = i as usize;
        let ((p0, d0, l0), (p1, d1, l1)) = (self.at[i]?, self.at[i + 1]?);
        let (s, h) = (x - i as f64, self.h);
        let (s2, s3) = (s * s, s * s * s);
        let p = p0 * (2.0 * s3 - 3.0 * s2 + 1.0)
            + d0 * (h * (s3 - 2.0 * s2 + s))
            + p1 * (-2.0 * s3 + 3.0 * s2)
            + d1 * (h * (s3 - s2));
        let d = (p0 * (6.0 * s2 - 6.0 * s) + p1 * (-6.0 * s2 + 6.0 * s)) * (1.0 / h)
            + d0 * (3.0 * s2 - 4.0 * s + 1.0)
            + d1 * (3.0 * s2 - 2.0 * s);
        let dd = (p0 * (12.0 * s - 6.0) + p1 * (-12.0 * s + 6.0)) * (1.0 / (h * h))
            + (d0 * (6.0 * s - 4.0) + d1 * (6.0 * s - 2.0)) * (1.0 / h);
        Some((p, d, dd, l0 + (l1 - l0) * s))
    }

    /// Whether `p`, a point under the roof, lies in the fillet beside the wall, run on past the
    /// walls it ends on: past the wall, and in the plane square to the path through it, out past
    /// the ball and between the directions of its contacts with the wall and the roof.
    fn holds(&self, p: Vec3) -> bool {
        let (n, d) = self.wall;
        if p.dot(n) <= d {
            return false;
        }
        // The foot on the path, by Newton steps on (p − c)·c′ from the point's place along it.
        let mut t = p.dot(self.e);
        for _ in 0..6 {
            let Some((c, d1, d2, _)) = self.eval(t) else {
                return false;
            };
            t -= (p - c).dot(d1) / ((p - c).dot(d2) - d1.dot(d1));
        }
        let Some((c, d1, _, last)) = self.eval(t) else {
            return false;
        };
        let r = p - c;
        if r.norm() < R {
            return false;
        }
        let b = -n;
        let m = b.cross(d1.unit().unwrap());
        let m = if m.dot(roof_frame().z) < 0.0 { -m } else { m };
        let theta = r.dot(m).atan2(r.dot(b));
        (0.0..=last).contains(&theta)
    }
}

/// The corner of the house where walls `a` and `b` meet the roof's underside.
fn house_corner(a: usize, b: usize) -> Vec3 {
    let roof = roof_frame();
    let rows = [wall(a), wall(b), (roof.z, roof.z.dot(roof.origin))];
    let det = |m: [Vec3; 3]| m[0].dot(m[1].cross(m[2]));
    let cols = [
        Vec3::new(rows[0].0.x, rows[1].0.x, rows[2].0.x),
        Vec3::new(rows[0].0.y, rows[1].0.y, rows[2].0.y),
        Vec3::new(rows[0].0.z, rows[1].0.z, rows[2].0.z),
    ];
    let rhs = Vec3::new(rows[0].1, rows[1].1, rows[2].1);
    let whole = det(cols);
    Vec3::new(
        det([rhs, cols[1], cols[2]]) / whole,
        det([cols[0], rhs, cols[2]]) / whole,
        det([cols[0], cols[1], rhs]) / whole,
    )
}

/// The volume the fillets beside walls `a` and `b` share past the corner between them, where
/// each runs on past the other's wall: [`added_volume`]'s integral over the sections of `a`'s
/// fillet about the corner, each ray kept where it lies in `b`'s ([`Tabled::holds`]), cut where
/// that changes.
fn corner_volume(a: usize, b: usize) -> f64 {
    let rule = gauss_legendre(8);
    let corner = house_corner(a, b);
    let path = Path::of(a);
    let (pb, ea) = (Path::of(b), path.e);
    let around = |e: Vec3| (corner.dot(e) - 4.0 * R, corner.dot(e) + 4.0 * R);
    let other = Tabled::of(b, around(pb.e), 1e-3);
    // The sections of `a`'s fillet past `b`'s wall: from a little short of the corner to well
    // past `b`'s fillet's reach.
    let past = wall(b).0.dot(ea).signum();
    let (t0, t1) = (
        corner.dot(ea) - past * 0.25 * R,
        corner.dot(ea) + past * 2.5 * R,
    );
    let span = (t0.min(t1), t0.max(t1));
    let (n, _) = wall(a);
    let wall_dir = -n;
    let h = 1e-4;
    let plane = |t: f64| -> Option<(Vec3, Vec3, f64, f64, f64)> {
        let (c0, c, c1) = (path.at(t - h)?, path.at(t)?, path.at(t + h)?);
        let (d1, d2) = ((c1 - c0) * (0.5 / h), (c1 - c * 2.0 + c0) * (1.0 / (h * h)));
        let speed = d1.norm();
        let m = wall_dir.cross(d1 * (1.0 / speed));
        let m = if m.dot(roof_frame().z) < 0.0 { -m } else { m };
        let g = |v: Vec3| (off_roof(c + v * 1e-6).0 - off_roof(c - v * 1e-6).0) / 2e-6;
        let to_roof = -Vec3::new(g(Vec3::X), g(Vec3::Y), g(Vec3::Z));
        let last = to_roof.dot(m).atan2(to_roof.dot(wall_dir));
        Some((c, m, speed, d2.dot(m) / (speed * speed), last))
    };
    // Along a ray from the centre, out past the ball to the wall or the roof, the stretches that
    // lie in the other fillet.
    const SAMPLES: usize = 8;
    let kept = |c: Vec3, m: Vec3, theta: f64| -> Vec<(f64, f64)> {
        let d = wall_dir * theta.cos() + m * theta.sin();
        let mut far = R / theta.cos().max(1e-300);
        let off = |rho: f64| off_roof(c + d * rho).0;
        if off(far) < 0.0 {
            let (mut lo, mut hi) = (R, far);
            for _ in 0..48 {
                let mid = 0.5 * (lo + hi);
                if off(mid) > 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            far = 0.5 * (lo + hi);
        }
        if far <= R {
            return Vec::new();
        }
        let inside = |rho: f64| other.holds(c + d * rho);
        let at = |i: usize| R + (far - R) * i as f64 / SAMPLES as f64;
        let mut cuts = vec![R];
        for i in 0..SAMPLES {
            changes(
                &inside,
                (at(i), inside(at(i))),
                (at(i + 1), inside(at(i + 1))),
                &mut cuts,
            );
        }
        cuts.push(far);
        cuts.windows(2)
            .filter(|w| inside(0.5 * (w[0] + w[1])))
            .map(|w| (w[0], w[1]))
            .collect()
    };
    const STEPS: usize = 8;
    let slice = |t: f64| -> f64 {
        let Some((c, m, speed, curvature, last)) = plane(t) else {
            return 0.0;
        };
        let across = |theta: f64| {
            let part = |rho: f64| rho * rho / 2.0 - curvature * theta.sin() * rho.powi(3) / 3.0;
            kept(c, m, theta)
                .into_iter()
                .map(|(lo, hi)| part(hi) - part(lo))
                .sum::<f64>()
        };
        let kind = |theta: f64| kept(c, m, theta).len();
        speed * pieced((0.0, last), STEPS, 2, &rule, kind, across)
    };
    let kinds = |t: f64| {
        let Some((c, m, .., last)) = plane(t) else {
            return Vec::new();
        };
        let mut all: Vec<usize> = (0..=STEPS)
            .map(|i| kept(c, m, last * i as f64 / STEPS as f64).len())
            .collect();
        all.dedup();
        all
    };
    pieced(span, 8, 3, &rule, kinds, slice)
}

fn watertight(b: &Brep) -> bool {
    let opt = MeshOptions::new(0.01, 0.2);
    let mesh = mesh::tessellate(b, &opt).expect("the result meshes");
    let solid = b.solid_ids().next().expect("one solid");
    mesh::report(b, &mesh, solid).watertight()
}

/// Every point of each face of `feature` lies on a ball of radius `R` that touches wall `k` and
/// the rounded roof: `R` along the face's normal from the point, a centre `R` off both.
fn assert_ball_touches(b: &Brep, feature: &str, k: usize) {
    let (n, d) = wall(k);
    let mut faces = 0;
    for f in b.face_ids() {
        if !b.face(f).names.iter().any(|name| name.feature == feature) {
            continue;
        }
        faces += 1;
        let s = &b.face(f).surface;
        let Surface::Nurbs(fitted) = s else {
            panic!("a rolled fillet is a NURBS surface");
        };
        let ((u0, u1), (v0, v1)) = fitted.domain();
        for i in 0..=64 {
            for j in 0..=8 {
                let (u, v) = (
                    u0 + (u1 - u0) * i as f64 / 64.0,
                    v0 + (v1 - v0) * j as f64 / 8.0,
                );
                let (p, nrm) = (s.eval(u, v), s.normal(u, v));
                let c = [p + nrm * R, p - nrm * R]
                    .into_iter()
                    .max_by(|x, y| x.dot(n).total_cmp(&y.dot(n)))
                    .unwrap();
                assert!((c.dot(n) - d - R).abs() < 1e-6, "{p:?}");
                assert!((off_roof(c).0 - R).abs() < 1e-6, "{p:?}");
            }
        }
    }
    assert!(faces > 0);
}

/// The wheelhouse's four eaves as [`eave_edges`] finds them: each one's wall, and the walls it
/// ends on.
const EAVE_WALLS: [(usize, [usize; 2]); 4] = [(0, [3, 4]), (1, [3, 4]), (3, [0, 1]), (4, [0, 1])];

/// The stretch of wall `k`'s eave `edge`, along its path, with the ball's reach past each end.
fn span_of(body: &Brep, edge: EdgeId, k: usize) -> (f64, f64) {
    let x = body.edge(edge);
    let e = Path::of(k).e;
    let (a, b) = (
        body.vertex(x.start).point.dot(e),
        body.vertex(x.end).point.dot(e),
    );
    (a.min(b) - 2.0 * R, a.max(b) + 2.0 * R)
}

#[test]
fn an_eave_under_a_roof_whose_rim_turns_its_corners_rolls_from_one_round_onto_the_next() {
    // Each wall of the wheelhouse stands 0.6 or less from the rim's round, and its eave's
    // fillet would touch the flat 0.63 to 0.8 from it: the ball rolls on the round all along.
    // Towards each end of the wall the roof's outline turns its corner, and the rim's round
    // with it, a torus there: the contact passes from the straight round onto the torus over
    // the edge between them, the flat's corner under the strip.
    let body = wheelhouse(true);
    let edges = eave_edges(&body);
    assert_eq!(edges.len(), 4);
    for (i, (k, ends)) in EAVE_WALLS.into_iter().enumerate() {
        let b = fillet_edges(&body, &[edges[i]], R, "eave").unwrap();
        assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
        assert!(watertight(&b));
        assert_ball_touches(&b, "eave", k);
        let added = measure::volume(&b) - measure::volume(&body);
        let expected = added_volume(k, ends, span_of(&body, edges[i], k));
        assert!(
            (added - expected).abs() < 2e-6,
            "eave {i}: {added} {expected}"
        );
    }
}

/// How far over the roof's underside the fillets' material stands at the point (`u`, `v`) of it,
/// in the roof's frame, where every wall's eave is filleted on a roof whose rims are sharp: the
/// length of the line down from the point that the fillets fill.
///
/// The material is what lies under the underside, within the roof's outline and outside the
/// house, in the section of every wall it lies past: between that wall, the underside and the
/// ball of `R` against both, so past one wall in its fillet and past two in what both fillets
/// share, the corner they cross in. Down the line each of those bounds is crossed where a
/// linear or a quadratic form of the depth vanishes, and the material is the stretches between
/// crossings whose middles are in it.
fn depth_filled(u: f64, v: f64, made: [bool; 4]) -> (f64, Vec<bool>) {
    let roof = roof_frame();
    // Within the outline: the quadrilateral of arc centres grown by 1.4.
    // At the core's level a point lies off the rounded roof by what it lies outside the core,
    // less `RIM`: outside the outline where that is positive.
    let outside = off_roof(roof.to_world(Vec3::new(u, v, RIM))).0 > 0.0;
    if outside {
        return (0.0, Vec::new());
    }
    // Each wall in the roof's frame, with its ball's axis: a point of it and its direction.
    let walls: Vec<(Vec3, f64, Vec3, Vec3)> = [0, 1, 3, 4]
        .into_iter()
        .map(|k| {
            let (n, d) = wall(k);
            let n_local = Vec3::new(n.dot(roof.x), n.dot(roof.y), n.dot(roof.z));
            let d_local = d - n.dot(roof.origin);
            let along = n_local.cross(Vec3::Z).unit().unwrap();
            // R past the wall and R under the underside.
            let across = Vec3::new(n_local.x, n_local.y, 0.0);
            let foot = across * ((d_local + R + n_local.z * R) / across.dot(across));
            (n_local, d_local, foot - Vec3::Z * R, along)
        })
        .collect();
    let at = |z: f64| Vec3::new(u, v, z);
    let inside = |z: f64| -> bool {
        let p = at(z);
        let mut past_any = false;
        for (i, &(n, d, c0, along)) in walls.iter().enumerate() {
            if n.dot(p) - d <= 0.0 {
                continue;
            }
            if !made[i] {
                return false;
            }
            past_any = true;
            let r = p - c0 - along * (p - c0).dot(along);
            // r = a·(−n) + b·z, both square to the axis.
            let (e, f) = (-n, Vec3::Z);
            let (ee, ef, ff) = (e.dot(e), e.dot(f), f.dot(f));
            let (re, rf) = (r.dot(e), r.dot(f));
            let det = ee * ff - ef * ef;
            let (a, b) = ((re * ff - rf * ef) / det, (rf * ee - re * ef) / det);
            if !(r.norm() >= R && a >= 0.0 && b >= 0.0) {
                return false;
            }
        }
        past_any
    };
    // The depths at which a bound is crossed.
    let mut cuts = vec![-2.0 * R, 0.0];
    for &(n, d, c0, along) in &walls {
        let p0 = at(0.0);
        if n.z.abs() > 1e-300 {
            cuts.push(-(n.dot(p0) - d) / n.z);
        }
        let r0 = p0 - c0 - along * (p0 - c0).dot(along);
        // |r0 + z·ẑ| = R, ẑ square to the axis.
        let (half, rest) = (r0.z, r0.dot(r0) - R * R);
        if half * half >= rest {
            let root = (half * half - rest).sqrt();
            cuts.extend([-half - root, -half + root]);
        }
        // The sides of the wedge between the ball's contacts.
        let (e, f) = (-n, Vec3::Z);
        let (ee, ef, ff) = (e.dot(e), e.dot(f), f.dot(f));
        let (re, rf) = (r0.dot(e), r0.dot(f));
        // With r·e = re + z·ef and r·f = rf + z·ff, the side b = 0 is where
        // (rf + z·ff)·ee − (re + z·ef)·ef vanishes; the side a = 0 runs straight down.
        if (ef * ef - ff * ee).abs() > 1e-300 {
            cuts.push(-(rf * ee - re * ef) / (ff * ee - ef * ef));
        }
    }
    cuts.retain(|z| (-2.0 * R..=0.0).contains(z));
    cuts.sort_by(f64::total_cmp);
    let mut filled = 0.0;
    let mut kinds = Vec::with_capacity(cuts.len());
    for w in cuts.windows(2) {
        let is_in = w[1] > w[0] && inside(0.5 * (w[0] + w[1]));
        kinds.push(is_in);
        if is_in {
            filled += w[1] - w[0];
        }
    }
    (filled, kinds)
}

/// The volume the four eaves' fillets add under a roof whose rims are sharp: [`depth_filled`]
/// over the underside, by Gauss–Legendre quadrature on pieces cut wherever the stretches filled
/// down a line change.
fn eaves_volume(made: [bool; 4]) -> f64 {
    let rule = gauss_legendre(8);
    const STEPS: usize = 220;
    let (lo, hi) = (-11.0, 11.0);
    let strip = |u: f64| -> f64 {
        pieced(
            (lo, hi),
            STEPS,
            4,
            &rule,
            |v| depth_filled(u, v, made).1,
            |v| depth_filled(u, v, made).0,
        )
    };
    let cuts_across = |u: f64| {
        let mut all: Vec<Vec<bool>> = (0..=STEPS)
            .map(|i| depth_filled(u, lo + (hi - lo) * i as f64 / STEPS as f64, made).1)
            .collect();
        all.dedup();
        all
    };
    pieced((-6.0, 19.0), 250, 3, &rule, cuts_across, strip)
}

#[test]
fn eaves_cross_past_a_house_corner_that_stands_near_the_roof_s_rounded_corner() {
    // On the roof with its rims still sharp every eave fits on the flat, and at each corner of
    // the house two of them cross past the sharp edge between their walls. The house's corner
    // stands 0.85 inside the roof's rounded corner and the fillets are 0.8 wide along both
    // walls, so what the two share past the corner reaches beyond the roof's outline: the
    // roof's side bounds the body there, and trims the corner as it would a fillet's own strip.
    let body = wheelhouse(false);
    let edges = eave_edges(&body);
    let b = fillet_edges(&body, &edges, R, "eave").unwrap();
    assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
    assert!(watertight(&b));
    let roof = roof_frame();
    let mut walls: Vec<usize> = Vec::new();
    for f in b.face_ids() {
        if !b.face(f).names.iter().any(|name| name.feature == "eave") {
            continue;
        }
        // Each round an exact cylinder of the radius, its axis that far from a wall and from
        // the underside.
        let Surface::Cylinder(c) = &b.face(f).surface else {
            panic!("a cylinder");
        };
        assert!((c.radius - R).abs() < 1e-9);
        assert!((roof.to_local(c.frame.origin).z + R).abs() < 1e-9);
        assert!(c.frame.z.dot(roof.z).abs() < 1e-9);
        let k = [0, 1, 3, 4]
            .into_iter()
            .find(|&k| {
                let (n, d) = wall(k);
                (c.frame.origin.dot(n) - d - R).abs() < 1e-9 && c.frame.z.dot(n).abs() < 1e-9
            })
            .expect("a round along a wall");
        walls.push(k);
    }
    walls.sort();
    assert_eq!(walls, [0, 1, 3, 4]);
    let added = measure::volume(&b) - measure::volume(&body);
    let expected = eaves_volume([true; 4]);
    assert!((added - expected).abs() < 5e-6, "{added} {expected}");
}

#[test]
fn a_rim_rolled_on_one_eave_is_refused_where_its_contact_would_jump_off_the_eave_s_end() {
    // With the rims still sharp, one eave fits on the flat and is swept as its exact cylinder,
    // ending square on the planes of the walls either side. The rim's round asked for after it
    // runs on over the eave's round, where the flat between the two is narrower than the rim's
    // strip, but the eave's round stops at its flat ends: there the rim's ball would leave the
    // round over a sharp edge and land back on the flat, its contact jumping from the one to
    // the other, as no rolling ball's does. The refusal says so.
    let body = wheelhouse(false);
    let edges = eave_edges(&body);
    let b = fillet_edges(&body, &[edges[0]], R, "eave").unwrap();
    let why = fillet(&b, &RIMS, RIM, "rim").unwrap_err().to_string();
    assert!(why.contains("contact would jump"), "{why}");
}

#[test]
fn eaves_that_roll_onto_the_rim_cross_past_the_house_s_sharp_corners() {
    // With the rims rounded first every eave rolls onto the rim's rounds, and no one section
    // sweeps any of them: the rounds turn the roof's corners beside each wall's ends. All four
    // asked for at once meet at the house's sharp corners, which no ball rolls round. Each eave
    // is rolled alone, run on past the walls it ends on, and at each corner the two cross: the
    // corner is what lies in both fillets past both walls.
    let body = wheelhouse(true);
    let edges = eave_edges(&body);
    let b = fillet_edges(&body, &edges, R, "eave").unwrap();
    assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
    assert!(watertight(&b));
    // Every point of every round lies on a ball against one of the walls and the rounded roof,
    // past the corners as along the walls.
    let mut walls: Vec<usize> = Vec::new();
    for f in b.face_ids() {
        if !b.face(f).names.iter().any(|name| name.feature == "eave") {
            continue;
        }
        let s = &b.face(f).surface;
        let Surface::Nurbs(fitted) = s else {
            panic!("a rolled fillet is a NURBS surface");
        };
        let ((u0, u1), (v0, v1)) = fitted.domain();
        let centre = |u: f64, v: f64, k: usize| {
            let (p, nrm) = (s.eval(u, v), s.normal(u, v));
            let (n, _) = wall(k);
            [p + nrm * R, p - nrm * R]
                .into_iter()
                .max_by(|x, y| x.dot(n).total_cmp(&y.dot(n)))
                .unwrap()
        };
        let mid = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
        let k = [0, 1, 3, 4]
            .into_iter()
            .find(|&k| {
                let (n, d) = wall(k);
                (centre(mid.0, mid.1, k).dot(n) - d - R).abs() < 1e-6
            })
            .expect("a round beside a wall");
        walls.push(k);
        let (n, d) = wall(k);
        for i in 0..=64 {
            for j in 0..=8 {
                let (u, v) = (
                    u0 + (u1 - u0) * i as f64 / 64.0,
                    v0 + (v1 - v0) * j as f64 / 8.0,
                );
                let c = centre(u, v, k);
                assert!((c.dot(n) - d - R).abs() < 1e-6, "{c:?}");
                assert!((off_roof(c).0 - R).abs() < 1e-6, "{c:?}");
            }
        }
    }
    walls.sort();
    walls.dedup();
    assert_eq!(walls, [0, 1, 3, 4]);
    // The rounds meet the rim's rounds with no strip of the underside left between them, as
    // the walls stand nearer the rim than the eaves are wide.
    assert!(springrep::pick::faces_named(&b, "roof.start").is_empty());
    let added = measure::volume(&b) - measure::volume(&body);
    let pieces: f64 = EAVE_WALLS
        .into_iter()
        .enumerate()
        .map(|(i, (k, ends))| added_volume(k, ends, span_of(&body, edges[i], k)))
        .sum();
    let corners: f64 = [(0, 3), (0, 4), (1, 3), (1, 4)]
        .into_iter()
        .map(|(a, b)| corner_volume(a, b))
        .sum();
    assert!(
        (added - pieces - corners).abs() < 1e-6,
        "{added} {pieces} {corners}"
    );
}

#[test]
fn a_rim_rolled_after_all_four_eaves_is_refused_where_their_crease_runs_out_through_the_rim() {
    // With the rims still sharp all four eaves are filleted at once, and at each corner of the
    // house the two cross past the wall between them in a crease. The house's corner stands
    // nearer the roof's rounded corner than the point where the two eaves' contacts with the
    // underside would cross, so the crease runs out through the roof's side, nearly level with
    // the underside: the rim's chain turns there, between two rounds, and its ball would have to
    // pass over the crease. A creased crossing of the rim's runs there meets at a glancing
    // angle; the corner needs a patch tangent to the rounds, and the refusal says so.
    let body = wheelhouse(false);
    let edges = eave_edges(&body);
    let b = fillet_edges(&body, &edges, R, "eave").unwrap();
    let why = fillet(&b, &RIMS, RIM, "rim").unwrap_err().to_string();
    assert!(why.contains("cross in a crease"), "{why}");
    assert!(why.contains("a patch tangent to the rounds"), "{why}");
}

/// The deck's top, z = `DECK`.
const DECK: f64 = 8.5;
/// The radius of the rounds on the house's upright corners.
const CORNER: f64 = 0.5;

/// The house standing on a deck, a plate up to `DECK` round its foot, under its roof: with
/// `rims`, the roof's lower rim rounded first.
fn on_deck(rims: bool) -> Brep {
    on_deck_rimmed(rims.then_some(RIM))
}

/// [`on_deck`] with the roof's lower rim rounded `rim` first where given.
fn on_deck_rimmed(rim: Option<f64>) -> Brep {
    let at = Frame::new(Vec3::new(-20., -15., 0.), Vec3::Z, Vec3::X).unwrap();
    let deck = block(&at, Vec3::new(45., 30., DECK), "deck").unwrap();
    union(&deck, &wheelhouse_rimmed(rim)).unwrap()
}

/// The house's upright corners as edges of `body`: each edge between faces on the planes of the
/// back or the front wall and of a side wall, with those two walls.
fn corner_edges(body: &Brep) -> Vec<(EdgeId, usize, usize)> {
    let on = |f, k: usize| {
        let Surface::Plane(p) = &body.face(f).surface else {
            return false;
        };
        let (n, d) = wall(k);
        p.frame.z.cross(n).norm() < 1e-12 && (p.frame.origin.dot(n) - d).abs() < 1e-9
    };
    let mut out = Vec::new();
    for id in body.edge_ids() {
        let uses: Vec<_> = body
            .coedge_ids()
            .filter(|&c| body.coedge(c).edge == id)
            .map(|c| body.coedge_face(c))
            .collect();
        let [f, g] = uses[..] else { continue };
        for (a, b) in [(0, 3), (0, 4), (1, 3), (1, 4)] {
            if (on(f, a) && on(g, b)) || (on(f, b) && on(g, a)) {
                out.push((id, a, b));
            }
        }
    }
    out
}

/// The round of `CORNER` on the upright corner where walls `a` and `b` meet, from the deck up to
/// the roof's underside: a prism along the corner, cut by those two planes.
///
/// With the walls' outward normals at an angle β, the material between them takes in α = π − β.
/// Square to the corner the round takes off the kite between its tangents, r²·cot(α/2), less the
/// ball's sector of half-angle φ = β/2, r²·φ; its strip on each wall is r·cot(α/2) wide, and its
/// face is the arc of 2rφ. As the length between two planes along the corner is affine across the
/// section, a prism cut by them holds its section's area times the length through the section's
/// centroid, and a strip or the arc on its side its width times the length through its own
/// centroid. Each end plane gains the section over the cosine of its slant to the corner.
///
/// Returns the volume the round takes off and the area it adds, less than none.
fn corner_round(a: usize, b: usize) -> (f64, f64) {
    let r = CORNER;
    let ((na, da), (nb, db)) = (wall(a), wall(b));
    let e = na.cross(nb).unit().unwrap();
    // A point of the corner: on both walls and on the plane through the origin square to it.
    let v = (nb.cross(e) * da + e.cross(na) * db) * (1.0 / na.dot(nb.cross(e)));
    let beta = na.dot(nb).acos();
    let (half, phi) = (0.5 * (PI - beta), 0.5 * beta);
    // Into the material along the bisector: the ball's centre is r/sin(α/2) in, its contacts
    // r·cot(α/2) along each wall from the corner.
    let u = -(na + nb).unit().unwrap();
    let centre = r / half.sin();
    let tangent = r / half.tan();
    // The kite as two right triangles corner, contact, centre, each's centroid the mean of its
    // corners along u; the sector's centroid 2r·sin φ/(3φ) from the centre towards the corner.
    let kite = r * tangent;
    let kite_at = (tangent * half.cos() + centre) / 3.0;
    let sector = r * r * phi;
    let sector_at = centre - 2.0 * r * phi.sin() / (3.0 * phi);
    let area = kite - sector;
    let at = (kite * kite_at - sector * sector_at) / area;
    // The length along the corner through `p`, between the deck and the underside.
    let roof = roof_frame();
    let length = |p: Vec3| {
        let up = (roof.z.dot(roof.origin) - roof.z.dot(p)) / roof.z.dot(e);
        let down = (DECK - p.z) / e.z;
        (up - down).abs()
    };
    let volume = area * length(v + u * at);
    // The arc's centroid r·sin φ/φ from the centre towards the corner; each strip's halfway
    // from the corner to its contact, r along the wall's normal from the centre.
    let arc = 2.0 * r * phi * length(v + u * (centre - r * phi.sin() / phi));
    let c = v + u * centre;
    let strips: f64 = [na, nb]
        .into_iter()
        .map(|n| tangent * length((v + c + n * r) * 0.5))
        .sum();
    let ends = area / e.z.abs() + area / roof.z.dot(e).abs();
    (volume, arc - strips + ends)
}

#[test]
fn the_house_s_upright_corners_round_from_the_deck_to_the_roof_s_underside() {
    // Each corner of the house is where an end wall leaning out 1.5° at the back or 4.5° at the
    // front meets a side wall turned 3.2° in plan and leaning out 1.5°, so the edge stands off
    // the upright and both the deck and the tilted roof meet it aslant. Each round is the
    // cylinder of `CORNER` along its corner, cut by the deck and by the underside.
    let body = on_deck(false);
    let corners = corner_edges(&body);
    assert_eq!(corners.len(), 4);
    let edges: Vec<EdgeId> = corners.iter().map(|c| c.0).collect();
    let b = fillet_edges(&body, &edges, CORNER, "corner").unwrap();
    assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
    assert!(watertight(&b));
    // Each round an exact cylinder along its corner, its axis `CORNER` in from both walls, so
    // every point of it lies on a ball against both; every vertex of its face on it, and on a
    // wall, the deck or the underside.
    let roof = roof_frame();
    let mut found = Vec::new();
    for f in b.face_ids() {
        if !b.face(f).names.iter().any(|name| name.feature == "corner") {
            continue;
        }
        let Surface::Cylinder(c) = &b.face(f).surface else {
            panic!("a round of a straight edge between planes is a cylinder");
        };
        assert!((c.radius - CORNER).abs() < 1e-12);
        let &(_, a, k) = corners
            .iter()
            .find(|&&(_, a, k)| {
                let ((na, da), (nb, db)) = (wall(a), wall(k));
                (c.frame.origin.dot(na) - da + CORNER).abs() < 1e-9
                    && (c.frame.origin.dot(nb) - db + CORNER).abs() < 1e-9
                    && c.frame.z.cross(na.cross(nb).unit().unwrap()).norm() < 1e-9
            })
            .expect("a round along a corner, its axis the radius in from both walls");
        found.push((a, k));
        let ((na, da), (nb, db)) = (wall(a), wall(k));
        for &lp in &b.face(f).loops {
            for &ce in &b.lp(lp).coedges {
                let p = b.vertex(b.coedge_start(ce)).point;
                let off = p - c.frame.origin;
                let radial = off - c.frame.z * off.dot(c.frame.z);
                assert!((radial.norm() - CORNER).abs() < 1e-9, "{p:?}");
                let on_wall = (p.dot(na) - da).abs() < 1e-9 || (p.dot(nb) - db).abs() < 1e-9;
                let on_end = (p.z - DECK).abs() < 1e-9 || roof.to_local(p).z.abs() < 1e-9;
                assert!(on_wall || on_end, "{p:?}");
            }
        }
    }
    found.sort();
    assert_eq!(found, [(0, 3), (0, 4), (1, 3), (1, 4)]);
    let (taken, added) = corners
        .iter()
        .map(|&(_, a, k)| corner_round(a, k))
        .fold((0.0, 0.0), |(v, s), (dv, ds)| (v + dv, s + ds));
    let volume = measure::volume(&body) - measure::volume(&b);
    let area = measure::area(&b) - measure::area(&body);
    assert!((volume - taken).abs() < 1e-9, "{volume} {taken}");
    assert!((area - added).abs() < 1e-9, "{area} {added}");
}

/// A grid of `nu` by `nv` steps over face `f`, each point with the surface's normal there: over a
/// fitted face's whole domain, and over the rectangle of parameters between a closed-form face's
/// corners, which a rolled round's cylinder or torus covers, its edges on parameter lines.
fn face_grid(b: &Brep, f: FaceId, nu: usize, nv: usize) -> Vec<(Vec3, Vec3)> {
    let s = &b.face(f).surface;
    let ((u0, u1), (v0, v1)) = match s {
        Surface::Nurbs(fitted) => fitted.domain(),
        Surface::Cylinder(_) | Surface::Torus(_) => {
            let corners: Vec<Vec3> = b
                .face(f)
                .loops
                .iter()
                .flat_map(|&lp| b.lp(lp).coedges.clone())
                .map(|c| b.vertex(b.coedge_start(c)).point)
                .collect();
            let first = s.project(corners[0]);
            let uv: Vec<Vec2> = corners.iter().map(|&p| s.project_near(p, first)).collect();
            let lo = |g: fn(&Vec2) -> f64| uv.iter().map(g).fold(f64::INFINITY, f64::min);
            let hi = |g: fn(&Vec2) -> f64| uv.iter().map(g).fold(f64::NEG_INFINITY, f64::max);
            ((lo(|q| q.x), hi(|q| q.x)), (lo(|q| q.y), hi(|q| q.y)))
        }
        other => panic!("a rolled round is fitted, a cylinder or a torus, not {other:?}"),
    };
    let mut out = Vec::new();
    for i in 0..=nu {
        for j in 0..=nv {
            let (u, v) = (
                u0 + (u1 - u0) * i as f64 / nu as f64,
                v0 + (v1 - v0) * j as f64 / nv as f64,
            );
            out.push((s.eval(u, v), s.normal(u, v)));
        }
    }
    out
}

/// Every point of each face of `feature` in `b` lies on a ball of `CORNER` that touches two of
/// the house's walls and its eaves' rounds of `R`: its centre `CORNER` in from a wall's plane, or
/// `R + CORNER` from an eave's axis, for two of them.
fn assert_on_corner_balls(b: &Brep, feature: &str) {
    let axes: Vec<(Vec3, Vec3)> = b
        .face_ids()
        .filter_map(|f| match &b.face(f).surface {
            Surface::Cylinder(c) if (c.radius - R).abs() < 1e-12 => {
                Some((c.frame.origin, c.frame.z))
            }
            _ => None,
        })
        .collect();
    assert_eq!(axes.len(), 4);
    // How far a ball centred at `c` is from touching its second-nearest wall or eave.
    let second = |c: Vec3| {
        let mut off: Vec<f64> = [0, 1, 3, 4]
            .into_iter()
            .map(|k| {
                let (n, d) = wall(k);
                (c.dot(n) - d + CORNER).abs()
            })
            .collect();
        off.extend(axes.iter().map(|&(o, z)| {
            let q = c - o;
            ((q - z * q.dot(z)).norm() - R - CORNER).abs()
        }));
        off.sort_by(f64::total_cmp);
        off[1]
    };
    let mut faces = 0;
    for f in b.face_ids() {
        if !b.face(f).names.iter().any(|name| name.feature == feature) {
            continue;
        }
        faces += 1;
        for (p, nrm) in face_grid(b, f, 32, 8) {
            let off = second(p + nrm * CORNER).min(second(p - nrm * CORNER));
            assert!(off < 1e-8, "{p:?} {off}");
        }
    }
    assert!(faces > 0);
}

#[test]
fn the_house_s_corners_round_up_between_its_eaves_where_those_cross_past_them() {
    // With the rims sharp the eaves are cylinders of `R` that cross past each corner of the
    // house, in a crease that runs on from the corner's edge, tangent to it. The corner's round
    // of `CORNER`, smaller than the eaves', rolls on from between the two walls to between a
    // wall and the other wall's eave, and up the crease between the two eaves, to the roof's
    // underside: three rounds of two sizes meet at each corner, closed by the smallest ball
    // rolling between the other two.
    let body = on_deck(false);
    let eaves = fillet_edges(&body, &eave_edges(&body), R, "eave").unwrap();
    let edges: Vec<EdgeId> = corner_edges(&eaves).iter().map(|c| c.0).collect();
    assert_eq!(edges.len(), 4);
    let b = fillet_edges(&eaves, &edges, CORNER, "corner").unwrap();
    assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
    assert!(watertight(&b));
    assert_on_corner_balls(&b, "corner");
}

/// Every edge of `eaves` ends on its vertex, within the vertex's tolerance, and runs into it along
/// the way it was going: at each end the tangent is the one a thousandth of its length in, to the
/// turn a smooth curve makes over that.
fn assert_creases_smooth_to_their_ends(eaves: &Brep, rim: f64) {
    for e in eaves.edge_ids() {
        let x = eaves.edge(e);
        let Some(c) = &x.curve else { continue };
        let (a, b) = x.range;
        let tangent = |t: f64| c.d1(t).1.unit().unwrap();
        for (end, v, into) in [(a, x.start, b - a), (b, x.end, a - b)] {
            let gap = c.eval(end).dist(eaves.vertex(v).point);
            assert!(
                gap <= eaves.vertex_tolerance(v),
                "{rim}: {e:?} ends {gap:e} from its vertex"
            );
            let inner = tangent(end + 1e-3 * into);
            for k in [1e-9, 1e-7, 1e-5] {
                let turn = tangent(end + k * into).dot(inner).clamp(-1.0, 1.0).acos();
                assert!(turn < 1e-2, "{rim}: {e:?} turns {turn} toward its end");
            }
        }
    }
}

/// The corner's ball touches both supports at each section of the fitted strip.
fn assert_corner_round_up(eaves: &Brep, rim: f64) {
    let edges: Vec<EdgeId> = corner_edges(eaves).iter().map(|c| c.0).collect();
    assert_eq!(edges.len(), 4);
    let b = fillet_edges(eaves, &edges, CORNER, "corner").unwrap_or_else(|e| panic!("{rim}: {e}"));
    assert!(check::check(&b).is_empty());
    assert!(watertight(&b));
    assert!(corner_edges(&b).is_empty());
    let mut corners = std::collections::BTreeSet::new();
    for f in b.face_ids() {
        let face = b.face(f);
        if !face.names.iter().any(|n| n.feature == "corner") {
            continue;
        }
        let Surface::Nurbs(s) = &face.surface else {
            continue;
        };
        let ((a, z), (lo, hi)) = s.domain();
        // The two contact edges run along u at the limits of v. Take the
        // support across each edge, not just any surface near the contact.
        let supports = [lo, hi].map(|v| {
            let c = face
                .loops
                .iter()
                .flat_map(|&lp| &b.lp(lp).coedges)
                .copied()
                .find(|&c| {
                    matches!(b.coedge(c).pcurve, PCurve::Affine { origin, dir }
                        if origin.y == v && dir.y == 0.0)
                })
                .expect("a contact edge along the strip");
            let e = b.coedge(c).edge;
            let other = b
                .edge_uses(e)
                .iter()
                .copied()
                .find(|&o| o != c)
                .expect("a support across the contact edge");
            (b.edge(e), b.face(b.coedge_face(other)))
        });
        for i in 1..16 {
            let u = a + (z - a) * i as f64 / 16.0;
            for (v, (edge, support)) in [lo, hi].into_iter().zip(supports) {
                let q = s.eval(u, v);
                assert!((edge.range.0..=edge.range.1).contains(&u));
                assert!(edge.curve.as_ref().unwrap().eval(u).dist(q) < 1e-6);
                let uv = support.surface.project(q);
                let gap = support.surface.eval(uv.x, uv.y).dist(q);
                assert!(gap < 1e-6, "{rim}: {q:?} is {gap} from its support");
                let n = face.surface.normal(u, v) * if face.reversed { -1.0 } else { 1.0 };
                let m =
                    support.surface.normal(uv.x, uv.y) * if support.reversed { -1.0 } else { 1.0 };
                let crease = n.cross(m).norm();
                assert!(
                    crease < 1e-6 && n.dot(m) > 0.0,
                    "{rim}: crease of {crease} at {q:?}"
                );
            }
            let p = s.eval(u, lo);
            corners.insert((p.x > 0.0, p.y > 0.0));
            let n = face.surface.normal(u, lo);
            let centre = p + n * if face.reversed { CORNER } else { -CORNER };
            for j in 1..=8 {
                let q = s.eval(u, lo + (hi - lo) * j as f64 / 8.0);
                let off = (centre.dist(q) - CORNER).abs();
                assert!(off < 1e-6, "{rim}: {q:?} off by {off}");
            }
        }
    }
    assert_eq!(corners.len(), 4);
}

#[test]
fn eaves_rolled_onto_the_rim_end_their_creases_smoothly_and_take_a_corner_round_between() {
    // With the rims rounded first the eaves roll onto the rim's rounds, fitted surfaces that
    // cross past each corner of the house. Where two of them cross past a back corner, their
    // surfaces close on tangency toward the vertex the crease ends at, and a point on both is
    // found only across a band microns wide; the crease's curve still ends on its vertex and
    // runs smoothly into it. With the rim a hair wider the walk used to stall short of the
    // vertex on every platform. Both walks now land on the known tangent point without
    // widening the vertex's tolerance.
    //
    // Where a contact runs past the limit of a fitted eave it continues on the
    // next face. A projection clamped to that limit is no longer on the ball.
    for rim in [RIM, RIM + 1e-8] {
        let body = on_deck_rimmed(Some(rim));
        let eaves = fillet_edges(&body, &eave_edges(&body), R, "eave").unwrap();
        assert_creases_smooth_to_their_ends(&eaves, rim);
        assert!(!eaves.has_tolerances(), "{rim}: loose eaves");
        assert!(check::check(&eaves).is_empty());
        assert!(watertight(&eaves));
        assert_corner_round_up(&eaves, rim);
    }
}
