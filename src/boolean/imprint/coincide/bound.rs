//! Bounds over a whole Bézier patch, or a whole Bézier curve, on how far it lies from a surface
//! or from a curve, each worked out from its control points with their rounding.
//!
//! A polynomial in Bernstein form lies between its least and greatest coefficients (the convex
//! hull property: G. Farin, *Curves and Surfaces for CAGD*, 5th ed., 2002, §5.2 and §15.1), and
//! a product of two is again one, of the summed degrees, whose coefficients follow from theirs
//! (R. T. Farouki and V. T. Rajan, "Algorithms for polynomials in Bernstein form", *Computer
//! Aided Geometric Design* 5(1), 1988).

use super::H;
use crate::{
    geom::{Bezier, Surface, bernstein::Net},
    math::{Point3, Vec3},
};

/// How a patch is bounded against what it should lie on.
pub(super) enum Bound<'a> {
    /// The signed distance to a plane, which is linear in the point.
    Plane { origin: Point3, normal: Vec3 },
    /// A sphere about `origin`, without an axis; with one, through `origin` along the unit
    /// `axis`, the cylinder or cone whose radius at height `h` along the axis is
    /// `radius + slope·h`. The squared distance from the centre or the axis less the square of
    /// that radius is a polynomial in the point; see [`Bound::holds`].
    Round {
        origin: Point3,
        axis: Option<Vec3>,
        radius: f64,
        slope: f64,
    },
    /// The torus about the line through `origin` along the unit `axis`: its quartic, see
    /// [`Bound::holds`].
    Torus {
        origin: Point3,
        axis: Vec3,
        major: f64,
        minor: f64,
    },
    /// The line through `point` along the unit `dir`: its distance from the line along two
    /// directions across it, each linear.
    Line { point: Point3, dir: Vec3 },
    /// The circle about `centre` in the plane across the unit `normal`: a point `q` from the
    /// centre and `h` off that plane lies within `| |q| − radius | + 2·|h|` of it.
    Circle {
        centre: Point3,
        normal: Vec3,
        radius: f64,
    },
    /// Any other surface, through a ball about the patch's middle and a point of the surface
    /// near that middle. It holds only once the whole patch is narrower than the tolerance, so
    /// it proves almost nothing within any fair amount of work; it is here for the patches that
    /// are that narrow already.
    Ball(&'a Surface),
}

/// A polynomial worked out from the net, with two others that bound its error: the same
/// operations on the coefficients' magnitudes, once with the error each input may carry added
/// and once without. For a polynomial `P` and its form `P⁺` with every coefficient's magnitude,
/// `|P(x) − P(x̃)| ≤ P⁺(|x̃| + e) − P⁺(|x̃|)` where `|x − x̃| ≤ e`; the rounding of the work
/// itself is a small multiple of `P⁺(|x̃| + e)`.
struct Tracked {
    v: Net,
    m: Net,
    m0: Net,
}

impl Tracked {
    fn times(&self, o: &Tracked) -> Tracked {
        Tracked {
            v: self.v.times(&o.v),
            m: self.m.times(&o.m),
            m0: self.m0.times(&o.m0),
        }
    }

    fn plus(&self, o: &Tracked) -> Tracked {
        Tracked {
            v: self.v.plus(&o.v),
            m: self.m.plus(&o.m),
            m0: self.m0.plus(&o.m0),
        }
    }

    fn minus(&self, o: &Tracked) -> Tracked {
        Tracked {
            v: self.v.minus(&o.v),
            m: self.m.plus(&o.m),
            m0: self.m0.plus(&o.m0),
        }
    }

    fn scaled(&self, k: f64) -> Tracked {
        Tracked {
            v: self.v.scaled(k),
            m: self.m.scaled(k.abs()),
            m0: self.m0.scaled(k.abs()),
        }
    }

    /// The greatest magnitude the exact polynomial's coefficients may have, and the least the
    /// exact ones may have of one sign, or `None` where they may change sign.
    fn bounds(&self) -> (f64, Option<f64>) {
        let gamma = 4.0 * f64::EPSILON * (64 + 4 * self.v.c.len()) as f64;
        let err = |i: usize| (self.m.c[i] - self.m0.c[i]) + gamma * self.m.c[i];
        let far = (0..self.v.c.len())
            .map(|i| self.v.c[i].abs() + err(i))
            .fold(0.0, f64::max);
        let pos = (0..self.v.c.len())
            .map(|i| self.v.c[i] - err(i))
            .fold(f64::INFINITY, f64::min);
        let neg = (0..self.v.c.len())
            .map(|i| -self.v.c[i] - err(i))
            .fold(f64::INFINITY, f64::min);
        let near = if pos > 0.0 {
            Some(pos)
        } else if neg > 0.0 {
            Some(neg)
        } else {
            None
        };
        (far, near)
    }
}

impl Bound<'_> {
    pub(super) fn of(b: &Surface) -> Bound<'_> {
        match b {
            Surface::Plane(p) => Bound::Plane {
                origin: p.frame.origin,
                normal: p.frame.z,
            },
            Surface::Sphere(s) if s.radius > 0.0 => Bound::Round {
                origin: s.frame.origin,
                axis: None,
                radius: s.radius,
                slope: 0.0,
            },
            Surface::Cylinder(c) if c.radius > 0.0 => Bound::Round {
                origin: c.frame.origin,
                axis: Some(c.frame.z),
                radius: c.radius,
                slope: 0.0,
            },
            Surface::Cone(c) if c.half_angle.cos().abs() > 1e-3 => Bound::Round {
                origin: c.frame.origin,
                axis: Some(c.frame.z),
                radius: c.radius,
                slope: c.half_angle.tan(),
            },
            Surface::Torus(t) if t.minor > 0.0 && t.major > 0.0 => Bound::Torus {
                origin: t.frame.origin,
                axis: t.frame.z,
                major: t.major,
                minor: t.minor,
            },
            other => Bound::Ball(other),
        }
    }

    /// Whether every point of the patch lies within `limit` of what the bound is of, its net
    /// made from exact ones by at most `steps` rounded convex combinations.
    pub(super) fn holds(&self, bz: &Bezier, steps: usize, limit: f64) -> bool {
        self.distance(bz, steps)
            .is_some_and(|d| d * (1.0 + 16.0 * f64::EPSILON) <= limit)
    }

    /// A bound on how far the patch lies from what the bound is of, where one is found.
    fn distance(&self, bz: &Bezier, steps: usize) -> Option<f64> {
        let net = bz.points();
        if net.iter().any(|h| h[3].is_nan() || h[3] <= 0.0) {
            return None;
        }
        let eps = f64::EPSILON;
        let big = net
            .iter()
            .flat_map(|h| h.iter().map(|x| x.abs()))
            .fold(0.0, f64::max);
        let w_min = net.iter().map(|h| h[3]).fold(f64::INFINITY, f64::min);
        let point = |h: &H| Vec3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]);
        let p_max = net.iter().map(|h| point(h).max_abs()).fold(0.0, f64::max);
        // How far a homogeneous coordinate, and a point, of the exact net may lie from the
        // computed one.
        let e_h = 8.0 * eps * big * (steps + 2) as f64;
        let e_p = e_h * (1.0 + p_max) / w_min + 4.0 * eps * p_max;
        // The patch lies in the hull of its control points, so a linear function is greatest
        // over it at one of them.
        let linear = |origin: Point3, normal: Vec3| {
            net.iter()
                .map(|h| (point(h) - origin).dot(normal).abs())
                .fold(0.0, f64::max)
                + e_p
                + 8.0 * eps * (p_max + origin.max_abs())
        };
        match *self {
            Bound::Plane { origin, normal } => Some(linear(origin, normal)),
            Bound::Line { point: o, dir } => {
                let across = dir.any_perpendicular().unit()?;
                let other = dir.cross(across);
                let (a, b) = (linear(o, across), linear(o, other));
                Some((a * a + b * b).sqrt() * (1.0 + 4.0 * eps))
            }
            Bound::Circle {
                centre,
                normal,
                radius,
            } => {
                let ball = Bound::Round {
                    origin: centre,
                    axis: None,
                    radius,
                    slope: 0.0,
                };
                Some(ball.distance(bz, steps)? + 2.0 * linear(centre, normal))
            }
            Bound::Round {
                origin,
                axis,
                radius,
                slope,
            } => {
                let (rows, cols) = bz.shape();
                let input = |f: &dyn Fn(&H) -> f64, m: &dyn Fn(&H) -> f64, e: f64| Tracked {
                    v: Net {
                        rows,
                        cols,
                        c: net.iter().map(f).collect(),
                    },
                    m: Net {
                        rows,
                        cols,
                        c: net.iter().map(|h| m(h) + e).collect(),
                    },
                    m0: Net {
                        rows,
                        cols,
                        c: net.iter().map(m).collect(),
                    },
                };
                // `y = X − o·w`, the point from the origin times the weight, and `w`.
                let y: [Tracked; 3] = std::array::from_fn(|k| {
                    input(
                        &|h| h[k] - origin[k] * h[3],
                        &|h| h[k].abs() + origin[k].abs() * h[3],
                        e_h * (1.0 + origin[k].abs()),
                    )
                });
                let w = input(&|h| h[3], &|h| h[3], e_h);
                let yy = y[0]
                    .times(&y[0])
                    .plus(&y[1].times(&y[1]))
                    .plus(&y[2].times(&y[2]));
                // With ρ the distance from the centre or the axis, and c the radius there:
                // `n = w²·(ρ² − c²)` and `d = w·(w·c)`, so that |ρ − |c|| = |ρ² − c²|/(ρ + |c|)
                // ≤ |n|/|d|; across the axis a cone's generator lies at that, times the cosine
                // of its half angle, from the point. This holds for either sign of c: past the
                // apex c < 0, and the cone's other nappe, part of the surface, lies at radius |c|
                // in the point's half-plane, so `bounds` proving one sign of d is enough.
                let (n, d, cos) = match axis {
                    None => {
                        let ww = w.times(&w);
                        (
                            yy.minus(&ww.scaled(radius * radius)),
                            ww.scaled(radius),
                            1.0,
                        )
                    }
                    Some(z) => {
                        let h = y[0]
                            .scaled(z.x)
                            .plus(&y[1].scaled(z.y))
                            .plus(&y[2].scaled(z.z));
                        let c = w.scaled(radius).plus(&h.scaled(slope));
                        let n = yy.minus(&h.times(&h)).minus(&c.times(&c));
                        (n, w.times(&c), 1.0 / (1.0 + slope * slope).sqrt())
                    }
                };
                let (far, _) = n.bounds();
                let (_, near) = d.bounds();
                Some(far / near? * cos * (1.0 + 16.0 * eps))
            }
            Bound::Torus {
                origin,
                axis: z,
                major,
                minor,
            } => {
                // With ρ the distance from the axis and h the height, take the meridian circle
                // of radius r about (R, 0), at distance Dₙ, and the one about (−R, 0), at
                // distance D_f. Both lie on the surface: the second is the first turned half a
                // turn, and on a spindle torus (r > R) its arc with ρ ≥ 0 is the inner sheet
                // (`major + minor·cos v < 0`). So the distance to the torus is at most
                // min(|Dₙ − r|, |D_f − r|), and |D − r| = |D² − r²|/(D + r) ≤ |D² − r²|/r.
                // With g = |X − o|² + R² − r², Dₙ² − r² = g − 2Rρ and D_f² − r² = g + 2Rρ, whose
                // product is q = g² − 4R²ρ². Where g > 0, |g + 2Rρ| ≥ g, so |Dₙ − r| ≤ |q|/(g·r);
                // where g < 0, |g − 2Rρ| ≥ |g|, so |D_f − r| ≤ |q|/(|g|·r). Either way the
                // distance is at most |q|/(|g|·r), so `bounds` proving one sign of g is enough.
                // Times w⁴: `q = G² − 4R²·w²·(|y|² − h²)`, `G = |y|² + (R² − r²)·w²`, over `w²·G`.
                let (rows, cols) = bz.shape();
                let input = |f: &dyn Fn(&H) -> f64, m: &dyn Fn(&H) -> f64, e: f64| Tracked {
                    v: Net {
                        rows,
                        cols,
                        c: net.iter().map(f).collect(),
                    },
                    m: Net {
                        rows,
                        cols,
                        c: net.iter().map(|h| m(h) + e).collect(),
                    },
                    m0: Net {
                        rows,
                        cols,
                        c: net.iter().map(m).collect(),
                    },
                };
                let y: [Tracked; 3] = std::array::from_fn(|k| {
                    input(
                        &|h| h[k] - origin[k] * h[3],
                        &|h| h[k].abs() + origin[k].abs() * h[3],
                        e_h * (1.0 + origin[k].abs()),
                    )
                });
                let w = input(&|h| h[3], &|h| h[3], e_h);
                let ww = w.times(&w);
                let yy = y[0]
                    .times(&y[0])
                    .plus(&y[1].times(&y[1]))
                    .plus(&y[2].times(&y[2]));
                let h = y[0]
                    .scaled(z.x)
                    .plus(&y[1].scaled(z.y))
                    .plus(&y[2].scaled(z.z));
                let g = yy.plus(&ww.scaled(major * major - minor * minor));
                let q = g.times(&g).minus(
                    &ww.times(&yy.minus(&h.times(&h)))
                        .scaled(4.0 * major * major),
                );
                let (far, _) = q.bounds();
                let (_, near) = ww.times(&g).bounds();
                Some(far / near? / minor * (1.0 + 16.0 * eps))
            }
            Bound::Ball(b) => {
                let [mid, _, _] = bz.at(0.5, 0.5);
                if mid[3].is_nan() || mid[3] <= 0.0 {
                    return None;
                }
                let c = point(&mid);
                let reach = net.iter().map(|h| point(h).dist(c)).fold(0.0, f64::max) + e_p;
                let limit = crate::tol::LINEAR;
                if reach >= limit {
                    return None;
                }
                let uv = b.point_within(c, limit - reach)?;
                let d = b.eval(uv.x, uv.y).dist(c);
                Some((d + reach + 16.0 * eps * (p_max + d)) * (1.0 + 8.0 * eps))
            }
        }
    }
}
