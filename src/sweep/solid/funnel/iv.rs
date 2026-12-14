//! Interval arithmetic with outward rounding, and intervals carrying the interval of their
//! derivative along one parameter (R. E. Moore, R. B. Kearfott and M. J. Cloud, *Introduction to
//! Interval Analysis*, SIAM, 2009, ch. 2–5).

use crate::math::Vec3;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

/// The closed interval `[lo, hi]`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Iv {
    pub lo: f64,
    pub hi: f64,
}

/// What one rounding can move a result by, as a part of it: four ulps covers the rounding of
/// each operation below, done in one or two steps.
const ROUND: f64 = 4.0 * f64::EPSILON;

impl Iv {
    pub(crate) const ZERO: Iv = Iv { lo: 0.0, hi: 0.0 };

    pub(crate) fn point(x: f64) -> Iv {
        Iv { lo: x, hi: x }
    }

    pub(crate) fn new(a: f64, b: f64) -> Iv {
        Iv {
            lo: a.min(b),
            hi: a.max(b),
        }
    }

    /// `[lo, hi]` widened past the rounding of the step that computed it.
    fn out(lo: f64, hi: f64) -> Iv {
        Iv {
            lo: lo - lo.abs() * ROUND - f64::MIN_POSITIVE,
            hi: hi + hi.abs() * ROUND + f64::MIN_POSITIVE,
        }
    }

    /// The greatest magnitude in it.
    pub(crate) fn mag(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }

    /// The least magnitude in it: zero where it holds zero.
    pub(crate) fn mig(self) -> f64 {
        if self.holds_zero() {
            0.0
        } else {
            self.lo.abs().min(self.hi.abs())
        }
    }

    pub(crate) fn holds_zero(self) -> bool {
        self.lo <= 0.0 && self.hi >= 0.0
    }

    pub(crate) fn mid(self) -> f64 {
        0.5 * (self.lo + self.hi)
    }

    pub(crate) fn rad(self) -> f64 {
        0.5 * (self.hi - self.lo)
    }

    /// The common part, `None` where they do not meet.
    pub(crate) fn meet(self, o: Iv) -> Option<Iv> {
        let (lo, hi) = (self.lo.max(o.lo), self.hi.min(o.hi));
        (lo <= hi).then_some(Iv { lo, hi })
    }

    pub(crate) fn add(self, o: Iv) -> Iv {
        Iv::out(self.lo + o.lo, self.hi + o.hi)
    }

    pub(crate) fn sub(self, o: Iv) -> Iv {
        Iv::out(self.lo - o.hi, self.hi - o.lo)
    }

    pub(crate) fn neg(self) -> Iv {
        Iv {
            lo: -self.hi,
            hi: -self.lo,
        }
    }

    pub(crate) fn mul(self, o: Iv) -> Iv {
        let p = [
            self.lo * o.lo,
            self.lo * o.hi,
            self.hi * o.lo,
            self.hi * o.hi,
        ];
        let lo = p.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = p.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        Iv::out(lo, hi)
    }

    /// The square, which is never below zero, unlike the product of the interval with itself.
    pub(crate) fn sqr(self) -> Iv {
        let (a, b) = (self.lo * self.lo, self.hi * self.hi);
        let lo = if self.holds_zero() { 0.0 } else { a.min(b) };
        let out = Iv::out(lo, a.max(b));
        Iv {
            lo: out.lo.max(0.0),
            hi: out.hi,
        }
    }

    pub(crate) fn scale(self, k: f64) -> Iv {
        Iv::out(
            (self.lo * k).min(self.hi * k),
            (self.lo * k).max(self.hi * k),
        )
    }

    /// `self + o·[−1, 1]`, for a bound `o ≥ 0` on what is left out.
    pub(crate) fn spread(self, o: f64) -> Iv {
        Iv::out(self.lo - o, self.hi + o)
    }

    /// The cosine over the interval: the ends', and 1 or −1 wherever a multiple of π lies
    /// inside. The multiples are looked for a hair past the ends, so rounding of the division
    /// cannot lose one.
    pub(crate) fn cos(self) -> Iv {
        if (self.hi - self.lo).partial_cmp(&TAU) != Some(std::cmp::Ordering::Less) {
            return Iv { lo: -1.0, hi: 1.0 };
        }
        let (a, b) = (self.lo.cos(), self.hi.cos());
        let (mut lo, mut hi) = (a.min(b), a.max(b));
        let hair = 1e-12;
        let k0 = (self.lo / PI - hair).ceil() as i64;
        let k1 = (self.hi / PI + hair).floor() as i64;
        for k in k0..=k1 {
            if k.rem_euclid(2) == 0 {
                hi = 1.0;
            } else {
                lo = -1.0;
            }
        }
        // The library's cosine is within an ulp or two of the true one.
        Iv {
            lo: (lo - 2.0 * f64::EPSILON).max(-1.0),
            hi: (hi + 2.0 * f64::EPSILON).min(1.0),
        }
    }

    pub(crate) fn sin(self) -> Iv {
        Iv::out(self.lo - FRAC_PI_2, self.hi - FRAC_PI_2).cos()
    }
}

/// Three intervals, a box in space or the bounds of a vector.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Iv3(pub [Iv; 3]);

impl Iv3 {
    pub(crate) const ZERO: Iv3 = Iv3([Iv::ZERO; 3]);

    pub(crate) fn point(v: Vec3) -> Iv3 {
        Iv3([Iv::point(v.x), Iv::point(v.y), Iv::point(v.z)])
    }

    pub(crate) fn add(self, o: Iv3) -> Iv3 {
        Iv3(std::array::from_fn(|k| self.0[k].add(o.0[k])))
    }

    pub(crate) fn sub(self, o: Iv3) -> Iv3 {
        Iv3(std::array::from_fn(|k| self.0[k].sub(o.0[k])))
    }

    /// The vector `v` times the interval `k`.
    pub(crate) fn along(v: Vec3, k: Iv) -> Iv3 {
        Iv3([k.scale(v.x), k.scale(v.y), k.scale(v.z)])
    }

    pub(crate) fn scale(self, k: Iv) -> Iv3 {
        Iv3(std::array::from_fn(|i| self.0[i].mul(k)))
    }

    pub(crate) fn dot(self, o: Iv3) -> Iv {
        self.0[0]
            .mul(o.0[0])
            .add(self.0[1].mul(o.0[1]))
            .add(self.0[2].mul(o.0[2]))
    }

    pub(crate) fn cross(self, o: Iv3) -> Iv3 {
        let (a, b) = (self.0, o.0);
        Iv3([
            a[1].mul(b[2]).sub(a[2].mul(b[1])),
            a[2].mul(b[0]).sub(a[0].mul(b[2])),
            a[0].mul(b[1]).sub(a[1].mul(b[0])),
        ])
    }

    /// The greatest length of a vector in it.
    pub(crate) fn mag(self) -> f64 {
        let m = self.0.map(Iv::mag);
        (m[0] * m[0] + m[1] * m[1] + m[2] * m[2]).sqrt() * (1.0 + ROUND)
    }
}

/// An interval of values with the interval of their derivative along one parameter.
#[derive(Clone, Copy, Debug)]
pub(crate) struct D {
    pub v: Iv,
    pub d: Iv,
}

impl D {
    pub(crate) fn constant(x: f64) -> D {
        D {
            v: Iv::point(x),
            d: Iv::ZERO,
        }
    }

    /// The parameter itself over `[lo, hi]`.
    pub(crate) fn var(lo: f64, hi: f64) -> D {
        D {
            v: Iv::new(lo, hi),
            d: Iv::point(1.0),
        }
    }

    pub(crate) fn add(self, o: D) -> D {
        D {
            v: self.v.add(o.v),
            d: self.d.add(o.d),
        }
    }

    pub(crate) fn sub(self, o: D) -> D {
        D {
            v: self.v.sub(o.v),
            d: self.d.sub(o.d),
        }
    }

    pub(crate) fn mul(self, o: D) -> D {
        D {
            v: self.v.mul(o.v),
            d: self.d.mul(o.v).add(self.v.mul(o.d)),
        }
    }

    pub(crate) fn scale(self, k: f64) -> D {
        D {
            v: self.v.scale(k),
            d: self.d.scale(k),
        }
    }

    pub(crate) fn plus(self, k: f64) -> D {
        D {
            v: self.v.add(Iv::point(k)),
            d: self.d,
        }
    }

    pub(crate) fn sin(self) -> D {
        D {
            v: self.v.sin(),
            d: self.v.cos().mul(self.d),
        }
    }

    pub(crate) fn cos(self) -> D {
        D {
            v: self.v.cos(),
            d: self.v.sin().neg().mul(self.d),
        }
    }
}

/// Three of [`D`]: a vector and its derivative.
#[derive(Clone, Copy, Debug)]
pub(crate) struct D3(pub [D; 3]);

impl D3 {
    pub(crate) fn constant(v: Vec3) -> D3 {
        D3([D::constant(v.x), D::constant(v.y), D::constant(v.z)])
    }

    /// The constant vector `v` times `k`.
    pub(crate) fn along(v: Vec3, k: D) -> D3 {
        D3([k.scale(v.x), k.scale(v.y), k.scale(v.z)])
    }

    pub(crate) fn add(self, o: D3) -> D3 {
        D3(std::array::from_fn(|k| self.0[k].add(o.0[k])))
    }

    pub(crate) fn sub(self, o: D3) -> D3 {
        D3(std::array::from_fn(|k| self.0[k].sub(o.0[k])))
    }

    pub(crate) fn cross(self, o: D3) -> D3 {
        let (a, b) = (self.0, o.0);
        D3([
            a[1].mul(b[2]).sub(a[2].mul(b[1])),
            a[2].mul(b[0]).sub(a[0].mul(b[2])),
            a[0].mul(b[1]).sub(a[1].mul(b[0])),
        ])
    }

    pub(crate) fn value(self) -> Iv3 {
        Iv3(self.0.map(|x| x.v))
    }

    pub(crate) fn rate(self) -> Iv3 {
        Iv3(self.0.map(|x| x.d))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Each bound holds every value of the function at points spread over the interval, and the
    // extremes it reports are reached.
    #[test]
    fn cosine_and_sine_bound_every_value_and_reach_their_extremes() {
        for &(lo, hi) in &[
            (0.1, 0.4),
            (-0.3, 0.2),
            (2.0, 4.0),
            (-7.0, -1.0),
            (3.0, 9.0),
            (PI, PI),
            (-FRAC_PI_2, FRAC_PI_2),
        ] {
            let iv = Iv::new(lo, hi);
            let (c, s) = (iv.cos(), iv.sin());
            let (mut cl, mut ch, mut sl, mut sh) = (1.0f64, -1.0f64, 1.0f64, -1.0f64);
            for k in 0..=1000 {
                let x = lo + (hi - lo) * k as f64 / 1000.0;
                assert!(c.lo <= x.cos() && x.cos() <= c.hi, "cos {x} in {c:?}");
                assert!(s.lo <= x.sin() && x.sin() <= s.hi, "sin {x} in {s:?}");
                (cl, ch) = (cl.min(x.cos()), ch.max(x.cos()));
                (sl, sh) = (sl.min(x.sin()), sh.max(x.sin()));
            }
            assert!(cl - c.lo < 1e-5 && c.hi - ch < 1e-5, "{lo} {hi}: {c:?}");
            assert!(sl - s.lo < 1e-5 && s.hi - sh < 1e-5, "{lo} {hi}: {s:?}");
        }
    }

    // The derivative carried by `D` holds the slope of the function between any two points.
    #[test]
    fn a_product_of_sines_carries_its_derivative() {
        let t = D::var(0.3, 0.5);
        let f = t.scale(3.0).sin().mul(t.cos()).add(t.mul(t));
        let g = |x: f64| (3.0 * x).sin() * x.cos() + x * x;
        for k in 0..20 {
            let (a, b) = (0.3 + 0.01 * k as f64, 0.3 + 0.01 * (k + 1) as f64);
            let slope = (g(b) - g(a)) / (b - a);
            assert!(f.d.lo <= slope && slope <= f.d.hi);
            assert!(f.v.lo <= g(a) && g(a) <= f.v.hi);
        }
    }
}
