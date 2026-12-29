//! A minimal outward-rounded interval type, for running the real geometry
//! code (`billiards::geom`, generic over `Real`) on an enclosure of ℝ.
//!
//! Each operation is computed in `f64` round-to-nearest on the endpoints and
//! widened by one ulp on each side; a round-to-nearest result is within half
//! an ulp of the exact value, so the exact result is enclosed (absent
//! overflow). Division by an interval containing 0 gives the whole line.

use billiards::real::Real;
use std::ops::{Add, Div, Mul, Neg, Sub};

#[derive(Clone, Copy, Debug)]
pub struct I {
    pub lo: f64,
    pub hi: f64,
}

fn down(x: f64) -> f64 {
    x.next_down()
}
fn up(x: f64) -> f64 {
    x.next_up()
}

impl I {
    /// An exact point (every `f32` is an exact `f64`).
    pub fn pt(x: f32) -> Self {
        Self {
            lo: x as f64,
            hi: x as f64,
        }
    }
    pub fn contains(self, x: f64) -> bool {
        self.lo <= x && x <= self.hi
    }
    pub fn width(self) -> f64 {
        self.hi - self.lo
    }
    fn widen(lo: f64, hi: f64) -> Self {
        Self {
            lo: down(lo),
            hi: up(hi),
        }
    }
}

impl Add for I {
    type Output = I;
    fn add(self, o: I) -> I {
        I::widen(self.lo + o.lo, self.hi + o.hi)
    }
}
impl Sub for I {
    type Output = I;
    fn sub(self, o: I) -> I {
        I::widen(self.lo - o.hi, self.hi - o.lo)
    }
}
impl Mul for I {
    type Output = I;
    fn mul(self, o: I) -> I {
        let p = [
            self.lo * o.lo,
            self.lo * o.hi,
            self.hi * o.lo,
            self.hi * o.hi,
        ];
        I::widen(
            p.iter().cloned().fold(f64::INFINITY, f64::min),
            p.iter().cloned().fold(f64::NEG_INFINITY, f64::max),
        )
    }
}
impl Div for I {
    type Output = I;
    fn div(self, o: I) -> I {
        if o.lo <= 0.0 && 0.0 <= o.hi {
            return I {
                lo: f64::NEG_INFINITY,
                hi: f64::INFINITY,
            };
        }
        let p = [
            self.lo / o.lo,
            self.lo / o.hi,
            self.hi / o.lo,
            self.hi / o.hi,
        ];
        I::widen(
            p.iter().cloned().fold(f64::INFINITY, f64::min),
            p.iter().cloned().fold(f64::NEG_INFINITY, f64::max),
        )
    }
}
impl Neg for I {
    type Output = I;
    fn neg(self) -> I {
        I {
            lo: -self.hi,
            hi: -self.lo,
        }
    }
}

impl Real for I {
    fn lit(x: f64) -> Self {
        I { lo: x, hi: x }
    }
    fn sqrt(self) -> Self {
        assert!(self.hi >= 0.0, "sqrt of a negative interval {self:?}");
        I {
            lo: down(self.lo.max(0.0).sqrt()).max(0.0),
            hi: up(self.hi.sqrt()),
        }
    }
    fn abs(self) -> Self {
        if self.lo >= 0.0 {
            self
        } else if self.hi <= 0.0 {
            -self
        } else {
            I {
                lo: 0.0,
                hi: (-self.lo).max(self.hi),
            }
        }
    }
    fn signum(self) -> Self {
        I::lit(if self.val() >= 0.0 { 1.0 } else { -1.0 })
    }
    fn max0(self) -> Self {
        I {
            lo: self.lo.max(0.0),
            hi: self.hi.max(0.0),
        }
    }
    fn val(self) -> f64 {
        0.5 * (self.lo + self.hi)
    }
    fn powi(self, n: u32) -> Self {
        // Even powers of an interval straddling 0 are ≥ 0: use |x|.
        let base = if n.is_multiple_of(2) {
            self.abs()
        } else {
            self
        };
        let mut r = I::lit(1.0);
        for _ in 0..n {
            r = r * base;
        }
        r
    }
}
