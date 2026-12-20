//! Scalars the geometry can run on.
//!
//! The core geometry ([`crate::geom`]) is written once, generic over [`Real`].
//! Production runs it on `f32` (bit-identical to the original glam code).
//! The spec tests run the *same source* on an outward-rounded interval type,
//! which encloses the exact-ℝ result of that code path, and check the Lean
//! theorems (stated over ℝ) as exact containments — no tolerances.
//!
//! Branches compare [`Real::val`], a representative value: exact for floats,
//! the midpoint for intervals (so intervals follow the branch the exact value
//! takes whenever it is not within the enclosure's width of a threshold).

use std::ops::{Add, Div, Mul, Neg, Sub};

pub trait Real:
    Copy
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
{
    /// A numeric literal, rounded to `Self` (as the literal would be in code).
    fn lit(x: f64) -> Self;
    fn sqrt(self) -> Self;
    fn abs(self) -> Self;
    /// `±1` with the sign of `self` (`f32::signum` semantics for floats).
    fn signum(self) -> Self;
    /// `max(self, 0)` (`f32::max(0.0)` semantics for floats).
    fn max0(self) -> Self;
    /// Representative value, for branch decisions only.
    fn val(self) -> f64;
    /// `self^n` by repeated multiplication (generated code uses it for `x ^ n`).
    fn powi(self, n: u32) -> Self {
        let mut r = Self::lit(1.0);
        for _ in 0..n {
            r = r * self;
        }
        r
    }
}

macro_rules! float_real {
    ($t:ty) => {
        impl Real for $t {
            #[inline]
            fn lit(x: f64) -> Self {
                x as $t
            }
            #[inline]
            fn sqrt(self) -> Self {
                <$t>::sqrt(self)
            }
            #[inline]
            fn abs(self) -> Self {
                <$t>::abs(self)
            }
            #[inline]
            fn signum(self) -> Self {
                <$t>::signum(self)
            }
            #[inline]
            fn max0(self) -> Self {
                <$t>::max(self, 0.0)
            }
            #[inline]
            fn val(self) -> f64 {
                self as f64
            }
            #[inline]
            fn powi(self, n: u32) -> Self {
                <$t>::powi(self, n as i32)
            }
        }
    };
}

float_real!(f32);
float_real!(f64);
