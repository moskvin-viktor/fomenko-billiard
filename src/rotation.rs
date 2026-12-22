//! Rotation number of a confocal level, and its periodic (Poncelet) levels.
//!
//! On a level `Λ` both confocal coordinates librate (or, for `λ₂` on the full
//! ellipse with an elliptic caustic, circulate) and their phases advance at the
//! same rate (`Rotation.phase_rates`). A full cycle of `λᵢ` costs the phase
//! `Tᵢ = 2·kᵢ·Wᵢ` (`Wᵢ` the half-period, `kᵢ = 2` through a fold), so the
//! frequency ratio is
//!
//! ```text
//! ρ = ω₁/ω₂ = T₂/T₁ = k₂W₂ / (k₁W₁)            (Rotation.slope_of_equal_rates)
//! ```
//!
//! It depends on `Λ` only, not on the orbit. If `ρ = p/q` every orbit of the
//! level closes after `p` cycles of `λ₁` and `q` of `λ₂` (`Rotation.closes_of_rational`):
//! Poncelet's porism. Counting wall hits per cycle gives the number of bounces
//! per period.
//!
//! The half-periods are computed here in `f64` with their own quadrature
//! (endpoint singularities removed by substitution), independent of the `f32`
//! tables of [`crate::torus::Libration`] — `tests/periodic_orbits.rs` checks
//! that the two agree and that the predicted orbits really close.

use crate::confocal::ConfocalStructure;
use crate::torus::{End, Oval};

/// Knots of the half-period quadratures.
const KNOTS: usize = 400;

/// Distance from a degenerate level (`Λ = b`, a wall, `Λ = a`) at which the
/// search for periodic levels stops.
const EDGE_EPS: f64 = 1e-4;

/// Grid size per regime for bracketing the periodic levels.
const SCAN: usize = 600;

/// The two frequencies of one level.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rotation {
    /// Phase length of one full cycle of `λ₁`, `T₁ = 2k₁W₁`.
    pub period1: f64,
    /// Phase length of one full cycle of `λ₂`, `T₂ = 2k₂W₂` (`4·∫_b^a` when
    /// `λ₂` circulates).
    pub period2: f64,
    /// Wall hits per `λ₁` cycle.
    pub hits1: u32,
    /// Wall hits per `λ₂` cycle.
    pub hits2: u32,
}

impl Rotation {
    /// `ρ = ω₁/ω₂`.
    pub fn rho(&self) -> f64 {
        self.period2 / self.period1
    }

    /// `ρ/(1 + ρ) = ω₁/(ω₁ + ω₂) ∈ (0, 1)`: the bounded coordinate the axis
    /// is drawn in. `p : q` sits at `p/(p + q)`.
    pub fn fraction(&self) -> f64 {
        self.period2 / (self.period1 + self.period2)
    }

    /// Bounces in `p` cycles of `λ₁` and `q` of `λ₂`.
    pub fn bounces(&self, p: u32, q: u32) -> u32 {
        p * self.hits1 + q * self.hits2
    }
}

/// A level on which every orbit is periodic.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PeriodicLevel {
    /// The caustic parameter `Λ`.
    pub lam: f32,
    /// `ρ = p/q` in lowest terms.
    pub p: u32,
    pub q: u32,
    /// Bounces per period.
    pub bounces: u32,
}

impl PeriodicLevel {
    /// Where the level sits on the axis, `p/(p + q)`.
    pub fn fraction(&self) -> f64 {
        self.p as f64 / (self.p + self.q) as f64
    }
}

/// Whether the table's levels are tori this module can measure: a confocal
/// quadrilateral or the full ellipse (not the L, whose levels can be genus 2).
pub fn supported(s: &ConfocalStructure) -> bool {
    s.is_quadrilateral || s.is_full_ellipse
}

/// The frequencies of level `lc`, or `None` when the level is degenerate or
/// empty, or the table is not [`supported`].
pub fn rotation(s: &ConfocalStructure, lc: f64) -> Option<Rotation> {
    if !supported(s) {
        return None;
    }
    let cf = s.cf;
    let (a, b) = (cf.a as f64, cf.b as f64);
    if (lc - b).abs() < 1e-6 || lc >= a {
        return None;
    }
    let (wall, beta) = s.torus_bounds();
    let roots = [a, b, lc];

    let o1 = Oval::lambda1(&cf, lc as f32, wall)?;
    let (period1, hits1) = cycle(&o1, lc, roots);

    let (period2, hits2) = match Oval::lambda2(&cf, lc as f32, beta) {
        Some(o2) => cycle(&o2, lc, roots),
        // λ₂ circulates (full ellipse, elliptic caustic): b → a → b → a → b,
        // four quarter-arcs, no wall.
        None if beta.is_none() && lc < b => (4.0 * half_period(b, a, true, roots), 0),
        None => return None,
    };
    Some(Rotation {
        period1,
        period2,
        hits1,
        hits2,
    })
}

/// `(T, hits)` of one oval: the cycle is `2kW` long and meets a wall at each
/// unfolded end that is a wall — `k` hits if the lower end is a wall, else 0.
fn cycle(o: &Oval, lc: f64, roots: [f64; 3]) -> (f64, u32) {
    let at = |e: End| match e {
        End::Wall(l) | End::Fold(l) => l as f64,
        End::Turn(_) => lc,
    };
    let w = half_period(at(o.lo()), at(o.hi()), o.lo().is_root(), roots);
    let hits = if o.lo().is_root() { 0 } else { o.k() };
    (2.0 * o.k() as f64 * w, hits)
}

/// `W = ∫_lo^hi dλ/√|P|`, `P = (a−λ)(b−λ)(Λ−λ)`, `hi` a simple root of `P`.
///
/// * both ends roots: `λ = lo + (hi−lo) sin²φ` turns it into `∫ 2 dφ/√|r−λ|`
///   (`r` the third root) — smooth and even at both ends of `[0, π/2]`, so the
///   trapezoid rule converges exponentially;
/// * lower end a wall: `λ = hi − s²` turns it into `∫ 2 ds/√|P/(hi−λ)|`,
///   smooth on `[0, √(hi−lo)]`; Simpson.
pub fn half_period(lo: f64, hi: f64, lo_is_root: bool, roots: [f64; 3]) -> f64 {
    let near = |x: f64| roots.iter().copied().min_by(|r, s| (r - x).abs().total_cmp(&(s - x).abs())).unwrap();
    if lo_is_root {
        let (rlo, rhi) = (near(lo), near(hi));
        let r = roots
            .iter()
            .copied()
            .find(|&r| r != rlo && r != rhi)
            .unwrap_or(f64::NAN);
        let h = std::f64::consts::FRAC_PI_2 / KNOTS as f64;
        let f = |phi: f64| {
            let lam = lo + (hi - lo) * phi.sin().powi(2);
            2.0 / (r - lam).abs().sqrt()
        };
        let mut acc = 0.5 * (f(0.0) + f(std::f64::consts::FRAC_PI_2));
        for i in 1..KNOTS {
            acc += f(h * i as f64);
        }
        acc * h
    } else {
        let rhi = near(hi);
        let others = |lam: f64| -> f64 {
            let mut skipped = false;
            let mut out = 1.0;
            for &r in &roots {
                if !skipped && r == rhi {
                    skipped = true;
                } else {
                    out *= r - lam;
                }
            }
            out
        };
        let smax = (hi - lo).max(0.0).sqrt();
        let h = smax / KNOTS as f64;
        let f = |s: f64| 2.0 / others(hi - s * s).abs().sqrt();
        let mut acc = f(0.0) + f(smax);
        for i in 1..KNOTS {
            acc += if i % 2 == 1 { 4.0 } else { 2.0 } * f(h * i as f64);
        }
        acc * h / 3.0
    }
}

/// The open `Λ` intervals on which the table's levels are tori: the elliptic
/// side `(λ_ell, b)` and the hyperbolic side `(max(b, β), a)`.
pub fn regimes(s: &ConfocalStructure) -> Vec<(f64, f64)> {
    let (a, b) = (s.cf.a as f64, s.cf.b as f64);
    let hyp_lo = s.lambda_hyp.map_or(b, |h| (h as f64).max(b));
    vec![(s.lambda_ell as f64, b), (hyp_lo, a)]
}

/// Every level whose `ρ = p/q` has `p + q ≤ max_order`, sorted by `Λ`.
pub fn periodic_levels(s: &ConfocalStructure, max_order: u32) -> Vec<PeriodicLevel> {
    if !supported(s) {
        return Vec::new();
    }
    let targets = fractions(max_order);
    let mut out = Vec::new();
    for (lo, hi) in regimes(s) {
        let (lo, hi) = (lo + EDGE_EPS, hi - EDGE_EPS);
        if hi <= lo {
            continue;
        }
        let frac = |l: f64| rotation(s, l).map(|r| r.fraction());
        let grid: Vec<(f64, Option<f64>)> = (0..=SCAN)
            .map(|i| {
                let l = lo + (hi - lo) * i as f64 / SCAN as f64;
                (l, frac(l))
            })
            .collect();
        for &(p, q) in &targets {
            let y = p as f64 / (p + q) as f64;
            for w in grid.windows(2) {
                let ((l0, Some(f0)), (l1, Some(f1))) = (w[0], w[1]) else {
                    continue;
                };
                if (f0 - y) * (f1 - y) > 0.0 || f0 == f1 {
                    continue;
                }
                let Some(lam) = bisect(&frac, y, l0, l1, f0) else {
                    continue;
                };
                let Some(r) = rotation(s, lam) else { continue };
                out.push(PeriodicLevel {
                    lam: lam as f32,
                    p,
                    q,
                    bounces: r.bounces(p, q),
                });
            }
        }
    }
    out.sort_by(|x, y| x.lam.total_cmp(&y.lam));
    out.dedup_by(|x, y| x.p == y.p && x.q == y.q && (x.lam - y.lam).abs() < 1e-6);
    out
}

/// Root of `frac(Λ) = y` in `[l0, l1]`, where `frac(l0) = f0` and the sign
/// of `frac − y` changes across the bracket.
fn bisect(frac: &impl Fn(f64) -> Option<f64>, y: f64, mut l0: f64, mut l1: f64, f0: f64) -> Option<f64> {
    let s0 = (f0 - y).signum();
    for _ in 0..60 {
        let m = 0.5 * (l0 + l1);
        if (frac(m)? - y).signum() == s0 {
            l0 = m;
        } else {
            l1 = m;
        }
    }
    Some(0.5 * (l0 + l1))
}

/// `(p, q)` coprime, `p, q ≥ 1`, `p + q ≤ n`, by increasing `p + q`.
pub fn fractions(n: u32) -> Vec<(u32, u32)> {
    fn gcd(a: u32, b: u32) -> u32 {
        if b == 0 {
            a
        } else {
            gcd(b, a % b)
        }
    }
    let mut out = Vec::new();
    for sum in 2..=n {
        for p in 1..sum {
            if gcd(p, sum - p) == 1 {
                out.push((p, sum - p));
            }
        }
    }
    out
}

/// The previous / next periodic level around `current`, wrapping.
pub fn snap(levels: &[PeriodicLevel], current: f32, dir: i32) -> Option<f32> {
    if levels.is_empty() {
        return None;
    }
    let eps = 1e-6;
    let pick = if dir > 0 {
        levels.iter().find(|l| l.lam > current + eps).or(levels.first())
    } else {
        levels.iter().rev().find(|l| l.lam < current - eps).or(levels.last())
    };
    pick.map(|l| l.lam)
}

/// The periodic level at `current`, if `Λ` sits on one.
pub fn at(levels: &[PeriodicLevel], current: f32) -> Option<&PeriodicLevel> {
    levels.iter().find(|l| (l.lam - current).abs() <= 1e-6)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fractions_are_coprime_and_ordered() {
        let f = fractions(5);
        assert_eq!(f, vec![(1, 1), (1, 2), (2, 1), (1, 3), (3, 1), (1, 4), (2, 3), (3, 2), (4, 1)]);
    }

    /// `∫_0^1 dλ/√(λ(1−λ)(2−λ))` both ways: root–root in one piece, and
    /// wall–root on `[½, 1]` plus `[0, ½]` by `λ = t²` (smooth: `2dt/√((1−t²)(2−t²))`).
    #[test]
    fn substitutions_agree() {
        let roots = [0.0, 1.0, 2.0];
        let both = half_period(0.0, 1.0, true, roots);
        let upper = half_period(0.5, 1.0, false, roots);
        let n = 2000;
        let tmax = 0.5f64.sqrt();
        let h = tmax / n as f64;
        let g = |t: f64| 2.0 / ((1.0 - t * t) * (2.0 - t * t)).sqrt();
        let mut lower = g(0.0) + g(tmax);
        for i in 1..n {
            lower += if i % 2 == 1 { 4.0 } else { 2.0 } * g(h * i as f64);
        }
        lower *= h / 3.0;
        assert!((both - (upper + lower)).abs() < 1e-9, "{both} vs {}", upper + lower);
    }
}
