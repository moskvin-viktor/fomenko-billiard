//! Libration integrals and torus families on a Hooke level.

use super::{chart_point, Chart, Level, LevelGrid};
use crate::generated::spec;
use std::f64::consts::PI;

/// How a libration interval continues through the folds of the chart.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Fold {
    /// Both ends turn the motion back (a caustic or a wall).
    None,
    /// The upper end is a fold: the motion crosses an axis there.
    Hi,
    /// The lower end is a fold.
    Lo,
    /// Both ends are folds (`λ₂ ∈ [b, a]`): the motion circulates through
    /// the four quadrants.
    Both,
}

/// One coordinate's libration on `[lo, hi]`: the normalised abelian
/// integral `u(λ) = ∫_lo^λ dλ/√R / ∫_lo^hi dλ/√R`.
#[derive(Clone, Debug)]
pub struct Libration {
    pub lo: f64,
    pub hi: f64,
    pub fold: Fold,
    /// Cumulative integral on the uniform grid in `ψ`, `λ = lo + (hi − lo)(1 − cos ψ)/2`
    /// (removes the inverse-square-root singularities at simple roots).
    cum: Vec<f64>,
}

const LIB_N: usize = 512;

impl Libration {
    pub fn new(lv: &Level, lo: f64, hi: f64, fold: Fold) -> Self {
        let mut cum = vec![0.0; LIB_N + 1];
        let dpsi = PI / LIB_N as f64;
        for n in 0..LIB_N {
            let psi = (n as f64 + 0.5) * dpsi;
            let lam = lo + (hi - lo) * (1.0 - psi.cos()) / 2.0;
            let dl = (hi - lo) / 2.0 * psi.sin();
            let r = lv.r(lam).abs().max(1e-300);
            cum[n + 1] = cum[n] + dl / r.sqrt() * dpsi;
        }
        Self { lo, hi, fold, cum }
    }

    /// Total `∫_lo^hi dλ/√R`.
    pub fn total(&self) -> f64 {
        self.cum[LIB_N]
    }

    /// Un-normalised length `∫_lo^λ dλ/√R` (the flat coordinate).
    pub fn length(&self, lam: f64) -> f64 {
        self.u(lam) * self.total()
    }

    /// Which ends are folds: `(lo, hi)`.
    pub fn fold_ends(&self) -> (bool, bool) {
        match self.fold {
            Fold::None => (false, false),
            Fold::Hi => (false, true),
            Fold::Lo => (true, false),
            Fold::Both => (true, true),
        }
    }

    /// `u(λ) ∈ [0, 1]`.
    pub fn u(&self, lam: f64) -> f64 {
        let t = ((lam - self.lo) / (self.hi - self.lo)).clamp(0.0, 1.0);
        let psi = (1.0 - 2.0 * t).clamp(-1.0, 1.0).acos();
        let x = psi / PI * LIB_N as f64;
        let i = (x.floor() as usize).min(LIB_N - 1);
        let f = x - i as f64;
        (self.cum[i] + f * (self.cum[i + 1] - self.cum[i])) / self.total()
    }

    /// The phase angle `θ ∈ [0, 2π)`. `up`: the coordinate increases;
    /// `sigma`: sign of the axis coordinate that flips at the fold
    /// (`Hi`/`Lo`); `quadrant`: 0..4 counter-clockwise (`Both`).
    pub fn angle(&self, lam: f64, up: bool, sigma: f64, quadrant: usize) -> f64 {
        let u = self.u(lam);
        let phi = if up { u } else { 2.0 - u };
        let th = match self.fold {
            Fold::None => PI * phi,
            Fold::Hi => {
                PI / 2.0 * phi
                    + if (sigma < 0.0) ^ (phi >= 1.0) {
                        PI
                    } else {
                        0.0
                    }
            }
            Fold::Lo => {
                let psi = (phi + 1.0) % 2.0;
                PI / 2.0 * psi
                    + if (sigma < 0.0) ^ (psi >= 1.0) {
                        PI
                    } else {
                        0.0
                    }
            }
            Fold::Both => {
                let f = if quadrant.is_multiple_of(2) {
                    u
                } else {
                    1.0 - u
                };
                PI / 2.0 * (quadrant as f64 + f)
            }
        };
        th.rem_euclid(2.0 * PI)
    }
}

/// A rectangular component of the level: a family of Liouville tori.
#[derive(Clone, Debug)]
pub struct TorusFamily {
    pub component: u32,
    pub l1: Libration,
    pub l2: Libration,
    /// `y` changes sign inside this family (a fold on `λ₁ = b` or `λ₂ = b`).
    pub y_fold: bool,
    /// `x` changes sign inside (a fold on `λ₂ = a`).
    pub x_fold: bool,
}

/// Everything about one level: grid, torus families, and the key that tells
/// which physical surface a phase point lies on.
pub struct LevelInfo {
    pub level: Level,
    pub grid: LevelGrid,
    pub families: Vec<TorusFamily>,
    pub symmetric: bool,
    /// Put `λ₂`'s phase on the tube angle `θ₁` (the one the renderer shrinks
    /// at a degeneration): set when `λ₂` is the libration that collapses at
    /// the nearest degenerate level ([`LevelInfo::orient_towards`]).
    pub swap: bool,
}

impl LevelInfo {
    pub fn new(chart: &Chart, level: Level) -> Self {
        let grid = LevelGrid::new(chart, &level);
        let (a, b) = (chart.a, chart.b);
        let near = |x: f64, y: f64| (x - y).abs() < 1e-5;
        let mut families = Vec::new();
        for (c, &g) in grid.genus.iter().enumerate() {
            if g != 1 {
                continue;
            }
            let (lo1, hi1, lo2, hi2) = grid.bounds(c as u32);
            let s = chart.symmetric;
            let f1_hi = s && near(hi1, b) && near(*chart.ell.last().unwrap(), b);
            let f2_lo = s && near(lo2, b) && near(chart.hyp[0], b);
            let f2_hi = s && near(hi2, a) && near(*chart.hyp.last().unwrap(), a);
            let fold1 = if f1_hi { Fold::Hi } else { Fold::None };
            let fold2 = match (f2_lo, f2_hi) {
                (true, true) => Fold::Both,
                (true, false) => Fold::Lo,
                (false, true) => Fold::Hi,
                _ => Fold::None,
            };
            families.push(TorusFamily {
                component: c as u32,
                l1: Libration::new(&level, lo1, hi1, fold1),
                l2: Libration::new(&level, lo2, hi2, fold2),
                y_fold: f1_hi || f2_lo,
                x_fold: f2_hi,
            });
        }
        Self {
            level,
            grid,
            families,
            symmetric: chart.symmetric,
            swap: false,
        }
    }

    /// Number of separate invariant surfaces, and the genus of each.
    pub fn surfaces(&self) -> Vec<u32> {
        let mut out = Vec::new();
        for (c, &g) in self.grid.genus.iter().enumerate() {
            let fam = self.families.iter().find(|f| f.component == c as u32);
            let copies = match fam {
                Some(f) if self.symmetric => {
                    let sx = if f.x_fold { 1 } else { 2 };
                    let sy = if f.y_fold { 1 } else { 2 };
                    let orient = if f.l2.fold == Fold::Both { 2 } else { 1 };
                    sx * sy * orient
                }
                None if self.symmetric => 4,
                _ => 1,
            };
            out.extend(std::iter::repeat_n(g, copies));
        }
        out
    }

    /// Which surface a phase state lies on: `(component, x-copy, y-copy,
    /// orientation)` packed into one key; `None` off the level's grid.
    pub fn surface_key(&self, x: f64, y: f64, u: f64, v: f64) -> Option<u32> {
        let (l1, l2) = chart_point(&self.level, x, y);
        let c = self.grid.component_at(l1, l2)?;
        if !self.symmetric {
            return Some(c * 8);
        }
        let fam = self.families.iter().find(|f| f.component == c);
        let (xf, yf, both) = fam.map_or((false, false, false), |f| {
            (f.x_fold, f.y_fold, f.l2.fold == Fold::Both)
        });
        let sx = u32::from(!xf && x < 0.0);
        let sy = u32::from(!yf && y < 0.0);
        let o = u32::from(both && (x * v - y * u) < 0.0);
        Some(c * 8 + sx * 4 + sy * 2 + o)
    }

    /// Torus angles `(θ₁, θ₂)` of a phase state on a torus family.
    pub fn angles(&self, x: f64, y: f64, u: f64, v: f64) -> Option<(f64, f64)> {
        let lv = &self.level;
        let (l1, l2) = chart_point(lv, x, y);
        let c = self.grid.component_at(l1, l2)?;
        let f = self.families.iter().find(|f| f.component == c)?;
        // λ̇₁ = 2G₁/(λ₁ − λ₂) (λ₁ < λ₂), λ̇₂ = 2G₂/(λ₂ − λ₁)  (`lamDot`)
        let up1 = spec::g(lv.a, lv.b, l1, x, y, u, v) < 0.0;
        let up2 = spec::g(lv.a, lv.b, l2, x, y, u, v) > 0.0;
        let quadrant = match (x >= 0.0, y >= 0.0) {
            (true, true) => 0,
            (false, true) => 1,
            (false, false) => 2,
            (true, false) => 3,
        };
        let sy = if y >= 0.0 { 1.0 } else { -1.0 };
        let sx = if x >= 0.0 { 1.0 } else { -1.0 };
        let th1 = f.l1.angle(l1, up1, sy, quadrant);
        let sigma2 = if f.l2.fold == Fold::Hi { sx } else { sy };
        let th2 = f.l2.angle(l2, up2, sigma2, quadrant);
        Some(if self.swap { (th2, th1) } else { (th1, th2) })
    }

    /// Choose which phase is the tube angle: the libration that shrinks as the
    /// level moves toward the degenerate value `s_crit` collapses there.
    pub fn orient_towards(&mut self, chart: &Chart, s: f64, s_crit: f64) {
        let lv = self.level;
        let near = LevelInfo::new(
            chart,
            Level::new(chart, lv.k, lv.h2, s + 0.9 * (s_crit - s)),
        );
        let (Some(f), Some(g)) = (self.families.first(), near.families.first()) else {
            return;
        };
        let r1 = (g.l1.hi - g.l1.lo) / (f.l1.hi - f.l1.lo).max(1e-12);
        let r2 = (g.l2.hi - g.l2.lo) / (f.l2.hi - f.l2.lo).max(1e-12);
        self.swap = r2 < r1;
    }

    /// Up-flags `(λ̇₁ > 0, λ̇₂ > 0)` of a phase state (`lamDot`).
    pub fn ups(&self, x: f64, y: f64, u: f64, v: f64) -> (bool, bool) {
        let lv = &self.level;
        let (l1, l2) = chart_point(lv, x, y);
        (
            spec::g(lv.a, lv.b, l1, x, y, u, v) < 0.0,
            spec::g(lv.a, lv.b, l2, x, y, u, v) > 0.0,
        )
    }
}
