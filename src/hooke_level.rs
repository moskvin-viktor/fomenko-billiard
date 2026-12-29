//! Levels of the Hooke billiard: start points, Liouville tori and the molecule
//! strip for `k ≠ 0`.
//!
//! Lean: `BilliardSpec/Hooke.lean` (separated equation, accessible region,
//! caustics = roots of `Φ`) and `BilliardSpec/HookeGenus.lean` (genus of the
//! table cut by the libration box, critical lines).
//!
//! **Level.** The energy `2h = H` is a parameter (the app's default is
//! [`energy_for`], scaled by its energy keys) and the slider value is `s = K/H`. At `k = 0` this is the caustic parameter
//! `Λ` of the free billiard (`Φ(λ) = H(Λ − λ)`).
//!
//! **Chart.** The table in confocal coordinates `(λ₁, λ₂)` is a union of
//! cells ([`Chart`]). On a level the accessible cells are those with
//! `Φ(λ₁) ≥ 0` and `Φ(λ₂) ≤ 0` (`accessible_hooke_*`); the roots of `Φ` are
//! inserted as grid lines, and `molecule::grid::topology` gives the
//! components and their genus (`genus_inter_box`).
//!
//! **Tori.** On a rectangular component each coordinate librates in an
//! interval; its phase is the abelian integral `∫ dλ/√R` (`lamDot_sq_hooke`),
//! normalised to the interval, and continued through the folds of the chart
//! (`λ₁ = b`, `λ₂ = b`: the `x`-axis; `λ₂ = a`: the `y`-axis) by the sign of
//! the coordinate that changes there.

use crate::confocal::ConfocalStructure;
use crate::domain::Domain;
use crate::generated::spec;
use crate::molecule::grid::{components, topology, Grid};
use crate::molecule::TransitionKind;
use crate::phase3d::PhasePoint;
use crate::pseudo::{FlatMorph, FlatPhasePoint, LevelGeometry};
use crate::table::Table;
use macroquad::prelude::*;
use std::f64::consts::PI;

const EPS: f64 = 1e-6;

/// The table in the confocal chart: cells `[ell[i], ell[i+1]] × [hyp[j], hyp[j+1]]`.
#[derive(Clone, Debug)]
pub struct Chart {
    pub a: f64,
    pub b: f64,
    pub ell: Vec<f64>,
    pub hyp: Vec<f64>,
    pub cells: Vec<Vec<bool>>,
    /// The table is symmetric in both axes: the chart covers four quadrant
    /// copies, glued along the folds. (`false` for in-quadrant tables.)
    pub symmetric: bool,
}

impl Chart {
    /// The chart of a confocal domain (quadrilateral, full ellipse, L).
    pub fn of_domain(domain: &Domain) -> Option<Self> {
        let s = ConfocalStructure::of_domain(domain)?;
        let (a, b) = (s.cf.a as f64, s.cf.b as f64);
        if let Some(t) = Table::from_domain(domain, &s.cf) {
            return Some(Self {
                a,
                b,
                ell: t.ell.iter().map(|&v| v as f64).collect(),
                hyp: t.hyp.iter().map(|&v| v as f64).collect(),
                cells: t.cells.clone(),
                symmetric: false,
            });
        }
        if s.is_quadrilateral || s.is_full_ellipse {
            let hyp0 = s.lambda_hyp.map_or(b, |h| h as f64);
            return Some(Self {
                a,
                b,
                ell: vec![s.lambda_ell as f64, b],
                hyp: vec![hyp0, a],
                cells: vec![vec![true]],
                symmetric: true,
            });
        }
        None
    }

    fn occupied(&self, l1: f64, l2: f64) -> bool {
        let (Some(i), Some(j)) = (cell_index(&self.ell, l1), cell_index(&self.hyp, l2)) else {
            return false;
        };
        self.cells[i][j]
    }

    /// Every chart line: walls, reflex-corner coordinates, and the folds.
    pub fn lines(&self) -> Vec<f64> {
        let mut v: Vec<f64> = self.ell.iter().chain(&self.hyp).copied().collect();
        v.push(self.b);
        v.push(self.a);
        v.sort_by(f64::total_cmp);
        v.dedup_by(|x, y| (*x - *y).abs() < EPS);
        v
    }
}

fn cell_index(lines: &[f64], x: f64) -> Option<usize> {
    let n = lines.len() - 1;
    if x < lines[0] - EPS || x > lines[n] + EPS {
        return None;
    }
    let i = lines.partition_point(|&v| v <= x).saturating_sub(1);
    Some(i.min(n - 1))
}

/// The energy `H = 2h` used for spring constant `k`: unit speed where the
/// potential is largest on the table, so every wall stays reachable
/// (`H = 1` for `k ≤ 0`, the free billiard's unit speed at `k = 0`).
pub fn energy_for(domain: &Domain, k: f32) -> f64 {
    let r2 = domain
        .sample_boundary(64)
        .iter()
        .map(|p| (p.x * p.x + p.y * p.y) as f64)
        .fold(0.0, f64::max);
    1.0 + (k as f64).max(0.0) * r2
}

/// A level `(k, H, K)` of the Hooke billiard.
#[derive(Clone, Copy, Debug)]
pub struct Level {
    pub a: f64,
    pub b: f64,
    pub k: f64,
    /// `H = 2h`.
    pub h2: f64,
    /// `K`.
    pub kv: f64,
}

impl Level {
    /// The level with slider value `s = K/H`.
    pub fn new(chart: &Chart, k: f64, h2: f64, s: f64) -> Self {
        Self { a: chart.a, b: chart.b, k, h2, kv: s * h2 }
    }

    /// `Φ(λ) = K − Hλ − k(a − λ)(b − λ)`.
    pub fn phi(&self, lam: f64) -> f64 {
        spec::phi(self.a, self.b, self.k, self.h2, self.kv, lam)
    }

    /// `R(λ) = (a − λ)(b − λ)Φ(λ)`.
    pub fn r(&self, lam: f64) -> f64 {
        spec::r_quartic(self.a, self.b, self.k, self.h2, self.kv, lam)
    }

    /// Real roots of `Φ` (the caustics), ascending.
    pub fn roots(&self) -> Vec<f64> {
        // Φ = −kλ² + (k(a + b) − H)λ + (K − kab)
        let (qa, qb, qc) = (-self.k, self.k * (self.a + self.b) - self.h2, self.kv - self.k * self.a * self.b);
        let mut r = if qa.abs() < 1e-12 {
            if qb.abs() < 1e-300 { vec![] } else { vec![-qc / qb] }
        } else {
            let d = qb * qb - 4.0 * qa * qc;
            if d < 0.0 {
                vec![]
            } else {
                let q = -0.5 * (qb + qb.signum() * d.sqrt());
                if q == 0.0 { vec![0.0] } else { vec![q / qa, qc / q] }
            }
        };
        r.sort_by(f64::total_cmp);
        r
    }

    /// Whether the chart point is accessible on this level.
    pub fn accessible(&self, l1: f64, l2: f64) -> bool {
        self.phi(l1) >= 0.0 && self.phi(l2) <= 0.0
    }

    /// The (up to four) velocities at `p` on this level, or none outside the
    /// accessible region. Pointwise the level is a free level
    /// (`hooke_level_iff`): `|v|² = H − kr²`, local caustic `Λ = F/|v|²`,
    /// solved from the quadratic form of `level_quadratic`.
    pub fn velocities(&self, p: (f64, f64)) -> Vec<(f64, f64)> {
        let (x, y) = p;
        let s2 = self.h2 - self.k * (x * x + y * y);
        if s2 <= 1e-9 {
            return vec![];
        }
        let lam = (self.kv - self.k * (self.b * x * x + self.a * y * y)) / s2;
        let (qa, qb, qc) = (self.b - lam - y * y, x * y, self.a - lam - x * x);
        let disc = qb * qb - qa * qc;
        if disc < 0.0 {
            return vec![];
        }
        let sq = disc.sqrt();
        // Cancellation-free quadratic formula (matching `level::fibre`):
        // qa·u² + 2·qb·u·v + qc·v² = 0.
        let dirs: [(f64, f64); 2] = if qa.abs().max(qc.abs()) <= 1e-12 {
            [(1.0, 0.0), (0.0, 1.0)]
        } else if qc.abs() >= qa.abs() {
            let qq = -(qb + qb.signum() * sq);
            if qq == 0.0 {
                [(1.0, 0.0), (1.0, 0.0)]
            } else {
                [(1.0, qq / qc), (1.0, qa / qq)]
            }
        } else {
            let qq = -(qb + qb.signum() * sq);
            if qq == 0.0 {
                [(0.0, 1.0), (0.0, 1.0)]
            } else {
                [(qq / qa, 1.0), (qc / qq, 1.0)]
            }
        };
        let speed = s2.sqrt();
        let mut out = Vec::with_capacity(4);
        for (u, v) in dirs {
            let n = u.hypot(v);
            if n == 0.0 || !n.is_finite() {
                continue;
            }
            out.push((speed * u / n, speed * v / n));
            out.push((-speed * u / n, -speed * v / n));
        }
        out
    }
}

/// Confocal coordinates of a point, `λ₁ ≤ λ₂`.
pub fn chart_point(lv: &Level, x: f64, y: f64) -> (f64, f64) {
    crate::geom::confocal_coords(lv.a, lv.b, x, y)
}

/// The accessible chart region of a level, as a grid with the caustics
/// inserted, and its components.
pub struct LevelGrid {
    pub xs: Vec<f64>,
    pub ys: Vec<f64>,
    pub inside: Vec<Vec<bool>>,
    /// Component label per cell.
    pub labels: Vec<Vec<Option<u32>>>,
    /// Genus per component (`1 + n_reflex`, `genus_inter_box`).
    pub genus: Vec<u32>,
}

impl LevelGrid {
    pub fn new(chart: &Chart, lv: &Level) -> Self {
        let roots = lv.roots();
        let with = |lines: &[f64]| {
            let mut v = lines.to_vec();
            for &r in &roots {
                if r > lines[0] + EPS && r < lines[lines.len() - 1] - EPS {
                    v.push(r);
                }
            }
            v.sort_by(f64::total_cmp);
            v.dedup_by(|x, y| (*x - *y).abs() < EPS);
            v
        };
        let (xs, ys) = (with(&chart.ell), with(&chart.hyp));
        let inside: Vec<Vec<bool>> = (0..xs.len() - 1)
            .map(|i| {
                let cx = 0.5 * (xs[i] + xs[i + 1]);
                (0..ys.len() - 1)
                    .map(|j| {
                        let cy = 0.5 * (ys[j] + ys[j + 1]);
                        chart.occupied(cx, cy) && lv.accessible(cx, cy)
                    })
                    .collect()
            })
            .collect();
        let grid = Grid {
            xs: xs.iter().map(|&v| v as f32).collect(),
            ys: ys.iter().map(|&v| v as f32).collect(),
            inside: inside.clone(),
        };
        let (labels, _) = components(&grid);
        let topo = topology(&grid);
        Self { xs, ys, inside, labels, genus: topo.genus }
    }

    /// Component of the chart point; a point on a cell edge (a turning point
    /// on the caustic, a hit on a wall) belongs to the accessible side.
    pub fn component_at(&self, l1: f64, l2: f64) -> Option<u32> {
        const D: f64 = 1e-6;
        for d1 in [0.0, -D, D] {
            for d2 in [0.0, -D, D] {
                let (Some(i), Some(j)) = (cell_index(&self.xs, l1 + d1), cell_index(&self.ys, l2 + d2)) else {
                    continue;
                };
                if let Some(c) = self.labels[i][j] {
                    return Some(c);
                }
            }
        }
        None
    }

    /// Chart box `[lo₁, hi₁] × [lo₂, hi₂]` of component `c`.
    pub fn bounds(&self, c: u32) -> (f64, f64, f64, f64) {
        let (mut lo1, mut hi1, mut lo2, mut hi2) = (f64::MAX, f64::MIN, f64::MAX, f64::MIN);
        for (i, row) in self.labels.iter().enumerate() {
            for (j, l) in row.iter().enumerate() {
                if *l == Some(c) {
                    lo1 = lo1.min(self.xs[i]);
                    hi1 = hi1.max(self.xs[i + 1]);
                    lo2 = lo2.min(self.ys[j]);
                    hi2 = hi2.max(self.ys[j + 1]);
                }
            }
        }
        (lo1, hi1, lo2, hi2)
    }
}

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
            Fold::Hi => PI / 2.0 * phi + if (sigma < 0.0) ^ (phi >= 1.0) { PI } else { 0.0 },
            Fold::Lo => {
                let psi = (phi + 1.0) % 2.0;
                PI / 2.0 * psi + if (sigma < 0.0) ^ (psi >= 1.0) { PI } else { 0.0 }
            }
            Fold::Both => {
                let f = if quadrant.is_multiple_of(2) { u } else { 1.0 - u };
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
        Self { level, grid, families, symmetric: chart.symmetric, swap: false }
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
        let (xf, yf, both) = fam.map_or((false, false, false), |f| (f.x_fold, f.y_fold, f.l2.fold == Fold::Both));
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
        let near = LevelInfo::new(chart, Level::new(chart, lv.k, lv.h2, s + 0.9 * (s_crit - s)));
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
        (spec::g(lv.a, lv.b, l1, x, y, u, v) < 0.0, spec::g(lv.a, lv.b, l2, x, y, u, v) > 0.0)
    }
}

/// Points of the curve `λᵢ = μ` inside a component's chart box, in every
/// quadrant copy of the chart (only the first quadrant for in-quadrant
/// tables): `x² = (a−λ₁)(a−λ₂)/(a−b)`, `y² = (b−λ₁)(b−λ₂)/(b−a)`.
fn chart_curve(info: &LevelInfo, c: u32, first: bool, mu: f64, n: usize) -> Vec<(f64, f64)> {
    let (lo1, hi1, lo2, hi2) = info.grid.bounds(c);
    let (a, b) = (info.level.a, info.level.b);
    let (lo, hi) = if first { (lo2, hi2) } else { (lo1, hi1) };
    let mut out = Vec::new();
    for i in 0..=n {
        let t = lo + (hi - lo) * (i as f64 + 0.5) / (n as f64 + 1.0);
        let (l1, l2) = if first { (mu, t) } else { (t, mu) };
        if info.grid.component_at(l1, l2) != Some(c) {
            continue;
        }
        let x2 = ((a - l1) * (a - l2) / (a - b)).max(0.0);
        let y2 = ((b - l1) * (b - l2) / (b - a)).max(0.0);
        let (x, y) = (x2.sqrt(), y2.sqrt());
        if info.symmetric {
            for (sx, sy) in [(1.0, 1.0), (-1.0, 1.0), (-1.0, -1.0), (1.0, -1.0)] {
                out.push((sx * x, sy * y));
            }
        } else {
            out.push((x, y));
        }
    }
    out
}

/// The walls and caustics bounding a component, as chart curves: `(first
/// coordinate?, value, is_caustic)`. Folds are not boundaries.
fn boundary_curves(info: &LevelInfo, c: u32) -> Vec<(bool, f64, bool)> {
    let roots = info.level.roots();
    let is_root = |v: f64| roots.iter().any(|r| (r - v).abs() < 1e-6);
    let (lo1, hi1, lo2, hi2) = info.grid.bounds(c);
    let fam = info.families.iter().find(|f| f.component == c);
    let (f1, f2) = fam.map_or(((false, false), (false, false)), |f| (f.l1.fold_ends(), f.l2.fold_ends()));
    let mut out = Vec::new();
    for (first, v, fold) in [(true, lo1, f1.0), (true, hi1, f1.1), (false, lo2, f2.0), (false, hi2, f2.1)] {
        if !fold {
            out.push((first, v, is_root(v)));
        }
    }
    // Interior chart lines of a non-rectangular component (the L's walls
    // at the reflex corner) are walls too.
    for (i, &x) in info.grid.xs.iter().enumerate() {
        if x > lo1 + EPS && x < hi1 - EPS && i > 0 {
            out.push((true, x, is_root(x)));
        }
    }
    for &y in &info.grid.ys {
        if y > lo2 + EPS && y < hi2 - EPS {
            out.push((false, y, is_root(y)));
        }
    }
    out
}

/// Phase states on the walls and caustics of component `c`: every level
/// velocity at every sampled boundary point, with `true` = caustic.
fn boundary_states(info: &LevelInfo, c: u32) -> Vec<((f64, f64, f64, f64), bool)> {
    let mut out = Vec::new();
    for (first, mu, caustic) in boundary_curves(info, c) {
        for (x, y) in chart_curve(info, c, first, mu, 120) {
            for (u, v) in info.level.velocities((x, y)) {
                out.push(((x, y, u, v), caustic));
            }
        }
    }
    out
}

/// Candidate start states on a level: a grid of interior points, each with
/// its level velocities, grouped by surface.
pub fn starts_by_surface(
    domain: &Domain,
    info: &LevelInfo,
    per_surface: usize,
) -> Vec<(u32, Vec<(Vec2, Vec2)>)> {
    let (mut lo, mut hi) = (vec2(f32::MAX, f32::MAX), vec2(f32::MIN, f32::MIN));
    for q in domain.sample_boundary(32) {
        lo = lo.min(q);
        hi = hi.max(q);
    }
    const N: usize = 41;
    let mut groups: Vec<(u32, Vec<(Vec2, Vec2)>)> = Vec::new();
    for i in 1..N {
        for j in 1..N {
            // Odd offsets keep the samples off the symmetry axes (folds).
            let p = vec2(
                lo.x + (hi.x - lo.x) * (i as f32 + 0.37) / N as f32,
                lo.y + (hi.y - lo.y) * (j as f32 + 0.29) / N as f32,
            );
            if !domain.contains(p) {
                continue;
            }
            let (x, y) = (p.x as f64, p.y as f64);
            for (u, v) in info.level.velocities((x, y)) {
                let Some(key) = info.surface_key(x, y, u, v) else { continue };
                let vel = vec2(u as f32, v as f32);
                match groups.iter_mut().find(|(k, _)| *k == key) {
                    Some((_, list)) => list.push((p, vel)),
                    None => groups.push((key, vec![(p, vel)])),
                }
            }
        }
    }
    groups.sort_by_key(|(k, _)| *k);
    for (_, list) in &mut groups {
        // Spread the kept starts over the whole sample list.
        let n = list.len();
        if n > per_surface {
            let step = n as f32 / per_surface as f32;
            *list = (0..per_surface).map(|i| list[(i as f32 * step) as usize]).collect();
        }
    }
    groups
}

/// Phase points along a Hooke trace, with torus angles (`PhasePoint`).
pub fn phase_trace(
    domain: &Domain,
    info: &LevelInfo,
    key_index: u32,
    start: (Vec2, Vec2),
    bounces: usize,
    per_arc: usize,
) -> Vec<PhasePoint> {
    let k = info.level.k as f32;
    let mut out = Vec::new();
    for arc in crate::hooke::trace(domain, start.0, start.1, k, bounces) {
        for i in 0..per_arc {
            let (q, w) = arc.flight.advance(arc.p, arc.v, arc.t * (i as f64 + 0.5) / per_arc as f64);
            if let Some((t1, t2)) = info.angles(q.0, q.1, w.0, w.1) {
                out.push(PhasePoint {
                    x: q.0 as f32,
                    y: q.1 as f32,
                    theta: (w.1.atan2(w.0) / PI) as f32,
                    theta1: t1 as f32,
                    theta2: t2 as f32,
                    torus_index: key_index,
                });
            }
        }
    }
    out
}

/// The flat (translation-surface) picture of one component, for the
/// renderer of `pseudo`: flat coordinates `uᵢ = √H ∫ dλᵢ/√R` (at `k = 0` the
/// free billiard's `∫ dλ/√P`), the momentum sheet `(sign λ̇₁, sign λ̇₂)`.
pub struct FlatData {
    pub geo: LevelGeometry,
    pub trajectories: Vec<Vec<FlatPhasePoint>>,
    pub highlights: Vec<Vec<FlatPhasePoint>>,
    /// Walls (`false`) and caustics (`true`).
    pub boundary: Vec<(FlatPhasePoint, bool)>,
}

fn flat_data(domain: &Domain, info: &LevelInfo, c: u32, starts: &[(Vec2, Vec2)]) -> FlatData {
    let lv = &info.level;
    let g = &info.grid;
    let (lo1, hi1, lo2, hi2) = g.bounds(c);
    let sq = lv.h2.sqrt();
    let m1 = Libration::new(lv, lo1, hi1, Fold::None);
    let m2 = Libration::new(lv, lo2, hi2, Fold::None);
    let u1 = |l: f64| (m1.length(l) * sq) as f32;
    let u2 = |l: f64| (m2.length(l) * sq) as f32;
    let flat_pt = |x: f64, y: f64, u: f64, v: f64| -> Option<FlatPhasePoint> {
        let (l1, l2) = chart_point(lv, x, y);
        if g.component_at(l1, l2) != Some(c) {
            return None;
        }
        let (up1, up2) = info.ups(x, y, u, v);
        Some(FlatPhasePoint {
            u1: u1(l1),
            u2: u2(l2),
            sheet: (if up1 { 1 } else { -1 }, if up2 { 1 } else { -1 }),
            component: 0,
        })
    };
    let trace = |st: (Vec2, Vec2), bounces: usize, per_arc: usize| -> Vec<FlatPhasePoint> {
        let mut out = Vec::new();
        for arc in crate::hooke::trace(domain, st.0, st.1, lv.k as f32, bounces) {
            for i in 0..per_arc {
                let (q, w) = arc.flight.advance(arc.p, arc.v, arc.t * (i as f64 + 0.5) / per_arc as f64);
                out.extend(flat_pt(q.0, q.1, w.0, w.1));
            }
        }
        out
    };
    let trajectories = starts.iter().map(|&st| trace(st, 120, 8)).collect();
    let highlights = starts.first().map(|&st| vec![trace(st, 4, 24)]).unwrap_or_default();
    let boundary = boundary_states(info, c)
        .into_iter()
        .filter_map(|((x, y, u, v), ca)| flat_pt(x, y, u, v).map(|p| (p, ca)))
        .collect();

    // Geometry from the component's cells (as `pseudo::level_geometry`):
    // spine up to the reflex line, handle beyond it over the attach band.
    let inc = |i: usize, j: usize| g.labels.get(i).and_then(|r| r.get(j)).copied().flatten() == Some(c);
    let (nx, ny) = (g.xs.len() - 1, g.ys.len() - 1);
    let (mut a1, mut b1, mut a2, mut b2) = (f32::MAX, f32::MIN, f32::MAX, f32::MIN);
    for i in 0..nx {
        for j in 0..ny {
            if inc(i, j) {
                a1 = a1.min(u1(g.xs[i]));
                b1 = b1.max(u1(g.xs[i + 1]));
                a2 = a2.min(u2(g.ys[j]));
                b2 = b2.max(u2(g.ys[j + 1]));
            }
        }
    }
    let mut pinch = Vec::new();
    for vi in 1..nx {
        for vj in 1..ny {
            let n = [inc(vi - 1, vj - 1), inc(vi, vj - 1), inc(vi - 1, vj), inc(vi, vj)].iter().filter(|&&x| x).count();
            if n == 3 {
                pinch.push((u1(g.xs[vi]), u2(g.ys[vj])));
            }
        }
    }
    let geo = match pinch.first() {
        None => LevelGeometry {
            origin: (a1, a2),
            split: b1,
            d1: 0.0,
            d2: 0.0,
            u1_extent: b1 - a1,
            u2_extent: b2 - a2,
            attach: (a2, a2),
            pinch: Vec::new(),
        },
        Some(&(split, _)) => {
            let (mut lo, mut hi) = (f32::MAX, f32::MIN);
            for i in 0..nx {
                if u1(g.xs[i]) < split - 1e-6 {
                    continue;
                }
                for j in 0..ny {
                    if inc(i, j) {
                        lo = lo.min(u2(g.ys[j]));
                        hi = hi.max(u2(g.ys[j + 1]));
                    }
                }
            }
            let (attach, d1, d2) = if lo <= hi { ((lo, hi), b1 - split, hi - lo) } else { ((a2, a2), 0.0, 0.0) };
            LevelGeometry {
                origin: (a1, a2),
                split,
                d1,
                d2,
                u1_extent: b1 - a1,
                u2_extent: b2 - a2,
                attach,
                pinch,
            }
        }
    };
    FlatData { geo, trajectories, highlights, boundary }
}

/// What the app draws for a Hooke level.
pub struct HookeView {
    /// One 2D start point per surface.
    pub starts: Vec<(Vec2, Vec2)>,
    /// Dense torus trajectories (symmetric tables), and short red highlights.
    pub trajectories: Vec<Vec<PhasePoint>>,
    pub highlights: Vec<Vec<PhasePoint>>,
    /// The walls (`false`) and caustics (`true`) on the tori.
    pub boundary: Vec<(PhasePoint, bool)>,
    /// In-quadrant tables (the L): the flat surface of the highest-genus
    /// component — a torus or a genus-≥2 surface.
    pub flat: Option<FlatData>,
    /// Genus of every surface on the level.
    pub surfaces: Vec<u32>,
}

impl HookeView {
    /// `collapse_to`: the nearest degenerate level (orients the tube angle).
    #[allow(clippy::too_many_arguments)]
    pub fn build(
        domain: &Domain,
        chart: &Chart,
        k: f32,
        h2: f64,
        s: f32,
        dense: bool,
        collapse_to: Option<f32>,
    ) -> Self {
        let mut info = LevelInfo::new(chart, Level::new(chart, k as f64, h2, s as f64));
        if let Some(c) = collapse_to {
            info.orient_towards(chart, s as f64, c as f64);
        }
        let groups = starts_by_surface(domain, &info, if dense { 10 } else { 1 });
        let mut view = Self {
            starts: groups.iter().filter_map(|(_, l)| l.first().copied()).collect(),
            trajectories: Vec::new(),
            highlights: Vec::new(),
            boundary: Vec::new(),
            flat: None,
            surfaces: info.surfaces(),
        };
        if !dense {
            return view;
        }
        if !chart.symmetric {
            // The component with the highest genus (keys are `8·component`).
            let best = (0..info.grid.genus.len() as u32).max_by_key(|&c| (info.grid.genus[c as usize], u32::MAX - c));
            if let Some(c) = best {
                let starts: Vec<(Vec2, Vec2)> = groups
                    .iter()
                    .filter(|(key, _)| key / 8 == c)
                    .flat_map(|(_, l)| l.iter().copied())
                    .collect();
                view.flat = Some(flat_data(domain, &info, c, &starts));
            }
            return view;
        }
        for (idx, (_, list)) in groups.iter().enumerate() {
            let (x, y, u, v) = (list[0].0.x as f64, list[0].0.y as f64, list[0].1.x as f64, list[0].1.y as f64);
            if info.angles(x, y, u, v).is_none() {
                continue; // not a torus (genus ≥ 2)
            }
            for &st in list {
                view.trajectories.push(phase_trace(domain, &info, idx as u32, st, 120, 8));
            }
            view.highlights.push(phase_trace(domain, &info, idx as u32, list[0], 4, 24));
        }
        for fam in &info.families {
            for ((x, y, u, v), caustic) in boundary_states(&info, fam.component) {
                let Some(key) = info.surface_key(x, y, u, v) else { continue };
                let Some(idx) = groups.iter().position(|(k, _)| *k == key) else { continue };
                let Some((t1, t2)) = info.angles(x, y, u, v) else { continue };
                view.boundary.push((
                    PhasePoint {
                        x: x as f32,
                        y: y as f32,
                        theta: (v.atan2(u) / PI) as f32,
                        theta1: t1 as f32,
                        theta2: t2 as f32,
                        torus_index: idx as u32,
                    },
                    caustic,
                ));
            }
        }
        view
    }

    /// One-line description: `2 tori`, `1 genus-2 surface`, …
    pub fn summary(&self) -> String {
        if self.surfaces.is_empty() {
            return "empty level".into();
        }
        let tori = self.surfaces.iter().filter(|&&g| g == 1).count();
        let mut parts = Vec::new();
        if tori > 0 {
            parts.push(format!("{tori} {}", if tori == 1 { "torus" } else { "tori" }));
        }
        for &g in self.surfaces.iter().filter(|&&g| g > 1) {
            parts.push(format!("genus-{g} surface"));
        }
        parts.join(" + ")
    }
}

fn smoothstep(x: f32) -> f32 {
    let x = x.clamp(0.0, 1.0);
    x * x * (3.0 - 2.0 * x)
}

/// Fraction of the band between degenerate levels over which a torus thins.
const COLLAPSE_WINDOW: f32 = 0.35;

/// How far the tori are from degenerating at `s`: `(factor, nearest)`.
/// `factor ∈ [0, 1]` is 0 at a degenerate level (birth, death, split/merge on
/// the strip, where a libration shrinks to a point) and 1 mid-band; `nearest`
/// is the closest degenerate level. The renderer scales the tube by `factor`,
/// so sweeping `s` collapses the tori continuously.
pub fn collapse(markers: &[crate::molecule_view::LayerMarker], s: f32) -> (f32, Option<f32>) {
    let crit: Vec<f32> = markers
        .iter()
        .filter(|m| matches!(m.label, "birth" | "death" | "split/merge"))
        .map(|m| m.lam)
        .collect();
    let below = crit.iter().copied().filter(|&c| c <= s).reduce(f32::max);
    let above = crit.iter().copied().filter(|&c| c >= s).reduce(f32::min);
    let span = match (markers.first(), markers.last()) {
        (Some(a), Some(b)) => (b.lam - a.lam).max(1e-6),
        _ => 1.0,
    };
    let band = match (below, above) {
        (Some(lo), Some(hi)) if hi > lo => hi - lo,
        _ => span,
    };
    let mut f = 1.0;
    for c in below.iter().chain(above.iter()) {
        f *= smoothstep((s - c).abs() / (COLLAPSE_WINDOW * band));
    }
    let nearest = match (below, above) {
        (Some(lo), Some(hi)) => Some(if s - lo <= hi - s { lo } else { hi }),
        (x, y) => x.or(y),
    };
    (f, nearest)
}

/// The flat surface's morph: the handle shrinks with its own slivers (zero at
/// a genus jump, as in `pseudo::flat_morph`), the tube with [`collapse`].
pub fn flat_morph(geo: &LevelGeometry, collapse: f32) -> FlatMorph {
    let handle_t = if geo.d1 <= 0.0 || geo.d2 <= 0.0 {
        0.0
    } else {
        let r1 = geo.d1 / (0.5 * geo.u1_extent.max(1e-6));
        let r2 = geo.d2 / (0.5 * geo.u2_extent.max(1e-6));
        smoothstep(r1.min(r2))
    };
    FlatMorph { handle_t, tube_collapse: collapse }
}

/// The slider value `s = K/H` at which a caustic sits on the chart line `λ*`
/// (`Phi_zero_iff_line`: `K = Hλ* + k(a − λ*)(b − λ*)`).
pub fn critical_through(chart: &Chart, k: f64, h2: f64, lstar: f64) -> f64 {
    lstar + k / h2 * (chart.a - lstar) * (chart.b - lstar)
}

/// The slider value at which the two caustics merge (`Phi_complete_square`:
/// `Δ = (k(a+b) − H)² + 4k(K − kab) = 0`).
pub fn double_root(chart: &Chart, k: f64, h2: f64) -> Option<f64> {
    if k.abs() < 1e-12 {
        return None;
    }
    let q = k * (chart.a + chart.b) - h2;
    Some((k * chart.a * chart.b - q * q / (4.0 * k)) / h2)
}

/// Surface genera on the level `s`, sorted (the molecule's vertex type).
fn signature(chart: &Chart, k: f64, h2: f64, s: f64) -> Vec<u32> {
    let info = LevelInfo::new(chart, Level::new(chart, k, h2, s));
    let mut g = info.surfaces();
    g.sort();
    g
}

/// The molecule strip for spring constant `k`: every critical value of `s`
/// (a caustic through a chart line, or a double caustic), classified by the
/// surfaces just below and above it, plus regular levels in between.
pub fn markers(chart: &Chart, k: f32, h2: f64) -> Vec<crate::molecule_view::LayerMarker> {
    use crate::molecule_view::LayerMarker;
    let kf = k as f64;
    let mut crit: Vec<f64> = chart.lines().iter().map(|&l| critical_through(chart, kf, h2, l)).collect();
    if let Some(d) = double_root(chart, kf, h2) {
        crit.push(d);
    }
    crit.retain(|v| v.is_finite());
    crit.sort_by(f64::total_cmp);
    crit.dedup_by(|x, y| (*x - *y).abs() < 1e-5);
    let (Some(&lo), Some(&hi)) = (crit.first(), crit.last()) else {
        return vec![];
    };
    let span = (hi - lo).max(1e-6);
    let d = 1e-4 * span;
    // Keep only the critical values bordering a non-empty level.
    let mut marks: Vec<LayerMarker> = Vec::new();
    for &c in &crit {
        let below = signature(chart, kf, h2, c - d);
        let above = signature(chart, kf, h2, c + d);
        if below.is_empty() && above.is_empty() {
            continue;
        }
        let (label, kind) = if below.is_empty() {
            ("birth", TransitionKind::BirthA)
        } else if above.is_empty() {
            ("death", TransitionKind::DeathA)
        } else if below.len() != above.len() {
            ("split/merge", TransitionKind::SplitMerge)
        } else if below != above {
            ("genus jump", TransitionKind::GenusJump)
        } else {
            ("edge swap", TransitionKind::EdgeSwap)
        };
        marks.push(LayerMarker { lam: c as f32, label, kind });
    }
    const N: usize = 30;
    for i in 1..N {
        let s = lo + span * i as f64 / N as f64;
        if !signature(chart, kf, h2, s).is_empty() {
            marks.push(LayerMarker { lam: s as f32, label: "regular", kind: TransitionKind::EdgeSwap });
        }
    }
    marks.sort_by(|x, y| x.lam.total_cmp(&y.lam));
    marks.dedup_by(|x, y| (x.lam - y.lam).abs() < 1e-5 && x.label == "regular");
    marks
}
