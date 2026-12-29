//! Levels of the Hooke billiard: start points, Liouville tori and the molecule
//! strip for `k ≠ 0`.
//!
//! Lean: `BilliardSpec/Hooke.lean` (separated equation, accessible region,
//! caustics = roots of `Φ`) and `BilliardSpec/HookeGenus.lean` (genus of the
//! table cut by the libration box, critical lines).
//!
//! **Level.** The energy `2h = H` is a parameter (the app's default is
//! [`energy_for`], scaled by its energy keys) and the slider value is `s = K/H`.
//! At `k = 0` this is the caustic parameter `Λ` of the free billiard
//! (`Φ(λ) = H(Λ − λ)`).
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

mod flat;
mod libration;
mod view;

pub use flat::{flat_morph, FlatData};
pub use libration::{Fold, LevelInfo, Libration, TorusFamily};
pub use view::{
    collapse, critical_through, double_root, markers, phase_trace, starts_by_surface, HookeView,
};

use crate::confocal::ConfocalStructure;
use crate::domain::Domain;
use crate::generated::spec;
use crate::molecule::grid::{components, topology, Grid};
use crate::table::Table;

pub(crate) const EPS: f64 = 1e-6;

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

pub(crate) fn cell_index(lines: &[f64], x: f64) -> Option<usize> {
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
        Self {
            a: chart.a,
            b: chart.b,
            k,
            h2,
            kv: s * h2,
        }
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
        let mut r = crate::hooke::quadratic_roots(
            -self.k,
            self.k * (self.a + self.b) - self.h2,
            self.kv - self.k * self.a * self.b,
        );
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
        Self {
            xs,
            ys,
            inside,
            labels,
            genus: topo.genus,
        }
    }

    /// Component of the chart point; a point on a cell edge (a turning point
    /// on the caustic, a hit on a wall) belongs to the accessible side.
    pub fn component_at(&self, l1: f64, l2: f64) -> Option<u32> {
        const D: f64 = 1e-6;
        for d1 in [0.0, -D, D] {
            for d2 in [0.0, -D, D] {
                let (Some(i), Some(j)) =
                    (cell_index(&self.xs, l1 + d1), cell_index(&self.ys, l2 + d2))
                else {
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
