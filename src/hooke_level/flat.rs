//! Flat (translation-surface) data and morph parameters for in-quadrant Hooke
//! tables.

use super::libration::{Fold, LevelInfo, Libration};
use super::view::{boundary_states, sample_hooke_trace};
use super::chart_point;
use crate::domain::Domain;
use crate::pseudo::morph::smoothstep;
use crate::pseudo::{FlatMorph, FlatPhasePoint, LevelGeometry};
use macroquad::prelude::*;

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

pub(crate) fn flat_data(
    domain: &Domain,
    info: &LevelInfo,
    c: u32,
    starts: &[(Vec2, Vec2)],
) -> FlatData {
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
        sample_hooke_trace(domain, st, lv.k as f32, bounces, per_arc, |q, w| {
            flat_pt(q.0, q.1, w.0, w.1)
        })
    };
    let trajectories = starts.iter().map(|&st| trace(st, 120, 8)).collect();
    let highlights = starts
        .first()
        .map(|&st| vec![trace(st, 4, 24)])
        .unwrap_or_default();
    let boundary = boundary_states(info, c)
        .into_iter()
        .filter_map(|((x, y, u, v), ca)| flat_pt(x, y, u, v).map(|p| (p, ca)))
        .collect();

    // Geometry from the component's cells (as `pseudo::level_geometry`):
    // spine up to the reflex line, handle beyond it over the attach band.
    let inc = |i: usize, j: usize| {
        g.labels
            .get(i)
            .and_then(|r| r.get(j))
            .copied()
            .flatten()
            == Some(c)
    };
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
            let n = [
                inc(vi - 1, vj - 1),
                inc(vi, vj - 1),
                inc(vi - 1, vj),
                inc(vi, vj),
            ]
            .iter()
            .filter(|&&x| x)
            .count();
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
            let (attach, d1, d2) = if lo <= hi {
                ((lo, hi), b1 - split, hi - lo)
            } else {
                ((a2, a2), 0.0, 0.0)
            };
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
    FlatData {
        geo,
        trajectories,
        highlights,
        boundary,
    }
}

/// The flat surface's morph: the handle shrinks with its own slivers (zero at
/// a genus jump, as in `pseudo::flat_morph`), the tube with [`super::collapse`].
pub fn flat_morph(geo: &LevelGeometry, collapse: f32) -> FlatMorph {
    let handle_t = if geo.d1 <= 0.0 || geo.d2 <= 0.0 {
        0.0
    } else {
        let r1 = geo.d1 / (0.5 * geo.u1_extent.max(1e-6));
        let r2 = geo.d2 / (0.5 * geo.u2_extent.max(1e-6));
        smoothstep(r1.min(r2))
    };
    FlatMorph {
        handle_t,
        tube_collapse: collapse,
    }
}
