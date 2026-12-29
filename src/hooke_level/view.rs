//! View assembly, sampling, collapse factors, and molecule markers for Hooke
//! levels.

use super::flat::{flat_data, FlatData};
use super::libration::LevelInfo;
use super::{Chart, Level, EPS};
use crate::domain::Domain;
use crate::molecule::TransitionKind;
use crate::phase3d::PhasePoint;
use crate::pseudo::morph::smoothstep;
use macroquad::prelude::*;
use std::f64::consts::PI;

/// Sample midpoint states along a Hooke trace and map each through `emit`.
pub(crate) fn sample_hooke_trace<T>(
    domain: &Domain,
    start: (Vec2, Vec2),
    k: f32,
    bounces: usize,
    per_arc: usize,
    mut emit: impl FnMut((f64, f64), (f64, f64)) -> Option<T>,
) -> Vec<T> {
    let mut out = Vec::new();
    for arc in crate::hooke::trace(domain, start.0, start.1, k, bounces) {
        for i in 0..per_arc {
            let (q, w) =
                arc.flight
                    .advance(arc.p, arc.v, arc.t * (i as f64 + 0.5) / per_arc as f64);
            if let Some(item) = emit(q, w) {
                out.push(item);
            }
        }
    }
    out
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
    let (f1, f2) = fam.map_or(((false, false), (false, false)), |f| {
        (f.l1.fold_ends(), f.l2.fold_ends())
    });
    let mut out = Vec::new();
    for (first, v, fold) in [
        (true, lo1, f1.0),
        (true, hi1, f1.1),
        (false, lo2, f2.0),
        (false, hi2, f2.1),
    ] {
        if !fold {
            out.push((first, v, is_root(v)));
        }
    }
    // Interior chart lines of a non-rectangular component (the L's walls
    // at the reflex corner) are walls too.
    for &x in &info.grid.xs {
        if x > lo1 + EPS && x < hi1 - EPS {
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
pub(crate) fn boundary_states(info: &LevelInfo, c: u32) -> Vec<((f64, f64, f64, f64), bool)> {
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
                let Some(key) = info.surface_key(x, y, u, v) else {
                    continue;
                };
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
            *list = (0..per_surface)
                .map(|i| list[(i as f32 * step) as usize])
                .collect();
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
    sample_hooke_trace(
        domain,
        start,
        info.level.k as f32,
        bounces,
        per_arc,
        |q, w| {
            info.angles(q.0, q.1, w.0, w.1).map(|(t1, t2)| PhasePoint {
                x: q.0 as f32,
                y: q.1 as f32,
                theta: (w.1.atan2(w.0) / PI) as f32,
                theta1: t1 as f32,
                theta2: t2 as f32,
                torus_index: key_index,
            })
        },
    )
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
            starts: groups
                .iter()
                .filter_map(|(_, l)| l.first().copied())
                .collect(),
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
            let best = (0..info.grid.genus.len() as u32)
                .max_by_key(|&c| (info.grid.genus[c as usize], u32::MAX - c));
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
            let (x, y, u, v) = (
                list[0].0.x as f64,
                list[0].0.y as f64,
                list[0].1.x as f64,
                list[0].1.y as f64,
            );
            if info.angles(x, y, u, v).is_none() {
                continue; // not a torus (genus ≥ 2)
            }
            for &st in list {
                view.trajectories
                    .push(phase_trace(domain, &info, idx as u32, st, 120, 8));
            }
            view.highlights
                .push(phase_trace(domain, &info, idx as u32, list[0], 4, 24));
        }
        for fam in &info.families {
            for ((x, y, u, v), caustic) in boundary_states(&info, fam.component) {
                let Some(key) = info.surface_key(x, y, u, v) else {
                    continue;
                };
                let Some(idx) = groups.iter().position(|(k, _)| *k == key) else {
                    continue;
                };
                let Some((t1, t2)) = info.angles(x, y, u, v) else {
                    continue;
                };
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
            parts.push(format!(
                "{tori} {}",
                if tori == 1 { "torus" } else { "tori" }
            ));
        }
        for &g in self.surfaces.iter().filter(|&&g| g > 1) {
            parts.push(format!("genus-{g} surface"));
        }
        parts.join(" + ")
    }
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
    let mut crit: Vec<f64> = chart
        .lines()
        .iter()
        .map(|&l| critical_through(chart, kf, h2, l))
        .collect();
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
        marks.push(LayerMarker {
            lam: c as f32,
            label,
            kind,
        });
    }
    const N: usize = 30;
    for i in 1..N {
        let s = lo + span * i as f64 / N as f64;
        if !signature(chart, kf, h2, s).is_empty() {
            marks.push(LayerMarker {
                lam: s as f32,
                label: "regular",
                kind: TransitionKind::EdgeSwap,
            });
        }
    }
    marks.sort_by(|x, y| x.lam.total_cmp(&y.lam));
    marks.dedup_by(|x, y| (x.lam - y.lam).abs() < 1e-5 && x.label == "regular");
    marks
}
