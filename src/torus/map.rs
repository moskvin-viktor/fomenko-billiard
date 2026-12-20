//! The top-level phase-space → torus mapping.
//!
//! Maps one phase-space sample `(x, y, vx, vy)` to a point `(θ₁, θ₂,
//! torus_index)` on a Liouville torus.  Everything reduces to the single cubic
//!
//! ```text
//! w² = P(λ) = (a − λ)(b − λ)(λc − λ)
//! ```
//!
//! and the phases are built from its Abelian differentials `dλ/√P` via the
//! `Libration` quadrature tables.  This is a faithful port of the reference
//! implementation in `docs/math/liouville_tori.md`.

use crate::torus::confocal::{caustic, confocal, lam_dots, nu_angle, ConfocalParams, PhaseSample};
use crate::torus::oval::Oval;
use crate::torus::quadrature::Libration;

/// Per-trajectory cache of the precomputed `Libration`s.  `λc` is fixed along
/// a trajectory, so build the splines once and reuse them for every sample.
/// Each spline remembers the [`Oval`] it was built for and is rebuilt if asked
/// for a different one, so a cache reused across levels never returns a stale
/// phase table.
#[derive(Default)]
pub struct TorusCache {
    l1: Option<(Oval, Libration)>,
    l2: Option<(Oval, Libration)>,
}

impl TorusCache {
    /// Number of interpolation knots per `Libration`.  Higher = smoother phase
    /// but costlier to build (built once per trajectory, then O(log n) lookups).
    const KNOTS: usize = 512;

    fn get<'c>(slot: &'c mut Option<(Oval, Libration)>, oval: &Oval) -> &'c Libration {
        if slot.as_ref().is_none_or(|(o, _)| o != oval) {
            *slot = Some((*oval, Libration::new(oval, Self::KNOTS)));
        }
        &slot.as_ref().unwrap().1
    }

    /// The `λ₁` `Libration` on `oval`, built on first use.
    fn l1(&mut self, oval: &Oval) -> &Libration {
        Self::get(&mut self.l1, oval)
    }

    /// The `λ₂` `Libration` on `oval`, built on first use.
    fn l2(&mut self, oval: &Oval) -> &Libration {
        Self::get(&mut self.l2, oval)
    }
}

/// All the per-trajectory context `to_torus` needs, bundled so the hot mapping
/// takes two arguments instead of ten and the domain-shape parameters are never
/// re-derived or passed individually.
pub struct TorusParams<'a> {
    /// The confocal family `(a, b)`.
    pub confocal: &'a ConfocalParams,
    /// `λ₁` of the outer boundary (0 for the base ellipse).
    pub lam_wall: f32,
    /// `λ₂` of the hyperbola walls; `None` means the full ellipse.
    pub beta: Option<f32>,
    /// Separatrix tolerance for `|λc − b|`.
    pub sep_eps: f32,
    /// Reused quadrature cache (one per trajectory).
    pub cache: &'a mut TorusCache,
}

/// Values derived once per sample in `to_torus`, shared by the three case
/// functions so nothing is recomputed and the signatures stay small.
struct CaseParams {
    /// Confocal coordinates `(λ₁, λ₂)`.
    lam1: f32,
    lam2: f32,
    /// Caustic parameter `λc`.
    lc: f32,
    /// Time derivatives of `(λ₁, λ₂)`.
    d1: f32,
    d2: f32,
}

/// Map one phase-space sample to `(θ₁, θ₂, torus_index)`.
///
/// `params` carries the confocal family, the domain-shape parameters and the
/// per-trajectory cache, so the signature stays small and the expensive
/// `Libration` splines are built once per trajectory rather than per sample.
pub fn to_torus(s: &PhaseSample, params: &mut TorusParams) -> (f32, f32, u32) {
    let cf = params.confocal;
    let (lam1, lam2) = confocal(s.x, s.y, cf);
    let lc = caustic(s, cf);
    let (d1, d2) = lam_dots(s, lam1, lam2, cf);
    let root = CaseParams {
        lam1,
        lam2,
        lc,
        d1,
        d2,
    };

    // Separatrix: the torus degenerates here.  Return a sentinel index.
    if (lc - cf.b).abs() < params.sep_eps {
        return (0.0, 0.0, u32::MAX);
    }

    match params.beta {
        None if lc < cf.b => elliptic_full_ellipse(params, s, &root),
        Some(_) if lc < cf.b => elliptic_confocal_square(params, s, &root),
        _ => hyperbolic(params, s, &root),
    }
}

/// θ on a simple libration (wall ↔ turn, `k = 1`): `π w/W` on the increasing
/// branch, `2π − π w/W` on the decreasing one.
fn simple_angle(cache: &mut TorusCache, oval: &Oval, lam: f32, increasing: bool) -> f32 {
    debug_assert_eq!(oval.k(), 1);
    cache.l1(oval).theta(lam, increasing)
}

/// θ on a libration through a fold (`k = 2`): the unfolded phase
/// `u ∈ [0, 2W]` maps to `π u/(2W)`, mirrored on the decreasing branch.
fn folded_angle(lib: &Libration, u: f32, increasing: bool) -> f32 {
    let f = std::f32::consts::PI * u / (2.0 * lib.w_full);
    if increasing {
        f
    } else {
        2.0 * std::f32::consts::PI - f
    }
}

/// Case A — elliptic caustic on a full ellipse (no hyperbola walls): `β = None`.
/// `ν` circulates and the torus splits by the sign of the angular momentum.
fn elliptic_full_ellipse(
    params: &mut TorusParams,
    s: &PhaseSample,
    r: &CaseParams,
) -> (f32, f32, u32) {
    let cf = params.confocal;
    // A collapsed λ₁ oval (the caustic on the wall) is a single phase.
    let th1 = Oval::lambda1(cf, r.lc, params.lam_wall)
        .map_or(0.0, |o| simple_angle(params.cache, &o, r.lam1, r.d1 > 0.0));

    let th2 = nu_angle(s.x, s.y, r.lam1, cf).rem_euclid(2.0 * std::f32::consts::PI);
    let idx = if s.x * s.vy - s.y * s.vx > 0.0 { 0 } else { 1 };
    (th1, th2, idx)
}

/// Case C — elliptic caustic on a confocal square (`β` wall): folded libration.
/// The accessible region splits into an upper and lower part, split by `sign(y)`.
fn elliptic_confocal_square(
    params: &mut TorusParams,
    s: &PhaseSample,
    r: &CaseParams,
) -> (f32, f32, u32) {
    let cf = params.confocal;
    let th1 = Oval::lambda1(cf, r.lc, params.lam_wall)
        .map_or(0.0, |o| simple_angle(params.cache, &o, r.lam1, r.d1 > 0.0));

    // λ₂: wall β → fold at a (x = 0), unfolded by sign(x).
    let tau = if s.x >= 0.0 { 1.0 } else { -1.0 };
    let th2 = Oval::lambda2(cf, r.lc, params.beta).map_or(0.0, |o| {
        let l2 = params.cache.l2(&o);
        let u2 = l2.w_full - tau * l2.tail(r.lam2);
        folded_angle(l2, u2, tau * r.d2 > 0.0)
    });
    let idx = if s.y >= 0.0 { 0 } else { 1 };
    (th1, th2, idx)
}

/// Cases B / C-hyperbola — hyperbolic caustic: both coordinates fold, and the
/// accessible region is a single torus.
///
/// Angle convention: θ₁ is always the angle whose libration *collapses* at the
/// degenerate levels of the band (matching the elliptic cases, where θ₁ is the
/// wall–caustic libration).  Here that is the `λ₂` libration up to the fold at
/// `a` — its width vanishes as `λc → a` (focal axis).  The surviving `λ₁` cycle
/// (wall → b → wall) is θ₂.  With this convention the standard-donut embedder
/// can always render a collapse as the *tube* radius shrinking (torus thins
/// onto its equator ring) instead of the hole closing.
fn hyperbolic(params: &mut TorusParams, s: &PhaseSample, r: &CaseParams) -> (f32, f32, u32) {
    let cf = params.confocal;

    // λ₂ → fold at a: θ₁.  Its lower end (caustic, or the wall β when the
    // caustic lies outside the table) is decided by `Oval::lambda2`.
    let tau = if s.x >= 0.0 { 1.0 } else { -1.0 };
    let th1 = Oval::lambda2(cf, r.lc, params.beta).map_or(0.0, |o| {
        let h2 = params.cache.l2(&o);
        let u2 = h2.w_full - tau * h2.tail(r.lam2);
        folded_angle(h2, u2, tau * r.d2 > 0.0)
    });

    // λ₁: wall → fold at b (focal segment, y = 0) → wall: θ₂.
    let sig = if s.y >= 0.0 { 1.0 } else { -1.0 };
    let th2 = Oval::lambda1(cf, r.lc, params.lam_wall).map_or(0.0, |o| {
        let h1 = params.cache.l1(&o);
        let u1 = h1.w_full + sig * h1.tail(r.lam1);
        folded_angle(h1, u1, -sig * r.d1 > 0.0)
    });

    (th1, th2, 0)
}
