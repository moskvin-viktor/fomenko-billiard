//! Confocal coordinates and phase-space helpers.
//!
//! The confocal family `(a, b)` and a phase-space sample `(x, y, vx, vy)` are
//! the two values threaded through the torus mapping; the functions here convert
//! between them and the confocal-coordinate view `(λ₁, λ₂)` used by
//! [`crate::torus::map`].

/// The confocal family `(a, b)` the whole module works in.  Every quadric,
/// phase-space function and torus map lives in one such family, so threading a
/// single value instead of two scalars cuts the noise on every signature.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ConfocalParams {
    pub a: f32,
    pub b: f32,
}

impl ConfocalParams {
    pub fn new(a: f32, b: f32) -> Self {
        Self { a, b }
    }

    /// The confocal family in which every billiard in this crate lives
    /// (`a = 4.0`, `b = 1.0`).  This is the single source of truth for the
    /// family; everything else derives from it.
    pub fn standard() -> Self {
        Self::new(4.0, 1.0)
    }
}

/// A point in phase space: position `(x, y)` and velocity `(vx, vy)`.
/// Used so sampled points are not passed as a jumble of positional scalars.
#[derive(Clone, Copy, Debug)]
pub struct PhaseSample {
    pub x: f32,
    pub y: f32,
    pub vx: f32,
    pub vy: f32,
}

impl PhaseSample {
    pub fn new(x: f32, y: f32, vx: f32, vy: f32) -> Self {
        Self { x, y, vx, vy }
    }
}

/// Confocal coordinates `(λ₁, λ₂)` with `λ₁ ≤ b ≤ λ₂ ≤ a`, as roots of
/// `λ² − (a + b − x² − y²)λ + (ab − bx² − ay²) = 0`.
///
/// Sign-safe near the foci, where the discriminant `(λ₂ − λ₁)²` vanishes:
/// compute the larger-magnitude root by the standard formula and get the
/// other from the product `q / λ_big`.
pub fn confocal(x: f32, y: f32, cf: &ConfocalParams) -> (f32, f32) {
    crate::geom::confocal_coords(cf.a, cf.b, x, y)
    }

/// Caustic parameter `λc`.  Normalizes `v`, so any speed is fine.
pub fn caustic(s: &PhaseSample, cf: &ConfocalParams) -> f32 {
    crate::geom::caustic(cf.a, cf.b, (s.x, s.y), (s.vx, s.vy))
    }

/// Unfolded angle around the ellipse `λ = λ₁`.  Exact:
/// `x = √(a − λ₁) cos ν`, `y = √(b − λ₁) sin ν`.
pub fn nu_angle(x: f32, y: f32, lam1: f32, cf: &ConfocalParams) -> f32 {
    let cx = (cf.a - lam1).max(1e-30).sqrt();
    let cy = (cf.b - lam1).max(1e-30).sqrt();
    (y / cy).atan2(x / cx)
}

/// Time derivatives of the confocal coordinates, by implicit differentiation
/// of the quadratic — no square roots, no branch ambiguity.
pub fn lam_dots(s: &PhaseSample, lam1: f32, lam2: f32, cf: &ConfocalParams) -> (f32, f32) {
    crate::geom::lam_dots(cf.a, cf.b, (s.x, s.y), (s.vx, s.vy), lam1, lam2)
    }
