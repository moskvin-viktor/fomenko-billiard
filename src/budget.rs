//! Floating-point budget for the conservation of `Λ` across one bounce.
//!
//! Over ℝ, flight and reflection off any confocal quadric conserve `Λ` exactly
//! (Lean: `Integral.integrals_conserved`). In `f32` each bounce's change in
//! `Λ` splits *exactly* into four terms (`Perturbation.lean`), each computable
//! from quantities the bounce already has:
//!
//! 1. the hit is off the ray `p + s·v̂` — `F_shift`: `|ΔL|(2|L| + |ΔL|)`;
//! 2. the hit is off the wall — `F_reflect_off_wall`: `|coef|·|Q(hit)|`;
//! 3. the reflected direction is rounded — `F_dir_bound`:
//!    `δ·(2a + 2b + 2(|x| + |y|)²)`;
//! 4. the nudge off the wall is off the new ray — `F_shift` again.
//!
//! The budget explains *any* residuals, so on its own it cannot tell a sloppy
//! `reflect` from a correct one. [`Check::ok`] therefore also holds the two
//! residuals the code controls to their proved per-operation bounds
//! (`Rounding.lean`): the reflected velocity within `reflectBound u e₄ V` of
//! the exact mirror image (`reflect_error`), and the hit within the
//! `offline_error` bound of the exact ray.
//!
//! [`Bounce::check`] evaluates the observed change and the budget in `f64`.
//! `Domain::trace` asserts it in debug builds, so any change that breaks the
//! accuracy of `intersect` / `reflect` fails in every debug run that traces a
//! confocal table — not just in `tests/lean_spec.rs`.

use crate::generated::spec;
use crate::quadratic::ConfocalQuadric;
use macroquad::prelude::*;

/// One bounce: from `p` with velocity `v`, hit the wall `curve` at `hit`,
/// leave with `v2` from the nudged point `p2`.
pub struct Bounce<'a> {
    pub curve: &'a ConfocalQuadric,
    pub p: Vec2,
    pub v: Vec2,
    /// Ray parameter of the hit: `hit = p + (v/|v|)·t`.
    pub t: f32,
    pub hit: Vec2,
    pub v2: Vec2,
    pub p2: Vec2,
}

/// The observed `|ΔΛ|` of a bounce and its budget.
#[derive(Clone, Copy, Debug)]
pub struct Check {
    pub observed: f64,
    pub budget: f64,
    /// `max_i |v2_i − R(v)_i|` against the exact mirror `R` (0 at a corner).
    pub reflect_err: f64,
    /// `reflectBound u e₄ V`.
    pub reflect_bound: f64,
    /// `|(hit − p) × v̂|`.
    pub offray: f64,
    /// `offline_error`'s bound.
    pub offray_bound: f64,
}

impl Check {
    pub fn ok(&self) -> bool {
        let le = |x: f64, b: f64| x <= b * (1.0 + 1e-9) + 1e-12;
        le(self.observed, self.budget)
            && le(self.reflect_err, self.reflect_bound)
            && le(self.offray, self.offray_bound)
    }
}

/// Unit roundoff of `f32`.
const U: f64 = 1.0 / (1u64 << 24) as f64;

fn f64v(v: Vec2) -> (f64, f64) {
    (v.x as f64, v.y as f64)
}

fn unit(v: Vec2) -> (f64, f64) {
    let (x, y) = f64v(v);
    let n = (x * x + y * y).sqrt();
    (x / n, y / n)
}

impl Bounce<'_> {
    /// Every formula below is generated from the Lean definition it names
    /// (`crate::generated::spec`), so the check evaluates exactly the
    /// proved expressions.
    pub fn check(&self) -> Check {
        let (a, b) = (self.curve.a_param as f64, self.curve.b_param as f64);
        let lam = self.curve.lambda as f64;
        let (pf, hf, p2f) = (f64v(self.p), f64v(self.hit), f64v(self.p2));
        let (vh, vh2) = (unit(self.v), unit(self.v2));
        let caustic = |p: (f64, f64), v: (f64, f64)| {
            spec::f(a, b, p.0, p.1, v.0, v.1) / spec::energy(v.0, v.1)
        };
        let (x, y) = hf;

        // (1) flight to an off-ray hit — `F_shift_le`.
        let b1 = spec::shift_budget(pf.0, pf.1, hf.0, hf.1, vh.0, vh.1);
        // (2) exact mirror in ∇Q at the (off-wall) hit — `F_reflect_off_wall`.
        let (nx, ny) = (spec::grad_x(b, lam, x), spec::grad_y(a, lam, y));
        let mirror = (
            spec::reflect_x(nx, ny, vh.0, vh.1),
            spec::reflect_y(nx, ny, vh.0, vh.1),
        );
        let b2 =
            spec::off_wall_coef(a, b, lam, x, y, vh.0, vh.1).abs() * spec::q(a, b, lam, x, y).abs();
        // (3) rounded reflection vs the exact mirror (or a π/2-corner
        //     retro-reflection, which conserves Λ exactly) — `F_dir_bound`.
        let delta = |r: (f64, f64)| (vh2.0 - r.0).abs().max((vh2.1 - r.1).abs());
        let dmin = delta(mirror).min(delta((-vh.0, -vh.1)));
        let b3 = spec::dir_budget(a, b, x, y, dmin);
        // (4) the nudge off the wall along v2 — `F_shift_le`.
        let b4 = spec::shift_budget(hf.0, hf.1, p2f.0, p2f.1, vh2.0, vh2.1);

        // Proved residual bounds — `reflect_error`, `offline_error`.
        let e = spec::e4(U);
        let (vx, vy) = f64v(self.v);
        let r = (
            spec::reflect_x(nx, ny, vx, vy),
            spec::reflect_y(nx, ny, vx, vy),
        );
        let reflect_err = if self.v2 == -self.v {
            0.0
        } else {
            (self.v2.x as f64 - r.0)
                .abs()
                .max((self.v2.y as f64 - r.1).abs())
        };
        let offray = ((hf.0 - pf.0) * vh.1 - (hf.1 - pf.1) * vh.0).abs();

        Check {
            observed: (caustic(p2f, vh2) - caustic(pf, vh)).abs(),
            budget: b1 + b2 + b3 + b4,
            reflect_err,
            reflect_bound: spec::reflect_bound(U, e, vx.abs().max(vy.abs())),
            offray,
            offray_bound: spec::offline_bound(U, e, self.t as f64, vh.0, vh.1, pf.0, pf.1),
        }
    }
}
