/-
Rotation number of a Liouville torus (`docs/math/liouville_tori.md` §6).

The torus angles of `torus::to_torus` are `θᵢ = π·uᵢ/(kᵢWᵢ)` on the increasing
branch and `2π − …` on the decreasing one, where `uᵢ` is the (unfolded) phase
`w(λᵢ)`, `Wᵢ` its half-period and `kᵢ = 1` for a simple libration, `2` for one
through a fold. Along the flow each angle therefore advances at rate
`π|dwᵢ/dt|/(kᵢWᵢ)`, and `phase_rates` says `|dw₁/dt| = |dw₂/dt|`. Hence:

* **The orbit is a straight line on the torus** (`orbit_is_straight`), slope
  `ρ = k₂W₂/(k₁W₁)` (`slope_of_equal_rates`) — the phase angles linearise the
  orbits; only the time parametrisation is non-uniform (`liouville_tori.md`
  calls the time-parametrised curve "wiggly"; its image is a line).
* **Wall-hit counts**: a coordinate whose oval runs wall → (turn or fold) →
  wall advances its phase by `2Wᵢ` between consecutive hits of its walls, so
  the ratio of ellipse-wall to hyperbola-wall hits tends to `W₂/W₁`
  (`hit_ratio`).

* **Rational slope closes every orbit** (`closes_of_rational`): if `ρ = p/q`,
  after `q` turns of `θ₂` the angle `θ₁` has made `p` — the periodic levels
  of the rotation axis (`src/rotation.rs`).

Not formalised: the true action variables `Iⱼ = (1/2π)∮ p dλ` and the
time-linearising angles `∂S/∂Iⱼ`. The rotation number they give is the same
`ρ` — it is a property of the orbit, not of the chart.

Rust property tests: `tests/lean_spec.rs` (module `rotation_spec`).
-/
import Mathlib

open Filter Topology

namespace BilliardSpec

/-- Two angles whose rates stay in fixed proportion trace a straight line. -/
theorem orbit_is_straight {θ₁ θ₂ r₁ r₂ : ℝ → ℝ} {c : ℝ}
    (h₁ : ∀ t, HasDerivAt θ₁ (r₁ t) t) (h₂ : ∀ t, HasDerivAt θ₂ (r₂ t) t)
    (hr : ∀ t, r₁ t = c * r₂ t) (t : ℝ) :
    θ₁ t - θ₁ 0 = c * (θ₂ t - θ₂ 0) := by
  have hd : ∀ s, HasDerivAt (fun s => θ₁ s - c * θ₂ s) 0 s := by
    intro s
    have := (h₁ s).sub ((h₂ s).const_mul c)
    rwa [hr s, sub_self] at this
  have := is_const_of_deriv_eq_zero (fun s => (hd s).differentiableAt)
    (fun s => (hd s).deriv) t 0
  linarith

/-- The angle rates `π q/(kᵢWᵢ)` built from one common phase rate `q`
(`phase_rates`) are in the fixed ratio `ρ = k₂W₂/(k₁W₁)`. -/
theorem slope_of_equal_rates {k₁ k₂ W₁ W₂ q : ℝ} (h₂ : k₂ * W₂ ≠ 0) :
    Real.pi * q / (k₁ * W₁) = (k₂ * W₂ / (k₁ * W₁)) * (Real.pi * q / (k₂ * W₂)) := by
  rw [div_mul_div_comm, mul_comm (k₂ * W₂), mul_div_mul_right _ _ h₂]

/-- **Hit-count ratio → `W₂/W₁`.** If the common phase has advanced by `T`,
coordinate `i` has completed `⌊T/(2Wᵢ)⌋` wall-to-wall periods. -/
theorem hit_ratio {W₁ W₂ : ℝ} (h₁ : 0 < W₁) (h₂ : 0 < W₂) :
    Tendsto (fun T : ℝ => (⌊T / (2 * W₁)⌋₊ : ℝ) / ⌊T / (2 * W₂)⌋₊) atTop (𝓝 (W₂ / W₁)) := by
  have l : ∀ {W : ℝ}, 0 < W →
      Tendsto (fun T : ℝ => (⌊T / (2 * W)⌋₊ : ℝ) / T) atTop (𝓝 (1 / (2 * W))) := by
    intro W hW
    have := tendsto_nat_floor_mul_div_atTop (R := ℝ) (a := 1 / (2 * W)) (by positivity)
    refine this.congr (fun T => ?_)
    congr 3; ring
  have hq := (l h₁).div (l h₂) (by positivity)
  have hlim : 1 / (2 * W₁) / (1 / (2 * W₂)) = W₂ / W₁ := by field_simp
  rw [hlim] at hq
  refine hq.congr' ?_
  filter_upwards [eventually_gt_atTop 0] with T hT
  simp only [Pi.div_apply]
  rw [div_div_div_cancel_right₀ hT.ne']

/-- **Rational slope ⇒ closed orbit** (Poncelet's porism). On a straight orbit
(`orbit_is_straight`) of slope `ρ = p/q`, by the time `θ₂` has made `q` full
turns `θ₁` has made exactly `p`: the orbit is back where it started. Nothing
here depends on the starting point, so on such a level *every* orbit closes
with the same period. Rust: `rotation::periodic_levels`, and
`tests/periodic_orbits.rs` traces the billiard to check the closure. -/
theorem closes_of_rational {θ₁ θ₂ : ℝ → ℝ} {p q : ℕ} {T : ℝ} (hq : q ≠ 0)
    (hline : θ₁ T - θ₁ 0 = ((p : ℝ) / q) * (θ₂ T - θ₂ 0))
    (hturns : θ₂ T - θ₂ 0 = 2 * Real.pi * q) :
    θ₁ T - θ₁ 0 = 2 * Real.pi * p := by
  have hq' : (q : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr hq
  rw [hline, hturns]
  calc (p : ℝ) / q * (2 * Real.pi * q) = 2 * Real.pi * p * ((q : ℝ) / q) := by ring
    _ = 2 * Real.pi * p := by rw [div_self hq', mul_one]

end BilliardSpec
