/-
The Abelian phase behind the torus angles (`docs/math/liouville_tori.md` §3
"Separation", "Time is not the phase", §6).

`w(λ) = ∫_c^λ dλ'/√P(λ')` on an oval of `P(λ) = (a − λ)(b − λ)(Λ − λ)`; the
torus angles are `θᵢ = π w(λᵢ)/W`. What makes `(θ₁, θ₂)` a torus chart with a
well-defined winding is the separation of variables: along the flow the two
phases advance at the **same** rate,

    |d/dt w(λ₁(t))| = |d/dt w(λ₂(t))| = 2|v| / |λ₁ − λ₂|,

so `dλ₁/√P(λ₁) = ± dλ₂/√P(λ₂)` (Jacobi). Time itself is *not* the phase (the
`|λ₁ − λ₂|` factor).

Rust counterparts:
    w(λ), W                      -- torus::quadrature::Libration::{w, w_full}
    θᵢ                           -- torus::map::to_torus

Rust property tests: `tests/lean_spec.rs` (module `phase_spec`).
-/
import BilliardSpec.Chart

open Real Set Filter Topology intervalIntegral MeasureTheory

namespace BilliardSpec

variable (a b : ℝ)

/-- The phase integrand `1/√P`. -/
noncomputable def phaseDensity (Λ lam : ℝ) : ℝ := 1 / √(Pc a b Λ lam)

/-- `w(λ) = ∫_c^λ dλ'/√P(λ')`. -/
noncomputable def phase (Λ c lam : ℝ) : ℝ := ∫ s in c..lam, phaseDensity a b Λ s

theorem continuousOn_phaseDensity (Λ : ℝ) :
    ContinuousOn (phaseDensity a b Λ) {s | 0 < Pc a b Λ s} := by
  intro s hs
  have hc : Continuous fun s => Pc a b Λ s := by unfold Pc; fun_prop
  apply ContinuousAt.continuousWithinAt
  unfold phaseDensity
  exact continuousAt_const.div (Real.continuous_sqrt.continuousAt.comp hc.continuousAt)
    (Real.sqrt_ne_zero'.mpr hs)

theorem isOpen_pos (Λ : ℝ) : IsOpen {s | 0 < Pc a b Λ s} := by
  have hc : Continuous fun s => Pc a b Λ s := by unfold Pc; fun_prop
  exact isOpen_lt continuous_const hc

/-- **FTC:** inside an oval (`P > 0` on `[c, λ]`), `w' = 1/√P`. This is the
derivative `Libration::w` tabulates. -/
theorem hasDerivAt_phase {Λ c lam : ℝ} (h : uIcc c lam ⊆ {s | 0 < Pc a b Λ s}) :
    HasDerivAt (phase a b Λ c) (phaseDensity a b Λ lam) lam := by
  have hU := isOpen_pos a b Λ
  have hf := continuousOn_phaseDensity a b Λ
  have hlam : lam ∈ {s | 0 < Pc a b Λ s} := h right_mem_uIcc
  exact integral_hasDerivAt_right ((hf.mono h).intervalIntegrable)
    (hf.stronglyMeasurableAtFilter hU lam hlam) (hf.continuousAt (hU.mem_nhds hlam))

/-- `|λ̇|·|λ₁ − λ₂| = 2√(P(λ))·|v|` from the squared chart-speed law. -/
theorem abs_rate {d Δ P E : ℝ} (hP : 0 ≤ P) (h : (d * Δ) ^ 2 = 4 * (P * E)) :
    |d| * |Δ| = 2 * √P * √E := by
  rw [← abs_mul, ← Real.sqrt_sq_eq_abs, h, Real.sqrt_mul (by norm_num),
    Real.sqrt_mul hP, show √(4 : ℝ) = 2 by
      rw [show (4 : ℝ) = 2 ^ 2 by norm_num]; exact Real.sqrt_sq (by norm_num)]
  ring

/-- **Equal phase rates (separation of variables).** Let `λ₁(t), λ₂(t)` be the
confocal coordinates along a motion of speed `√E`, obeying the chart-speed law
`(λ̇ᵢ (λ₁ − λ₂))² = 4 P(λᵢ) E` (`lamDot` + `chart_speed_sq`), each strictly inside
its oval. Then both phases advance at rate `2√E / |λ₁ − λ₂|`. -/
theorem phase_rates {Λ c₁ c₂ t d₁ d₂ E : ℝ} {l₁ l₂ : ℝ → ℝ}
    (hd₁ : HasDerivAt l₁ d₁ t) (hd₂ : HasDerivAt l₂ d₂ t)
    (hne : l₁ t ≠ l₂ t)
    (s₁ : (d₁ * (l₁ t - l₂ t)) ^ 2 = 4 * (Pc a b Λ (l₁ t) * E))
    (s₂ : (d₂ * (l₁ t - l₂ t)) ^ 2 = 4 * (Pc a b Λ (l₂ t) * E))
    (o₁ : uIcc c₁ (l₁ t) ⊆ {s | 0 < Pc a b Λ s})
    (o₂ : uIcc c₂ (l₂ t) ⊆ {s | 0 < Pc a b Λ s}) :
    HasDerivAt (fun s => phase a b Λ c₁ (l₁ s)) (phaseDensity a b Λ (l₁ t) * d₁) t ∧
    HasDerivAt (fun s => phase a b Λ c₂ (l₂ s)) (phaseDensity a b Λ (l₂ t) * d₂) t ∧
    |phaseDensity a b Λ (l₁ t) * d₁| = 2 * √E / |l₁ t - l₂ t| ∧
    |phaseDensity a b Λ (l₂ t) * d₂| = 2 * √E / |l₁ t - l₂ t| := by
  have p₁ : 0 < Pc a b Λ (l₁ t) := o₁ right_mem_uIcc
  have p₂ : 0 < Pc a b Λ (l₂ t) := o₂ right_mem_uIcc
  have hΔ : 0 < |l₁ t - l₂ t| := abs_pos.mpr (sub_ne_zero.mpr hne)
  have key : ∀ {d P : ℝ}, 0 < P → (d * (l₁ t - l₂ t)) ^ 2 = 4 * (P * E) →
      |1 / √P * d| = 2 * √E / |l₁ t - l₂ t| := by
    intro d P hP hs
    have r := abs_rate hP.le hs
    have hsP : 0 < √P := Real.sqrt_pos.mpr hP
    rw [abs_mul, abs_of_pos (by positivity : (0 : ℝ) < 1 / √P)]
    field_simp
    linarith
  refine ⟨(hasDerivAt_phase a b o₁).comp t hd₁, (hasDerivAt_phase a b o₂).comp t hd₂,
    key p₁ s₁, key p₂ s₂⟩

/-- The chart-speed law used by `phase_rates`, from the chart theorems: with
`λ̇₁ = 2G₁/(λ₁ − λ₂)` and `G₁² = P(λ₁)|v|²`. -/
theorem chart_rate_sq {Λ lam lam' x y u v d : ℝ} (hQ : Q a b lam x y = 0)
    (hF : F a b x y u v = Λ * energy u v) (hne : lam ≠ lam')
    (hd : d = 2 * G a b lam x y u v / (lam - lam')) :
    (d * (lam - lam')) ^ 2 = 4 * (Pc a b Λ lam * energy u v) := by
  have hne' : lam - lam' ≠ 0 := sub_ne_zero.mpr hne
  rw [hd, div_mul_cancel₀ _ hne', mul_pow, chart_speed_sq a b hQ hF]
  ring

end BilliardSpec
