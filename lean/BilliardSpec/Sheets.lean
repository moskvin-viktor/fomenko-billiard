/-
The four-sheet model *is* the level set, on every open stratum.

For a chart point `(λ₁, λ₂)` with `λ₁ < b < λ₂ < a` and a sign pair
`σ = (σ₁, σ₂) ∈ {±1}²`, the **sheet map**

    Φ(λ₁, λ₂, σ) = ( x, y,  σ₁√P(λ₁)·g₁/|g₁|² + σ₂√P(λ₂)·g₂/|g₂|² )

with `x = √((a−λ₁)(a−λ₂)/(a−b))`, `y = √((b−λ₁)(b−λ₂)/(b−a))` (first quadrant)
and `gᵢ = ((b−λᵢ)x, (a−λᵢ)y)` (half of `∇Q_λᵢ`):

* lands on the level set: unit speed and `F = Λ` (`sheet_on_level`) — the
  speed is automatic: `P(λ₁)/|g₁|² + P(λ₂)/|g₂|² = 1`;
* hits every level-set velocity at that point, exactly once
  (`sheet_complete`, `sheet_injective`): the fibre is the four sheets;
* has chart velocities `Gᵢ = σᵢ√P(λᵢ)` (`sheet_G`);
* is continuous on the open stratum (`continuousOn_sheet`), with continuous
  inverse chart `(x, y) ↦ (λ₁, λ₂)` (`continuous_chart`, `chart_sheet`).

Boundary identifications — exactly the gluing rules of `Genus.lean`:

* **caustic** `λᵢ = Λ`: sheets `σᵢ = ±` coincide (`sheets_merge_at_caustic`);
* **wall** `λ₁ = const`: the billiard reflection maps sheet `(σ₁, σ₂)` to
  `(−σ₁, σ₂)` (`wall_glues_sheets`), and likewise for `λ₂`.

Rust counterparts:
    four velocities at a point  -- level::fibre
    chart                        -- torus::confocal::confocal
-/
import BilliardSpec.Chart

open Real

set_option linter.unusedSectionVars false

namespace BilliardSpec

variable (a b : ℝ)

/-- First-quadrant point of a chart point. -/
noncomputable def ptX (l₁ l₂ : ℝ) : ℝ := √(cornerX2 a b l₁ l₂)
noncomputable def ptY (l₁ l₂ : ℝ) : ℝ := √(cornerY2 a b l₁ l₂)

/-- `|g_λ|²` at the chart point. -/
theorem g_normsq {l₁ l₂ x y : ℝ} (hab : a ≠ b)
    (hx : x ^ 2 = cornerX2 a b l₁ l₂) (hy : y ^ 2 = cornerY2 a b l₁ l₂) :
    ((b - l₁) * x) ^ 2 + ((a - l₁) * y) ^ 2 = (a - l₁) * (b - l₁) * (l₂ - l₁) ∧
    ((b - l₂) * x) ^ 2 + ((a - l₂) * y) ^ 2 = (a - l₂) * (b - l₂) * (l₁ - l₂) := by
  have h1 : a - b ≠ 0 := sub_ne_zero.mpr hab
  have h2 : b - a ≠ 0 := sub_ne_zero.mpr hab.symm
  simp only [mul_pow, hx, hy, cornerX2, cornerY2]
  constructor <;> field_simp <;> ring

/-- The sheet velocity, x- and y-components. -/
noncomputable def sheetU (Λ l₁ l₂ s₁ s₂ : ℝ) : ℝ :=
  s₁ * √(Pc a b Λ l₁) * ((b - l₁) * ptX a b l₁ l₂) / ((a - l₁) * (b - l₁) * (l₂ - l₁))
  + s₂ * √(Pc a b Λ l₂) * ((b - l₂) * ptX a b l₁ l₂) / ((a - l₂) * (b - l₂) * (l₁ - l₂))

noncomputable def sheetV (Λ l₁ l₂ s₁ s₂ : ℝ) : ℝ :=
  s₁ * √(Pc a b Λ l₁) * ((a - l₁) * ptY a b l₁ l₂) / ((a - l₁) * (b - l₁) * (l₂ - l₁))
  + s₂ * √(Pc a b Λ l₂) * ((a - l₂) * ptY a b l₁ l₂) / ((a - l₂) * (b - l₂) * (l₁ - l₂))

/-- The open stratum of the level `Λ`: chart point strictly inside both ovals. -/
structure Stratum (Λ l₁ l₂ : ℝ) : Prop where
  hab : b < a
  h1 : l₁ < b
  h2 : b < l₂
  h3 : l₂ < a
  c1 : l₁ ≤ Λ
  c2 : Λ ≤ l₂

variable {a b}

section
variable {Λ l₁ l₂ : ℝ} (h : Stratum a b Λ l₁ l₂)
include h

theorem Stratum.x2 : ptX a b l₁ l₂ ^ 2 = cornerX2 a b l₁ l₂ :=
  sq_sqrt (corner_exists a b h.hab h.h1 h.h2 h.h3).1.le
theorem Stratum.y2 : ptY a b l₁ l₂ ^ 2 = cornerY2 a b l₁ l₂ :=
  sq_sqrt (corner_exists a b h.hab h.h1 h.h2 h.h3).2.le

theorem Stratum.P1 : 0 ≤ Pc a b Λ l₁ := by
  have := h.hab; have := h.h1; have := h.c1
  unfold Pc; exact mul_nonneg (mul_nonneg (by linarith) (by linarith)) (by linarith)
theorem Stratum.P2 : 0 ≤ Pc a b Λ l₂ := by
  have := h.h2; have := h.h3; have := h.c2
  unfold Pc
  have : 0 ≤ (a - l₂) * (b - l₂) * (Λ - l₂) :=
    mul_nonneg_of_nonpos_of_nonpos (mul_nonpos_of_nonneg_of_nonpos (by linarith) (by linarith))
      (by linarith)
  exact this

theorem Stratum.N1 : (a - l₁) * (b - l₁) * (l₂ - l₁) ≠ 0 := by
  have := h.hab; have := h.h1; have := h.h2
  exact mul_ne_zero (mul_ne_zero (by linarith) (by linarith)) (by linarith)
theorem Stratum.N2 : (a - l₂) * (b - l₂) * (l₁ - l₂) ≠ 0 := by
  have := h.hab; have := h.h1; have := h.h2; have := h.h3
  exact mul_ne_zero (mul_ne_zero (by linarith) (by linarith)) (by linarith)

theorem Stratum.on₁ : Q a b l₁ (ptX a b l₁ l₂) (ptY a b l₁ l₂) = 0 :=
  (corner_on_both a b (ne_of_gt h.hab) h.x2 h.y2).1
theorem Stratum.on₂ : Q a b l₂ (ptX a b l₁ l₂) (ptY a b l₁ l₂) = 0 :=
  (corner_on_both a b (ne_of_gt h.hab) h.x2 h.y2).2

/-- **Chart velocities of a sheet:** `Gᵢ = σᵢ √P(λᵢ)`. -/
theorem sheet_G (s₁ s₂ : ℝ) :
    G a b l₁ (ptX a b l₁ l₂) (ptY a b l₁ l₂) (sheetU a b Λ l₁ l₂ s₁ s₂) (sheetV a b Λ l₁ l₂ s₁ s₂)
      = s₁ * √(Pc a b Λ l₁) ∧
    G a b l₂ (ptX a b l₁ l₂) (ptY a b l₁ l₂) (sheetU a b Λ l₁ l₂ s₁ s₂) (sheetV a b Λ l₁ l₂ s₁ s₂)
      = s₂ * √(Pc a b Λ l₂) := by
  obtain ⟨n1, n2⟩ := g_normsq a b (ne_of_gt h.hab) h.x2 h.y2
  have ho := confocal_orthogonal a b h.on₁ h.on₂ (by have := h.h1; have := h.h2; linarith)
  unfold gradX gradY at ho
  have N1 := h.N1; have N2 := h.N2
  constructor
  · have e : G a b l₁ (ptX a b l₁ l₂) (ptY a b l₁ l₂) (sheetU a b Λ l₁ l₂ s₁ s₂)
        (sheetV a b Λ l₁ l₂ s₁ s₂)
        = s₁ * √(Pc a b Λ l₁) * (((b - l₁) * ptX a b l₁ l₂) ^ 2 + ((a - l₁) * ptY a b l₁ l₂) ^ 2)
            / ((a - l₁) * (b - l₁) * (l₂ - l₁))
          + s₂ * √(Pc a b Λ l₂) * ((2 * (b - l₁) * ptX a b l₁ l₂ * (2 * (b - l₂) * ptX a b l₁ l₂)
              + 2 * (a - l₁) * ptY a b l₁ l₂ * (2 * (a - l₂) * ptY a b l₁ l₂)) / 4)
            / ((a - l₂) * (b - l₂) * (l₁ - l₂)) := by
      unfold G sheetU sheetV; ring
    rw [e, n1, ho, zero_div, mul_zero, zero_div, add_zero, mul_div_assoc, div_self N1, mul_one]
  · have e : G a b l₂ (ptX a b l₁ l₂) (ptY a b l₁ l₂) (sheetU a b Λ l₁ l₂ s₁ s₂)
        (sheetV a b Λ l₁ l₂ s₁ s₂)
        = s₁ * √(Pc a b Λ l₁) * ((2 * (b - l₁) * ptX a b l₁ l₂ * (2 * (b - l₂) * ptX a b l₁ l₂)
              + 2 * (a - l₁) * ptY a b l₁ l₂ * (2 * (a - l₂) * ptY a b l₁ l₂)) / 4)
            / ((a - l₁) * (b - l₁) * (l₂ - l₁))
          + s₂ * √(Pc a b Λ l₂) * (((b - l₂) * ptX a b l₁ l₂) ^ 2 + ((a - l₂) * ptY a b l₁ l₂) ^ 2)
            / ((a - l₂) * (b - l₂) * (l₁ - l₂)) := by
      unfold G sheetU sheetV; ring
    rw [e, n2, ho, zero_div, mul_zero, zero_div, zero_add, mul_div_assoc, div_self N2, mul_one]

/-- **Sheets lie on the level set** — unit speed and `Λ`. -/
theorem sheet_on_level {s₁ s₂ : ℝ} (hs₁ : s₁ ^ 2 = 1) (hs₂ : s₂ ^ 2 = 1) :
    energy (sheetU a b Λ l₁ l₂ s₁ s₂) (sheetV a b Λ l₁ l₂ s₁ s₂) = 1 ∧
    F a b (ptX a b l₁ l₂) (ptY a b l₁ l₂) (sheetU a b Λ l₁ l₂ s₁ s₂) (sheetV a b Λ l₁ l₂ s₁ s₂)
      = Λ := by
  obtain ⟨n1, n2⟩ := g_normsq a b (ne_of_gt h.hab) h.x2 h.y2
  have ho := confocal_orthogonal a b h.on₁ h.on₂ (by have := h.h1; have := h.h2; linarith)
  unfold gradX gradY at ho
  have N1 := h.N1; have N2 := h.N2
  have q1 := sq_sqrt h.P1; have q2 := sq_sqrt h.P2
  have hE : energy (sheetU a b Λ l₁ l₂ s₁ s₂) (sheetV a b Λ l₁ l₂ s₁ s₂) = 1 := by
    set X := ptX a b l₁ l₂
    set Y := ptY a b l₁ l₂
    set A := s₁ * √(Pc a b Λ l₁) / ((a - l₁) * (b - l₁) * (l₂ - l₁)) with hA
    set B := s₂ * √(Pc a b Λ l₂) / ((a - l₂) * (b - l₂) * (l₁ - l₂)) with hB
    have hU : sheetU a b Λ l₁ l₂ s₁ s₂ = A * ((b - l₁) * X) + B * ((b - l₂) * X) := by
      unfold sheetU; rw [hA, hB]; ring
    have hV : sheetV a b Λ l₁ l₂ s₁ s₂ = A * ((a - l₁) * Y) + B * ((a - l₂) * Y) := by
      unfold sheetV; rw [hA, hB]; ring
    have orth : (b - l₁) * X * ((b - l₂) * X) + (a - l₁) * Y * ((a - l₂) * Y) = 0 := by
      linear_combination ho / 4
    have e : energy (sheetU a b Λ l₁ l₂ s₁ s₂) (sheetV a b Λ l₁ l₂ s₁ s₂)
        = A ^ 2 * (((b - l₁) * X) ^ 2 + ((a - l₁) * Y) ^ 2)
          + B ^ 2 * (((b - l₂) * X) ^ 2 + ((a - l₂) * Y) ^ 2)
          + 2 * A * B * ((b - l₁) * X * ((b - l₂) * X) + (a - l₁) * Y * ((a - l₂) * Y)) := by
      unfold energy; rw [hU, hV]; ring
    rw [e, n1, n2, orth, hA, hB]
    simp only [div_pow, mul_pow, q1, q2, hs₁, hs₂, mul_zero, add_zero, one_mul]
    unfold Pc
    have := h.hab; have := h.h1; have := h.h2; have := h.h3
    have d1 : a - l₁ ≠ 0 := by linarith
    have d2 : b - l₁ ≠ 0 := by linarith
    have d3 : l₂ - l₁ ≠ 0 := by linarith
    have d4 : a - l₂ ≠ 0 := by linarith
    have d5 : b - l₂ ≠ 0 := by linarith
    have d6 : l₁ - l₂ ≠ 0 := by linarith
    field_simp
    ring
  refine ⟨hE, ?_⟩
  obtain ⟨g1, -⟩ := sheet_G h s₁ s₂
  have key := G_sq_identity a b l₁ (ptX a b l₁ l₂) (ptY a b l₁ l₂)
    (sheetU a b Λ l₁ l₂ s₁ s₂) (sheetV a b Λ l₁ l₂ s₁ s₂)
  rw [h.on₁, mul_zero, g1, hE, mul_pow, q1, hs₁, one_mul] at key
  unfold Pc at key
  have hne : (a - l₁) * (b - l₁) ≠ 0 := by
    have := h.hab; have := h.h1
    exact mul_ne_zero (by linarith) (by linarith)
  have : (a - l₁) * (b - l₁) * (Λ - (F a b (ptX a b l₁ l₂) (ptY a b l₁ l₂)
      (sheetU a b Λ l₁ l₂ s₁ s₂) (sheetV a b Λ l₁ l₂ s₁ s₂))) = 0 := by linear_combination key
  rcases mul_eq_zero.mp this with h0 | h0
  · exact absurd h0 hne
  · linarith

/-- **The four sheets exhaust the fibre.** Every unit velocity on the level `Λ`
at the chart point is one of the sheets, with `σᵢ = ±1`. -/
theorem sheet_complete {u v : ℝ} (hE : energy u v = 1)
    (hF : F a b (ptX a b l₁ l₂) (ptY a b l₁ l₂) u v = Λ)
    (hx : ptX a b l₁ l₂ ≠ 0) (hy : ptY a b l₁ l₂ ≠ 0) :
    ∃ s₁ s₂ : ℝ, (s₁ = 1 ∨ s₁ = -1) ∧ (s₂ = 1 ∨ s₂ = -1) ∧
      u = sheetU a b Λ l₁ l₂ s₁ s₂ ∧ v = sheetV a b Λ l₁ l₂ s₁ s₂ := by
  have hF' : F a b (ptX a b l₁ l₂) (ptY a b l₁ l₂) u v = Λ * energy u v := by rw [hE, mul_one, hF]
  have c1 := chart_speed_sq a b h.on₁ hF'
  have c2 := chart_speed_sq a b h.on₂ hF'
  rw [hE, mul_one] at c1 c2
  have pick : ∀ {g P : ℝ}, 0 ≤ P → g ^ 2 = P → ∃ s : ℝ, (s = 1 ∨ s = -1) ∧ g = s * √P := by
    intro g P hP hg
    rcases le_total 0 g with hg0 | hg0
    · exact ⟨1, Or.inl rfl, by rw [one_mul, ← hg, sqrt_sq hg0]⟩
    · exact ⟨-1, Or.inr rfl, by rw [← hg, sqrt_sq_eq_abs, abs_of_nonpos hg0]; ring⟩
  obtain ⟨s₁, hs₁, e₁⟩ := pick h.P1 c1
  obtain ⟨s₂, hs₂, e₂⟩ := pick h.P2 c2
  obtain ⟨g1, g2⟩ := sheet_G h s₁ s₂
  have ne : l₁ ≠ l₂ := by have := h.h1; have := h.h2; linarith
  obtain ⟨hu, hv⟩ := velocity_determined a b (ne_of_gt h.hab) ne hx hy
    (e₁.trans g1.symm) (e₂.trans g2.symm)
  exact ⟨s₁, s₂, hs₁, hs₂, hu, hv⟩

/-- **Distinct signs, distinct sheets** (strictly inside both ovals). -/
theorem sheet_injective (p1 : l₁ < Λ) (p2 : Λ < l₂) {s₁ s₂ t₁ t₂ : ℝ}
    (hu : sheetU a b Λ l₁ l₂ s₁ s₂ = sheetU a b Λ l₁ l₂ t₁ t₂)
    (hv : sheetV a b Λ l₁ l₂ s₁ s₂ = sheetV a b Λ l₁ l₂ t₁ t₂) :
    s₁ = t₁ ∧ s₂ = t₂ := by
  obtain ⟨g1, g2⟩ := sheet_G h s₁ s₂
  obtain ⟨g1', g2'⟩ := sheet_G h t₁ t₂
  rw [hu, hv] at g1 g2
  have P1 : 0 < √(Pc a b Λ l₁) := by
    apply sqrt_pos.mpr; have := h.hab; have := h.h1; unfold Pc
    exact mul_pos (mul_pos (by linarith) (by linarith)) (by linarith)
  have P2 : 0 < √(Pc a b Λ l₂) := by
    apply sqrt_pos.mpr; have := h.h2; have := h.h3; unfold Pc
    exact mul_pos_of_neg_of_neg (mul_neg_of_pos_of_neg (by linarith) (by linarith)) (by linarith)
  exact ⟨mul_right_cancel₀ P1.ne' (g1'.symm.trans g1).symm,
    mul_right_cancel₀ P2.ne' (g2'.symm.trans g2).symm⟩

/-- **Caustic gluing.** On the caustic `λ₁ = Λ` the sheets `σ₁ = ±` coincide. -/
theorem sheets_merge_at_caustic (hc : l₁ = Λ) (s₂ : ℝ) :
    sheetU a b Λ l₁ l₂ 1 s₂ = sheetU a b Λ l₁ l₂ (-1) s₂ ∧
    sheetV a b Λ l₁ l₂ 1 s₂ = sheetV a b Λ l₁ l₂ (-1) s₂ := by
  have : Pc a b Λ l₁ = 0 := by unfold Pc; rw [hc]; ring
  unfold sheetU sheetV; rw [this, sqrt_zero]; constructor <;> ring

theorem sheets_merge_at_caustic₂ (hc : l₂ = Λ) (s₁ : ℝ) :
    sheetU a b Λ l₁ l₂ s₁ 1 = sheetU a b Λ l₁ l₂ s₁ (-1) ∧
    sheetV a b Λ l₁ l₂ s₁ 1 = sheetV a b Λ l₁ l₂ s₁ (-1) := by
  have : Pc a b Λ l₂ = 0 := by unfold Pc; rw [hc]; ring
  unfold sheetU sheetV; rw [this, sqrt_zero]; constructor <;> ring

/-- **Wall gluing.** Reflecting off the quadric `λ₁` maps sheet `(σ₁, σ₂)` to
`(−σ₁, σ₂)`. -/
theorem wall_glues_sheets (s₁ s₂ : ℝ) :
    reflectX (gradX b l₁ (ptX a b l₁ l₂)) (gradY a l₁ (ptY a b l₁ l₂))
        (sheetU a b Λ l₁ l₂ s₁ s₂) (sheetV a b Λ l₁ l₂ s₁ s₂) = sheetU a b Λ l₁ l₂ (-s₁) s₂ ∧
    reflectY (gradX b l₁ (ptX a b l₁ l₂)) (gradY a l₁ (ptY a b l₁ l₂))
        (sheetU a b Λ l₁ l₂ s₁ s₂) (sheetV a b Λ l₁ l₂ s₁ s₂) = sheetV a b Λ l₁ l₂ (-s₁) s₂ := by
  obtain ⟨g1, -⟩ := sheet_G h s₁ s₂
  obtain ⟨n1, -⟩ := g_normsq a b (ne_of_gt h.hab) h.x2 h.y2
  have N1 := h.N1
  have hn : gradX b l₁ (ptX a b l₁ l₂) ^ 2 + gradY a l₁ (ptY a b l₁ l₂) ^ 2
      = 4 * ((a - l₁) * (b - l₁) * (l₂ - l₁)) := by
    unfold gradX gradY; rw [← n1]; ring
  have hd : sheetU a b Λ l₁ l₂ s₁ s₂ * gradX b l₁ (ptX a b l₁ l₂)
      + sheetV a b Λ l₁ l₂ s₁ s₂ * gradY a l₁ (ptY a b l₁ l₂) = 2 * (s₁ * √(Pc a b Λ l₁)) := by
    rw [← g1]; unfold G gradX gradY; ring
  unfold reflectX reflectY
  rw [hn, hd]
  unfold sheetU sheetV gradX gradY
  constructor <;> field_simp <;> ring

/-- Wall gluing for the other family (`λ₂ = const`). -/
theorem wall_glues_sheets₂ (s₁ s₂ : ℝ) :
    reflectX (gradX b l₂ (ptX a b l₁ l₂)) (gradY a l₂ (ptY a b l₁ l₂))
        (sheetU a b Λ l₁ l₂ s₁ s₂) (sheetV a b Λ l₁ l₂ s₁ s₂) = sheetU a b Λ l₁ l₂ s₁ (-s₂) ∧
    reflectY (gradX b l₂ (ptX a b l₁ l₂)) (gradY a l₂ (ptY a b l₁ l₂))
        (sheetU a b Λ l₁ l₂ s₁ s₂) (sheetV a b Λ l₁ l₂ s₁ s₂) = sheetV a b Λ l₁ l₂ s₁ (-s₂) := by
  obtain ⟨-, g2⟩ := sheet_G h s₁ s₂
  obtain ⟨-, n2⟩ := g_normsq a b (ne_of_gt h.hab) h.x2 h.y2
  have N2 := h.N2
  have hn : gradX b l₂ (ptX a b l₁ l₂) ^ 2 + gradY a l₂ (ptY a b l₁ l₂) ^ 2
      = 4 * ((a - l₂) * (b - l₂) * (l₁ - l₂)) := by
    unfold gradX gradY; rw [← n2]; ring
  have hd : sheetU a b Λ l₁ l₂ s₁ s₂ * gradX b l₂ (ptX a b l₁ l₂)
      + sheetV a b Λ l₁ l₂ s₁ s₂ * gradY a l₂ (ptY a b l₁ l₂) = 2 * (s₂ * √(Pc a b Λ l₂)) := by
    rw [← g2]; unfold G gradX gradY; ring
  unfold reflectX reflectY
  rw [hn, hd]
  unfold sheetU sheetV gradX gradY
  constructor <;> field_simp <;> ring

end

/-! ### Continuity of the sheet map and of its inverse -/

/-- The smaller confocal coordinate, as an explicit (everywhere continuous)
function: the discriminant is `(x²+y²−a+b)² + 4(a−b)y² ≥ 0`. -/
noncomputable def chart₁ (a b x y : ℝ) : ℝ :=
  ((a + b - x ^ 2 - y ^ 2) - √((a + b - x ^ 2 - y ^ 2) ^ 2 - 4 * (a * b - b * x ^ 2 - a * y ^ 2))) / 2
noncomputable def chart₂ (a b x y : ℝ) : ℝ :=
  ((a + b - x ^ 2 - y ^ 2) + √((a + b - x ^ 2 - y ^ 2) ^ 2 - 4 * (a * b - b * x ^ 2 - a * y ^ 2))) / 2

variable (a b) in
theorem continuous_chart : Continuous (fun p : ℝ × ℝ => (chart₁ a b p.1 p.2, chart₂ a b p.1 p.2)) := by
  unfold chart₁ chart₂; fun_prop

/-- The inverse chart undoes the sheet map. -/
theorem chart_sheet {Λ l₁ l₂ : ℝ} (h : Stratum a b Λ l₁ l₂) :
    chart₁ a b (ptX a b l₁ l₂) (ptY a b l₁ l₂) = l₁ ∧ chart₂ a b (ptX a b l₁ l₂) (ptY a b l₁ l₂) = l₂ := by
  obtain ⟨hs, hp⟩ := vieta_of_on_both a b h.on₁ h.on₂ (by have := h.h1; have := h.h2; linarith)
  have hd : (a + b - ptX a b l₁ l₂ ^ 2 - ptY a b l₁ l₂ ^ 2) ^ 2
      - 4 * (a * b - b * ptX a b l₁ l₂ ^ 2 - a * ptY a b l₁ l₂ ^ 2) = (l₂ - l₁) ^ 2 := by
    rw [← hs, ← hp]; ring
  have hl : l₁ ≤ l₂ := by have := h.h1; have := h.h2; linarith
  unfold chart₁ chart₂
  rw [hd, sqrt_sq (by linarith), ← hs]
  constructor <;> ring

/-- The sheet map is continuous on the open stratum (each sheet is a
continuous section over the chart). -/
theorem continuousOn_sheet (Λ s₁ s₂ : ℝ) :
    ContinuousOn (fun c : ℝ × ℝ => (ptX a b c.1 c.2, ptY a b c.1 c.2,
        sheetU a b Λ c.1 c.2 s₁ s₂, sheetV a b Λ c.1 c.2 s₁ s₂))
      {c | Stratum a b Λ c.1 c.2} := by
  set S := {c : ℝ × ℝ | Stratum a b Λ c.1 c.2}
  have d1 : ∀ c ∈ S, (a - c.1) * (b - c.1) * (c.2 - c.1) ≠ 0 := fun c hc => hc.N1
  have d2 : ∀ c ∈ S, (a - c.2) * (b - c.2) * (c.1 - c.2) ≠ 0 := fun c hc => hc.N2
  have da : ∀ c ∈ S, a - b ≠ 0 := fun c hc => by have := hc.hab; linarith
  have db : ∀ c ∈ S, b - a ≠ 0 := fun c hc => by have := hc.hab; linarith
  have hX : ContinuousOn (fun c : ℝ × ℝ => ptX a b c.1 c.2) S := by
    unfold ptX cornerX2; exact (ContinuousOn.div (by fun_prop) (by fun_prop) da).sqrt
  have hY : ContinuousOn (fun c : ℝ × ℝ => ptY a b c.1 c.2) S := by
    unfold ptY cornerY2; exact (ContinuousOn.div (by fun_prop) (by fun_prop) db).sqrt
  have hP1 : ContinuousOn (fun c : ℝ × ℝ => s₁ * √(Pc a b Λ c.1)) S := by
    unfold Pc; exact Continuous.continuousOn (by fun_prop)
  have hP2 : ContinuousOn (fun c : ℝ × ℝ => s₂ * √(Pc a b Λ c.2)) S := by
    unfold Pc; exact Continuous.continuousOn (by fun_prop)
  have lin : ∀ k : ℝ, ∀ f : ℝ × ℝ → ℝ, Continuous f →
      ContinuousOn (fun c : ℝ × ℝ => k - f c) S := fun k f hf =>
    (continuous_const.sub hf).continuousOn
  have N1c : ContinuousOn (fun c : ℝ × ℝ => (a - c.1) * (b - c.1) * (c.2 - c.1)) S :=
    Continuous.continuousOn (by fun_prop)
  have N2c : ContinuousOn (fun c : ℝ × ℝ => (a - c.2) * (b - c.2) * (c.1 - c.2)) S :=
    Continuous.continuousOn (by fun_prop)
  refine hX.prodMk (hY.prodMk (ContinuousOn.prodMk ?_ ?_))
  · unfold sheetU
    exact ((hP1.mul ((lin b Prod.fst continuous_fst).mul hX)).div N1c d1).add
      ((hP2.mul ((lin b Prod.snd continuous_snd).mul hX)).div N2c d2)
  · unfold sheetV
    exact ((hP1.mul ((lin a Prod.fst continuous_fst).mul hY)).div N1c d1).add
      ((hP2.mul ((lin a Prod.snd continuous_snd).mul hY)).div N2c d2)

end BilliardSpec
