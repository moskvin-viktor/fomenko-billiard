/-
The admissible range of the second integral and the slider that sweeps it.

The caustic parameter lives on two sides of the separatrix `Λ = b`: the
elliptic side `[e₀, e₁]` (`e₁ < b`) and the hyperbolic side `[h₀, h₁]`
(`b < h₀`). The UI maps a slider fraction `t ∈ [0, 1]` onto the concatenation
of the two intervals, skipping the forbidden gap `(e₁, h₀)`.

Rust counterparts:
    valueAt   -- second_integral::SecondIntegralRange::value_at_fraction
    fracOf    -- second_integral::SecondIntegralRange::fraction_of_value
    clampΛ    -- second_integral::LambdaRange::clamp

Rust property tests: `tests/lean_spec.rs` (module `slider`).
-/
import Mathlib

namespace BilliardSpec.Slider

/-- The two admissible sides `[e₀, e₁] ∪ [h₀, h₁]`, separated by a gap. -/
structure Sides where
  e₀ : ℝ
  e₁ : ℝ
  h₀ : ℝ
  h₁ : ℝ
  he : e₀ ≤ e₁
  hgap : e₁ < h₀
  hh : h₀ ≤ h₁

variable (S : Sides)

def Sides.valid (x : ℝ) : Prop := (S.e₀ ≤ x ∧ x ≤ S.e₁) ∨ (S.h₀ ≤ x ∧ x ≤ S.h₁)

/-- Total slider length: both sides laid end to end. -/
def Sides.total : ℝ := (S.e₁ - S.e₀) + (S.h₁ - S.h₀)

/-- `value_at_fraction` (for `t ∈ [0, 1]`). -/
noncomputable def valueAt (t : ℝ) : ℝ :=
  let pos := t * S.total
  if pos ≤ S.e₁ - S.e₀ then S.e₀ + pos else S.h₀ + (pos - (S.e₁ - S.e₀))

/-- `fraction_of_value`. -/
noncomputable def fracOf (x : ℝ) : ℝ :=
  if x ≤ S.e₁ then (x - S.e₀) / S.total
  else if S.h₀ ≤ x then ((S.e₁ - S.e₀) + (x - S.h₀)) / S.total
  else (S.e₁ - S.e₀) / S.total

/-- Every slider position lands on an admissible value: the gap is never shown. -/
theorem valueAt_valid (t : ℝ) (h0 : 0 ≤ t) (h1 : t ≤ 1) : S.valid (valueAt S t) := by
  have he := S.he; have hh := S.hh
  have ht : 0 ≤ S.total := by unfold Sides.total; linarith
  unfold valueAt Sides.valid
  simp only
  split_ifs with h
  · left; constructor <;> nlinarith
  · right; push Not at h
    constructor
    · linarith
    · have : t * S.total ≤ S.total := by nlinarith
      have htot : S.total = (S.e₁ - S.e₀) + (S.h₁ - S.h₀) := rfl
      linarith

/-- The fraction of an admissible value lies on the track. -/
theorem fracOf_mem (x : ℝ) (hx : S.valid x) (hT : 0 < S.total) :
    0 ≤ fracOf S x ∧ fracOf S x ≤ 1 := by
  have he := S.he; have hh := S.hh; have hg := S.hgap
  have htot : S.total = (S.e₁ - S.e₀) + (S.h₁ - S.h₀) := rfl
  unfold fracOf
  rcases hx with ⟨a, b⟩ | ⟨a, b⟩ <;>
  · split_ifs <;>
    · constructor
      · exact div_nonneg (by linarith) hT.le
      · rw [div_le_one hT]; linarith

/-- **Round trip.** `value_at_fraction ∘ fraction_of_value` is the identity on
the admissible set — except at the seam: `h₀` and `e₁` share one slider
position, which reads back as `e₁` (`seam_reads_e₁`). -/
theorem valueAt_fracOf (x : ℝ) (hx : (S.e₀ ≤ x ∧ x ≤ S.e₁) ∨ (S.h₀ < x ∧ x ≤ S.h₁))
    (hT : 0 < S.total) : valueAt S (fracOf S x) = x := by
  have hg := S.hgap
  unfold valueAt fracOf
  rcases hx with ⟨a, b⟩ | ⟨a, b⟩
  · simp only [b, ↓reduceIte, div_mul_cancel₀ _ hT.ne']
    split_ifs <;> linarith
  · have nb : ¬ x ≤ S.e₁ := by linarith
    simp only [nb, a.le, ↓reduceIte, div_mul_cancel₀ _ hT.ne']
    split_ifs <;> linarith

theorem seam_reads_e₁ (hT : 0 < S.total) : valueAt S (fracOf S S.h₀) = S.e₁ := by
  have hg := S.hgap
  have nb : ¬ S.h₀ ≤ S.e₁ := by linarith
  unfold valueAt fracOf
  simp only [nb, le_refl, ↓reduceIte, div_mul_cancel₀ _ hT.ne']
  split_ifs <;> linarith

/-- `fraction_of_value` is monotone: dragging right never decreases `Λ`. -/
theorem fracOf_mono (hT : 0 < S.total) : Monotone (fracOf S) := by
  have hg := S.hgap
  intro x y hxy
  unfold fracOf
  split_ifs <;> apply div_le_div_of_nonneg_right _ hT.le <;> linarith

/-- `LambdaRange::clamp`: clamp to `[e₀, h₁]`, then push a value in the gap to
the side the user was moving towards (`prev` is the previous value). -/
noncomputable def clampΛ (x prev : ℝ) : ℝ :=
  let c := max S.e₀ (min x S.h₁)
  if S.e₁ < c ∧ c < S.h₀ then (if prev < x then S.h₀ else S.e₁) else c

/-- **Clamp never lands in the gap.** -/
theorem clampΛ_valid (x prev : ℝ) : S.valid (clampΛ S x prev) := by
  have he := S.he; have hh := S.hh; have hg := S.hgap
  unfold clampΛ Sides.valid
  simp only
  split_ifs with h1 h2
  · right; exact ⟨le_rfl, hh⟩
  · left; exact ⟨he, le_rfl⟩
  · rw [not_and_or, not_lt, not_lt] at h1
    rcases h1 with h | h
    · left; exact ⟨le_max_left _ _, h⟩
    · right; exact ⟨h, max_le (by linarith) (min_le_right _ _)⟩

/-- Clamp is the identity on admissible values. -/
theorem clampΛ_of_valid (x prev : ℝ) (hx : S.valid x) : clampΛ S x prev = x := by
  have he := S.he; have hh := S.hh; have hg := S.hgap
  have hc : max S.e₀ (min x S.h₁) = x := by
    rcases hx with ⟨a, b⟩ | ⟨a, b⟩
    · rw [min_eq_left (by linarith), max_eq_right a]
    · rw [min_eq_left b, max_eq_right (by linarith)]
  unfold clampΛ; simp only; rw [hc]
  by_cases h : S.e₁ < x ∧ x < S.h₀
  · exfalso; obtain ⟨h1, h2⟩ := h
    rcases hx with ⟨_, b⟩ | ⟨a, _⟩ <;> linarith
  · simp [h]

end BilliardSpec.Slider
