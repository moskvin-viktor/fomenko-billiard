/-
Unfolding the chart across the axes (`docs/math/liouville_tori.md` §4 "Folds").

The chart `(x, y) ↦ (λ₁, λ₂)` is even in `x` and in `y` (`chart_even`), so it
is 4:1 onto its image; a point is recovered from its chart **and** its quadrant
signs (`unfold_injective`, `point_of_chart`). This is what `table::Quadrant`
and the `sign(x)`, `sign(y)` labels of `torus::to_torus` carry.

Across the folds the chart is not a coordinate, but the signed square roots

    ũ₁ = y·√((a − b)/(λ₂ − b)),   ũ₂ = x·√((a − b)/(a − λ₁))

are: they are continuous wherever `λ₂ > b` / everywhere, carry the sign of
`y` / `x`, and square to the distance to the fold, `ũ₁² = b − λ₁`,
`ũ₂² = a − λ₂` (`unfold_b`, `unfold_a`). So the motion through the focal
segment (`y = 0`, `λ₁ = b`) or the minor axis (`x = 0`, `λ₂ = a`) is smooth in
the unfolded coordinate — the fold is an artefact of the chart, unlike a wall
or a caustic.

Rust counterparts:
    quadrant labels           -- table::Quadrant, torus::map (`sign(x)`, `sign(y)`)
    unfolded phases           -- torus::map (`u₁ = W ± tail`, `u₂ = W ∓ tail`)

Rust property tests: `tests/lean_spec.rs` (module `unfold_spec`).
-/
import BilliardSpec.Chart

open Real

namespace BilliardSpec

variable (a b : ℝ)

theorem chart_even (x y lam : ℝ) :
    charPoly a b (-x) y lam = charPoly a b x y lam ∧ charPoly a b x (-y) lam = charPoly a b x y lam := by
  unfold charPoly; constructor <;> ring

/-- The squared coordinates are functions of the chart. -/
theorem point_of_chart {l₁ l₂ x y : ℝ} (hab : a ≠ b)
    (hs : l₁ + l₂ = a + b - x ^ 2 - y ^ 2) (hp : l₁ * l₂ = a * b - b * x ^ 2 - a * y ^ 2) :
    x ^ 2 = cornerX2 a b l₁ l₂ ∧ y ^ 2 = cornerY2 a b l₁ l₂ := by
  have h1 : a - b ≠ 0 := sub_ne_zero.mpr hab
  have h2 : b - a ≠ 0 := sub_ne_zero.mpr hab.symm
  have fa := fold_a a b hs hp
  have fb := fold_b a b hs hp
  unfold cornerX2 cornerY2
  constructor
  · field_simp; linear_combination -fa
  · field_simp; linear_combination fb

/-- **Chart + quadrant determine the point.** -/
theorem unfold_injective {l₁ l₂ x y x' y' : ℝ} (hab : a ≠ b)
    (hs : l₁ + l₂ = a + b - x ^ 2 - y ^ 2) (hp : l₁ * l₂ = a * b - b * x ^ 2 - a * y ^ 2)
    (hs' : l₁ + l₂ = a + b - x' ^ 2 - y' ^ 2) (hp' : l₁ * l₂ = a * b - b * x' ^ 2 - a * y' ^ 2)
    (sx : 0 ≤ x ↔ 0 ≤ x') (sy : 0 ≤ y ↔ 0 ≤ y') : x = x' ∧ y = y' := by
  obtain ⟨hx, hy⟩ := point_of_chart a b hab hs hp
  obtain ⟨hx', hy'⟩ := point_of_chart a b hab hs' hp'
  have ex : x ^ 2 = x' ^ 2 := hx.trans hx'.symm
  have ey : y ^ 2 = y' ^ 2 := hy.trans hy'.symm
  have pick : ∀ {p q : ℝ}, p ^ 2 = q ^ 2 → (0 ≤ p ↔ 0 ≤ q) → p = q := by
    intro p q h hs
    rcases sq_eq_sq_iff_eq_or_eq_neg.mp h with h | h
    · exact h
    · rcases le_total 0 p with hp | hp
      · have := hs.mp hp; nlinarith
      · rcases eq_or_lt_of_le hp with hp | hp
        · subst hp; simp at h; linarith
        · have : ¬ 0 ≤ q := fun hq => absurd (hs.mpr hq) (not_le.mpr hp)
          push Not at this; linarith
  exact ⟨pick ex sx, pick ey sy⟩

/-- **Unfolding the focal fold** (`λ₁ = b` ⇔ `y = 0`): `ũ₁² = b − λ₁`. -/
theorem unfold_b {l₁ l₂ x y : ℝ} (hab : b < a) (h2 : b < l₂)
    (hs : l₁ + l₂ = a + b - x ^ 2 - y ^ 2) (hp : l₁ * l₂ = a * b - b * x ^ 2 - a * y ^ 2) :
    (y * √((a - b) / (l₂ - b))) ^ 2 = b - l₁ := by
  have fb := fold_b a b hs hp
  have hpos : 0 ≤ (a - b) / (l₂ - b) := div_nonneg (by linarith) (by linarith)
  have hne : l₂ - b ≠ 0 := by linarith
  rw [mul_pow, sq_sqrt hpos]
  field_simp
  linear_combination -fb

/-- **Unfolding the minor-axis fold** (`λ₂ = a` ⇔ `x = 0`): `ũ₂² = a − λ₂`. -/
theorem unfold_a {l₁ l₂ x y : ℝ} (hab : b < a) (h1 : l₁ ≤ b)
    (hs : l₁ + l₂ = a + b - x ^ 2 - y ^ 2) (hp : l₁ * l₂ = a * b - b * x ^ 2 - a * y ^ 2) :
    (x * √((a - b) / (a - l₁))) ^ 2 = a - l₂ := by
  have fa := fold_a a b hs hp
  have hpos : 0 ≤ (a - b) / (a - l₁) := div_nonneg (by linarith) (by linarith)
  have hne : a - l₁ ≠ 0 := by linarith
  rw [mul_pow, sq_sqrt hpos]
  field_simp
  linear_combination -fa

/-- The unfolded coordinates carry the quadrant sign. -/
theorem unfold_sign {l₁ l₂ x y : ℝ} (hab : b < a) (h1 : l₁ < a) (h2 : b < l₂) :
    (0 < y * √((a - b) / (l₂ - b)) ↔ 0 < y) ∧ (0 < x * √((a - b) / (a - l₁)) ↔ 0 < x) := by
  have p1 : 0 < √((a - b) / (l₂ - b)) := sqrt_pos.mpr (div_pos (by linarith) (by linarith))
  have p2 : 0 < √((a - b) / (a - l₁)) := sqrt_pos.mpr (div_pos (by linarith) (by linarith))
  exact ⟨mul_pos_iff_of_pos_right p1, mul_pos_iff_of_pos_right p2⟩

end BilliardSpec
