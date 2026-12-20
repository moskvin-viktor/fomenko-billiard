/-
The confocal family of quadrics (`docs/math/confocal_quadrics.md`).

Rust counterparts:
    Q_λ(x, y), ∇Q_λ                  -- quadratic::ConfocalQuadric::{eval, grad}
    ray coefficients qa, qb, qc       -- quadratic::ConfocalQuadric::intersect_roots
    corner of two quadrics            -- quadratic::ConfocalQuadric::intersections
    caustic tangent (−(a−Λ)y, (b−Λ)x) -- quadratic::ConfocalQuadric::velocity_from_caustic
    confocal coordinates (λ₁, λ₂)     -- torus::confocal::confocal

Rust property tests: `tests/lean_spec.rs` (module `confocal`).
-/
import Mathlib

namespace BilliardSpec

variable (a b : ℝ)

/-- The confocal quadric `Q_λ(x, y) = (b − λ)x² + (a − λ)y² − (a − λ)(b − λ)`.
The billiard interior is `Q < 0`. -/
def Q (lam x y : ℝ) : ℝ := (b - lam) * x ^ 2 + (a - lam) * y ^ 2 - (a - lam) * (b - lam)

/-- `∇Q_λ`, x-component. -/
def gradX (lam x : ℝ) : ℝ := 2 * (b - lam) * x
/-- `∇Q_λ`, y-component. -/
def gradY (lam y : ℝ) : ℝ := 2 * (a - lam) * y

/-- The characteristic polynomial whose roots are the confocal coordinates of
`(x, y)`: `λ² − (a + b − x² − y²)λ + (ab − bx² − ay²)`. -/
def charPoly (x y lam : ℝ) : ℝ := lam ^ 2 - (a + b - x ^ 2 - y ^ 2) * lam + (a * b - b * x ^ 2 - a * y ^ 2)

/-- `(x, y)` lies on `Q_λ = 0` iff `λ` is a root of the characteristic polynomial:
the quadrics through a point are exactly its confocal coordinates. -/
theorem Q_eq_neg_charPoly (lam x y : ℝ) : Q a b lam x y = -charPoly a b x y lam := by
  unfold Q charPoly; ring

/-- **Vieta.** If `λ₁, λ₂` are the two roots then `λ₁ + λ₂ = a + b − r²` and
`λ₁ λ₂ = ab − bx² − ay²` — the `p` and `q` that `torus::confocal::confocal` uses. -/
theorem charPoly_factor (x y l₁ l₂ : ℝ)
    (hs : l₁ + l₂ = a + b - x ^ 2 - y ^ 2) (hp : l₁ * l₂ = a * b - b * x ^ 2 - a * y ^ 2)
    (lam : ℝ) : charPoly a b x y lam = (lam - l₁) * (lam - l₂) := by
  unfold charPoly; rw [← hs, ← hp]; ring

theorem charPoly_at_b (x y : ℝ) : charPoly a b x y b = -((a - b) * y ^ 2) := by
  unfold charPoly; ring

theorem charPoly_at_a (x y : ℝ) : charPoly a b x y a = (a - b) * x ^ 2 := by
  unfold charPoly; ring

/-- **Interlacing.** For `a > b`, the confocal coordinates of any point satisfy
`λ₁ ≤ b ≤ λ₂ ≤ a`: through every point passes exactly one ellipse (`λ₁ ≤ b`)
and one hyperbola (`b ≤ λ₂ ≤ a`). -/
theorem interlacing {x y l₁ l₂ : ℝ} (hab : b < a) (hle : l₁ ≤ l₂)
    (hs : l₁ + l₂ = a + b - x ^ 2 - y ^ 2) (hp : l₁ * l₂ = a * b - b * x ^ 2 - a * y ^ 2) :
    l₁ ≤ b ∧ b ≤ l₂ ∧ l₂ ≤ a := by
  have fb := charPoly_factor a b x y l₁ l₂ hs hp b
  have fa := charPoly_factor a b x y l₁ l₂ hs hp a
  rw [charPoly_at_b] at fb
  rw [charPoly_at_a] at fa
  have hb : (b - l₁) * (b - l₂) ≤ 0 := by nlinarith [sq_nonneg y]
  have ha : 0 ≤ (a - l₁) * (a - l₂) := by nlinarith [sq_nonneg x]
  have h1 : l₁ ≤ b := by
    by_contra h; push Not at h; nlinarith
  have h2 : b ≤ l₂ := by
    by_contra h; push Not at h; nlinarith
  refine ⟨h1, h2, ?_⟩
  by_contra h; push Not at h
  have : (a - l₁) * (a - l₂) < 0 := mul_neg_of_pos_of_neg (by linarith) (by linarith)
  linarith

/-- The ray `p + t·d` meets `Q_λ` where `qa t² + qb t + qc = 0`, with exactly the
coefficients `intersect_roots` uses. -/
theorem Q_along_ray (lam x y dx dy t : ℝ) :
    Q a b lam (x + t * dx) (y + t * dy) =
      ((b - lam) * dx ^ 2 + (a - lam) * dy ^ 2) * t ^ 2
      + (2 * ((b - lam) * x * dx + (a - lam) * y * dy)) * t
      + Q a b lam x y := by
  unfold Q; ring

/-- Squared corner coordinates of two confocal quadrics `λ₁ ≠ λ₂` (Cramer's rule,
as derived in `intersections`). -/
noncomputable def cornerX2 (l₁ l₂ : ℝ) : ℝ := (a - l₁) * (a - l₂) / (a - b)
noncomputable def cornerY2 (l₁ l₂ : ℝ) : ℝ := (b - l₁) * (b - l₂) / (b - a)

/-- **Corners.** The point with `x² = (a−λ₁)(a−λ₂)/(a−b)`, `y² = (b−λ₁)(b−λ₂)/(b−a)`
lies on both quadrics. -/
theorem corner_on_both {x y l₁ l₂ : ℝ} (hab : a ≠ b)
    (hx : x ^ 2 = cornerX2 a b l₁ l₂) (hy : y ^ 2 = cornerY2 a b l₁ l₂) :
    Q a b l₁ x y = 0 ∧ Q a b l₂ x y = 0 := by
  have hab' : a - b ≠ 0 := sub_ne_zero.mpr hab
  have hba' : b - a ≠ 0 := sub_ne_zero.mpr hab.symm
  unfold Q; rw [hx, hy]; unfold cornerX2 cornerY2
  constructor <;> field_simp <;> ring

/-- An ellipse (`λ₁ < b`) and a hyperbola (`b < λ₂ < a`) really intersect:
both squared coordinates are positive, so `intersections` returns `Some`. -/
theorem corner_exists {l₁ l₂ : ℝ} (hab : b < a) (h1 : l₁ < b) (h2 : b < l₂) (h3 : l₂ < a) :
    0 < cornerX2 a b l₁ l₂ ∧ 0 < cornerY2 a b l₁ l₂ := by
  unfold cornerX2 cornerY2
  constructor
  · apply div_pos _ (by linarith); nlinarith
  · apply div_pos_of_neg_of_neg _ (by linarith); nlinarith

/-- **Caustic tangent.** `(−(a−Λ)y, (b−Λ)x)` is orthogonal to `∇Q_Λ(x, y)`: the
velocity `velocity_from_caustic` returns is tangent to the caustic. -/
theorem caustic_tangent_orth (lam x y : ℝ) :
    gradX b lam x * (-(a - lam) * y) + gradY a lam y * ((b - lam) * x) = 0 := by
  unfold gradX gradY; ring

end BilliardSpec
