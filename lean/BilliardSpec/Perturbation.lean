/-
Floating-point error budget for the conservation of `Λ`.

`integrals_conserved` is exact over ℝ. The `f32` trace drifts, and each bounce's
drift splits exactly into three local errors the code can be held to:

1. **Off-line hit** — the computed hit is not exactly on the ray. Only the
   perpendicular offset matters (`F_shift`):
       ΔF = −ΔL (2L + ΔL),  ΔL = dx·v_y − dy·v_x.
2. **Off-wall hit** — the hit is not exactly on the quadric. Reflecting in the
   normal there changes `F` by a multiple of the residual `Q(hit)`
   (`F_reflect_identity`, re-exported as `F_reflect_off_wall`).
3. **Rounded reflection** — the computed `v'` differs from the exact mirror
   image. `F` is Lipschitz in the direction (`F_dir_identity`, `F_dir_bound`).

`drift_le_budget` adds them up over a run (triangle inequality). The Rust test
(`tests/lean_spec.rs`, module `float_spec`) measures the three residuals of the
real `Domain::intersect` / `Domain::reflect`, holds each to a few ulps, and
checks the observed drift stays within the summed budget — no magic tolerance.
-/
import BilliardSpec.Integral

namespace BilliardSpec

variable (a b : ℝ)

/-- (1) Moving the point changes `F` only through the angular momentum. -/
theorem F_shift (x y dx dy u v : ℝ) :
    F a b (x + dx) (y + dy) u v - F a b x y u v
      = -(dx * v - dy * u) * (2 * angMom x y u v + (dx * v - dy * u)) := by
  unfold F angMom; ring

/-- Budget for terms (1) and (4): moving the point from `(x, y)` to `(x', y')`
with direction `(u, v)` changes `F` by at most this (`F_shift_le`). -/
def shiftBudget (x y x' y' u v : ℝ) : ℝ :=
  |(x' - x) * v - (y' - y) * u| * (2 * |angMom x y u v| + |(x' - x) * v - (y' - y) * u|)

theorem F_shift_le (x y x' y' u v : ℝ) :
    |F a b x' y' u v - F a b x y u v| ≤ shiftBudget x y x' y' u v := by
  have h := F_shift a b x y (x' - x) (y' - y) u v
  simp only [add_sub_cancel] at h
  rw [h, shiftBudget, abs_mul, abs_neg]
  gcongr
  calc |2 * angMom x y u v + ((x' - x) * v - (y' - y) * u)|
      ≤ |2 * angMom x y u v| + |(x' - x) * v - (y' - y) * u| := abs_add_le _ _
    _ = 2 * |angMom x y u v| + |(x' - x) * v - (y' - y) * u| := by
        rw [abs_mul, abs_two]

/-- Moving along the velocity changes nothing (`F_flight` is the case `ΔL = 0`). -/
theorem F_shift_along (x y s u v : ℝ) :
    F a b (x + s * u) (y + s * v) u v = F a b x y u v := F_flight a b x y u v s

/-- The coefficient of `Q_λ(p)` in the change of `F` under reflection. -/
noncomputable def offWallCoef (lam x y u v : ℝ) : ℝ :=
  64 * x * y * (a - b)
    * (-a * u * y + b * v * x + lam * u * y - lam * v * x)
    * (a * v * y + b * u * x - lam * u * x - lam * v * y)
    / (gradX b lam x ^ 2 + gradY a lam y ^ 2) ^ 2

/-- (2) Reflecting at a point *off* the wall: the change is proportional to the
residual `Q_λ(p)`. -/
theorem F_reflect_off_wall (lam x y u v : ℝ)
    (hn : gradX b lam x ^ 2 + gradY a lam y ^ 2 ≠ 0) :
    |F a b x y (reflectX (gradX b lam x) (gradY a lam y) u v)
              (reflectY (gradX b lam x) (gradY a lam y) u v) - F a b x y u v|
      = |offWallCoef a b lam x y u v| * |Q a b lam x y| := by
  rw [F_reflect_identity a b lam x y u v hn, ← abs_mul, offWallCoef]
  congr 1; ring

/-- (3) Exact change of `F` under a change of direction. -/
theorem F_dir_identity (x y u v u' v' : ℝ) :
    F a b x y u' v' - F a b x y u v
      = b * (u' - u) * (u' + u) + a * (v' - v) * (v' + v)
        - (x * (v' - v) - y * (u' - u)) * (angMom x y u' v' + angMom x y u v) := by
  unfold F angMom; ring

/-- Budget for term (3): a direction error `δ` (componentwise, unit box). -/
def dirBudget (x y δ : ℝ) : ℝ := δ * (2 * |a| + 2 * |b| + 2 * (|x| + |y|) ^ 2)

/-- (3) Lipschitz bound on directions in the unit box:
`|ΔF| ≤ dirBudget` when every component moves by `≤ δ`. -/
theorem F_dir_bound {x y u v u' v' δ : ℝ}
    (hu : |u| ≤ 1) (hv : |v| ≤ 1) (hu' : |u'| ≤ 1) (hv' : |v'| ≤ 1)
    (du : |u' - u| ≤ δ) (dv : |v' - v| ≤ δ) :
    |F a b x y u' v' - F a b x y u v| ≤ dirBudget a b x y δ := by
  rw [F_dir_identity, dirBudget]
  have hδ : 0 ≤ δ := le_trans (abs_nonneg _) du
  have L : ∀ p q : ℝ, |p| ≤ 1 → |q| ≤ 1 → |angMom x y p q| ≤ |x| + |y| := by
    intro p q hp hq
    unfold angMom
    calc |x * q - y * p| ≤ |x * q| + |y * p| := abs_sub _ _
      _ = |x| * |q| + |y| * |p| := by rw [abs_mul, abs_mul]
      _ ≤ |x| * 1 + |y| * 1 := by gcongr
      _ = |x| + |y| := by ring
  have dL : |x * (v' - v) - y * (u' - u)| ≤ (|x| + |y|) * δ := by
    calc |x * (v' - v) - y * (u' - u)| ≤ |x * (v' - v)| + |y * (u' - u)| := abs_sub _ _
      _ = |x| * |v' - v| + |y| * |u' - u| := by rw [abs_mul, abs_mul]
      _ ≤ |x| * δ + |y| * δ := by gcongr
      _ = (|x| + |y|) * δ := by ring
  have sL : |angMom x y u' v' + angMom x y u v| ≤ 2 * (|x| + |y|) :=
    (abs_add_le _ _).trans (by linarith [L u' v' hu' hv', L u v hu hv])
  have su : |u' + u| ≤ 2 := (abs_add_le _ _).trans (by linarith)
  have sv : |v' + v| ≤ 2 := (abs_add_le _ _).trans (by linarith)
  have t1 : |b * (u' - u) * (u' + u)| ≤ |b| * δ * 2 := by
    rw [abs_mul, abs_mul]; gcongr
  have t2 : |a * (v' - v) * (v' + v)| ≤ |a| * δ * 2 := by
    rw [abs_mul, abs_mul]; gcongr
  have t3 : |(x * (v' - v) - y * (u' - u)) * (angMom x y u' v' + angMom x y u v)|
      ≤ (|x| + |y|) * δ * (2 * (|x| + |y|)) := by
    rw [abs_mul]; gcongr
  calc _ ≤ |b * (u' - u) * (u' + u) + a * (v' - v) * (v' + v)|
          + |(x * (v' - v) - y * (u' - u)) * (angMom x y u' v' + angMom x y u v)| := abs_sub _ _
    _ ≤ |b * (u' - u) * (u' + u)| + |a * (v' - v) * (v' + v)|
          + |(x * (v' - v) - y * (u' - u)) * (angMom x y u' v' + angMom x y u v)| := by
        gcongr; exact abs_add_le _ _
    _ ≤ |b| * δ * 2 + |a| * δ * 2 + (|x| + |y|) * δ * (2 * (|x| + |y|)) := by gcongr
    _ = δ * (2 * |a| + 2 * |b| + 2 * (|x| + |y|) ^ 2) := by ring

/-- Drift over a run is at most the sum of the per-step budgets. -/
theorem drift_le_budget (Λ : ℕ → ℝ) (β : ℕ → ℝ) (h : ∀ k, |Λ (k + 1) - Λ k| ≤ β k) (n : ℕ) :
    |Λ n - Λ 0| ≤ ∑ k ∈ Finset.range n, β k := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ]
    calc |Λ (n + 1) - Λ 0| = |(Λ (n + 1) - Λ n) + (Λ n - Λ 0)| := by ring_nf
      _ ≤ |Λ (n + 1) - Λ n| + |Λ n - Λ 0| := abs_add_le _ _
      _ ≤ β n + ∑ k ∈ Finset.range n, β k := add_le_add (h n) ih
      _ = _ := by ring

end BilliardSpec
