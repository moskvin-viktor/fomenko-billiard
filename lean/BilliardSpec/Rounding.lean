/-
A per-operation rounding model for the `f32` reflection and flight, with
proved error bounds.

**Model.** Every floating-point operation returns `exact · f` with a *rounding
factor* `f ∈ [1 − u, 1 + u]` (`u = 2⁻²⁴` for `f32`, round-to-nearest, no
overflow/underflow). An exact operation (scaling by 2, negation, or the product
inside an FMA) has factor `1`, which the model also allows, so the bounds hold
with or without FMA contraction. Products of factors are tracked by
`Fac u m f : (1 − u)ᵐ ≤ f ≤ (1 + u)ᵐ`.

**What is proved** (op sequences as in glam 0.27, `quadratic.rs`, `domain.rs`):

* `normalize_error` — `v.normalize() = v · (1/√(x·x + y·y))` of a vector whose
  components carry `Fac 2` errors (the computed gradient `2(b − λ)·x`) is the
  exact unit vector up to relative error `e₄ = ((1+u)/(1−u))⁴ − 1` (≈ 8u).
* `reflect_error` — `dir − 2(dir·n)·n` with such an `n` is within
  `reflectBound u e V` of the exact mirror image, componentwise (≈ 78u·V).
* `offline_error` — the hit `p + dir·t` lies off the exact ray `p + s·v̂` by at
  most `2|t|·|v̂₁v̂₂|·c + u(|p₁| + |p₂|)` in angular momentum, `c = (1+e)(1+u)² − 1`.
  The error in `t` itself only moves the hit *along* the ray: it never matters.

`tests/lean_spec.rs` (`float_spec`) evaluates these bounds per bounce and
checks the real `f32` code against them.
-/
import Mathlib

open Real

set_option linter.unusedSectionVars false

namespace BilliardSpec.Rounding

/-- Accumulated rounding factor of `m` operations. -/
def Fac (u : ℝ) (m : ℕ) (f : ℝ) : Prop := (1 - u) ^ m ≤ f ∧ f ≤ (1 + u) ^ m

variable {u : ℝ} (hu0 : 0 ≤ u) (hu1 : u < 1)
include hu0 hu1

theorem Fac.pos {m : ℕ} {f : ℝ} (h : Fac u m f) : 0 < f :=
  lt_of_lt_of_le (pow_pos (by linarith) m) h.1

theorem Fac.mul {m n : ℕ} {f g : ℝ} (hf : Fac u m f) (hg : Fac u n g) : Fac u (m + n) (f * g) := by
  have h1 : 0 ≤ (1 - u) ^ n := pow_nonneg (by linarith) n
  have h2 : 0 ≤ (1 - u) ^ m := pow_nonneg (by linarith) m
  have hf0 := (Fac.pos hu0 hu1 hf).le
  constructor
  · rw [pow_add]; exact mul_le_mul hf.1 hg.1 h1 hf0
  · rw [pow_add]; exact mul_le_mul hf.2 hg.2 (Fac.pos hu0 hu1 hg).le (le_trans h2 hf.1 |>.trans hf.2)

theorem Fac.one {m : ℕ} : Fac u m 1 :=
  ⟨pow_le_one₀ (by linarith) (by linarith), one_le_pow₀ (by linarith)⟩

theorem Fac.mono {m n : ℕ} {f : ℝ} (h : Fac u m f) (hmn : m ≤ n) : Fac u n f :=
  ⟨le_trans (pow_le_pow_of_le_one (by linarith) (by linarith) hmn) h.1,
   le_trans h.2 (pow_le_pow_right₀ (by linarith) hmn)⟩

theorem Fac.sq {m : ℕ} {f : ℝ} (h : Fac u m f) : Fac u (m + m) (f ^ 2) := by
  rw [pow_two]; exact h.mul hu0 hu1 h

theorem Fac.sqrt {k : ℕ} {f : ℝ} (h : Fac u (k + k) f) : Fac u k (√f) := by
  have e : ∀ x : ℝ, 0 ≤ x → √(x ^ (k + k)) = x ^ k := fun x hx => by
    rw [← two_mul, pow_mul', sqrt_sq (pow_nonneg hx k)]
  constructor
  · rw [← e (1 - u) (by linarith)]; exact Real.sqrt_le_sqrt h.1
  · rw [← e (1 + u) (by linarith)]; exact Real.sqrt_le_sqrt h.2

/-- A weighted average of factors is a factor. -/
theorem Fac.avg {m : ℕ} {x y f g : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y) (hxy : 0 < x + y)
    (hf : Fac u m f) (hg : Fac u m g) : Fac u m ((x * f + y * g) / (x + y)) := by
  constructor
  · rw [le_div_iff₀ hxy]; nlinarith [hf.1, hg.1]
  · rw [div_le_iff₀ hxy]; nlinarith [hf.2, hg.2]

/-- **Ratio of factors.** `|f/g − 1| ≤ ((1+u)/(1−u))ᵐ − 1`. -/
theorem Fac.ratio {m : ℕ} {f g : ℝ} (hf : Fac u m f) (hg : Fac u m g) :
    |f / g - 1| ≤ ((1 + u) / (1 - u)) ^ m - 1 := by
  have hg0 := Fac.pos hu0 hu1 hg
  have p : 0 < (1 - u) ^ m := pow_pos (by linarith) m
  set r := ((1 + u) / (1 - u)) ^ m with hr
  have hr' : r = (1 + u) ^ m / (1 - u) ^ m := by rw [hr, div_pow]
  have r1 : 1 ≤ r := by rw [hr']; rw [le_div_iff₀ p, one_mul]; exact pow_le_pow_left₀ (by linarith) (by linarith) m
  have up : f / g ≤ r := by
    rw [hr', div_le_div_iff₀ hg0 p]
    exact mul_le_mul hf.2 hg.1 p.le (pow_nonneg (by linarith) m)
  have lo : 1 / r ≤ f / g := by
    rw [hr', one_div_div, div_le_div_iff₀ (pow_pos (by linarith) m) hg0]
    calc (1 - u) ^ m * g ≤ (1 - u) ^ m * (1 + u) ^ m := mul_le_mul_of_nonneg_left hg.2 p.le
      _ ≤ f * (1 + u) ^ m := mul_le_mul_of_nonneg_right hf.1 (pow_nonneg (by linarith) m)
  have inv : 2 - r ≤ 1 / r := by
    rw [le_div_iff₀ (by linarith)]; nlinarith [sq_nonneg (r - 1)]
  rw [abs_le]; constructor <;> linarith

/-! ### `normalize` -/

/-- `e₄ = ((1+u)/(1−u))⁴ − 1`, the relative error of a normalized vector. -/
noncomputable def e₄ (u : ℝ) : ℝ := ((1 + u) / (1 - u)) ^ 4 - 1

/-- **`normalize` error.** Exact vector `g ≠ 0`; computed components
`c_i = g_i α_i` (`Fac 2`: `fl(b − λ)` then `·x`); squares `fl(c_i²) = c_i² β_i`,
sum `fl(·+·) = (…)γ`, `fl(√·) = √(…)δ`, `fl(1/·) = (1/…)ε`, `fl(c_i·q) = c_i q ζ_i`
(each `Fac 1`). Then `n_i = ĝ_i ρ_i` with `|ρ_i − 1| ≤ e₄`. -/
theorem normalize_error {g₁ g₂ α₁ α₂ β₁ β₂ γ δ ε ζ₁ ζ₂ : ℝ} (hg : g₁ ^ 2 + g₂ ^ 2 ≠ 0)
    (hα₁ : Fac u 2 α₁) (hα₂ : Fac u 2 α₂) (hβ₁ : Fac u 1 β₁) (hβ₂ : Fac u 1 β₂)
    (hγ : Fac u 1 γ) (hδ : Fac u 1 δ) (hε : Fac u 1 ε) (hζ₁ : Fac u 1 ζ₁) (hζ₂ : Fac u 1 ζ₂) :
    let s := ((g₁ * α₁) ^ 2 * β₁ + (g₂ * α₂) ^ 2 * β₂) * γ
    let q := 1 / (√s * δ) * ε
    let N := √(g₁ ^ 2 + g₂ ^ 2)
    (∃ ρ, g₁ * α₁ * q * ζ₁ = g₁ / N * ρ ∧ |ρ - 1| ≤ e₄ u) ∧
    (∃ ρ, g₂ * α₂ * q * ζ₂ = g₂ / N * ρ ∧ |ρ - 1| ≤ e₄ u) := by
  intro s q N
  have hG : 0 < g₁ ^ 2 + g₂ ^ 2 := lt_of_le_of_ne (by positivity) (Ne.symm hg)
  -- weighted average of the per-component factors α_i²β_i (Fac 5), times γ: Fac 6
  set w := (g₁ ^ 2 * (α₁ ^ 2 * β₁) + g₂ ^ 2 * (α₂ ^ 2 * β₂)) / (g₁ ^ 2 + g₂ ^ 2) with hw
  have fw : Fac u 5 w := Fac.avg hu0 hu1 (sq_nonneg _) (sq_nonneg _) hG
    ((hα₁.sq hu0 hu1).mul hu0 hu1 hβ₁) ((hα₂.sq hu0 hu1).mul hu0 hu1 hβ₂)
  have fwγ : Fac u (3 + 3) (w * γ) := fw.mul hu0 hu1 hγ
  have fσ : Fac u 3 (√(w * γ)) := fwγ.sqrt hu0 hu1
  have hs : s = (g₁ ^ 2 + g₂ ^ 2) * (w * γ) := by
    simp only [s, hw]; field_simp
  have hsq : √s = N * √(w * γ) := by
    rw [hs, Real.sqrt_mul hG.le]
  have hN : 0 < N := Real.sqrt_pos.mpr hG
  have hσ := Fac.pos hu0 hu1 fσ
  have hδ0 := Fac.pos hu0 hu1 hδ
  have num : ∀ {α ζ : ℝ}, Fac u 2 α → Fac u 1 ζ → Fac u 4 (α * ε * ζ) := fun hα hζ =>
    (hα.mul hu0 hu1 hε).mul hu0 hu1 hζ
  have den : Fac u 4 (√(w * γ) * δ) := fσ.mul hu0 hu1 hδ
  have rep : ∀ {g α ζ : ℝ}, g * α * q * ζ = g / N * ((α * ε * ζ) / (√(w * γ) * δ)) := by
    intro g α ζ; simp only [q, hsq]; field_simp
  exact ⟨⟨_, rep, Fac.ratio hu0 hu1 (num hα₁ hζ₁) den⟩, ⟨_, rep, Fac.ratio hu0 hu1 (num hα₂ hζ₂) den⟩⟩

/-! ### `reflect` -/

/-- The proved componentwise bound for `reflect` (see `reflect_error`). -/
noncomputable def reflectBound (u e V : ℝ) : ℝ :=
  (1 + u) * (2 * ((2 * e * V + 2 * V * (1 + e) * ((1 + u) ^ 2 - 1)) * (1 + e) * (1 + u)
    + 2 * V * ((1 + e) * (1 + u) - 1))) + 2 * u * V

omit hu0 hu1 in
theorem abs_mul_sub_le {x x' y y' A B X Y : ℝ} (hx : |x' - x| ≤ A) (hy : |y' - y| ≤ B)
    (hX : |x| ≤ X) (hY : |y'| ≤ Y) : |x' * y' - x * y| ≤ A * Y + X * B := by
  have : x' * y' - x * y = (x' - x) * y' + x * (y' - y) := by ring
  rw [this]
  calc _ ≤ |(x' - x) * y'| + |x * (y' - y)| := abs_add_le _ _
    _ = |x' - x| * |y'| + |x| * |y' - y| := by rw [abs_mul, abs_mul]
    _ ≤ A * Y + X * B := by
        gcongr
        · exact le_trans (abs_nonneg _) hx
        · exact le_trans (abs_nonneg _) hX

/-- **`reflect` error.** Exact unit normal `ĝ` (`|ĝ_i| ≤ 1`, `ĝ₁² + ĝ₂² = 1`),
computed normal `n_i = ĝ_i ρ_i` with `|ρ_i − 1| ≤ e`, input `|v_i| ≤ V`.
Computed: `p_i = v_i n_i φ_i`, `s = (p₁ + p₂)ψ`, `w_i = 2 s n_i χ_i`,
`o_i = (v_i − w_i) ω_i` (each factor `Fac 1`). Then
`|o_i − (v_i − 2(v·ĝ)ĝ_i)| ≤ reflectBound u e V`. -/
theorem reflect_error {v₁ v₂ g₁ g₂ ρ₁ ρ₂ φ₁ φ₂ ψ χ ω e V : ℝ}
    (hg : g₁ ^ 2 + g₂ ^ 2 = 1) (hv₁ : |v₁| ≤ V) (hv₂ : |v₂| ≤ V)
    (hρ₁ : |ρ₁ - 1| ≤ e) (hρ₂ : |ρ₂ - 1| ≤ e)
    (hφ₁ : Fac u 1 φ₁) (hφ₂ : Fac u 1 φ₂) (hψ : Fac u 1 ψ) (hχ : Fac u 1 χ) (hω : Fac u 1 ω) :
    let n₁ := g₁ * ρ₁
    let n₂ := g₂ * ρ₂
    let s := (v₁ * n₁ * φ₁ + v₂ * n₂ * φ₂) * ψ
    |(v₁ - 2 * s * n₁ * χ) * ω - (v₁ - 2 * (v₁ * g₁ + v₂ * g₂) * g₁)| ≤ reflectBound u e V := by
  intro n₁ n₂ s
  have he : 0 ≤ e := le_trans (abs_nonneg _) hρ₁
  have hV : 0 ≤ V := le_trans (abs_nonneg _) hv₁
  have g1 : |g₁| ≤ 1 := by
    rw [← abs_one, ← sq_le_sq]; nlinarith [sq_nonneg g₂, sq_abs g₁]
  have g2 : |g₂| ≤ 1 := by
    rw [← abs_one, ← sq_le_sq]; nlinarith [sq_nonneg g₁, sq_abs g₂]
  have fac1 : ∀ {f : ℝ}, Fac u 1 f → |f - 1| ≤ u := fun {f} h => by
    rw [abs_le]; simp only [Fac, pow_one] at h; constructor <;> linarith [h.1, h.2]
  have fac1' : ∀ {f : ℝ}, Fac u 1 f → |f| ≤ 1 + u := fun {f} h => by
    rw [abs_of_pos (Fac.pos hu0 hu1 h)]; simpa using h.2
  have ρb : ∀ {ρ : ℝ}, |ρ - 1| ≤ e → |ρ| ≤ 1 + e := fun {ρ} h => by
    have := abs_sub_abs_le_abs_sub ρ 1; rw [abs_one] at this; linarith
  -- |n_i − ĝ_i| ≤ e and |n_i| ≤ 1 + e
  have nb : ∀ {g ρ : ℝ}, |g| ≤ 1 → |ρ - 1| ≤ e → |g * ρ - g| ≤ e ∧ |g * ρ| ≤ 1 + e := by
    intro g ρ hg hρ
    constructor
    · rw [show g * ρ - g = g * (ρ - 1) by ring, abs_mul]
      calc |g| * |ρ - 1| ≤ 1 * e := mul_le_mul hg hρ (abs_nonneg _) zero_le_one
        _ = e := one_mul e
    · rw [abs_mul]
      calc |g| * |ρ| ≤ 1 * (1 + e) := mul_le_mul hg (ρb hρ) (abs_nonneg _) zero_le_one
        _ = 1 + e := one_mul _
  obtain ⟨n1e, n1b⟩ := nb g1 hρ₁
  obtain ⟨n2e, n2b⟩ := nb g2 hρ₂
  -- exact dot d = v·ĝ: |d| ≤ 2V
  set d := v₁ * g₁ + v₂ * g₂
  have db : |d| ≤ 2 * V := by
    calc |d| ≤ |v₁ * g₁| + |v₂ * g₂| := abs_add_le _ _
      _ = |v₁| * |g₁| + |v₂| * |g₂| := by rw [abs_mul, abs_mul]
      _ ≤ V * 1 + V * 1 := by gcongr
      _ = 2 * V := by ring
  -- |v·n − d| ≤ 2eV
  have dn : |(v₁ * n₁ + v₂ * n₂) - d| ≤ 2 * e * V := by
    have : (v₁ * n₁ + v₂ * n₂) - d = v₁ * (g₁ * ρ₁ - g₁) + v₂ * (g₂ * ρ₂ - g₂) := by
      simp only [n₁, n₂, d]; ring
    rw [this]
    calc _ ≤ |v₁ * (g₁ * ρ₁ - g₁)| + |v₂ * (g₂ * ρ₂ - g₂)| := abs_add_le _ _
      _ = |v₁| * |g₁ * ρ₁ - g₁| + |v₂| * |g₂ * ρ₂ - g₂| := by rw [abs_mul, abs_mul]
      _ ≤ V * e + V * e := by gcongr
      _ = 2 * e * V := by ring
  -- |s − v·n| ≤ 2V(1+e)((1+u)²−1)
  have q2 : ∀ {f g : ℝ}, Fac u 1 f → Fac u 1 g → |f * g - 1| ≤ (1 + u) ^ 2 - 1 := by
    intro f g hf hg
    have h := hf.mul hu0 hu1 hg
    simp only [Fac] at h
    norm_num at h
    rw [abs_le]; constructor <;> nlinarith [h.1, h.2]
  have sn : |s - (v₁ * n₁ + v₂ * n₂)| ≤ 2 * V * (1 + e) * ((1 + u) ^ 2 - 1) := by
    have : s - (v₁ * n₁ + v₂ * n₂) = v₁ * n₁ * (φ₁ * ψ - 1) + v₂ * n₂ * (φ₂ * ψ - 1) := by
      simp only [s]; ring
    rw [this]
    have t : ∀ {v n f : ℝ}, |v| ≤ V → |n| ≤ 1 + e → Fac u 1 f →
        |v * n * (f * ψ - 1)| ≤ V * (1 + e) * ((1 + u) ^ 2 - 1) := by
      intro v n f hv hn hf
      rw [abs_mul, abs_mul]
      gcongr
      exact q2 hf hψ
    calc _ ≤ |v₁ * n₁ * (φ₁ * ψ - 1)| + |v₂ * n₂ * (φ₂ * ψ - 1)| := abs_add_le _ _
      _ ≤ V * (1 + e) * ((1 + u) ^ 2 - 1) + V * (1 + e) * ((1 + u) ^ 2 - 1) :=
          add_le_add (t hv₁ n1b hφ₁) (t hv₂ n2b hφ₂)
      _ = _ := by ring
  set Δd := 2 * e * V + 2 * V * (1 + e) * ((1 + u) ^ 2 - 1)
  have sd : |s - d| ≤ Δd := by
    calc |s - d| = |(s - (v₁ * n₁ + v₂ * n₂)) + ((v₁ * n₁ + v₂ * n₂) - d)| := by ring_nf
      _ ≤ _ := abs_add_le _ _
      _ ≤ _ := add_le_add sn dn
      _ = Δd := by ring
  -- |n₁χ − ĝ₁| ≤ (1+e)(1+u) − 1, |n₁χ| ≤ (1+e)(1+u)
  have nχ : |n₁ * χ - g₁| ≤ (1 + e) * (1 + u) - 1 := by
    have h1 : n₁ * χ - g₁ = g₁ * (ρ₁ * χ - 1) := by simp only [n₁]; ring
    have h2 : |ρ₁ * χ - 1| ≤ (1 + e) * (1 + u) - 1 := by
      have : ρ₁ * χ - 1 = (ρ₁ - 1) * χ + (χ - 1) := by ring
      rw [this]
      calc _ ≤ |(ρ₁ - 1) * χ| + |χ - 1| := abs_add_le _ _
        _ = |ρ₁ - 1| * |χ| + |χ - 1| := by rw [abs_mul]
        _ ≤ e * (1 + u) + u := by gcongr; exact fac1' hχ; exact fac1 hχ
        _ = (1 + e) * (1 + u) - 1 := by ring
    rw [h1, abs_mul]
    calc |g₁| * |ρ₁ * χ - 1| ≤ 1 * ((1 + e) * (1 + u) - 1) :=
          mul_le_mul g1 h2 (abs_nonneg _) zero_le_one
      _ = _ := one_mul _
  have nχb : |n₁ * χ| ≤ (1 + e) * (1 + u) := by
    rw [abs_mul]; exact mul_le_mul n1b (fac1' hχ) (abs_nonneg _) (by linarith)
  -- |w₁ − 2dĝ₁| with w₁ = 2 s n₁ χ
  have wb : |2 * s * n₁ * χ - 2 * d * g₁|
      ≤ 2 * (Δd * ((1 + e) * (1 + u)) + 2 * V * ((1 + e) * (1 + u) - 1)) := by
    have h := abs_mul_sub_le sd nχ db nχb
    have : 2 * s * n₁ * χ - 2 * d * g₁ = 2 * (s * (n₁ * χ) - d * g₁) := by ring
    rw [this, abs_mul, abs_two]
    linarith
  -- final: o₁ = (v₁ − w₁)ω
  set R := v₁ - 2 * d * g₁
  have Rb : |R| ≤ 2 * V := by
    -- |R| ≤ |v| for a reflection; use the crude |R|² ≤ |v|² ≤ 2V²... bound by 2V
    have hR : R ^ 2 + (v₂ - 2 * d * g₂) ^ 2 = v₁ ^ 2 + v₂ ^ 2 := by
      simp only [R, d]; linear_combination 4 * (v₁ * g₁ + v₂ * g₂) ^ 2 * hg
    have v1 : v₁ ^ 2 ≤ V ^ 2 := by rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) hv₁ 2
    have v2 : v₂ ^ 2 ≤ V ^ 2 := by rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) hv₂ 2
    rw [← abs_of_nonneg (by linarith : (0:ℝ) ≤ 2 * V), ← sq_le_sq]
    nlinarith [sq_nonneg (v₂ - 2 * d * g₂)]
  have : (v₁ - 2 * s * n₁ * χ) * ω - R = (R - (2 * s * n₁ * χ - 2 * d * g₁)) * ω - R := by
    simp only [R]; ring
  rw [this]
  have : (R - (2 * s * n₁ * χ - 2 * d * g₁)) * ω - R
      = -(2 * s * n₁ * χ - 2 * d * g₁) * ω + R * (ω - 1) := by ring
  rw [this]
  calc _ ≤ |-(2 * s * n₁ * χ - 2 * d * g₁) * ω| + |R * (ω - 1)| := abs_add_le _ _
    _ = |2 * s * n₁ * χ - 2 * d * g₁| * |ω| + |R| * |ω - 1| := by
        rw [abs_mul, abs_neg, abs_mul]
    _ ≤ 2 * (Δd * ((1 + e) * (1 + u)) + 2 * V * ((1 + e) * (1 + u) - 1)) * (1 + u)
          + 2 * V * u := by
        have hΔ : 0 ≤ Δd := by
          simp only [Δd]; have : 0 ≤ (1 + u) ^ 2 - 1 := by nlinarith
          positivity
        have hk : 0 ≤ (1 + e) * (1 + u) - 1 := by nlinarith
        exact add_le_add (mul_le_mul wb (fac1' hω) (abs_nonneg _) (by positivity))
          (mul_le_mul Rb (fac1 hω) (abs_nonneg _) (by linarith))
    _ = reflectBound u e V := by unfold reflectBound; ring

/-! ### Flight -/

/-- The proved off-ray bound of `offline_error`. -/
noncomputable def offlineBound (u e t v₁ v₂ p₁ p₂ : ℝ) : ℝ :=
  2 * |t| * |v₁ * v₂| * ((1 + e) * (1 + u) ^ 2 - 1) + u * (|p₁| + |p₂|)

/-- **Off-ray error of the hit.** Direction `d_i = v̂_i ρ_i` (`|ρ_i − 1| ≤ e`,
from `normalize_error`), `m_i = d_i t μ_i`, `h_i = (p_i + m_i) ν_i`. The angular
momentum offset of `h` from the exact ray through `p` along `v̂` is
`|(h − p) × v̂| ≤ 2|t||v̂₁ v̂₂| c + u(|p₁| + |p₂|)` with `c = (1+e)(1+u)² − 1`,
whatever `t` is. -/
theorem offline_error {p₁ p₂ v₁ v₂ t ρ₁ ρ₂ μ₁ μ₂ ν₁ ν₂ e : ℝ}
    (hv₁ : |v₁| ≤ 1) (hv₂ : |v₂| ≤ 1) (hρ₁ : |ρ₁ - 1| ≤ e) (hρ₂ : |ρ₂ - 1| ≤ e)
    (hμ₁ : Fac u 1 μ₁) (hμ₂ : Fac u 1 μ₂) (hν₁ : Fac u 1 ν₁) (hν₂ : Fac u 1 ν₂) :
    let h₁ := (p₁ + v₁ * ρ₁ * t * μ₁) * ν₁
    let h₂ := (p₂ + v₂ * ρ₂ * t * μ₂) * ν₂
    |(h₁ - p₁) * v₂ - (h₂ - p₂) * v₁| ≤ offlineBound u e t v₁ v₂ p₁ p₂ := by
  intro h₁ h₂
  unfold offlineBound
  have he : 0 ≤ e := le_trans (abs_nonneg _) hρ₁
  have c3 : ∀ {ρ μ ν : ℝ}, |ρ - 1| ≤ e → Fac u 1 μ → Fac u 1 ν →
      |ρ * μ * ν - 1| ≤ (1 + e) * (1 + u) ^ 2 - 1 := by
    intro ρ μ ν hρ hμ hν
    have hμν := hμ.mul hu0 hu1 hν
    simp only [Fac] at hμν
    norm_num at hμν
    have hμν0 : 0 < μ * ν := Fac.pos hu0 hu1 (hμ.mul hu0 hu1 hν)
    have : ρ * μ * ν - 1 = (ρ - 1) * (μ * ν) + (μ * ν - 1) := by ring
    rw [this]
    calc _ ≤ |(ρ - 1) * (μ * ν)| + |μ * ν - 1| := abs_add_le _ _
      _ = |ρ - 1| * (μ * ν) + |μ * ν - 1| := by rw [abs_mul, abs_of_pos hμν0]
      _ ≤ e * (1 + u) ^ 2 + ((1 + u) ^ 2 - 1) := by
          gcongr
          · exact hμν.2
          · rw [abs_le]; constructor <;> nlinarith [hμν.1, hμν.2]
      _ = (1 + e) * (1 + u) ^ 2 - 1 := by ring
  have f1 : ∀ {ν : ℝ}, Fac u 1 ν → |ν - 1| ≤ u := fun {ν} h => by
    rw [abs_le]; simp only [Fac, pow_one] at h; constructor <;> linarith [h.1, h.2]
  have key : (h₁ - p₁) * v₂ - (h₂ - p₂) * v₁
      = t * v₁ * v₂ * ((ρ₁ * μ₁ * ν₁ - 1) - (ρ₂ * μ₂ * ν₂ - 1))
        + (p₁ * (ν₁ - 1) * v₂ - p₂ * (ν₂ - 1) * v₁) := by
    simp only [h₁, h₂]; ring
  rw [key]
  have A : |t * v₁ * v₂ * ((ρ₁ * μ₁ * ν₁ - 1) - (ρ₂ * μ₂ * ν₂ - 1))|
      ≤ |t| * |v₁ * v₂| * (2 * ((1 + e) * (1 + u) ^ 2 - 1)) := by
    rw [mul_assoc t, abs_mul, abs_mul]
    gcongr
    calc _ ≤ |ρ₁ * μ₁ * ν₁ - 1| + |ρ₂ * μ₂ * ν₂ - 1| := abs_sub _ _
      _ ≤ _ := add_le_add (c3 hρ₁ hμ₁ hν₁) (c3 hρ₂ hμ₂ hν₂)
      _ = _ := by ring
  have B : |p₁ * (ν₁ - 1) * v₂ - p₂ * (ν₂ - 1) * v₁| ≤ u * (|p₁| + |p₂|) := by
    calc _ ≤ |p₁ * (ν₁ - 1) * v₂| + |p₂ * (ν₂ - 1) * v₁| := abs_sub _ _
      _ = |p₁| * |ν₁ - 1| * |v₂| + |p₂| * |ν₂ - 1| * |v₁| := by simp only [abs_mul]
      _ ≤ |p₁| * u * 1 + |p₂| * u * 1 := by gcongr; exact f1 hν₁; exact f1 hν₂
      _ = u * (|p₁| + |p₂|) := by ring
  calc _ ≤ _ := abs_add_le _ _
    _ ≤ _ := add_le_add A B
    _ = _ := by ring

end BilliardSpec.Rounding
