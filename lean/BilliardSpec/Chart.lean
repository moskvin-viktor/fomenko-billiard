/-
The confocal chart `(λ₁, λ₂)` and why the grid model of `Genus.lean` is the
right one (`docs/math/liouville_tori.md` §3–§4, §7 "Fact 1").

What the grid model assumes, and where it is proved:

* **Four sheets over every chart point** — the level set `{F = Λ|v|²}` at a
  point off the axes has exactly the four velocities `(±|G₁|, ±|G₂|)`
  (`chart_speed_sq`, `velocity_determined`, `fiber_signs`).
* **A wall `λᵢ = const` flips sheet `σᵢ` and keeps `σⱼ`** — because confocal
  quadrics cross at right angles (`confocal_orthogonal`, `reflect_chart`).
* **The accessible region is the grid mask of `molecule::grid::accessible_grid`**
  — elliptic caustic `λ₁ ≤ Λ`, hyperbolic caustic `λ₂ ≥ Λ`
  (`accessible_elliptic`, `accessible_hyperbolic`), and the caustic itself is a
  turning point `λ̇ᵢ = 0` (`turning_at_caustic`), i.e. a fold of the sheet
  `σᵢ` — glued like a wall.
* **Folds** `λ₁ = b` (the `x`-axis) and `λ₂ = a` (the `y`-axis), where the chart
  is 2:1 (`fold_b`, `fold_a`) — handled by the quadrant labels of
  `table::Quadrant`; inside one quadrant every chart boundary is a wall, a
  caustic, or a fold.

Rust counterparts:
    λ̇ᵢ = 2Gᵢ / (λᵢ − λⱼ)        -- torus::confocal::lam_dots
    accessible mask             -- molecule::grid::accessible_grid
    four velocities at a point  -- level::fibre

Rust property tests: `tests/lean_spec.rs` (module `chart_spec`).
-/
import BilliardSpec.Integral

namespace BilliardSpec

variable (a b : ℝ)

/-- Half of `∇Q_λ · v`: `λ̇ = 2G/(λ − λ')` (`lam_dots`). -/
def G (lam x y u v : ℝ) : ℝ := x * (b - lam) * u + y * (a - lam) * v

/-- The cubic `P(λ) = (a − λ)(b − λ)(Λ − λ)` of the elliptic curve. -/
def Pc (Λ lam : ℝ) : ℝ := (a - lam) * (b - lam) * (Λ - lam)

/-- A point on two distinct quadrics has them as its confocal coordinates. -/
theorem vieta_of_on_both {l₁ l₂ x y : ℝ} (h₁ : Q a b l₁ x y = 0) (h₂ : Q a b l₂ x y = 0)
    (hne : l₁ ≠ l₂) :
    l₁ + l₂ = a + b - x ^ 2 - y ^ 2 ∧ l₁ * l₂ = a * b - b * x ^ 2 - a * y ^ 2 := by
  unfold Q at h₁ h₂
  have e : (l₂ - l₁) * (x ^ 2 + y ^ 2 - a - b + l₁ + l₂) = 0 := by linear_combination h₁ - h₂
  have hs : l₁ + l₂ = a + b - x ^ 2 - y ^ 2 := by
    rcases mul_eq_zero.mp e with h | h
    · exact absurd (by linarith) hne
    · linarith
  exact ⟨hs, by linear_combination h₁ + l₁ * hs⟩

/-- **Confocal quadrics cross at right angles.** -/
theorem confocal_orthogonal {l₁ l₂ x y : ℝ} (h₁ : Q a b l₁ x y = 0) (h₂ : Q a b l₂ x y = 0)
    (hne : l₁ ≠ l₂) :
    gradX b l₁ x * gradX b l₂ x + gradY a l₁ y * gradY a l₂ y = 0 := by
  obtain ⟨hs, hp⟩ := vieta_of_on_both a b h₁ h₂ hne
  unfold Q at h₁
  unfold gradX gradY
  linear_combination 4 * ((b - l₂) * h₁ + (a - l₁) * (hp - b * hs))

/-- **A wall is a sheet flip.** Reflecting off the quadric `λ₁` (through a
point whose other coordinate is `λ₂`) negates `G₁` — hence `λ̇₁` — and leaves
`G₂`, hence `λ̇₂`, unchanged. -/
theorem reflect_chart {l₁ l₂ x y u v : ℝ} (h₁ : Q a b l₁ x y = 0) (h₂ : Q a b l₂ x y = 0)
    (hne : l₁ ≠ l₂) (hn : gradX b l₁ x ^ 2 + gradY a l₁ y ^ 2 ≠ 0) :
    G a b l₁ x y (reflectX (gradX b l₁ x) (gradY a l₁ y) u v)
                 (reflectY (gradX b l₁ x) (gradY a l₁ y) u v) = -G a b l₁ x y u v ∧
    G a b l₂ x y (reflectX (gradX b l₁ x) (gradY a l₁ y) u v)
                 (reflectY (gradX b l₁ x) (gradY a l₁ y) u v) = G a b l₂ x y u v := by
  have ho := confocal_orthogonal a b h₁ h₂ hne
  constructor
  · set nx := gradX b l₁ x with hnx
    set ny := gradY a l₁ y with hny
    have k : G a b l₁ x y (reflectX nx ny u v) (reflectY nx ny u v)
        = G a b l₁ x y u v - 2 * (u * nx + v * ny) / (nx ^ 2 + ny ^ 2) * ((nx ^ 2 + ny ^ 2) / 2) := by
      simp only [hnx, hny, G, reflectX, reflectY, gradX, gradY]; ring
    have k2 : u * nx + v * ny = 2 * G a b l₁ x y u v := by
      simp only [hnx, hny, G, gradX, gradY]; ring
    rw [k, k2]; field_simp; ring
  · have : G a b l₂ x y (reflectX (gradX b l₁ x) (gradY a l₁ y) u v)
                 (reflectY (gradX b l₁ x) (gradY a l₁ y) u v) - G a b l₂ x y u v
        = -(2 * (u * gradX b l₁ x + v * gradY a l₁ y) / (gradX b l₁ x ^ 2 + gradY a l₁ y ^ 2))
            * ((gradX b l₁ x * gradX b l₂ x + gradY a l₁ y * gradY a l₂ y) / 2) := by
      unfold G reflectX reflectY gradX gradY; ring
    rw [ho, zero_div, mul_zero] at this
    linarith

/-- **Implicit differentiation** (`lam_dots`). If `λ(s)` stays a root of the
characteristic polynomial along a motion with velocity `(u, v)`, and `l₂` is the
other root at time `t`, then `λ̇ = 2G/(λ − l₂)`. -/
theorem lamDot {X Y Lm : ℝ → ℝ} {u v d l₂ t : ℝ}
    (hX : HasDerivAt X u t) (hY : HasDerivAt Y v t) (hL : HasDerivAt Lm d t)
    (hroot : ∀ s, charPoly a b (X s) (Y s) (Lm s) = 0)
    (hs : Lm t + l₂ = a + b - X t ^ 2 - Y t ^ 2) (hne : Lm t ≠ l₂) :
    d = 2 * G a b (Lm t) (X t) (Y t) u v / (Lm t - l₂) := by
  have T := ((hL.pow 2).sub ((((hasDerivAt_const t (a + b)).sub (hX.pow 2)).sub
      (hY.pow 2)).mul hL)).add (((hasDerivAt_const t (a * b)).sub
      ((hX.pow 2).const_mul b)).sub ((hY.pow 2).const_mul a))
  have T' : HasDerivAt (fun _ => (0 : ℝ))
      (2 * Lm t * d - ((-2 * X t * u - 2 * Y t * v) * Lm t + (a + b - X t ^ 2 - Y t ^ 2) * d)
        + (-b * (2 * X t * u) - a * (2 * Y t * v))) t := by
    convert T using 1
    · funext s
      simp only [Pi.add_apply, Pi.sub_apply, Pi.mul_apply, Pi.pow_apply]
      have := hroot s; unfold charPoly at this; linarith
    · simp
  have h0 := T'.unique (hasDerivAt_const t (0 : ℝ))
  have hne' : Lm t - l₂ ≠ 0 := sub_ne_zero.mpr hne
  rw [eq_div_iff hne']
  unfold G
  linear_combination h0 - d * hs

/-- The identity behind the chart speed (from sympy, checked by `ring`):
`G_λ² − (a−λ)(b−λ)(F − λ|v|²) = (b u² + a v² − λ|v|²)·Q_λ`. -/
theorem G_sq_identity (lam x y u v : ℝ) :
    G a b lam x y u v ^ 2 - (a - lam) * (b - lam) * (F a b x y u v - lam * energy u v)
      = (b * u ^ 2 + a * v ^ 2 - lam * energy u v) * Q a b lam x y := by
  unfold G F angMom energy Q; ring

/-- **Chart speed.** On the quadric `λ` and the level `F = Λ|v|²`:
`G² = P(λ)|v|²`, i.e. `λ̇ᵢ² = 4 P(λᵢ)|v|² / (λ₁ − λ₂)²`. -/
theorem chart_speed_sq {Λ lam x y u v : ℝ} (hQ : Q a b lam x y = 0)
    (hF : F a b x y u v = Λ * energy u v) :
    G a b lam x y u v ^ 2 = Pc a b Λ lam * energy u v := by
  have := G_sq_identity a b lam x y u v
  rw [hQ, mul_zero, hF] at this
  unfold Pc; linear_combination this

/-- **Elliptic caustic:** the motion stays where `λ₁ ≤ Λ`. -/
theorem accessible_elliptic {Λ lam x y u v : ℝ} (hab : b < a) (hl : lam < b)
    (hQ : Q a b lam x y = 0) (hF : F a b x y u v = Λ * energy u v) (hE : 0 < energy u v) :
    lam ≤ Λ := by
  have h := chart_speed_sq a b hQ hF
  have hP : 0 ≤ Pc a b Λ lam := by
    by_contra hc; push Not at hc
    nlinarith [sq_nonneg (G a b lam x y u v), mul_neg_of_neg_of_pos hc hE]
  unfold Pc at hP
  have hpos : 0 < (a - lam) * (b - lam) := mul_pos (by linarith) (by linarith)
  by_contra hc; push Not at hc
  nlinarith

/-- **Hyperbolic caustic:** the motion stays where `λ₂ ≥ Λ`. -/
theorem accessible_hyperbolic {Λ lam x y u v : ℝ} (hb : b < lam) (ha : lam < a)
    (hQ : Q a b lam x y = 0) (hF : F a b x y u v = Λ * energy u v) (hE : 0 < energy u v) :
    Λ ≤ lam := by
  have h := chart_speed_sq a b hQ hF
  have hP : 0 ≤ Pc a b Λ lam := by
    by_contra hc; push Not at hc
    nlinarith [sq_nonneg (G a b lam x y u v), mul_neg_of_neg_of_pos hc hE]
  unfold Pc at hP
  have hneg : (a - lam) * (b - lam) < 0 := mul_neg_of_pos_of_neg (by linarith) (by linarith)
  by_contra hc; push Not at hc
  nlinarith

/-- **Turning point:** on the caustic `λᵢ = Λ` the chart velocity vanishes. -/
theorem turning_at_caustic {Λ x y u v : ℝ} (hQ : Q a b Λ x y = 0)
    (hF : F a b x y u v = Λ * energy u v) : G a b Λ x y u v = 0 := by
  have h := chart_speed_sq a b hQ hF
  unfold Pc at h; simp at h; exact h

/-- `(G₁, G₂)` determines the velocity at a point off the axes. -/
theorem velocity_determined {l₁ l₂ x y u v u' v' : ℝ} (hab : a ≠ b) (hne : l₁ ≠ l₂)
    (hx : x ≠ 0) (hy : y ≠ 0)
    (e₁ : G a b l₁ x y u v = G a b l₁ x y u' v') (e₂ : G a b l₂ x y u v = G a b l₂ x y u' v') :
    u = u' ∧ v = v' := by
  unfold G at e₁ e₂
  have hd : x * y * (a - b) * (l₂ - l₁) ≠ 0 :=
    mul_ne_zero (mul_ne_zero (mul_ne_zero hx hy) (sub_ne_zero.mpr hab))
      (sub_ne_zero.mpr (Ne.symm hne))
  have hu : x * y * (a - b) * (l₂ - l₁) * (u - u') = 0 := by
    linear_combination (a - l₂) * y * e₁ - (a - l₁) * y * e₂
  have hv : x * y * (a - b) * (l₂ - l₁) * (v - v') = 0 := by
    linear_combination -(b - l₂) * x * e₁ + (b - l₁) * x * e₂
  constructor
  · have := (mul_eq_zero.mp hu).resolve_left hd; linarith
  · have := (mul_eq_zero.mp hv).resolve_left hd; linarith

/-- **Four sheets.** Two velocities of the same speed and `Λ` at the same
point agree in `|G₁|` and `|G₂|`: each `Gᵢ` can only flip sign. With
`velocity_determined`, the fibre over a chart point is the four sign choices. -/
theorem fiber_signs {l x y u v u' v' : ℝ} (hQ : Q a b l x y = 0)
    (hE : energy u v = energy u' v') (hF : F a b x y u v = F a b x y u' v') :
    G a b l x y u' v' = G a b l x y u v ∨ G a b l x y u' v' = -G a b l x y u v := by
  have h₁ := G_sq_identity a b l x y u v
  have h₂ := G_sq_identity a b l x y u' v'
  rw [hQ, mul_zero] at h₁ h₂
  have : G a b l x y u' v' ^ 2 = G a b l x y u v ^ 2 := by
    rw [hE, hF] at h₁; linarith
  exact sq_eq_sq_iff_eq_or_eq_neg.mp this

/-- **Fold at `λ₁ = b`:** `(b − λ₁)(λ₂ − b) = (a − b)y²` — `λ₁` touches `b`
exactly on the `x`-axis, quadratically (the chart is 2:1 there). -/
theorem fold_b {l₁ l₂ x y : ℝ} (hs : l₁ + l₂ = a + b - x ^ 2 - y ^ 2)
    (hp : l₁ * l₂ = a * b - b * x ^ 2 - a * y ^ 2) :
    (b - l₁) * (l₂ - b) = (a - b) * y ^ 2 := by
  linear_combination -hp + b * hs

/-- **Fold at `λ₂ = a`:** `(a − λ₂)(a − λ₁) = (a − b)x²` — on the `y`-axis. -/
theorem fold_a {l₁ l₂ x y : ℝ} (hs : l₁ + l₂ = a + b - x ^ 2 - y ^ 2)
    (hp : l₁ * l₂ = a * b - b * x ^ 2 - a * y ^ 2) :
    (a - l₂) * (a - l₁) = (a - b) * x ^ 2 := by
  linear_combination hp - a * hs

/-! ### The fibre as a quadratic form -/

/-- **The level at a point is a quadratic form in the velocity.**
`F − Λ|v|² = (b − Λ − y²)u² + 2xy·uv + (a − Λ − x²)v²` — what
`level::fibre` solves for the level-`Λ` directions at `(x, y)`. -/
theorem level_quadratic (Λ x y u v : ℝ) :
    F a b x y u v - Λ * energy u v
      = (b - Λ - y ^ 2) * u ^ 2 + 2 * (x * y) * (u * v) + (a - Λ - x ^ 2) * v ^ 2 := by
  unfold F angMom energy; ring

/-- **Its discriminant is the caustic quadric.** `(xy)² − (b−Λ−y²)(a−Λ−x²) = Q_Λ(x, y)`:
the fibre has four points outside the caustic (`Q_Λ > 0`), two on it (one
tangent line, both orientations), none inside. -/
theorem level_discriminant (Λ x y : ℝ) :
    (x * y) ^ 2 - (b - Λ - y ^ 2) * (a - Λ - x ^ 2) = Q a b Λ x y := by
  unfold Q; ring

/-- A definite binary quadratic form vanishes only at zero. -/
theorem definite_form_zero {A B C u v : ℝ} (hd : B ^ 2 < A * C)
    (h : A * u ^ 2 + 2 * B * (u * v) + C * v ^ 2 = 0) : u = 0 ∧ v = 0 := by
  have hA : A ≠ 0 := by rintro rfl; nlinarith [sq_nonneg B]
  have key : A * (A * u ^ 2 + 2 * B * (u * v) + C * v ^ 2)
      = (A * u + B * v) ^ 2 + (A * C - B ^ 2) * v ^ 2 := by ring
  rw [h, mul_zero] at key
  have hv2 : v ^ 2 = 0 := by nlinarith [sq_nonneg (A * u + B * v), sq_nonneg v]
  have hv : v = 0 := pow_eq_zero_iff (two_ne_zero) |>.mp hv2
  subst hv
  have : A * u ^ 2 = 0 := by simpa using h
  exact ⟨pow_eq_zero_iff two_ne_zero |>.mp ((mul_eq_zero.mp this).resolve_left hA), rfl⟩

/-- Inside the caustic (`Q_Λ < 0`) no velocity is on the level. -/
theorem fibre_empty_inside {Λ x y u v : ℝ} (hQ : Q a b Λ x y < 0) (hv : energy u v ≠ 0) :
    F a b x y u v ≠ Λ * energy u v := by
  intro h
  have hq := level_quadratic a b Λ x y u v
  rw [h, sub_self] at hq
  have hd := level_discriminant a b Λ x y
  obtain ⟨hu, hv'⟩ := definite_form_zero (by linarith) hq.symm
  exact hv (by unfold energy; rw [hu, hv']; ring)

end BilliardSpec
