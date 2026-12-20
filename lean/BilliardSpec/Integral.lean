/-
The two integrals of motion of a confocal billiard, and why they are conserved
(`docs/math/confocal_quadrics.md`, "Integrals of Motion").

Rust counterparts:
    caustic parameter Λ(p, v)         -- torus::confocal::caustic
    specular reflection               -- quadratic::ConfocalQuadric::reflect
    free flight + reflection          -- domain::Domain::trace
    ray/caustic tangency              -- quadratic::ConfocalQuadric::intersect_roots

Rust property tests: `tests/lean_spec.rs` (module `integral`).
-/
import BilliardSpec.Confocal

namespace BilliardSpec

variable (a b : ℝ)

/-- Twice the kinetic energy, `|v|²`. -/
def energy (u v : ℝ) : ℝ := u ^ 2 + v ^ 2

/-- Angular momentum `L = x·v_y − y·v_x`. -/
def angMom (x y u v : ℝ) : ℝ := x * v - y * u

/-- The (unnormalized) second integral `F = b·v_x² + a·v_y² − L²`.
It is homogeneous of degree 2 in the velocity; the caustic parameter is
`Λ = F / |v|²`. -/
def F (x y u v : ℝ) : ℝ := b * u ^ 2 + a * v ^ 2 - angMom x y u v ^ 2

/-- The caustic parameter `Λ = F / |v|²`. -/
noncomputable def caustic (x y u v : ℝ) : ℝ := F a b x y u v / energy u v

/-- `torus::confocal::caustic` computes `b − L² + (a − b)v_y²` after normalizing
`v`; for a unit velocity this is exactly `F`. -/
theorem caustic_rust_form (x y u v : ℝ) (hv : energy u v = 1) :
    caustic a b x y u v = b - angMom x y u v ^ 2 + (a - b) * v ^ 2 := by
  unfold caustic; rw [hv, div_one]; unfold energy at hv; unfold F
  linear_combination b * hv

/-- **Doc correction.** `docs/math/confocal_quadrics.md` used to state
`Λ = v_x²/a + v_y²/b − L²/(ab)`.  That expression is `F/(ab)` — proportional to
the conserved quantity, but not the caustic parameter. -/
theorem doc_formula_eq (x y u v : ℝ) (ha : a ≠ 0) (hb : b ≠ 0) :
    u ^ 2 / a + v ^ 2 / b - angMom x y u v ^ 2 / (a * b) = F a b x y u v / (a * b) := by
  unfold F; field_simp

/-- `Λ` does not depend on the speed. -/
theorem caustic_scale (x y u v k : ℝ) (hk : k ≠ 0) :
    caustic a b x y (k * u) (k * v) = caustic a b x y u v := by
  unfold caustic F energy angMom
  by_cases h : u ^ 2 + v ^ 2 = 0
  · have : (k * u) ^ 2 + (k * v) ^ 2 = k ^ 2 * (u ^ 2 + v ^ 2) := by ring
    rw [this, h]; simp
  · field_simp

/-! ### Free flight -/

/-- **Free flight conserves `F`** (both `L` and the velocity are constant on a line). -/
theorem F_flight (x y u v t : ℝ) :
    F a b (x + t * u) (y + t * v) u v = F a b x y u v := by
  unfold F angMom; ring

/-! ### Reflection -/

/-- Specular reflection `v' = v − 2 (v·n)/(n·n) n` in an (unnormalized) normal `n`.
`ConfocalQuadric::reflect` uses the unit normal `−∇Q/|∇Q|`; the map is the same. -/
noncomputable def reflectX (nx ny u v : ℝ) : ℝ := u - 2 * (u * nx + v * ny) / (nx ^ 2 + ny ^ 2) * nx
noncomputable def reflectY (nx ny u v : ℝ) : ℝ := v - 2 * (u * nx + v * ny) / (nx ^ 2 + ny ^ 2) * ny

/-- Reflection is independent of the normal's length and sign. -/
theorem reflect_scale (nx ny u v k : ℝ) (hk : k ≠ 0) :
    reflectX (k * nx) (k * ny) u v = reflectX nx ny u v ∧
    reflectY (k * nx) (k * ny) u v = reflectY nx ny u v := by
  unfold reflectX reflectY
  by_cases h : nx ^ 2 + ny ^ 2 = 0
  · have hx : nx = 0 := by nlinarith [sq_nonneg nx, sq_nonneg ny]
    have hy : ny = 0 := by nlinarith [sq_nonneg nx, sq_nonneg ny]
    simp [hx, hy]
  · constructor <;> field_simp

/-- **Reflection conserves energy.** -/
theorem energy_reflect (nx ny u v : ℝ) (hn : nx ^ 2 + ny ^ 2 ≠ 0) :
    energy (reflectX nx ny u v) (reflectY nx ny u v) = energy u v := by
  unfold energy reflectX reflectY; field_simp; ring

/-- `F` is homogeneous of degree 2 in the velocity. -/
theorem F_div (x y X Y N : ℝ) (hN : N ≠ 0) :
    F a b x y (X / N) (Y / N) = F a b x y X Y / N ^ 2 := by
  unfold F angMom; field_simp

/-- The polynomial identity behind Joachimsthal/Chasles: reflecting in the normal
of `Q_λ` at `(x, y)` changes `F` by a multiple of `Q_λ(x, y)`. -/
theorem F_reflect_identity (lam x y u v : ℝ)
    (hn : gradX b lam x ^ 2 + gradY a lam y ^ 2 ≠ 0) :
    F a b x y (reflectX (gradX b lam x) (gradY a lam y) u v)
             (reflectY (gradX b lam x) (gradY a lam y) u v) - F a b x y u v
      = 64 * x * y * (a - b)
          * (-a * u * y + b * v * x + lam * u * y - lam * v * x)
          * (a * v * y + b * u * x - lam * u * x - lam * v * y)
          * Q a b lam x y / (gradX b lam x ^ 2 + gradY a lam y ^ 2) ^ 2 := by
  set nx := gradX b lam x with hnx
  set ny := gradY a lam y with hny
  set N := nx ^ 2 + ny ^ 2 with hN
  have hX : reflectX nx ny u v = (u * N - 2 * (u * nx + v * ny) * nx) / N := by
    unfold reflectX; rw [← hN]; field_simp
  have hY : reflectY nx ny u v = (v * N - 2 * (u * nx + v * ny) * ny) / N := by
    unfold reflectY; rw [← hN]; field_simp
  rw [hX, hY, F_div a b x y _ _ N hn, div_sub' (pow_ne_zero 2 hn), div_left_inj₀ (pow_ne_zero 2 hn)]
  simp only [hN, hnx, hny, gradX, gradY, F, angMom, Q]
  ring

/-- **Reflection off any confocal quadric conserves `F`** (hence `Λ`): the
quadric the ball bounces off can be any member `λ` of the family, not just the
caustic. -/
theorem F_reflect (lam x y u v : ℝ) (hQ : Q a b lam x y = 0)
    (hn : gradX b lam x ^ 2 + gradY a lam y ^ 2 ≠ 0) :
    F a b x y (reflectX (gradX b lam x) (gradY a lam y) u v)
             (reflectY (gradX b lam x) (gradY a lam y) u v) = F a b x y u v := by
  have h := F_reflect_identity a b lam x y u v hn
  rw [hQ] at h; simp at h; linarith

theorem caustic_reflect (lam x y u v : ℝ) (hQ : Q a b lam x y = 0)
    (hn : gradX b lam x ^ 2 + gradY a lam y ^ 2 ≠ 0) :
    caustic a b x y (reflectX (gradX b lam x) (gradY a lam y) u v)
                    (reflectY (gradX b lam x) (gradY a lam y) u v) = caustic a b x y u v := by
  unfold caustic
  rw [F_reflect a b lam x y u v hQ hn, energy_reflect _ _ u v hn]

/-! ### Whole trajectories -/

/-- One billiard step: fly for time `t` to a point on the wall `Q_λ = 0`, then
reflect there. -/
structure Step where
  lam : ℝ
  t : ℝ

/-- Phase state `(x, y, v_x, v_y)`. -/
structure State where
  x : ℝ
  y : ℝ
  u : ℝ
  v : ℝ

noncomputable def Step.apply (s : Step) (p : State) : State :=
  let x' := p.x + s.t * p.u
  let y' := p.y + s.t * p.v
  { x := x', y := y'
    u := reflectX (gradX b s.lam x') (gradY a s.lam y') p.u p.v
    v := reflectY (gradX b s.lam x') (gradY a s.lam y') p.u p.v }

/-- A step is admissible when it lands on its wall at a non-singular point. -/
def Step.Admissible (s : Step) (p : State) : Prop :=
  Q a b s.lam (p.x + s.t * p.u) (p.y + s.t * p.v) = 0 ∧
  gradX b s.lam (p.x + s.t * p.u) ^ 2 + gradY a s.lam (p.y + s.t * p.v) ^ 2 ≠ 0

noncomputable def run : List Step → State → State
  | [], p => p
  | s :: ss, p => run ss (s.apply a b p)

def RunAdmissible : List Step → State → Prop
  | [], _ => True
  | s :: ss, p => s.Admissible a b p ∧ RunAdmissible ss (s.apply a b p)

theorem F_step (s : Step) (p : State) (h : s.Admissible a b p) :
    F a b (s.apply a b p).x (s.apply a b p).y (s.apply a b p).u (s.apply a b p).v
      = F a b p.x p.y p.u p.v := by
  simp only [Step.apply]
  rw [F_reflect a b s.lam _ _ p.u p.v h.1 h.2, F_flight]

theorem energy_step (s : Step) (p : State) (h : s.Admissible a b p) :
    energy (s.apply a b p).u (s.apply a b p).v = energy p.u p.v := by
  simp only [Step.apply]; exact energy_reflect _ _ _ _ h.2

/-- **Liouville integrability of confocal billiards.** Along any sequence of
bounces off walls of the confocal family, `|v|²` and `F` — hence the caustic
parameter `Λ` — are constant. This is the invariant `domain::Domain::trace` must
preserve. -/
theorem integrals_conserved (ss : List Step) (p : State) (h : RunAdmissible a b ss p) :
    energy (run a b ss p).u (run a b ss p).v = energy p.u p.v ∧
    F a b (run a b ss p).x (run a b ss p).y (run a b ss p).u (run a b ss p).v
      = F a b p.x p.y p.u p.v := by
  induction ss generalizing p with
  | nil => exact ⟨rfl, rfl⟩
  | cons s ss ih =>
    obtain ⟨hs, hrest⟩ := h
    obtain ⟨he, hf⟩ := ih _ hrest
    exact ⟨he.trans (energy_step a b s p hs), hf.trans (F_step a b s p hs)⟩

theorem caustic_conserved (ss : List Step) (p : State) (h : RunAdmissible a b ss p) :
    caustic a b (run a b ss p).x (run a b ss p).y (run a b ss p).u (run a b ss p).v
      = caustic a b p.x p.y p.u p.v := by
  obtain ⟨he, hf⟩ := integrals_conserved a b ss p h
  unfold caustic; rw [he, hf]

/-! ### Tangency to the caustic -/

/-- The discriminant of `t ↦ Q_μ(p + t v)` factors through `F − μ|v|²`. -/
theorem ray_discriminant (mu x y u v : ℝ) :
    (2 * ((b - mu) * x * u + (a - mu) * y * v)) ^ 2
      - 4 * ((b - mu) * u ^ 2 + (a - mu) * v ^ 2) * Q a b mu x y
      = 4 * (a - mu) * (b - mu) * (F a b x y u v - mu * energy u v) := by
  unfold Q F angMom energy; ring

/-- **Every segment is tangent to the caustic.** For `μ ∉ {a, b}` and `v ≠ 0`,
the line through `p` with direction `v` touches `Q_μ = 0` (double root,
discriminant zero) iff `μ = Λ(p, v)`. -/
theorem tangent_iff (mu x y u v : ℝ) (ha : mu ≠ a) (hb : mu ≠ b) (hv : energy u v ≠ 0) :
    (2 * ((b - mu) * x * u + (a - mu) * y * v)) ^ 2
      - 4 * ((b - mu) * u ^ 2 + (a - mu) * v ^ 2) * Q a b mu x y = 0
      ↔ mu = caustic a b x y u v := by
  rw [ray_discriminant]
  have ha' : a - mu ≠ 0 := sub_ne_zero.mpr (Ne.symm ha)
  have hb' : b - mu ≠ 0 := sub_ne_zero.mpr (Ne.symm hb)
  unfold caustic
  constructor
  · intro h
    have : F a b x y u v - mu * energy u v = 0 := by
      rcases mul_eq_zero.mp h with h | h
      · exfalso
        rcases mul_eq_zero.mp h with h | h
        · rcases mul_eq_zero.mp h with h | h
          · norm_num at h
          · exact ha' h
        · exact hb' h
      · exact h
    field_simp; linarith
  · intro h
    rw [h]; field_simp; ring

end BilliardSpec
