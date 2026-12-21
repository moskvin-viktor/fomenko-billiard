/-
Billiards in a Hooke potential `V = ½k(x² + y²)` on confocal tables
(ellipse, confocal quadrilaterals, confocal L-shapes: every wall is a quadric
of the confocal family `Q_λ`).

Between bounces the ball obeys `ẍ = −k x`, so a flight is no longer a segment
but an arc of a centred conic. Everything is phrased through a *propagator*
`(C, S)` with `C' = −kS`, `S' = C`, `C(0) = 1`, `S(0) = 0`:

    x(t) = x·C(t) + u·S(t),   u(t) = −k·x·S(t) + u·C(t).

`C = cos ωt, S = sin ωt / ω` for `k = ω² > 0`, `cosh`/`sinh` for `k < 0`, and
`C = 1, S = t` for `k = 0` (the free billiard of `Integral.lean`).

Integrals:

    2h = |v|² + k(x² + y²)                       (hEnergy)
    K  = F + k(b x² + a y²)                      (Kh, F from Integral.lean)

Separated equation (generalizes `Chart.chart_speed_sq`): on the quadric `λ`,

    G_λ² = (a − λ)(b − λ)·Φ(λ),   Φ(λ) = K − 2h·λ − k(a − λ)(b − λ)

so `(λ₁ − λ₂)² λ̇ᵢ² = 4R(λᵢ)` with the quartic `R = (a − λ)(b − λ)Φ`.
The caustics are the (at most two) roots of the quadratic `Φ`.

Rust counterparts (to be written):
    propagator / flight      -- Flight::{Harmonic, Hyperbolic, Line}
    wall hit                 -- closed form of `Q_along_hooke`
    trace                    -- Domain::trace_hooke

Rust property tests: `tests/lean_spec.rs` (module `hooke_spec`).
-/
import BilliardSpec.Chart

namespace BilliardSpec

variable (a b : ℝ)

/-! ### Integrals -/

/-- Twice the energy, `2h = |v|² + k(x² + y²)`. -/
def hEnergy (k x y u v : ℝ) : ℝ := energy u v + k * (x ^ 2 + y ^ 2)

/-- The second integral `K = F + k(b x² + a y²)`. -/
def Kh (k x y u v : ℝ) : ℝ := F a b x y u v + k * (b * x ^ 2 + a * y ^ 2)

/-- `Φ(λ) = K − H λ − k(a − λ)(b − λ)` with `H = 2h`: the quadratic whose roots
are the caustics. -/
def Phi (k H Kv lam : ℝ) : ℝ := Kv - H * lam - k * ((a - lam) * (b - lam))

/-- The quartic `R(λ) = (a − λ)(b − λ)Φ(λ)` of the separated equation. -/
def Rq (k H Kv lam : ℝ) : ℝ := (a - lam) * (b - lam) * Phi a b k H Kv lam

/-- **`k = 0` is the free billiard:** `K = F`, `2h = |v|²`, and on the level
`F = Λ|v|²` the quartic is the cubic `P(λ)|v|²` of `Chart.lean`. -/
theorem hooke_k_zero (Λ x y u v lam : ℝ) (hF : F a b x y u v = Λ * energy u v) :
    Kh a b 0 x y u v = F a b x y u v ∧ hEnergy 0 x y u v = energy u v ∧
    Rq a b 0 (energy u v) (Kh a b 0 x y u v) lam = Pc a b Λ lam * energy u v := by
  refine ⟨by unfold Kh; ring, by unfold hEnergy; ring, ?_⟩
  unfold Rq Phi Kh Pc; rw [hF]; ring

/-- **Pointwise, the Hooke level is a free level.** At a fixed point, `(2h, K)`
fixes `|v|² = 2h − k r²` and `F = K − k(b x² + a y²)`: the fibre over a point
is the fibre of the free billiard with the *local* caustic
`Λ(p) = F/|v|²`. So `fiber_signs`, `velocity_determined` and the four-sheet
picture of `Sheets.lean` apply verbatim, point by point. -/
theorem hooke_level_iff (k H Kv x y u v : ℝ) :
    (hEnergy k x y u v = H ∧ Kh a b k x y u v = Kv) ↔
    (energy u v = H - k * (x ^ 2 + y ^ 2) ∧ F a b x y u v = Kv - k * (b * x ^ 2 + a * y ^ 2)) := by
  unfold hEnergy Kh
  constructor
  · rintro ⟨h1, h2⟩; exact ⟨by linarith, by linarith⟩
  · rintro ⟨h1, h2⟩; exact ⟨by linarith, by linarith⟩

/-! ### The flow -/

/-- Position after the flight, `x·C + u·S`. -/
def flowPos (C S x u : ℝ) : ℝ := x * C + u * S

/-- Velocity after the flight, `−k·x·S + u·C`. -/
def flowVel (k C S x u : ℝ) : ℝ := -k * x * S + u * C

/-- `u² + k x²` (twice the energy of one Cartesian oscillator) is kept by every
propagator matrix with `C² + kS² = 1`. -/
theorem flow_osc (k C S x u : ℝ) (hW : C ^ 2 + k * S ^ 2 = 1) :
    flowVel k C S x u ^ 2 + k * flowPos C S x u ^ 2 = u ^ 2 + k * x ^ 2 := by
  unfold flowVel flowPos; linear_combination (u ^ 2 + k * x ^ 2) * hW

/-- Angular momentum is kept (central force): the propagator has determinant
`C² + kS² = 1`. -/
theorem flow_angMom (k C S x y u v : ℝ) (hW : C ^ 2 + k * S ^ 2 = 1) :
    angMom (flowPos C S x u) (flowPos C S y v) (flowVel k C S x u) (flowVel k C S y v)
      = angMom x y u v := by
  unfold angMom flowVel flowPos; linear_combination (x * v - y * u) * hW

/-- **The flight conserves the energy.** -/
theorem hEnergy_flow (k C S x y u v : ℝ) (hW : C ^ 2 + k * S ^ 2 = 1) :
    hEnergy k (flowPos C S x u) (flowPos C S y v) (flowVel k C S x u) (flowVel k C S y v)
      = hEnergy k x y u v := by
  have hx := flow_osc k C S x u hW
  have hy := flow_osc k C S y v hW
  unfold hEnergy energy; linear_combination hx + hy

/-- **The flight conserves `K`** (`K = b(u² + kx²) + a(v² + ky²) − L²`, a sum of
three separately conserved quantities). -/
theorem Kh_flow (k C S x y u v : ℝ) (hW : C ^ 2 + k * S ^ 2 = 1) :
    Kh a b k (flowPos C S x u) (flowPos C S y v) (flowVel k C S x u) (flowVel k C S y v)
      = Kh a b k x y u v := by
  have hx := flow_osc k C S x u hW
  have hy := flow_osc k C S y v hW
  have hL := flow_angMom k C S x y u v hW
  unfold Kh F
  rw [hL]; linear_combination b * hx + a * hy

/-- A propagator of `ẍ = −kx`: `C' = −kS`, `S' = C`, `C(0) = 1`, `S(0) = 0`. -/
structure Propagator (k : ℝ) where
  C : ℝ → ℝ
  S : ℝ → ℝ
  hC : ∀ t, HasDerivAt C (-k * S t) t
  hS : ∀ t, HasDerivAt S (C t) t
  C0 : C 0 = 1
  S0 : S 0 = 0

namespace Propagator

variable {k : ℝ} (P : Propagator k)

/-- **Wronskian.** `C² + kS² = 1` at every time — the hypothesis of the
conservation theorems above. -/
theorem wronskian (t : ℝ) : P.C t ^ 2 + k * P.S t ^ 2 = 1 := by
  have hd : ∀ s, HasDerivAt (fun s => P.C s ^ 2 + k * P.S s ^ 2) 0 s := by
    intro s
    have := ((P.hC s).pow 2).add (((P.hS s).pow 2).const_mul k)
    convert this using 1; push_cast; ring
  have := is_const_of_deriv_eq_zero (fun s => (hd s).differentiableAt)
    (fun s => (hd s).deriv) t 0
  simpa [P.C0, P.S0] using this

/-- The flow solves the equations of motion: `ẋ = u(t)`. -/
theorem hasDerivAt_pos (x u t : ℝ) :
    HasDerivAt (fun s => flowPos (P.C s) (P.S s) x u) (flowVel k (P.C t) (P.S t) x u) t := by
  have := ((P.hC t).const_mul x).add ((P.hS t).const_mul u)
  unfold flowPos flowVel; convert this using 1; ring

/-- … and `u̇ = −k x(t)`: Newton's law for the Hooke force. -/
theorem hasDerivAt_vel (x u t : ℝ) :
    HasDerivAt (fun s => flowVel k (P.C s) (P.S s) x u) (-k * flowPos (P.C t) (P.S t) x u) t := by
  have := ((P.hS t).const_mul (-k * x)).add ((P.hC t).const_mul u)
  unfold flowPos flowVel; convert this using 1; ring

end Propagator

/-- `k = ω² > 0`: `C = cos ωt`, `S = sin ωt / ω` (`Flight::Harmonic`). -/
noncomputable def harmonic (ω : ℝ) (hω : ω ≠ 0) : Propagator (ω ^ 2) where
  C t := Real.cos (ω * t)
  S t := Real.sin (ω * t) / ω
  hC t := by
    have := ((hasDerivAt_id' t).const_mul ω).cos
    convert this using 1; field_simp
  hS t := by
    have := (((hasDerivAt_id' t).const_mul ω).sin).div_const ω
    convert this using 1; field_simp
  C0 := by simp
  S0 := by simp

/-- `k = −ω² < 0`: `C = cosh ωt`, `S = sinh ωt / ω` (`Flight::Hyperbolic`). -/
noncomputable def hyperbolic (ω : ℝ) (hω : ω ≠ 0) : Propagator (-ω ^ 2) where
  C t := Real.cosh (ω * t)
  S t := Real.sinh (ω * t) / ω
  hC t := by
    have := ((hasDerivAt_id' t).const_mul ω).cosh
    convert this using 1; field_simp
  hS t := by
    have := (((hasDerivAt_id' t).const_mul ω).sinh).div_const ω
    convert this using 1; field_simp
  C0 := by simp
  S0 := by simp

/-- `k = 0`: `C = 1`, `S = t` — the straight flight of the free billiard. -/
def free : Propagator 0 where
  C _ := 1
  S t := t
  hC t := by simpa using hasDerivAt_const t (1 : ℝ)
  hS t := hasDerivAt_id t
  C0 := rfl
  S0 := rfl

/-! ### Reflection -/

theorem hEnergy_reflect (k nx ny x y u v : ℝ) (hn : nx ^ 2 + ny ^ 2 ≠ 0) :
    hEnergy k x y (reflectX nx ny u v) (reflectY nx ny u v) = hEnergy k x y u v := by
  unfold hEnergy; rw [energy_reflect _ _ _ _ hn]

/-- **Reflection off any confocal quadric conserves `K`**: the potential term
only depends on the position, which a bounce does not move; the kinetic part
is `F`, conserved by `F_reflect`. -/
theorem Kh_reflect (k lam x y u v : ℝ) (hQ : Q a b lam x y = 0)
    (hn : gradX b lam x ^ 2 + gradY a lam y ^ 2 ≠ 0) :
    Kh a b k x y (reflectX (gradX b lam x) (gradY a lam y) u v)
                 (reflectY (gradX b lam x) (gradY a lam y) u v) = Kh a b k x y u v := by
  unfold Kh; rw [F_reflect a b lam x y u v hQ hn]

/-! ### Whole trajectories -/

/-- One Hooke step: fly with the propagator values `(C, S)` (at the hit time)
to a point on the wall `Q_λ = 0`, then reflect there. -/
structure HStep where
  lam : ℝ
  C : ℝ
  S : ℝ

noncomputable def HStep.apply (k : ℝ) (s : HStep) (p : State) : State :=
  let x' := flowPos s.C s.S p.x p.u
  let y' := flowPos s.C s.S p.y p.v
  let u' := flowVel k s.C s.S p.x p.u
  let v' := flowVel k s.C s.S p.y p.v
  { x := x', y := y'
    u := reflectX (gradX b s.lam x') (gradY a s.lam y') u' v'
    v := reflectY (gradX b s.lam x') (gradY a s.lam y') u' v' }

/-- Admissible: `(C, S)` are propagator values (`C² + kS² = 1`, e.g.
`Propagator.wronskian`), and the flight lands on its wall at a non-singular
point. Every wall of a confocal quadrilateral or L-shape is such a `Q_λ`. -/
def HStep.Admissible (k : ℝ) (s : HStep) (p : State) : Prop :=
  s.C ^ 2 + k * s.S ^ 2 = 1 ∧
  Q a b s.lam (flowPos s.C s.S p.x p.u) (flowPos s.C s.S p.y p.v) = 0 ∧
  gradX b s.lam (flowPos s.C s.S p.x p.u) ^ 2 + gradY a s.lam (flowPos s.C s.S p.y p.v) ^ 2 ≠ 0

noncomputable def hrun (k : ℝ) : List HStep → State → State
  | [], p => p
  | s :: ss, p => hrun k ss (s.apply a b k p)

def HRunAdmissible (k : ℝ) : List HStep → State → Prop
  | [], _ => True
  | s :: ss, p => s.Admissible a b k p ∧ HRunAdmissible k ss (s.apply a b k p)

theorem hstep_conserves (k : ℝ) (s : HStep) (p : State) (h : s.Admissible a b k p) :
    hEnergy k (s.apply a b k p).x (s.apply a b k p).y (s.apply a b k p).u (s.apply a b k p).v
      = hEnergy k p.x p.y p.u p.v ∧
    Kh a b k (s.apply a b k p).x (s.apply a b k p).y (s.apply a b k p).u (s.apply a b k p).v
      = Kh a b k p.x p.y p.u p.v := by
  obtain ⟨hW, hQ, hn⟩ := h
  simp only [HStep.apply]
  exact ⟨(hEnergy_reflect _ _ _ _ _ _ _ hn).trans (hEnergy_flow k _ _ _ _ _ _ hW),
         (Kh_reflect a b k s.lam _ _ _ _ hQ hn).trans (Kh_flow a b k _ _ _ _ _ _ hW)⟩

/-- **Liouville integrability with a Hooke potential.** Along any sequence of
flights and bounces off walls of the confocal family — in particular on every
confocal quadrilateral and confocal L-shape — `2h` and `K` are constant. -/
theorem hooke_integrals_conserved (k : ℝ) (ss : List HStep) (p : State)
    (h : HRunAdmissible a b k ss p) :
    hEnergy k (hrun a b k ss p).x (hrun a b k ss p).y (hrun a b k ss p).u (hrun a b k ss p).v
      = hEnergy k p.x p.y p.u p.v ∧
    Kh a b k (hrun a b k ss p).x (hrun a b k ss p).y (hrun a b k ss p).u (hrun a b k ss p).v
      = Kh a b k p.x p.y p.u p.v := by
  induction ss generalizing p with
  | nil => exact ⟨rfl, rfl⟩
  | cons s ss ih =>
    obtain ⟨hs, hrest⟩ := h
    obtain ⟨he, hk⟩ := ih _ hrest
    obtain ⟨he', hk'⟩ := hstep_conserves a b k s p hs
    exact ⟨he.trans he', hk.trans hk'⟩

/-! ### Wall hits in closed form -/

/-- Coefficients of `Q_μ` along a flight, as a quadratic form in `(C, S)`:
`A`, the `C²` part (`(b − μ)x² + (a − μ)y²`). -/
def hitA (mu x y : ℝ) : ℝ := (b - mu) * x ^ 2 + (a - mu) * y ^ 2
/-- `B`, half the `CS` coefficient (`(b − μ)xu + (a − μ)yv`). -/
def hitB (mu x y u v : ℝ) : ℝ := (b - mu) * x * u + (a - mu) * y * v
/-- `D`, the `S²` part (`(b − μ)u² + (a − μ)v²`). -/
def hitD (mu u v : ℝ) : ℝ := (b - mu) * u ^ 2 + (a - mu) * v ^ 2

/-- **`Q_μ` along a flight** (the Hooke `Q_along_ray`): a quadratic form in
`(C, S)`. With `C² + kS² = 1` it is homogeneous, so a hit is a root of
`(A − E)C² + 2B·CS + (D − kE)S² = 0`, `E = (a − μ)(b − μ)`. -/
theorem Q_along_hooke (k mu x y u v C S : ℝ) (hW : C ^ 2 + k * S ^ 2 = 1) :
    Q a b mu (flowPos C S x u) (flowPos C S y v)
      = (hitA a b mu x y - (a - mu) * (b - mu)) * C ^ 2 + 2 * hitB a b mu x y u v * (C * S)
        + (hitD a b mu u v - k * ((a - mu) * (b - mu))) * S ^ 2 := by
  unfold Q flowPos hitA hitB hitD
  linear_combination ((a - mu) * (b - mu)) * hW

/-- **Harmonic case, double-angle form** — what the Rust hit test solves with
one `atan2`/`acos`: for `k = ω²`, `Q_μ(x(t)) = α + β cos 2ωt + γ sin 2ωt`. -/
theorem Q_along_harmonic (ω mu x y u v t : ℝ) :
    Q a b mu (flowPos (Real.cos (ω * t)) (Real.sin (ω * t) / ω) x u)
             (flowPos (Real.cos (ω * t)) (Real.sin (ω * t) / ω) y v)
      = ((hitA a b mu x y + hitD a b mu u v / ω ^ 2) / 2 - (a - mu) * (b - mu))
        + (hitA a b mu x y - hitD a b mu u v / ω ^ 2) / 2 * Real.cos (2 * (ω * t))
        + hitB a b mu x y u v / ω * Real.sin (2 * (ω * t)) := by
  rw [Real.cos_two_mul, Real.sin_two_mul]
  unfold Q flowPos hitA hitB hitD
  linear_combination ((b - mu) * u ^ 2 + (a - mu) * v ^ 2) / ω ^ 2 * Real.sin_sq_add_cos_sq (ω * t)

/-- **The tangency discriminant is `Φ`** (the Hooke `ray_discriminant`). -/
theorem hooke_discriminant (k mu x y u v : ℝ) :
    hitB a b mu x y u v ^ 2
      - (hitA a b mu x y - (a - mu) * (b - mu)) * (hitD a b mu u v - k * ((a - mu) * (b - mu)))
      = (a - mu) * (b - mu)
          * Phi a b k (hEnergy k x y u v) (Kh a b k x y u v) mu := by
  unfold hitA hitB hitD Phi hEnergy Kh F angMom energy; ring

/-- **Caustics are the roots of `Φ`.** For `μ ∉ {a, b}`, a flight touches the
quadric `Q_μ` (double root of the hit equation) iff `Φ(μ) = 0`. -/
theorem hooke_tangent_iff (k mu x y u v : ℝ) (ha : mu ≠ a) (hb : mu ≠ b) :
    hitB a b mu x y u v ^ 2
      - (hitA a b mu x y - (a - mu) * (b - mu)) * (hitD a b mu u v - k * ((a - mu) * (b - mu))) = 0
      ↔ Phi a b k (hEnergy k x y u v) (Kh a b k x y u v) mu = 0 := by
  rw [hooke_discriminant]
  have hE : (a - mu) * (b - mu) ≠ 0 :=
    mul_ne_zero (sub_ne_zero.mpr (Ne.symm ha)) (sub_ne_zero.mpr (Ne.symm hb))
  constructor
  · intro h; exact (mul_eq_zero.mp h).resolve_left hE
  · intro h; rw [h, mul_zero]

/-! ### The chart: separated equation and accessible region -/

/-- The identity behind the Hooke chart speed:
`G_λ² − (a−λ)(b−λ)Φ(λ) = (b u² + a v² − λ|v|² − k(a−λ)(b−λ))·Q_λ`. -/
theorem G_sq_identity_hooke (k lam x y u v : ℝ) :
    G a b lam x y u v ^ 2
      - (a - lam) * (b - lam) * Phi a b k (hEnergy k x y u v) (Kh a b k x y u v) lam
      = (b * u ^ 2 + a * v ^ 2 - lam * energy u v - k * ((a - lam) * (b - lam)))
          * Q a b lam x y := by
  unfold G Phi hEnergy Kh F angMom energy Q; ring

/-- **Separated equation.** On the quadric `λ` and the level `(2h, K) = (H, K)`:
`G² = (a − λ)(b − λ)Φ(λ)`. -/
theorem chart_speed_sq_hooke {k H Kv lam x y u v : ℝ} (hQ : Q a b lam x y = 0)
    (hH : hEnergy k x y u v = H) (hK : Kh a b k x y u v = Kv) :
    G a b lam x y u v ^ 2 = Rq a b k H Kv lam := by
  have := G_sq_identity_hooke a b k lam x y u v
  rw [hQ, mul_zero, hH, hK] at this
  unfold Rq; linear_combination this

/-- With `Chart.lamDot` (`λ̇ = 2G/(λ − λ')`, pure kinematics):
`(λᵢ − λⱼ)² λ̇ᵢ² = 4R(λᵢ)`. -/
theorem lamDot_sq_hooke {k H Kv lam l₂ d x y u v : ℝ} (hQ : Q a b lam x y = 0)
    (hH : hEnergy k x y u v = H) (hK : Kh a b k x y u v = Kv) (hne : lam ≠ l₂)
    (hd : d = 2 * G a b lam x y u v / (lam - l₂)) :
    (lam - l₂) ^ 2 * d ^ 2 = 4 * Rq a b k H Kv lam := by
  rw [hd, ← chart_speed_sq_hooke a b hQ hH hK]
  have : lam - l₂ ≠ 0 := sub_ne_zero.mpr hne
  field_simp; ring

/-- **Elliptic coordinate:** the motion stays where `Φ(λ₁) ≥ 0`. -/
theorem accessible_hooke_elliptic {k H Kv lam x y u v : ℝ} (hab : b < a) (hl : lam < b)
    (hQ : Q a b lam x y = 0) (hH : hEnergy k x y u v = H) (hK : Kh a b k x y u v = Kv) :
    0 ≤ Phi a b k H Kv lam := by
  have h := chart_speed_sq_hooke a b hQ hH hK
  unfold Rq at h
  have hpos : 0 < (a - lam) * (b - lam) := mul_pos (by linarith) (by linarith)
  by_contra hc; push Not at hc
  nlinarith [sq_nonneg (G a b lam x y u v), mul_neg_of_pos_of_neg hpos hc]

/-- **Hyperbolic coordinate:** the motion stays where `Φ(λ₂) ≤ 0`. -/
theorem accessible_hooke_hyperbolic {k H Kv lam x y u v : ℝ} (hb : b < lam) (ha : lam < a)
    (hQ : Q a b lam x y = 0) (hH : hEnergy k x y u v = H) (hK : Kh a b k x y u v = Kv) :
    Phi a b k H Kv lam ≤ 0 := by
  have h := chart_speed_sq_hooke a b hQ hH hK
  unfold Rq at h
  have hneg : (a - lam) * (b - lam) < 0 := mul_neg_of_pos_of_neg (by linarith) (by linarith)
  by_contra hc; push Not at hc
  nlinarith [sq_nonneg (G a b lam x y u v), mul_neg_of_neg_of_pos hneg hc]

/-- **Turning point:** on a root of `Φ` the chart velocity vanishes — a caustic
is a fold of the sheet, glued like a wall (as in the free billiard). -/
theorem turning_hooke {k H Kv lam x y u v : ℝ} (hQ : Q a b lam x y = 0)
    (hH : hEnergy k x y u v = H) (hK : Kh a b k x y u v = Kv)
    (hΦ : Phi a b k H Kv lam = 0) : G a b lam x y u v = 0 := by
  have h := chart_speed_sq_hooke a b hQ hH hK
  unfold Rq at h; rw [hΦ, mul_zero] at h
  exact pow_eq_zero_iff two_ne_zero |>.mp h

/-- **Four sheets.** Two velocities at the same point on the same level
`(2h, K)` agree in `|G|`: the fibre is the four sign choices `(±|G₁|, ±|G₂|)`,
exactly as without the potential. -/
theorem fiber_signs_hooke {k l x y u v u' v' : ℝ} (hQ : Q a b l x y = 0)
    (hH : hEnergy k x y u v = hEnergy k x y u' v') (hK : Kh a b k x y u v = Kh a b k x y u' v') :
    G a b l x y u' v' = G a b l x y u v ∨ G a b l x y u' v' = -G a b l x y u v := by
  apply fiber_signs a b hQ
  · unfold hEnergy at hH; linarith
  · unfold Kh at hK; linarith

/-! ### Shape of the accessible region along one coordinate -/

/-- Interpolation identity for the quadratic `Φ` (leading coefficient `−k`):
`(r − l)Φ(m) = (r − m)Φ(l) + (m − l)Φ(r) + k(r − l)(m − l)(r − m)`. -/
theorem Phi_interp (k H Kv l m r : ℝ) :
    (r - l) * Phi a b k H Kv m
      = (r - m) * Phi a b k H Kv l + (m - l) * Phi a b k H Kv r
        + k * (r - l) * (m - l) * (r - m) := by
  unfold Phi; ring

/-- **Attractive (`k ≥ 0`): `{Φ ≥ 0}` is an interval.** The elliptic coordinate
`λ₁` librates in one interval `[r₁, r₂] ∩ table`, bounded by caustics or walls. -/
theorem Phi_nonneg_between {k H Kv l m r : ℝ} (hk : 0 ≤ k) (hlm : l ≤ m) (hmr : m ≤ r)
    (hl : 0 ≤ Phi a b k H Kv l) (hr : 0 ≤ Phi a b k H Kv r) : 0 ≤ Phi a b k H Kv m := by
  rcases eq_or_lt_of_le hlm with h | h
  · rw [← h]; exact hl
  have e := Phi_interp a b k H Kv l m r
  have hrl : 0 < r - l := by linarith
  have : 0 ≤ (r - l) * Phi a b k H Kv m := by
    rw [e]
    have := mul_nonneg (mul_nonneg (mul_nonneg hk hrl.le) (sub_nonneg.mpr hlm))
      (sub_nonneg.mpr hmr)
    nlinarith [mul_nonneg (sub_nonneg.mpr hmr) hl, mul_nonneg (sub_nonneg.mpr hlm) hr]
  exact nonneg_of_mul_nonneg_right (by linarith [mul_comm (r - l) (Phi a b k H Kv m)]) hrl

/-- **Attractive (`k ≥ 0`): `{Φ > 0}` is an interval,** so `{Φ ≤ 0}` — where
the hyperbolic coordinate `λ₂` may go — is `[b, a]` minus one open interval:
**at most two** librations of `λ₂`, i.e. the accessible chart region is at
most two rectangles (cut by the table). -/
theorem Phi_pos_between {k H Kv l m r : ℝ} (hk : 0 ≤ k) (hlm : l ≤ m) (hmr : m ≤ r)
    (hl : 0 < Phi a b k H Kv l) (hr : 0 < Phi a b k H Kv r) : 0 < Phi a b k H Kv m := by
  rcases eq_or_lt_of_le hlm with h | h
  · rw [← h]; exact hl
  have e := Phi_interp a b k H Kv l m r
  have hrl : 0 < r - l := by linarith
  have : 0 < (r - l) * Phi a b k H Kv m := by
    rw [e]
    have := mul_nonneg (mul_nonneg (mul_nonneg hk hrl.le) (sub_nonneg.mpr hlm))
      (sub_nonneg.mpr hmr)
    nlinarith [mul_nonneg (sub_nonneg.mpr hmr) hl.le, mul_pos (sub_pos.mpr h) hr]
  exact pos_of_mul_pos_right this hrl.le

/-- **Repulsive (`k ≤ 0`): `{Φ ≤ 0}` is an interval** (`Φ` convex): `λ₂`
librates in one interval, `λ₁` in at most two. -/
theorem Phi_nonpos_between {k H Kv l m r : ℝ} (hk : k ≤ 0) (hlm : l ≤ m) (hmr : m ≤ r)
    (hl : Phi a b k H Kv l ≤ 0) (hr : Phi a b k H Kv r ≤ 0) : Phi a b k H Kv m ≤ 0 := by
  rcases eq_or_lt_of_le hlm with h | h
  · rw [← h]; exact hl
  have e := Phi_interp a b k H Kv l m r
  have hrl : 0 < r - l := by linarith
  have : (r - l) * Phi a b k H Kv m ≤ 0 := by
    rw [e]
    have := mul_nonpos_of_nonpos_of_nonneg
      (mul_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonpos_of_nonneg hk hrl.le)
        (sub_nonneg.mpr hlm)) (sub_nonneg.mpr hmr)
    nlinarith [mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr hmr) hl,
      mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr hlm) hr]
  by_contra hc; push Not at hc
  nlinarith [mul_pos hrl hc]

end BilliardSpec
