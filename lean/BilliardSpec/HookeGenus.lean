/-
Invariant surfaces of a confocal table (rectangle, L-shape, any rectilinear
union of chart cells) **with a Hooke potential**.

By `Hooke.lean` the accessible chart region on a level `(2h, K)` is

    table ∩ {Φ(λ₁) ≥ 0} ∩ {Φ(λ₂) ≤ 0},

and along each coordinate the sign set of the quadratic `Φ` is one interval or
the complement of one (`Phi_nonneg_between`, `Phi_pos_between`,
`Phi_nonpos_between`). Refining the chart grid by the roots of `Φ`, the
accessible mask is therefore `S ∩ B` for the table's cell set `S` and a *box*
`B` of librations — or two boxes separated by a gap. Walls flip a sheet,
caustics (roots of `Φ`) are folds glued the same way (`turning_hooke`), and the
fibre has the same four sheets (`fiber_signs_hooke`): exactly the gluing model
of `Genus.lean`, so `GenusTheory.genus_eq` applies to `S ∩ B` unchanged.

What is new is only *which corners survive the cut*:

* `reflex_inter_box` — a vertex is a reflex corner of `S ∩ B` iff it is a
  reflex corner of `S` strictly inside `B` (a corner on the box boundary is
  cut to at most two cells);
* `genus_inter_box` — `g(S ∩ B) = 1 + #{reflex corners of S strictly inside B}`;
* `box_component` — two boxes with a gap between them are separate components,
  so each is a torus or higher-genus surface on its own (Rust's
  `molecule::grid::topology` attributes corners per component the same way,
  `reflex_iff_of_component`).

For an L-shape (one reflex corner at chart point `(λ₁*, λ₂*)`), the surface is
a double torus exactly while `λ₁*` is strictly inside the `λ₁` libration and
`λ₂*` strictly inside a `λ₂` libration; it changes when a caustic crosses the
corner, `Φ(λᵢ*) = 0`. In the `(2h, K)` plane those critical sets are the
straight lines `K = 2h·λ* + k(a − λ*)(b − λ*)` (`Phi_zero_iff_line`), plus the
parabola where `Φ` has a double root (`Phi_complete_square`).
-/
import BilliardSpec.GenusTheory
import BilliardSpec.Hooke

namespace BilliardSpec.Genus

open Finset

/-- The box of cells `[i₀, i₁) × [j₀, j₁)`: one libration interval of `λ₁`
times one of `λ₂`. -/
def box (i₀ i₁ j₀ j₁ : ℤ) : Finset Cell := (Ico i₀ i₁) ×ˢ (Ico j₀ j₁)

/-- Vertex `v` lies strictly inside the box: all four cells around it are in it. -/
def Inside (i₀ i₁ j₀ j₁ : ℤ) (v : Cell) : Prop := i₀ < v.1 ∧ v.1 < i₁ ∧ j₀ < v.2 ∧ v.2 < j₁

instance (i₀ i₁ j₀ j₁ : ℤ) (v : Cell) : Decidable (Inside i₀ i₁ j₀ j₁ v) := by
  unfold Inside; infer_instance

theorem mem_box {i₀ i₁ j₀ j₁ : ℤ} {c : Cell} :
    c ∈ box i₀ i₁ j₀ j₁ ↔ i₀ ≤ c.1 ∧ c.1 < i₁ ∧ j₀ ≤ c.2 ∧ c.2 < j₁ := by
  simp [box, mem_product, mem_Ico, and_assoc]

section
variable (S : Finset Cell) (i₀ i₁ j₀ j₁ : ℤ)

/-- Inside the box, cutting changes nothing around `v`. -/
theorem nbOf_inter_box_of_inside {v : Cell} (hv : Inside i₀ i₁ j₀ j₁ v) :
    nbOf (S ∩ box i₀ i₁ j₀ j₁) v = nbOf S v := by
  obtain ⟨h1, h2, h3, h4⟩ := hv
  have hb : ∀ o ∈ ({oSW, oSE, oNW, oNE} : Finset Cell), v + o ∈ box i₀ i₁ j₀ j₁ := by
    intro o ho
    simp only [mem_insert, mem_singleton] at ho
    rw [mem_box]
    rcases ho with rfl | rfl | rfl | rfl <;>
      simp only [oSW, oSE, oNW, oNE, Prod.fst_add, Prod.snd_add] <;> omega
  simp only [nbOf, mem_inter, hb oSW (by simp), hb oSE (by simp), hb oNW (by simp),
    hb oNE (by simp), and_true]

/-- A neighbourhood missing two cells on one side is never a reflex corner. -/
theorem not_reflex_of_side (p : Nbhd)
    (h : (p.sw = false ∧ p.nw = false) ∨ (p.se = false ∧ p.ne = false) ∨
         (p.sw = false ∧ p.se = false) ∨ (p.nw = false ∧ p.ne = false)) :
    p.isReflex = false := by
  obtain ⟨w, x, y, z⟩ := p
  revert h; cases w <;> cases x <;> cases y <;> cases z <;> decide

/-- On or outside the box boundary, the cut leaves at most two cells: no
reflex corner. -/
theorem not_reflex_of_not_inside {v : Cell} (hv : ¬Inside i₀ i₁ j₀ j₁ v) :
    (nbOf (S ∩ box i₀ i₁ j₀ j₁) v).isReflex = false := by
  apply not_reflex_of_side
  have out : ∀ o : Cell, ¬(i₀ ≤ (v + o).1 ∧ (v + o).1 < i₁ ∧ j₀ ≤ (v + o).2 ∧ (v + o).2 < j₁) →
      decide (v + o ∈ S ∩ box i₀ i₁ j₀ j₁) = false := by
    intro o ho; simp only [mem_inter, mem_box, decide_eq_false_iff_not]; tauto
  simp only [nbOf]
  unfold Inside at hv
  simp only [oSW, oSE, oNW, oNE] at out ⊢
  by_cases a1 : i₀ < v.1
  · by_cases a2 : v.1 < i₁
    · by_cases a3 : j₀ < v.2
      · have a4 : ¬v.2 < j₁ := fun h => hv ⟨a1, a2, a3, h⟩
        right; right; right
        exact ⟨out _ (by simp only [Prod.fst_add, Prod.snd_add]; omega),
               out _ (by simp only [Prod.fst_add, Prod.snd_add]; omega)⟩
      · right; right; left
        exact ⟨out _ (by simp only [Prod.fst_add, Prod.snd_add]; omega),
               out _ (by simp only [Prod.fst_add, Prod.snd_add]; omega)⟩
    · right; left
      exact ⟨out _ (by simp only [Prod.fst_add, Prod.snd_add]; omega),
             out _ (by simp only [Prod.fst_add, Prod.snd_add]; omega)⟩
  · left
    exact ⟨out _ (by simp only [Prod.fst_add, Prod.snd_add]; omega),
           out _ (by simp only [Prod.fst_add, Prod.snd_add]; omega)⟩

/-- A reflex corner has a cell around it, so it is a vertex of the cell set. -/
theorem mem_verts_of_reflex {T : Finset Cell} {v : Cell} (h : (nbOf T v).isReflex) :
    v ∈ verts T := by
  by_contra hv
  rw [nbOf_eq_empty T v hv] at h
  exact absurd h (by decide)

theorem verts_mono {T U : Finset Cell} (h : T ⊆ U) : verts T ⊆ verts U := by
  intro v hv
  simp only [verts, mem_biUnion] at hv ⊢
  obtain ⟨c, hc, hv⟩ := hv
  exact ⟨c, h hc, hv⟩

/-- **Reflex corners of the cut.** `v` is a reflex corner of `S ∩ B` iff it is
a reflex corner of `S` strictly inside `B`. -/
theorem reflex_inter_box (v : Cell) :
    (nbOf (S ∩ box i₀ i₁ j₀ j₁) v).isReflex = true ↔
      (nbOf S v).isReflex = true ∧ Inside i₀ i₁ j₀ j₁ v := by
  by_cases hv : Inside i₀ i₁ j₀ j₁ v
  · rw [nbOf_inter_box_of_inside S i₀ i₁ j₀ j₁ hv]; simp [hv]
  · rw [not_reflex_of_not_inside S i₀ i₁ j₀ j₁ hv]; simp [hv]

theorem reflexCount_inter_box :
    reflexCount (S ∩ box i₀ i₁ j₀ j₁)
      = ((verts S).filter fun v => (nbOf S v).isReflex = true ∧ Inside i₀ i₁ j₀ j₁ v).card := by
  unfold reflexCount
  congr 1
  ext v
  simp only [mem_filter]
  constructor
  · rintro ⟨hm, hr⟩
    exact ⟨verts_mono inter_subset_left hm, (reflex_inter_box S i₀ i₁ j₀ j₁ v).mp hr⟩
  · rintro ⟨-, hr⟩
    have h := (reflex_inter_box S i₀ i₁ j₀ j₁ v).mpr hr
    exact ⟨mem_verts_of_reflex h, h⟩

/-- **Genus with a Hooke potential.** On a level whose librations form the box
`B`, the invariant surface over the table `S` has genus
`1 + #{reflex corners of S strictly inside B}`. -/
theorem genus_inter_box :
    genus (S ∩ box i₀ i₁ j₀ j₁)
      = 1 + ((verts S).filter fun v => (nbOf S v).isReflex = true ∧ Inside i₀ i₁ j₀ j₁ v).card := by
  rw [genus_eq, reflexCount_inter_box]

/-- **Two `λ₂` librations are two components.** When `{Φ ≤ 0}` splits into
two intervals (`Phi_pos_between`), the boxes `[j₀, j₁)` and `[j₂, j₃)` are
separated by at least one row of cells (`j₁ < j₂`): no cell of one is adjacent
to a cell of the other, so each box carries its own surface. -/
theorem box_component {j₂ j₃ : ℤ} (hgap : j₁ < j₂) :
    IsComponentUnion (S ∩ box i₀ i₁ j₀ j₁) (S ∩ (box i₀ i₁ j₀ j₁ ∪ box i₀ i₁ j₂ j₃)) := by
  refine ⟨inter_subset_inter_left subset_union_left, ?_⟩
  intro c hc d hd hadj
  simp only [mem_inter, mem_union] at hc hd ⊢
  refine ⟨hd.1, ?_⟩
  rcases hd.2 with h | h
  · exact h
  · exfalso
    rw [mem_box] at h hc
    obtain ⟨-, -, -, hc4⟩ := hc.2
    obtain ⟨-, -, hd3, -⟩ := h
    unfold Adjacent at hadj
    rcases hadj with e | e | e | e <;>
      · have := congrArg Prod.snd e; simp at this; omega

end

/-! ### The L-shape -/

/-- The L of three cells; its reflex corner is the vertex `(1, 1)`. -/
def lCells : Finset Cell := {(0, 0), (0, 1), (1, 0)}

/-- The full L (box containing the corner strictly): a double torus. -/
example : genus (lCells ∩ box 0 2 0 2) = 2 := by
  rw [genus_inter_box]; decide +kernel

/-- A caustic at the corner's `λ₂` (box ends at row 1): the corner is on the
box boundary — torus. -/
example : genus (lCells ∩ box 0 2 0 1) = 1 := by
  rw [genus_inter_box]; decide +kernel

/-- A caustic at the corner's `λ₁`: torus. -/
example : genus (lCells ∩ box 0 1 0 2) = 1 := by
  rw [genus_inter_box]; decide +kernel

end BilliardSpec.Genus

namespace BilliardSpec

variable (a b : ℝ)

/-- **Critical lines.** A caustic sits at the chart value `λ*` (a wall, a reflex
corner coordinate, or a fold `a`, `b`) iff the level lies on the straight line
`K = H·λ* + k(a − λ*)(b − λ*)` of the `(H, K) = (2h, K)` plane. -/
theorem Phi_zero_iff_line (k H Kv lstar : ℝ) :
    Phi a b k H Kv lstar = 0 ↔ Kv = H * lstar + k * ((a - lstar) * (b - lstar)) := by
  unfold Phi; constructor <;> intro h <;> linarith

/-- **Double caustic.** Completing the square: with `q = k(a+b) − H` and
`Δ = q² + 4k(K − kab)`, `−4k·Φ(λ) = (q − 2kλ)² − Δ`. For `k ≠ 0` the two
caustics merge iff `Δ = 0` — a parabola in the `(H, K)` plane. -/
theorem Phi_complete_square (k H Kv lam : ℝ) :
    -4 * k * Phi a b k H Kv lam
      = (k * (a + b) - H - 2 * k * lam) ^ 2
        - ((k * (a + b) - H) ^ 2 + 4 * k * (Kv - k * a * b)) := by
  unfold Phi; ring

end BilliardSpec
