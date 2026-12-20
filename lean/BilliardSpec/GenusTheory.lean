/-
Global Gauss–Bonnet for the four-sheet surface of a rectilinear table: the
double-counting step that turns `Genus.local_gauss_bonnet` into
`genus = 1 + n_reflex` for **every** finite set of cells.

Cells are `ℤ × ℤ`; vertex `v` has the four cells `v + (−1,−1), v + (0,−1),
v + (−1,0), v` around it (SW, SE, NW, NE — `molecule::grid::surrounding`).

Global counts, written without any reference to vertex types:
* `F = 4·|S|` — four sheets of every cell;
* `E` — every unit grid edge, copies `4` between two cells, `2` on a wall;
* `V` — surface points over every vertex (`Nbhd.points`, derived from the gluing).

`two_euler_eq_sum_local` is the double count `2χ = Σ_v χ_v`;
`euler_eq` then gives `χ = −2·n_reflex`, i.e. `genus_eq : g = 1 + n_reflex`.
`reflex_iff_of_component` shows a component's reflex corners are exactly the
reflex corners of the whole mask that touch it — how
`molecule::grid::topology` attributes them.
-/
import Mathlib
import BilliardSpec.Genus

namespace BilliardSpec.Genus

open Finset

abbrev Cell := ℤ × ℤ

def oSW : Cell := (-1, -1)
def oSE : Cell := (0, -1)
def oNW : Cell := (-1, 0)
def oNE : Cell := (0, 0)

/-- The neighbourhood of vertex `v` in the cell set `S`. -/
def nbOf (S : Finset Cell) (v : Cell) : Nbhd :=
  ⟨decide (v + oSW ∈ S), decide (v + oSE ∈ S), decide (v + oNW ∈ S), decide (v + oNE ∈ S)⟩

def ind (S : Finset Cell) (c : Cell) : ℤ := if c ∈ S then 1 else 0

/-- All vertices touching a cell of `S`; every other vertex has an empty
neighbourhood (`nbOf_eq_empty`), so sums over it lose nothing. -/
def verts (S : Finset Cell) : Finset Cell :=
  S.biUnion fun c => {c, c + (1, 0), c + (0, 1), c + (1, 1)}

theorem nbOf_eq_empty (S : Finset Cell) (v : Cell) (hv : v ∉ verts S) :
    nbOf S v = ⟨false, false, false, false⟩ := by
  simp only [verts, mem_biUnion, mem_insert, mem_singleton, not_exists, not_and] at hv
  simp only [nbOf, oSW, oSE, oNW, oNE, Nbhd.mk.injEq]
  refine ⟨decide_eq_false fun h => ?_, decide_eq_false fun h => ?_,
    decide_eq_false fun h => ?_, decide_eq_false fun h => ?_⟩
  · exact hv _ h (Or.inr (Or.inr (Or.inr (by ext <;> simp))))
  · exact hv _ h (Or.inr (Or.inr (Or.inl (by ext <;> simp))))
  · exact hv _ h (Or.inr (Or.inl (by ext <;> simp)))
  · exact hv _ h (Or.inl (by ext <;> simp))

/-! ### Shift invariance: every cell is counted once from each of its corners -/

theorem sum_ind_shift (S : Finset Cell) (o : Cell)
    (ho : o = oSW ∨ o = oSE ∨ o = oNW ∨ o = oNE) :
    ∑ v ∈ verts S, ind S (v + o) = S.card := by
  simp only [ind]
  rw [Finset.sum_boole]
  congr 1
  have : (verts S).filter (fun v => v + o ∈ S) = S.image (· - o) := by
    ext v
    simp only [mem_filter, mem_image, verts, mem_biUnion, mem_insert, mem_singleton]
    constructor
    · rintro ⟨-, h⟩; exact ⟨v + o, h, by simp⟩
    · rintro ⟨c, hc, rfl⟩
      refine ⟨⟨c, hc, ?_⟩, by simpa using hc⟩
      rcases ho with rfl | rfl | rfl | rfl <;>
        simp [oSW, oSE, oNW, oNE, Prod.ext_iff, sub_eq_add_neg]
  rw [this, card_image_of_injective _ (sub_left_injective)]

/-! ### Pointwise facts about a neighbourhood (all 16, by `decide`) -/

theorem Nbhd.mem_all (p : Nbhd) : p ∈ Nbhd.all := by
  obtain ⟨a, b, c, d⟩ := p
  cases a <;> cases b <;> cases c <;> cases d <;> decide

/-- Every half-edge is shared by the two cells it separates, each cell
touching two half-edges: edge copies are `4 × (cells present)`. -/
theorem Nbhd.edgeCopies_eq : ∀ p ∈ Nbhd.all, p.edgeCopies = 4 * p.count := by decide +kernel

theorem Nbhd.chi2_eq (p : Nbhd) : p.chi2 = 2 * (p.points : ℤ) - 2 * p.count := by
  have := Nbhd.edgeCopies_eq p (Nbhd.mem_all p)
  unfold Nbhd.chi2; rw [this]; push_cast; ring

theorem count_nbOf (S : Finset Cell) (v : Cell) :
    ((nbOf S v).count : ℤ) =
      ind S (v + oSW) + ind S (v + oSE) + ind S (v + oNW) + ind S (v + oNE) := by
  simp only [Nbhd.count, Nbhd.cells, nbOf, ind]
  by_cases h1 : v + oSW ∈ S <;> by_cases h2 : v + oSE ∈ S <;>
    by_cases h3 : v + oNW ∈ S <;> by_cases h4 : v + oNE ∈ S <;> simp [h1, h2, h3, h4]

/-! ### Global counts -/

/-- Copies of an edge with cells `i`, `j` on its two sides. -/
def edgeCopiesOf (i j : Bool) : ℤ := if i && j then 4 else if i || j then 2 else 0

theorem edgeCopiesOf_eq (i j : Bool) :
    edgeCopiesOf i j = 2 * ((if i then 1 else 0) + (if j then 1 else 0)) := by
  cases i <;> cases j <;> decide

/-- Face copies. -/
def faces (S : Finset Cell) : ℤ := 4 * S.card

/-- Edge copies: from each vertex `v`, the horizontal edge to `v + (1,0)`
(cells `v + (0,−1)` below, `v` above) and the vertical edge to `v + (0,1)`
(cells `v + (−1,0)` left, `v` right). Every edge with a cell next to it starts
at a vertex in `verts S`. -/
def edges (S : Finset Cell) : ℤ :=
  ∑ v ∈ verts S, (edgeCopiesOf (decide (v + oSE ∈ S)) (decide (v + oNE ∈ S))
                 + edgeCopiesOf (decide (v + oNW ∈ S)) (decide (v + oNE ∈ S)))

/-- Surface points. -/
def vertices (S : Finset Cell) : ℤ := ∑ v ∈ verts S, ((nbOf S v).points : ℤ)

def euler (S : Finset Cell) : ℤ := vertices S - edges S + faces S

def reflexCount (S : Finset Cell) : ℕ := ((verts S).filter fun v => (nbOf S v).isReflex).card

theorem edges_eq (S : Finset Cell) : edges S = 8 * S.card := by
  have h : ∀ v, edgeCopiesOf (decide (v + oSE ∈ S)) (decide (v + oNE ∈ S))
            + edgeCopiesOf (decide (v + oNW ∈ S)) (decide (v + oNE ∈ S))
          = 2 * ind S (v + oSE) + 2 * ind S (v + oNW) + 4 * ind S (v + oNE) := by
    intro v; simp only [edgeCopiesOf_eq, ind, decide_eq_true_eq]; ring
  simp only [edges, h, sum_add_distrib, ← mul_sum]
  rw [sum_ind_shift S oSE (by simp), sum_ind_shift S oNW (by simp),
      sum_ind_shift S oNE (by simp)]
  ring

/-- **Double counting.** `2χ = Σ_v χ_v` (with `chi2 = 2χ_v`). -/
theorem two_euler_eq_sum_local (S : Finset Cell) :
    2 * euler S = ∑ v ∈ verts S, (nbOf S v).chi2 := by
  simp only [Nbhd.chi2_eq, count_nbOf, sum_sub_distrib, ← mul_sum, sum_add_distrib]
  rw [sum_ind_shift S oSW (by simp), sum_ind_shift S oSE (by simp),
      sum_ind_shift S oNW (by simp), sum_ind_shift S oNE (by simp)]
  unfold euler; rw [edges_eq]; unfold vertices faces; ring

/-- **Gauss–Bonnet.** `χ = −2·n_reflex` for every finite cell set. -/
theorem euler_eq (S : Finset Cell) : euler S = -2 * reflexCount S := by
  have h := two_euler_eq_sum_local S
  have hl : ∀ v, (nbOf S v).chi2 = if (nbOf S v).isReflex then -4 else 0 :=
    fun v => local_gauss_bonnet _ (Nbhd.mem_all _)
  simp only [hl] at h
  rw [sum_ite, sum_const_zero, add_zero, sum_const, nsmul_eq_mul] at h
  unfold reflexCount
  have : ((verts S).filter fun v => (nbOf S v).isReflex = true).card
       = ((verts S).filter fun v => (nbOf S v).isReflex).card := rfl
  omega

def genus (S : Finset Cell) : ℤ := 1 - euler S / 2

/-- **`genus = 1 + n_reflex`** — the formula of `molecule::grid::topology`. -/
theorem genus_eq (S : Finset Cell) : genus S = 1 + reflexCount S := by
  unfold genus; rw [euler_eq]; omega

/-! ### Attributing reflex corners to components -/

def Adjacent (c d : Cell) : Prop :=
  d - c = (1, 0) ∨ d - c = (-1, 0) ∨ d - c = (0, 1) ∨ d - c = (0, -1)

/-- `S` is a union of 4-connected components of the mask `M`. -/
structure IsComponentUnion (S M : Finset Cell) : Prop where
  sub : S ⊆ M
  closed : ∀ c ∈ S, ∀ d ∈ M, Adjacent c d → d ∈ S

/-- The propositional core, over all 256 membership patterns. -/
theorem reflex_bool : ∀ s₁ s₂ s₃ s₄ m₁ m₂ m₃ m₄ : Bool,
    ((!s₁ || m₁) && (!s₂ || m₂) && (!s₃ || m₃) && (!s₄ || m₄)
      -- SW–SE, SW–NW, SE–NE, NW–NE are adjacent pairs
      && (!(s₁ && m₂) || s₂) && (!(s₂ && m₁) || s₁)
      && (!(s₁ && m₃) || s₃) && (!(s₃ && m₁) || s₁)
      && (!(s₂ && m₄) || s₄) && (!(s₄ && m₂) || s₂)
      && (!(s₃ && m₄) || s₄) && (!(s₄ && m₃) || s₃)) = true →
    ((Nbhd.mk s₁ s₂ s₃ s₄).isReflex =
      ((Nbhd.mk m₁ m₂ m₃ m₄).isReflex && (s₁ || s₂ || s₃ || s₄))) := by decide

section component
variable {S M : Finset Cell} (h : IsComponentUnion S M) (v : Cell)
include h

theorem sub_fact (o : Cell) : (!decide (v + o ∈ S) || decide (v + o ∈ M)) = true := by
  by_cases h1 : v + o ∈ S
  · simp [h1, h.sub h1]
  · simp [h1]

theorem adj_fact (o₁ o₂ : Cell) (hd : Adjacent (v + o₁) (v + o₂)) :
    (!(decide (v + o₁ ∈ S) && decide (v + o₂ ∈ M)) || decide (v + o₂ ∈ S)) = true := by
  by_cases h1 : v + o₁ ∈ S
  · by_cases h2 : v + o₂ ∈ M
    · simp [h1, h2, h.closed _ h1 _ h2 hd]
    · simp [h1, h2]
  · simp [h1]

omit h in
theorem adjacent_shift (o₁ o₂ : Cell) (hd : Adjacent o₁ o₂) : Adjacent (v + o₁) (v + o₂) := by
  unfold Adjacent at *; simpa [add_sub_add_left_eq_sub] using hd

/-- A vertex is a reflex corner of a component iff it is a reflex corner of the
whole mask and has a cell in that component. -/
theorem reflex_iff_of_component :
    (nbOf S v).isReflex = ((nbOf M v).isReflex &&
      (decide (v + oSW ∈ S) || decide (v + oSE ∈ S) || decide (v + oNW ∈ S)
        || decide (v + oNE ∈ S))) := by
  have a12 : Adjacent oSW oSE := by left; decide
  have a13 : Adjacent oSW oNW := by right; right; left; decide
  have a24 : Adjacent oSE oNE := by right; right; left; decide
  have a34 : Adjacent oNW oNE := by left; decide
  have b12 : Adjacent oSE oSW := by right; left; decide
  have b13 : Adjacent oNW oSW := by right; right; right; decide
  have b24 : Adjacent oNE oSE := by right; right; right; decide
  have b34 : Adjacent oNE oNW := by right; left; decide
  apply reflex_bool
  simp only [sub_fact h v, adj_fact h v _ _ (adjacent_shift v _ _ a12),
    adj_fact h v _ _ (adjacent_shift v _ _ b12),
    adj_fact h v _ _ (adjacent_shift v _ _ a13), adj_fact h v _ _ (adjacent_shift v _ _ b13),
    adj_fact h v _ _ (adjacent_shift v _ _ a24), adj_fact h v _ _ (adjacent_shift v _ _ b24),
    adj_fact h v _ _ (adjacent_shift v _ _ a34), adj_fact h v _ _ (adjacent_shift v _ _ b34),
    Bool.and_self]

end component

end BilliardSpec.Genus
