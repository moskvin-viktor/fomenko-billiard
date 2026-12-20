/-
Genus of the invariant surface of a rectilinear (confocal-chart) table
(`docs/math/pseudo_integrable_genus.md`, `docs/math/bifurcation_atoms.md` §5).

Model. The accessible region at a caustic level is a union of grid cells
(`molecule::grid::Grid`, `inside[i][j]`). Motion at fixed `|λ̇₁|, |λ̇₂|` has four
velocity sheets `(σ₁, σ₂) ∈ {±}²`; the invariant surface is four copies of every
cell, glued

* across an edge between two accessible cells: same sheet to same sheet;
* across a wall (accessible | inaccessible): to itself, with the sheet flipped
  in the wall's normal direction (`σ₁` for a wall of constant `λ₁`, `σ₂` for
  constant `λ₂`).

Everything here is computed from that gluing alone — nothing mentions "reflex".
`vertexPoints` derives, by union–find over (cell, sheet) corner copies, how many
surface points sit over a grid vertex. `local_gauss_bonnet` (by `decide`, over
all 16 neighbourhoods) shows the local Euler contribution is `−2` at a reflex
corner (3 of 4 cells) and `0` otherwise, so `genus = 1 + n_reflex` per
component — the formula `molecule::grid::topology` uses.

The executable `genvectors` (`GenVectors.lean`) evaluates `surfaceGenera`
(global `V − E + F`) on pseudo-random masks; `tests/lean_spec.rs` checks Rust's
`topology()` against those vectors.

This file imports only Lean core so the generator builds without Mathlib.
-/

namespace BilliardSpec.Genus

/-! ### Local gluing at one grid vertex -/

/-- The four cells around a grid vertex, ordered `[SW, SE, NW, NE]` as in
`molecule::grid::surrounding`. -/
structure Nbhd where
  sw : Bool
  se : Bool
  nw : Bool
  ne : Bool
deriving DecidableEq, Repr

def Nbhd.cells (p : Nbhd) : List Bool := [p.sw, p.se, p.nw, p.ne]

def Nbhd.count (p : Nbhd) : Nat := (p.cells.filter id).length

def Nbhd.all : List Nbhd := Id.run do
  let mut out := []
  for sw in [false, true] do
    for se in [false, true] do
      for nw in [false, true] do
        for ne in [false, true] do
          out := ⟨sw, se, nw, ne⟩ :: out
  return out

/-- Sheet `s ∈ {0,1,2,3}` encodes `(σ₁, σ₂)` as bits; flipping `σ₁` is `xor 1`,
flipping `σ₂` is `xor 2`. -/
def flip1 (s : Nat) : Nat := s ^^^ 1
def flip2 (s : Nat) : Nat := s ^^^ 2

/-- The four half-edges leaving a vertex, each with the two cells it separates
(cell indices into `[SW, SE, NW, NE]`) and the sheet flip a wall there applies.
West/east half-edges are segments of constant `λ₂`; south/north of constant `λ₁`. -/
def halfEdges : List (Nat × Nat × (Nat → Nat)) :=
  [ (0, 2, flip2)   -- west:  SW | NW
  , (1, 3, flip2)   -- east:  SE | NE
  , (0, 1, flip1)   -- south: SW | SE
  , (2, 3, flip1) ] -- north: NW | NE

/-- Corner copy `(cell c, sheet s)` as node `4c + s`. -/
def node (c s : Nat) : Nat := 4 * c + s

/-- Gluing relation among the 16 corner copies at a vertex. -/
def Nbhd.glue (p : Nbhd) : List (Nat × Nat) := Id.run do
  let inside := p.cells
  let mut out := []
  for (c₁, c₂, fl) in halfEdges do
    let i₁ := inside.getD c₁ false
    let i₂ := inside.getD c₂ false
    for s in [0, 1, 2, 3] do
      if i₁ && i₂ then out := (node c₁ s, node c₂ s) :: out
      else if i₁ then out := (node c₁ s, node c₁ (fl s)) :: out
      else if i₂ then out := (node c₂ s, node c₂ (fl s)) :: out
  return out

/-- Connected-component labels by repeated min-propagation (`n` rounds suffice
for `n` nodes). -/
def propagate (n : Nat) (edges : List (Nat × Nat)) : List Nat := Id.run do
  let mut lab := List.range n
  for _ in List.range n do
    for (u, v) in edges do
      let m := min (lab.getD u u) (lab.getD v v)
      lab := (lab.set u m).set v m
  return lab

/-- Number of surface points over the vertex: classes of corner copies of
accessible cells. -/
def Nbhd.points (p : Nbhd) : Nat :=
  let lab := propagate 16 p.glue
  let live := (List.range 16).filter fun k => p.cells.getD (k / 4) false
  (live.map fun k => lab.getD k k).eraseDups.length

/-- Edge copies incident to the vertex: an edge between two accessible cells
has 4 copies, a wall 2. -/
def Nbhd.edgeCopies (p : Nbhd) : Nat :=
  halfEdges.foldl (fun acc (c₁, c₂, _) =>
    let i₁ := p.cells.getD c₁ false
    let i₂ := p.cells.getD c₂ false
    acc + (if i₁ && i₂ then 4 else if i₁ || i₂ then 2 else 0)) 0

/-- Twice the local Euler contribution: `2·V − E + 2·F`, where every edge copy
has 2 endpoints and every face copy 4 corners (4 sheets ⇒ `F` counts each cell
once per corner). -/
def Nbhd.chi2 (p : Nbhd) : Int := 2 * p.points - p.edgeCopies + 2 * p.count

def Nbhd.isReflex (p : Nbhd) : Bool := p.count == 3
def Nbhd.isConvex (p : Nbhd) : Bool := p.count == 1
def Nbhd.isPinch (p : Nbhd) : Bool := (p.sw && p.ne && !p.se && !p.nw) || (p.se && p.nw && !p.sw && !p.ne)

/-- Surface points over a vertex, by neighbourhood: one point (cone angle `2π`)
at a convex corner, one point of cone angle `6π` at a reflex corner. -/
theorem points_table :
    ∀ p ∈ Nbhd.all, p.points =
      (match p.count with
       | 0 => 0 | 1 => 1 | 2 => 2 | 3 => 1 | _ => 4) := by decide +kernel

/-- **Local Gauss–Bonnet.** Every neighbourhood contributes `0` to `χ`, except a
reflex corner, which contributes `−2`. Summed over vertices (each edge and face
copy is shared by its endpoints/corners), `χ = −2·n_reflex`, i.e.
`genus = 1 + n_reflex`. -/
theorem local_gauss_bonnet :
    ∀ p ∈ Nbhd.all, p.chi2 = if p.isReflex then -4 else 0 := by decide +kernel

/-- A pinch is two convex corners: no curvature, so it never carries genus. -/
theorem pinch_flat : ∀ p ∈ Nbhd.all, p.isPinch → p.chi2 = 0 := by decide +kernel

/-! ### Global count on a mask -/

/-- `mask[i][j]`: cell `(i, j)` is accessible; `i` along `λ₁`, `j` along `λ₂`. -/
abbrev Mask := Array (Array Bool)

def Mask.nx (m : Mask) : Nat := m.size
def Mask.ny (m : Mask) : Nat := (m[0]?.map Array.size).getD 0

def Mask.get (m : Mask) (i j : Int) : Bool :=
  if i < 0 || j < 0 then false else ((m[i.toNat]?).bind (·[j.toNat]?)).getD false

/-- 4-connected component labels in row-major discovery order (`none` =
inaccessible), and the number of components — the labelling convention of
`molecule::grid::components`. -/
def Mask.components (m : Mask) : Array (Array (Option Nat)) × Nat := Id.run do
  let nx := m.nx
  let ny := m.ny
  let mut lab : Array (Array (Option Nat)) := Array.replicate nx (Array.replicate ny none)
  let mut next := 0
  for i in List.range nx do
    for j in List.range ny do
      if m.get i j && ((lab[i]!)[j]!).isNone then
        let mut stack := [(i, j)]
        lab := lab.set! i ((lab[i]!).set! j (some next))
        -- each cell is pushed at most once, so `nx * ny` pops suffice
        for _ in List.range (nx * ny + 1) do
          match stack with
          | [] => pure ()
          | (ci, cj) :: rest =>
            stack := rest
            for (di, dj) in [((1 : Int), (0 : Int)), (-1, 0), (0, 1), (0, -1)] do
              let ni : Int := ci + di
              let nj : Int := cj + dj
              if m.get ni nj then
                let a := ni.toNat
                let b := nj.toNat
                if ((lab[a]!)[b]!).isNone then
                  lab := lab.set! a ((lab[a]!).set! b (some next))
                  stack := (a, b) :: stack
        next := next + 1
  return (lab, next)

/-- The neighbourhood of vertex `(vi, vj)` restricted to cells with label `c`. -/
def nbhdOf (lab : Array (Array (Option Nat))) (c : Nat) (vi vj : Nat) : Nbhd :=
  let at_ := fun (i j : Int) =>
    if i < 0 || j < 0 then false
    else (((lab[i.toNat]?).bind (·[j.toNat]?)).getD none) == some c
  ⟨at_ (vi - 1) (vj - 1), at_ vi (vj - 1), at_ (vi - 1) vj, at_ vi vj⟩

/-- Genus of every component from a global `V − E + F` of the glued four-sheet
complex: `F = 4·cells`, `E` = edge copies (4 interior, 2 wall),
`V` = surface points over every vertex. `g = 1 − χ/2`. -/
def surfaceGenera (m : Mask) : List Int := Id.run do
  let (lab, n) := m.components
  let mut out := []
  for c in List.range n do
    let mut cells : Int := 0
    let mut edges : Int := 0
    for i in List.range m.nx do
      for j in List.range m.ny do
        if ((lab[i]!)[j]!) == some c then
          cells := cells + 1
          -- each cell side: 2 copies for a wall, 4 shared by two cells (2 each)
          edges := edges + 8
    let mut verts : Int := 0
    for vi in List.range (m.nx + 1) do
      for vj in List.range (m.ny + 1) do
        verts := verts + (nbhdOf lab c vi vj).points
    let chi := verts - edges + 4 * cells
    out := out ++ [1 - chi / 2]
  return out

/-- Vertex-type counts over the whole mask: `(convex, reflex, pinch)`. -/
def cornerCounts (m : Mask) : Nat × Nat × Nat := Id.run do
  let mut cv := 0
  let mut rf := 0
  let mut pn := 0
  for vi in List.range (m.nx + 1) do
    for vj in List.range (m.ny + 1) do
      let p : Nbhd := ⟨m.get (vi - 1 : Int) (vj - 1 : Int), m.get vi (vj - 1 : Int),
                       m.get (vi - 1 : Int) vj, m.get vi vj⟩
      if p.isConvex then cv := cv + 1
      if p.isReflex then rf := rf + 1
      if p.isPinch then pn := pn + 1
  return (cv, rf, pn)

/-! ### Sanity checks on named tables -/

def rect : Mask := #[#[true]]
/-- The L (2×2 minus a corner): one reflex corner. -/
def lShape : Mask := #[#[true, true], #[true, false]]
/-- A U (3×2 minus the top middle): two reflex corners. -/
def uShape : Mask := #[#[true, true], #[true, false], #[true, true]]
/-- A 3×3 ring: four reflex corners around the hole. -/
def ring : Mask := #[#[true, true, true], #[true, false, true], #[true, true, true]]
/-- Two cells kissing at a corner: two tori. -/
def kiss : Mask := #[#[true, false], #[false, true]]

example : surfaceGenera rect = [1] := by decide +kernel
example : surfaceGenera lShape = [2] := by decide +kernel
example : surfaceGenera uShape = [3] := by decide +kernel
example : surfaceGenera ring = [5] := by decide +kernel
example : surfaceGenera kiss = [1, 1] := by decide +kernel

end BilliardSpec.Genus
