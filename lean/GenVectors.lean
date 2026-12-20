/-
Emit test vectors for `tests/lean_spec.rs` (module `genus`).

    lake exe genvectors > vectors/genus.txt

One line per pseudo-random mask:

    nx ny <cells, row-major over i then j, as 0/1> | <genus per component> | <convex> <reflex> <pinch>

Genera come from `surfaceGenera` (global `V − E + F` of the four-sheet gluing),
never from the reflex count.
-/
import BilliardSpec.Genus

open BilliardSpec.Genus

/-- Deterministic LCG (Numerical Recipes constants), so the file is reproducible. -/
def lcg (s : UInt64) : UInt64 := s * 6364136223846793005 + 1442695040888963407

def mkMask (seed : UInt64) : Mask × UInt64 := Id.run do
  let mut s := lcg seed
  let nx := (s >>> 33).toNat % 6 + 1
  s := lcg s
  let ny := (s >>> 33).toNat % 6 + 1
  s := lcg s
  let density := (s >>> 33).toNat % 60 + 35  -- percent
  let mut m : Mask := #[]
  for _ in List.range nx do
    let mut row : Array Bool := #[]
    for _ in List.range ny do
      s := lcg s
      row := row.push (decide ((s >>> 33).toNat % 100 < density))
    m := m.push row
  return (m, s)

def line (m : Mask) : String :=
  let cells := String.join (m.toList.flatMap fun r => r.toList.map fun c => if c then "1" else "0")
  let gs := String.intercalate "," ((surfaceGenera m).map toString)
  let (cv, rf, pn) := cornerCounts m
  s!"{m.nx} {m.ny} {cells} | {gs} | {cv} {rf} {pn}"

def main : IO Unit := do
  let named := [rect, lShape, uShape, ring, kiss]
  for m in named do IO.println (line m)
  let mut s : UInt64 := 20261206
  for _ in List.range 400 do
    let (m, s') := mkMask s
    s := s'
    IO.println (line m)
