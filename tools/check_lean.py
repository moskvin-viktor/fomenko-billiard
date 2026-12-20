#!/usr/bin/env python3
"""Verify that every Lean theorem in ``lean/BilliardSpec`` is proved with standard axioms only.

Stdlib only. Usage::

    python tools/check_lean.py [--lean-dir lean]

Checks performed:
1. Every ``.lean`` file under ``lean/BilliardSpec/`` is imported by ``lean/BilliardSpec.lean``.
2. Every theorem/lemma in ``BilliardSpec`` (inspected via Lean's compiled environment
   using ``Lean.collectAxioms``) depends only on the standard Lean axioms
   (``propext``, ``Classical.choice``, ``Quot.sound``) — catching ``sorry``
   (``sorryAx``), ``native_decide``, and any non-standard axioms.
3. No custom ``axiom`` declarations exist in ``BilliardSpec``.
"""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
from pathlib import Path

LEAN_CHECK_SCRIPT = """\
import BilliardSpec
import Lean

open Lean

def allowedAxioms : List Name :=
  [``propext, ``Classical.choice, ``Quot.sound]

#eval show MetaM Unit from do
  let env ← getEnv
  let modNames := env.header.moduleNames
  let mut checked : Nat := 0
  let mut failures : Array String := #[]
  for (name, cinfo) in env.constants.map₁.toList do
    let some modIdx := env.getModuleIdxFor? name | continue
    let some modName := modNames[modIdx.toNat]? | continue
    if modName.getRoot != `BilliardSpec then
      continue
    if name.isInternal then
      continue
    match cinfo with
    | .axiomInfo _ =>
      failures := failures.push s!"FAIL: custom axiom declared in BilliardSpec: {name}"
    | .thmInfo _ =>
      checked := checked + 1
      let axioms ← collectAxioms name
      let bad := axioms.toList.filter fun ax => !allowedAxioms.contains ax
      if bad.isEmpty then
        let axStr := String.intercalate ", " (axioms.toList.map toString)
        IO.println s!"OK: {name} [{axStr}]"
      else
        let badStr := String.intercalate ", " (bad.map toString)
        failures := failures.push s!"FAIL: {name} uses disallowed axioms: {badStr}"
    | _ => pure ()
  if checked == 0 then
    throwError "No theorems found in BilliardSpec modules."
  IO.println s!"Checked {checked} theorems in BilliardSpec."
  if !failures.isEmpty then
    for msg in failures do
      IO.eprintln msg
    throwError s!"{failures.size} axiom check failure(s)."
"""


def check_root_imports(lean_dir: Path) -> list[str]:
    """Ensure every file under ``BilliardSpec/`` is imported by ``BilliardSpec.lean``."""
    root_file = lean_dir / "BilliardSpec.lean"
    if not root_file.exists():
        return [f"Missing root module: {root_file}"]
    imports = set(re.findall(r"^\s*import\s+([\w.]+)", root_file.read_text(encoding="utf-8"), re.M))
    errors: list[str] = []
    for path in sorted((lean_dir / "BilliardSpec").rglob("*.lean")):
        mod = ".".join(path.relative_to(lean_dir).with_suffix("").parts)
        if mod not in imports:
            errors.append(f"Unimported Lean module in {root_file}: {mod} ({path})")
    return errors


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--lean-dir", type=Path, default=Path("lean"))
    args = parser.parse_args(argv)

    import_errors = check_root_imports(args.lean_dir)
    if import_errors:
        for err in import_errors:
            print(err, file=sys.stderr)
        return 1

    proc = subprocess.run(
        ["lake", "env", "lean", "--stdin"],
        input=LEAN_CHECK_SCRIPT,
        text=True,
        cwd=args.lean_dir,
        check=False,
    )
    return proc.returncode


if __name__ == "__main__":
    raise SystemExit(main())
