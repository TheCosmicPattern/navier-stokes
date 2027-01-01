import NavierStokesKernel
import ResidualObstruction.SceneClosureCommon
import Lean

/-!
The `#check` lines confirm that the shared theorems exist under these names.
They say nothing about what a proof rests on. The compiler therefore also walks
every theorem declared by the `NavierStokesKernel` modules and by the imported
`ResidualObstruction` modules, private and generated lemmas included, and stops
the build at the first one that depends on anything other than `propext`,
`Classical.choice` or `Quot.sound`.

A theorem belongs to the walk when the name it was written under begins with
one of the two roots, or when a module under one of them declares it. Lean
compiles a `private theorem` under a name beginning with `_private`, so a test
of the compiled name alone would pass over every private lemma.
-/

open Lean in
elab "compiledTheoremAudit" : term => do
  let env ← getEnv
  let under : Name → Name → Bool := fun root name =>
    root.isPrefixOf ((privateToUserName? name).getD name) ||
    (match env.getModuleIdxFor? name with
     | some idx => root.isPrefixOf env.header.moduleNames[idx.toNat]!
     | none => false)
  let mut own : Nat := 0
  let mut shared : Nat := 0
  for (name, info) in env.constants do
    if info.isTheorem then
      let isOwn := under `NavierStokesKernel name
      if isOwn || under `ResidualObstruction name then
        for ax in ← collectAxioms name do
          unless [`propext, `Classical.choice, `Quot.sound].contains ax do
            throwError "unapproved dependency {ax} in {(privateToUserName? name).getD name}"
        if isOwn then own := own + 1 else shared := shared + 1
  if own == 0 then throwError "no NavierStokesKernel theorem declarations imported"
  if shared == 0 then throwError "no ResidualObstruction theorem declarations imported"
  logInfo m!"Checked axiom dependencies for {own} compiled NavierStokesKernel theorems and {shared} shared ResidualObstruction theorems"
  return mkNatLit (own + shared)

private def auditedCount : Nat := compiledTheoremAudit

#check @ResidualObstruction.chiral_surplus_one_half_closure
#check @ResidualObstruction.ns_equal_length_sign_placement_dichotomy
#check @ResidualObstruction.stereoscopic_sum_diff_coboundary_and_local_shift_separation
#check @ResidualObstruction.mask61_visible_zero_full_carry_and_five_component_involution

def main : IO Unit := do
  let weight := NavierStokesKernel.waleffeCritWeight 3 4 5
  let same := weight 1 1 1
  let mixed := weight 1 1 (-1)
  let reversed := weight (-1) (-1) 1
  if (same, mixed, reversed) != (0, -10, 10) then
    throw <| IO.userError s!"Unexpected critical weights: {(same, mixed, reversed)}"
  IO.println s!"Triad lengths (3,4,5): critical weights +++ = {same}, ++- = {mixed}, --+ = {reversed}."
  IO.println s!"Dependencies checked at build time for {auditedCount} compiled theorems. To replay: lake env lean Main.lean"
