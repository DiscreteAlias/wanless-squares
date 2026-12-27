import Lean.Replay

/-! Verification utility separate from the mathematical proof. -/
open Lean

def dependencies (env : Environment) (decls : Std.HashMap Name ConstantInfo)
    (start : Name) : IO NameSet := do
  let mut seen : NameSet := {}
  let mut todo := #[start]
  for _ in [:decls.size+1] do
    if todo.isEmpty then return seen
    let mut next := #[]
    for name in todo do
      if !seen.contains name then
        seen := seen.insert name
        let some ci := env.find? name | throw (IO.userError s!"Missing {name}")
        for d in ci.getUsedConstantsAsSet do
          if decls.contains d && !seen.contains d then next := next.push d
    todo := next
  throw (IO.userError "Could not finish dependency traversal")

def main : IO Unit := do
  initSearchPath (← findSysroot)
  let base ← importModules #[{module := `Init}] {} (trustLevel := 0)
  let built ← importModules #[{module := `Wanless}] {} (trustLevel := 0)
  let mut decls : Std.HashMap Name ConstantInfo := {}
  let mut thms := 0
  let mut omitted := 0
  for (name, ci) in built.constants do
    if !base.contains name then
      if ci.isUnsafe || ci.isPartial then
        -- Exclude only compiler-generated execution artifacts. They are never
        -- inserted into the fresh kernel environment, even for dependencies.
        let s := name.toString
        unless ["._cstage", "._unsafe_rec", "._elambda_", "._spec_"].any
            (fun tag => (s.splitOn tag).length > 1) do
          throw (IO.userError s!"Unexpected nonlogical declaration {name}")
        omitted := omitted + 1
      else
        match ci with
        | .axiomInfo _ => throw (IO.userError s!"New assumption {name}")
        | .thmInfo _ => thms := thms + 1
        | _ => pure ()
        decls := decls.insert name ci
  let fresh ← base.replay decls
  for (name, _) in decls do
    if !fresh.contains name then
      throw (IO.userError s!"Missing replayed declaration {name}")
  for name in [`Wanless.repair_proved, `Wanless.transfer_proved, `Wanless.degreeSix,
               `Wanless.degreeSix_direct, `Wanless.degreeSix_exact] do
    let some (.thmInfo _) := fresh.find? name
      | throw (IO.userError s!"Missing theorem {name}")
  IO.println s!"Replay passed. {decls.size} declarations above Init, {thms} theorem declarations."
  IO.println s!"Excluded {omitted} nonlogical compiler artifacts from the replay environment."
  let original ← dependencies fresh decls `Wanless.degreeSix
  for name in [`Wanless.repair_proved, `Wanless.transfer_proved, `Wanless.conditional_degreeSix] do
    unless original.contains name do throw (IO.userError s!"Missing input {name}")
  let direct ← dependencies fresh decls `Wanless.degreeSix_direct
  for name in [`Wanless.narrow, `Wanless.residual, `Wanless.residualFree,
               `Wanless.finite_reduction, `Wanless.conditional_degreeSix, `Wanless.degreeSix] do
    if direct.contains name then throw (IO.userError s!"Direct proof uses {name}")
  for name in [`Wanless.repair_gain, `Wanless.transfer_uniform, `Wanless.three_orders] do
    unless direct.contains name do throw (IO.userError s!"Missing direct input {name}")
  IO.println "Dependency checks passed for both all-order derivations."
