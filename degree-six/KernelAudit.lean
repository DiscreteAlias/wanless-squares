import Lean.Environment
import Lean.Util.ForEachExpr

/- Independent Lean 4.19.0 check for WanlessSix or Wanless.
   Load a clean build, reinsert each logical declaration directly in an
   Init kernel and inspect dependencies including Init. No Lean.Replay. -/
open Lean
set_option autoImplicit false

abbrev Dict := Std.HashMap Name ConstantInfo
abbrev Names := Std.HashSet Name

def check (ok : Bool) (message : String) : IO Unit := do
  unless ok do throw (IO.userError message)

def pack (items : Dict) (ci : ConstantInfo) : IO (Option Declaration) := do
  match ci with
  | .thmInfo t => return some (.thmDecl t)
  | .defnInfo d => return some (.defnDecl d)
  | .inductInfo i =>
    check (i.all == [i.name] && i.numNested == 0) s!"Unexpected inductive group {i.name}"
    let mut ctors := []
    for name in i.ctors do
      let some (.ctorInfo c) := items[name]? | throw (IO.userError s!"Missing {name}")
      ctors := ctors ++ [Constructor.mk name c.type]
    return some (.inductDecl i.levelParams i.numParams [⟨i.name, i.type, ctors⟩] false)
  | .ctorInfo _ | .recInfo _ => return none -- generated afresh in the kernel
  | _ => throw (IO.userError s!"Unexpected declaration {ci.name}")

def ready (k : Kernel.Environment) (d : Declaration) : Bool := Id.run do
  let some ci := (match d with
    | .thmDecl t => some (ConstantInfo.thmInfo t)
    | .defnDecl v => some (ConstantInfo.defnInfo v)
    | _ => none) | return true
  for n in ci.getUsedConstantsAsSet do
    if (k.find? n).isNone then return false
  return true

def insertAll (k : Kernel.Environment) (items : Dict) : IO Kernel.Environment := do
  let mut env := k
  let mut work := #[]
  for (_,c) in items do
    if let some d ← pack items c then work := work.push d
  let total := work.size
  for step in [1:total + 2] do
    let mut next := #[]
    for d in work do
      if !ready env d then next := next.push d; continue
      match env.addDeclCore 0 d none with
      | .ok fresh => env := fresh
      | .error _ => next := next.push d
    if next.isEmpty then
      IO.println s!"Direct insertion of {total} declarations in {step} passes."
      return env
    if next.size == work.size then
      let failed := (next.toList.take 5).flatMap Declaration.getTopLevelNames
      throw (IO.userError s!"Kernel stopped with {next.size} pending. First names {failed}")
    work := next
  throw (IO.userError "No termination")

def refs (e : Expr) : IO Names := do
  let r ← IO.mkRef ({} : Names)
  e.forEach fun x => do
    match x with
    | .const n _ | .proj n _ _ => r.modify (·.insert n)
    | _ => pure ()
  r.get

def traceAll (k : Kernel.Environment) (items : Dict) (roots : Array Name) (tag : String) :
    IO Names := do
  let mut queue := roots
  let mut seen : Names := {}
  let mut project : Names := {}
  let mut axioms : Names := {}
  while !queue.isEmpty do
    let n := queue.back!
    queue := queue.pop
    if seen.contains n then continue
    seen := seen.insert n
    if items.contains n then project := project.insert n
    let some c := k.find? n | throw (IO.userError s!"Unresolved dependency {n}")
    check (!c.isUnsafe && !c.isPartial) s!"Unsafe dependency {n}"
    let mut es := #[c.type]
    if let some v := c.value? true then es := es.push v
    match c with
    | .axiomInfo _ => axioms := axioms.insert n
    | .inductInfo i => queue := queue ++ i.ctors.toArray ++ i.all.toArray
    | .ctorInfo t => queue := queue.push t.induct
    | .recInfo r =>
      queue := queue ++ r.all.toArray
      for rule in r.rules do
        queue := queue.push rule.ctor
        es := es.push rule.rhs
    | _ => pure ()
    for e in es do
      for dep in ← refs e do
        unless seen.contains dep do queue := queue.push dep
  IO.println s!"{tag} visits {seen.size} constants, {project.size} project constants, axioms {axioms.toList}."
  check (axioms.size == 3 && [`propext, `Classical.choice, `Quot.sound].all axioms.contains)
    s!"Unexpected assumptions {axioms.toList}"
  return project

def main (args : List String) : IO Unit := do
  let [name] := args | throw (IO.userError "Pass WanlessSix or Wanless as an argument")
  let target := name.toName
  check ([`WanlessSix, `Wanless].contains target) "Unexpected target"
  initSearchPath (← findSysroot)
  let base ← importModules #[{module := `Init}] {} (trustLevel := 0)
  let compiled ← importModules #[{module := target}] {} (trustLevel := 0)
  let initNames := Std.HashSet.ofList base.header.moduleNames.toList
  let mut delta := #[]
  let mut entries : Dict := {}
  let mut excluded : Names := {}
  let mut unsafeAx := 0
  let mut partialN := 0
  let mut thms := 0
  for m in compiled.header.moduleNames, data in compiled.header.moduleData do
    if initNames.contains m then continue
    check (target.isPrefixOf m) s!"Unexpected module {m}"
    delta := delta.push m
    for c in data.constants do
      let n := c.name
      -- Lean generates this equation on first use in each independent branch.
      -- Compare the actual proof bodies before treating them as one declaration.
      if n == `Wanless.E.eq_1 then
        if let some (.thmInfo t) := entries[n]? then
          let .thmInfo u := c | throw (IO.userError s!"Unexpected duplicate {n}")
          check (t.levelParams == u.levelParams && t.type == u.type && t.value == u.value &&
                 t.all == u.all) s!"Different equations at {n}"
          IO.println s!"Matched identical generated theorem {n} in {m}."
          continue
      check (!base.contains n && !entries.contains n && !excluded.contains n) s!"Name collision {n}"
      if c.isUnsafe || c.isPartial then
        excluded := excluded.insert n
        if c.isPartial then partialN := partialN + 1
        if let .axiomInfo _ := c then unsafeAx := unsafeAx + 1
      else
        if let .thmInfo _ := c then thms := thms + 1
        entries := entries.insert n c
  IO.println s!"{target}, {initNames.size} Init modules, {delta.size} additional modules."
  IO.println s!"{entries.size} logical declarations ({thms} theorems), {excluded.size} excluded ({unsafeAx} unsafe axioms, {partialN} partial)."
  let k ← insertAll base.toKernelEnv entries
  for (n,c) in entries do
    let some added := k.find? n | throw (IO.userError s!"No kernel declaration {n}")
    check (added.type == c.type && added.value? true == c.value? true) s!"Disagreement at {n}"
  for n in excluded do check ((k.find? n).isNone) s!"Excluded entry appeared {n}"
  for n in [`Wanless.degreeSix, `Wanless.degreeSix_direct, `Wanless.degreeSix_exact] do
    let some (.thmInfo t) := k.find? n | throw (IO.userError s!"Missing theorem {n}")
    if n != `Wanless.degreeSix_exact then
      check (t.type == mkConst `Wanless.DegreeSix) s!"Wrong type {n}"
    let closure ← traceAll k entries #[n] n.toString
    if n == `Wanless.degreeSix_direct then
      for no in [`Wanless.narrow, `Wanless.residual, `Wanless.residualFree, `Wanless.finite_reduction,
          `Wanless.conditional_degreeSix, `Wanless.degreeSix] do
        check (!closure.contains no) s!"Found forbidden dependency {no}"
      for yes in [`Wanless.repair_gain, `Wanless.transfer_uniform, `Wanless.three_orders] do
        check (closure.contains yes) s!"Missing dependency {yes}"
    else
      for yes in [`Wanless.repair_proved, `Wanless.transfer_proved, `Wanless.conditional_degreeSix] do
        check (closure.contains yes) s!"Missing dependency {yes}"
  let _ ← traceAll k entries entries.keys.toArray "Union of all project declarations"
  -- Negative control. Supply a wrong proof term under a new unused name.
  let some (.thmInfo t) := k.find? `Wanless.degreeSix | throw (IO.userError "Missing theorem")
  let q := `BogusAttempt
  check ((k.find? q).isNone) "Control name collision"
  let good := {t with name := q, all := [q]}
  check ((k.addDeclCore 0 (.thmDecl good) none).isOk) "Valid control rejected"
  let bad := {good with value := mkConst `True.intro}
  check (!(k.addDeclCore 0 (.thmDecl bad) none).isOk) "Invalid control accepted"
  IO.println "The kernel accepted the genuine proof and rejected True.intro at the same type."
