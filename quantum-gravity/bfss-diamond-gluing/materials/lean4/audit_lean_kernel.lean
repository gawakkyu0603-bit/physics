import Lean

open Lean

/-!
# OSTQD_P14 Kernel Environment Reflection & Bijection Audit

Executable via `lake env lean audit_lean_kernel.lean`.
Loads the compiled `OSTQD_P14` library via `Lean.importModules`, enumerates ALL kernel constants
and ALL public user declarations across the seven core modules, and verifies:
1. Exact 1-to-1 bijection between public kernel declarations and `OSTQD_P14/AxiomsCheck.lean`;
2. Zero duplicate short identifier names across all seven modules;
3. Every generated constant (public declarations, private helpers, equation lemmas, and compiler
   auxiliaries) depends ONLY on `{propext, Classical.choice, Quot.sound}` with zero `sorryAx`
   and zero custom axioms.
-/

def targetModules : List Name :=
  [ `OSTQD_P14.DiamondGluingAndQRF
  , `OSTQD_P14.KMSSDPAndThermodynamics
  , `OSTQD_P14.GaloisMourreAndCascade
  , `OSTQD_P14.PfaffianOpenCapsAndPhase
  , `OSTQD_P14.WeakPoincareA2AndFuzzyS3
  , `OSTQD_P14.MicroscopicATGAndNoGo
  , `OSTQD_P14.EpistemicConjecturesAndIntegrity ]

def allowedAxioms : List Name :=
  [`propext, `Classical.choice, `Quot.sound]

def isPublicUserDecl (modName c : Name) : Bool :=
  c.getPrefix == modName && !Lean.isPrivateName c && !c.isInternalDetail

def parseAxiomsCheckFile (path : System.FilePath) : IO (List String) := do
  let content <- IO.FS.readFile path
  let mut out : List String := []
  for rawLine in content.splitOn "\n" do
    let line := rawLine.trimAscii.toString
    if line.startsWith "#print axioms " then
      let nm := (line.drop 14).trimAscii.toString
      if !nm.isEmpty then
        out := out ++ [nm]
  return out

structure AxState where
  seen : NameMap (Array Name) := {}
  axioms : NameSet := {}

abbrev AxM := ReaderT Environment (StateM AxState)

def insertAxArray (s : NameSet) (axs : Array Name) : NameSet :=
  axs.foldl (init := s) (fun acc ax => acc.insert ax)

partial def collectConstAxioms (c : Name) : AxM Unit := do
  let env <- read
  let s <- get
  if let some axs := s.seen.find? c then
    modify fun st => { st with axioms := insertAxArray st.axioms axs }
    return
  let saved := s.axioms
  modify fun st => { st with axioms := {}, seen := st.seen.insert c #[] }
  let walkExpr (e : Expr) : AxM Unit := e.getUsedConstants.forM collectConstAxioms
  match env.find? c with
  | some (ConstantInfo.axiomInfo v) =>
    modify fun st => { st with axioms := st.axioms.insert c }
    walkExpr v.type
  | some (ConstantInfo.defnInfo v) =>
    walkExpr v.type *> walkExpr v.value
  | some (ConstantInfo.thmInfo v) =>
    walkExpr v.type *> walkExpr v.value
  | some (ConstantInfo.opaqueInfo v) =>
    walkExpr v.type *> walkExpr v.value
  | some (ConstantInfo.quotInfo _) => pure ()
  | some (ConstantInfo.ctorInfo v) => walkExpr v.type
  | some (ConstantInfo.recInfo v) => walkExpr v.type
  | some (ConstantInfo.inductInfo v) =>
    walkExpr v.type *> v.ctors.forM collectConstAxioms
  | none => pure ()
  let collected := (<- get).axioms
  let res := collected.toArray.qsort Name.lt
  modify fun st => { st with seen := st.seen.insert c res, axioms := insertAxArray saved res }

def collectAndGetAxioms (c : Name) : AxM (Array Name) := do
  collectConstAxioms c
  match (<- get).seen.find? c with
  | some axs => return axs
  | none => return #[]

def runAudit : IO Unit := do
  Lean.initSearchPath (<- Lean.findSysroot)
  let envRaw <- Lean.importModules #[{ module := `OSTQD_P14, importAll := true }] {} 0 (loadExts := false)
  let env := envRaw.setExporting false
  let mut axState : AxState := {}
  let mut totalAll : Nat := 0
  let mut totalPub : Nat := 0
  let mut totalThms : Nat := 0
  let mut totalDefs : Nat := 0
  let mut nonstandardHits : Nat := 0
  let mut axiomsUnion : List Name := []
  let mut kernelPubNames : List String := []
  let mut shortNames : List String := []
  let mut dupShortCount : Nat := 0

  for modName in targetModules do
    match env.getModuleIdx? modName with
    | none =>
      throw (IO.userError s!"AUDIT_FAIL: module {modName} not loaded in environment")
    | some modIdx =>
      let modData := env.header.moduleData[modIdx.toNat]!
      let constNames := modData.constNames
      let mut mAll : Nat := 0
      let mut mPub : Nat := 0
      let mut mThms : Nat := 0
      let mut mDefs : Nat := 0
      for c in constNames do
        mAll := mAll + 1
        let (axs, st') := ((collectAndGetAxioms c).run env).run axState
        axState := st'
        for ax in axs do
          if !axiomsUnion.contains ax then
            axiomsUnion := axiomsUnion ++ [ax]
          if !allowedAxioms.contains ax then
            nonstandardHits := nonstandardHits + 1
            IO.println s!"NONSTANDARD_AXIOM const={c} axiom={ax}"
        if isPublicUserDecl modName c then
          mPub := mPub + 1
          let fullStr := c.toString
          kernelPubNames := kernelPubNames ++ [fullStr]
          let shortStr := match c with
            | Name.str _ s => s
            | _ => fullStr
          if shortNames.contains shortStr then
            dupShortCount := dupShortCount + 1
            IO.println s!"DUP_SHORT_NAME {shortStr} ({fullStr})"
          else
            shortNames := shortNames ++ [shortStr]
          match env.find? c with
          | some (ConstantInfo.thmInfo _) => mThms := mThms + 1
          | some _ => mDefs := mDefs + 1
          | none => pure ()
      totalAll := totalAll + mAll
      totalPub := totalPub + mPub
      totalThms := totalThms + mThms
      totalDefs := totalDefs + mDefs
      IO.println s!"MODULE {modName}: all_consts={mAll} public_decls={mPub} (theorems={mThms}, defs_types={mDefs})"

  let acNames <- parseAxiomsCheckFile "OSTQD_P14/AxiomsCheck.lean"
  let mut acUnique : List String := []
  let mut dupInAC : Bool := false
  for nm in acNames do
    if acUnique.contains nm then
      dupInAC := true
      IO.println s!"DUP_IN_AC {nm}"
    else
      acUnique := acUnique ++ [nm]
  let missingInAC := kernelPubNames.filter (fun x => !acUnique.contains x)
  let extraInAC := acUnique.filter (fun x => !kernelPubNames.contains x)
  for m in missingInAC do
    IO.println s!"MISSING_IN_AC {m}"
  for e in extraInAC do
    IO.println s!"EXTRA_IN_AC {e}"

  let axListStr := String.intercalate ", " (axiomsUnion.map Name.toString)
  IO.println s!"AXIOMS_UNION [{axListStr}]"
  IO.println s!"SUMMARY total_all_consts={totalAll} total_public_decls={totalPub} (theorems={totalThms}, defs_types={totalDefs}) nonstandard_axiom_hits={nonstandardHits}"
  IO.println s!"BIJECTION kernel_pub={kernelPubNames.length} axioms_check={acNames.length} missing_in_AC={missingInAC.length} extra_in_AC={extraInAC.length} dup_in_AC={dupInAC} dup_short_names={dupShortCount}"

  if nonstandardHits != 0 || !missingInAC.isEmpty || !extraInAC.isEmpty || dupInAC || dupShortCount != 0 then
    throw (IO.userError "AUDIT_FAIL: kernel axiom or bijection check failed")

#eval runAudit
