import PythonFragment.Comprehension
import PythonFragment.Extract

/-! Execution-plan expansion from the validated parameter options. Stage materialization
is a parameter of the theorem: each call receives its own model and rate mode,
and every stage in a run receives the same table of selected indices. -/
namespace MobsPySource.ExecutionPlan
open PythonFragment

private def expandFn := pythonFromFile% "../../mobspy/runtime.py" "_expand_plan"
private def runFn := pythonFromFile% "../../mobspy/runtime.py" "_plan_run"

abbrev V := Value String
abbrev Options := String → List V
abbrev Stage := V × V
abbrev BindStage := V → V → V → V

private def index (n : Nat) : V := .integer n
private def stagesArg (ss : List Stage) : V := .list (ss.map fun (m, mode) => .pair m mode)
private def pools (options : Options) (name : String) : Option V := some (.list (options name))
def selection (row : List (String × Nat)) : V := .table (row.map fun (k,i) => (k,index i))
def chain (bind : BindStage) (ss : List Stage) (row : List (String × Nat)) : V :=
  .tuple (ss.map fun (m,mode) => bind m (selection row) mode)
def report (opts : Options) (row : List (String × Nat)) : V :=
  .table (row.map fun (k,i) => (k,(opts k)[i]?.getD .noneValue))

private def lookup (name : String) : V → Option V
  | .table fields => fields.lookup name
  | _ => none

/-- Looking up a shared name in the stage dictionary gives its selected index;
looking it up in the label dictionary gives the option at precisely that index. -/
theorem named_option (opts : Options) (row : List (String × Nat)) (name : String)
    (i : Nat) (chosen : row.lookup name = some i) (valid : i < (opts name).length) :
    lookup name (selection row) = some (index i) ∧
    lookup name (report opts row) = some ((opts name)[i]) := by
  induction row with
  | nil => simp at chosen
  | cons p rest ih =>
    obtain ⟨k,j⟩ := p
    by_cases h : name = k
    · subst k
      simp at chosen
      subst j
      simp [lookup, selection, report, valid]
    · have skipped : (name == k) = false := beq_false_of_ne h
      have tail := ih (by simpa [List.lookup, skipped] using chosen)
      simpa [lookup, selection, report, List.lookup, skipped] using tail

private def stageGlobals (bind : BindStage) : Globals String where
  functionCall name args := match name, args with
    | "_with_parameters", [m, selected, mode] => some (bind m selected mode)
    | _, _ => none

private def runRow (opts : Options) (bind : BindStage) (args : List V) :=
  (call runFn args (stageGlobals bind) (pools opts)).map Prod.fst

private theorem run_correct (opts : Options) (bind : BindStage) (ss : List Stage)
    (row : List (String × Nat)) (valid : ∀ p ∈ row, p.2 < (opts p.1).length) :
    runRow opts bind [stagesArg ss, selection row, .tableRef] =
      some (.pair (chain bind ss row) (report opts row)) := by
  let f := initial runFn [stagesArg ss, selection row, .tableRef] (stageGlobals bind) (pools opts)
  let item := match runFn.body with
    | .seq (.assign _ (.asTuple (.mapPairs _ _ _ e))) _ => e
    | _ => .noneLit
  let comp := Expr.mapPairs "model" "mode" (.var "stages") item
  let out := fun (s : Stage) => bind s.1 (selection row) s.2
  have mapped : eval f comp = some (.list (ss.map out)) := by
    have readStages : eval f (.var "stages") = some (stagesArg ss) := rfl
    unfold comp
    rw [eval, readStages]
    simp only [stagesArg, Option.bind_eq_bind, Option.bind_some, List.mapM_map]
    rw [mapM_values (value := out)]
    · rfl
    · intro s _; rfl
  let built := f.bind "chain" (chain bind ss row)
  have first : exec (.assign "chain" (.asTuple comp)) f = some built := by
    simp only [exec, eval, mapped, Option.bind_eq_bind, Option.bind_some]; rfl
  let rhs := Expr.lookup (.lookup (.var "options") (.var "name")) (.var "index")
  let label := Expr.tableItems "name" "index" (.var "selected") rhs
  have labels : eval built label = some (report opts row) := by
    have selected : eval built (.var "selected") = some (selection row) := rfl
    unfold label
    rw [eval, selected]
    simp only [selection, Option.bind_eq_bind, Option.bind_some, List.mapM_map]
    rw [mapM_values (value := fun (p : String × Nat) => (p.1,(opts p.1)[p.2]?.getD .noneValue))]
    · rfl
    · intro p hp
      have ok := valid p hp
      simp [rhs, eval, index, built, f, initial, runFn, Frame.bind,
        pools, ok]
  let ready := built.bind "report" (report opts row)
  have body : exec runFn.body f = some ready := by
    change exec (.seq (.assign "chain" (.asTuple comp)) (.assign "report" label)) f = _
    rw [exec, first]
    change exec (.assign "report" label) built = _
    simp [exec, labels, ready]
  change ((exec runFn.body f >>= fun fr => eval fr runFn.result >>= fun v =>
    some (v, fr)).map Prod.fst) = _
  rw [body]
  rfl

/-- Observe the three named ExecutionPlan constructor arguments. -/
def planValue (models settings labels : V) : V := .pair models (.pair settings labels)

private def planGlobals (opts : Options) (bind : BindStage) : Globals String where
  fromText := some
  functionCall name args := if name = "_plan_run" then runRow opts bind args else none
  keywordCall name args kws := match name, args, kws with
    | "mobspy.types.ExecutionPlan", [], [.pair (.string "models") m, .pair (.string "settings") s,
        .pair (.string "parameter_values") r] => some (planValue m s r)
    | _, _, _ => none

private theorem zipped_valid (opts : Options) (names : List String) (indices : List Nat)
    (h : inBounds (names.map (fun k => (opts k).length)) indices) :
    names.length = indices.length ∧ ∀ p ∈ names.zip indices, p.2 < (opts p.1).length := by
  induction names generalizing indices with
  | nil => cases indices <;> simp_all [inBounds]
  | cons k ks ih =>
    cases indices with
    | nil => contradiction
    | cons i is =>
      simp only [List.map_cons, inBounds, Bool.and_eq_true, decide_eq_true_eq] at h
      obtain ⟨len, tail⟩ := ih is h.2
      refine ⟨by simp [len], ?_⟩
      intro p hp
      rcases List.mem_cons.mp hp with rfl | m
      · exact h.1
      · exact tail _ m


def expand (opts : Options) (names : List String) (bind : BindStage) (stages : List Stage)
    (settings : V) :=
  (call expandFn [.list (names.map Value.string), .tableRef, stagesArg stages, settings]
    (planGlobals opts bind) (pools opts)).map Prod.fst

private theorem zip_indices (f : Frame String) (names : List String) (is : List Nat)
    (distinct : names.Nodup) (len : names.length = is.length)
    (keys : f.locals "names" = some (.list (names.map Value.string)))
    (vals : f.locals "indices" = some (.tuple (is.map index))) :
    eval f (.zipDict (.var "names") (.var "indices")) = some (selection (names.zip is)) := by
  simp only [eval, keys, vals, Option.bind_eq_bind, Option.bind_some, iterValues, List.mapM_map]
  rw [mapM_values (value := id)]
  · simp [selection, distinct, len, guard, List.zip_map_right, Prod.map]
  · intro _ _; rfl

/-- Every expected index vector appears in product order. Both output columns
are projections of that same sequence of rows. -/
theorem expand_correct (opts : Options) (names : List String) (distinct : names.Nodup)
    (bind : BindStage) (ss : List Stage) (settings : V) :
    let indices := cartesian (names.map fun k => List.range (opts k).length)
    let rows := indices.map (names.zip ·)
    expand opts names bind ss settings = some (planValue
      (.tuple (rows.map (chain bind ss))) settings (.tuple (rows.map (report opts)))) := by
  let lens := names.map fun k => (opts k).length
  let axes := lens.map List.range
  let indices := cartesian axes
  let rows := indices.map (names.zip ·)
  let result := fun is => Value.pair (chain bind ss (names.zip is)) (report opts (names.zip is))
  let f := initial expandFn [.list (names.map Value.string), .tableRef, stagesArg ss, settings]
    (planGlobals opts bind) (pools opts)
  let axis := Expr.rangeTo (.length (.lookup (.var "options") (.var "name")))
  let axisList := Expr.flatFor "name" (.var "names") (.singleton axis)
  let withAxes := f.bind "axes" (.list (lens.map Value.range))
  have axisValues := eval_map_comprehension (f := f) (it := .var "names") (name := "name")
    (body := axis) (xs := names) (encode := Value.string) (out := fun k => .range (opts k).length)
    (by rfl) (by intro k _; rfl)
  have first : exec (.assign "axes" axisList) f = some withAxes := by
    simp [exec, axisList, axisValues, withAxes, lens, List.map_map, Function.comp_def]
  let item := match expandFn.body with
    | .seq _ (.assign _ (.productFor _ _ b)) => b
    | _ => .noneLit
  let product := Expr.productFor "indices" (.var "axes") item
  have axesRead : eval withAxes (.var "axes") = some (.list (lens.map Value.range)) := rfl
  have elements : (lens.map Value.range).mapM (iterValues (K := String)) =
      some (axes.map (List.map index)) := by
    rw [List.mapM_map]
    simpa [axes, List.map_map, Function.comp_def] using mapM_values (xs := lens)
      (run := iterValues (K := String) ∘ Value.range)
      (value := fun n => (List.range n).map index) (fun _ _ => rfl)
  have computed : eval withAxes product = some (.list (indices.map result)) := by
    unfold product
    rw [eval, axesRead]
    simp only [Option.bind_eq_bind, Option.bind_some, elements, cartesian_map, List.mapM_map]
    rw [mapM_values (value := result)]
    · rfl
    intro is mem
    have occurs := List.count_pos_iff.mpr mem
    rw [count_indices] at occurs
    have ok : inBounds lens is := by split at occurs <;> simp_all
    obtain ⟨len, valid⟩ := zipped_valid opts names is ok
    let rowFrame := withAxes.bind "indices" (.tuple (is.map index))
    have zipped := zip_indices rowFrame names is distinct len rfl rfl
    change eval rowFrame item = some (result is)
    let z := Expr.zipDict (.var "names") (.var "indices")
    change eval rowFrame (.invoke "_plan_run" (.concatLists (.concatLists
      (.singleton (.var "stages")) (.singleton z)) (.singleton (.var "options")))) = _
    have rs : rowFrame.locals "stages" = some (stagesArg ss) := rfl
    have ro : rowFrame.locals "options" = some .tableRef := rfl
    have rc : rowFrame.locals "_plan_run" = none := rfl
    have zOk : eval rowFrame z = some (selection (names.zip is)) := zipped
    simp only [eval, rs, ro, rc, zOk, Option.bind_eq_bind, Option.bind_some]
    exact run_correct opts bind ss _ valid
  let ready := withAxes.bind "runs" (.list (indices.map result))
  have body : exec expandFn.body f = some ready := by
    change exec (.seq (.assign "axes" axisList) (.assign "runs" product)) f = _
    rw [exec, first]
    change exec (.assign "runs" product) withAxes = _
    simp [exec, computed, ready]
  have readRuns : eval ready (.var "runs") = some (.list (indices.map result)) := rfl
  have models : eval ready (.mapPairs "chain" "_" (.var "runs") (.var "chain")) =
      some (.list (rows.map (chain bind ss))) := by
    rw [eval, readRuns]
    simp only [Option.bind_eq_bind, Option.bind_some, List.mapM_map]
    rw [mapM_values (value := fun is => chain bind ss (names.zip is))]
    · simp [rows, List.map_map, Function.comp_def]
    · intro _ _; rfl
  have labels : eval ready (.mapPairs "_" "report" (.var "runs") (.var "report")) =
      some (.list (rows.map (report opts))) := by
    rw [eval, readRuns]
    simp only [Option.bind_eq_bind, Option.bind_some, List.mapM_map]
    rw [mapM_values (value := fun is => report opts (names.zip is))]
    · simp [rows, List.map_map, Function.comp_def]
    · intro _ _; rfl
  have ret : eval ready expandFn.result = some (planValue
      (.tuple (rows.map (chain bind ss))) settings (.tuple (rows.map (report opts)))) := by
    have lit (s : String) : ready.globals.fromText s = some s := rfl
    have sett : ready.locals "settings" = some settings := rfl
    simp only [expandFn]
    generalize hm : Expr.mapPairs "chain" "_" (.var "runs") (.var "chain") = m at models ⊢
    generalize hr : Expr.mapPairs "_" "report" (.var "runs") (.var "report") = r at labels ⊢
    simp [eval, models, labels, lit, sett]
    rfl
  change ((exec expandFn.body f >>= fun fr => eval fr expandFn.result >>= fun v =>
    some (v, fr)).map Prod.fst) = _
  rw [body]
  change ((eval ready expandFn.result >>= fun v => some (v, ready)).map Prod.fst) = _
  rw [ret]
  simp [rows, indices, axes, lens, List.map_map, Function.comp_def]


private def publicFn := pythonFromFile% "../../mobspy/runtime.py" "build_execution_plan"

/-- The validation and stage-preparation routines supply the accepted options and
settings. Execute the public entry point and its actual expansion callee on them. -/
private def publicGlobals (opts : Options) (names : List String) (bind : BindStage)
    (ss : List Stage) (settings : V) : Globals String :=
  { functionCall := fun name args => match name, args with
    | "_sweep_options", [.identity 0] => some (.pair (.list (names.map Value.string)) .tableRef)
    | "_plan_stages", [.identity 0, .identity 1] => some (.pair (stagesArg ss) settings)
    | "_expand_plan", vs => (call expandFn vs (planGlobals opts bind) (pools opts)).map Prod.fst
    | _, _ => none }

def publicPlan (opts : Options) (names : List String) (bind : BindStage)
    (ss : List Stage) (settings : V) :=
  let env := publicGlobals opts names bind ss settings
  (call publicFn [.identity 0, .identity 1] env).map Prod.fst

/-- The public planner supplies these exact constructor arguments. For successful
plans each validated axis and the stage sequence are nonempty and the settings match the stages. -/
theorem public_correct (opts : Options) (names : List String) (distinct : names.Nodup)
    (bind : BindStage) (ss : List Stage) (settings : V) :
    let rows := (cartesian (names.map fun k => List.range (opts k).length)).map (names.zip ·)
    publicPlan opts names bind ss settings = some (planValue
      (.tuple (rows.map (chain bind ss))) settings (.tuple (rows.map (report opts)))) := by
  let env := publicGlobals opts names bind ss settings
  let f := initial publicFn [.identity 0, .identity 1] env
  let ready := (((f.bind "names" (.list (names.map Value.string))).bind "options" .tableRef).bind
    "stages" (stagesArg ss)).bind "settings" settings
  have body : exec publicFn.body f = some ready := by rfl
  have ret : eval ready publicFn.result = expand opts names bind ss settings := by rfl
  change ((exec publicFn.body f >>= fun fr => eval fr publicFn.result >>= fun v =>
    some (v, fr)).map Prod.fst) = _
  rw [body]
  change ((eval ready publicFn.result >>= fun v => some (v, ready)).map Prod.fst) = _
  rw [ret, expand_correct opts names distinct bind ss settings]
  rfl

end MobsPySource.ExecutionPlan
