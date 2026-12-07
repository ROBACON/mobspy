import PythonFragment.Comprehension
import PythonFragment.Extract

/-! Initial amounts in parameter sweeps. For a fixed stage, Pint supplies one
conversion from each declared quantity to a finite native amount. Both the
literal compiler and the sweep use the extracted helpers below. -/
namespace MobsPySource.InitialSweeps
open PythonFragment
abbrev V := Value String
abbrev SpeciesTable := String → Option V

private def convertFn := pythonFromFile% "../../mobspy/units/parameters.py" "_native_amounts"
private def seedFn := pythonFromFile% "../../mobspy/units/parameters.py" "_initial_amounts"
private def assignFn := pythonFromFile% "../../mobspy/units/parameters.py" "assign_initial_amounts"

/-- An integer stays exact even if it exceeds the exact-integer range of a float.
A finite float is represented by its exact rational value. -/
inductive Native where
  | integer (i : Int)
  | floating (x : Rat)

def Native.value : Native → V
  | .integer i => .integer i
  | .floating x => .finiteFloat x

def Native.truncated : Native → V
  | .integer i => .integer i
  | .floating x => .integer (truncateInt x)

def Native.seed (mode : String) (molar : Bool) (x : Native) :=
  if mode = "deterministic" ∨ molar then x.value else x.truncated

/-- Abstract quantity names identify the declared values. Check that the Python
call passes the same volume, dimension and context to the converter each time. -/
private def imports (convert : String → Native) : Globals String where
  fromText := some
  functionCall name args := match name,args with
    | "mobspy.units.handler.convert_counts", [.string x,.identity 0,.identity 1,.identity 2] =>
      some (convert x).value
    | _,_ => none

private def convertOptions (xs : List String) (convert : String → Native) :=
  (call convertFn [.list (xs.map Value.string), .identity 0, .identity 1, .identity 2]
    (imports convert)).map Prod.fst

private theorem converted (xs : List String) (convert : String → Native) :
    convertOptions xs convert = some (.list (xs.map fun x => (convert x).value)) := by
  let f := initial convertFn [.list (xs.map Value.string), .identity 0, .identity 1, .identity 2] (imports convert)
  let body := match convertFn.result with | .flatFor _ _ (.singleton b) => b | _ => .noneLit
  have h := eval_map_comprehension (f := f) (it := .var "options") (name := "option")
    (body := body) (xs := xs) (encode := Value.string) (out := fun x => (convert x).value)
    (by rfl) (by intro x _; rfl)
  change ((eval f (.flatFor "option" (.var "options") (.singleton body)) >>= fun v => some (v,f)).map _) = _
  rw [h]; rfl

private def prepare (xs : List String) (convert : String → Native) (mode : String) (molar : Bool) := do
  let native ← convertOptions xs convert
  (call seedFn [native, .string mode, .boolean molar] (imports convert)).map Prod.fst

private theorem prepared (xs : List String) (convert : String → Native) (mode : String) (molar : Bool) :
    prepare xs convert mode molar = some (.list (xs.map fun x => (convert x).seed mode molar)) := by
  let native := xs.map fun x => (convert x).value
  let f := initial seedFn [.list native, .string mode, .boolean molar] (imports convert)
  have cut := eval_map_comprehension (f := f) (it := .var "native") (name := "value")
    (body := .truncateInt (.var "value")) (xs := xs) (encode := fun x => (convert x).value)
    (out := fun x => (convert x).truncated) (by rfl) (by
      intro x _; cases h : convert x <;> rfl)
  unfold prepare
  rw [converted]
  cases molar <;> by_cases hm : mode = "deterministic" <;>
    simp [seedFn, call, initial, exec, eval, Frame.bind, imports, guard, hm, Native.seed,
      f, native, iterValues, integerConversion] at cut ⊢ <;> rw [cut] <;> rfl

private def applyOptions (old : SpeciesTable) (targets : List String) (amounts : V) (index : Nat) :=
  (call assignFn [.tableRef, .list (targets.map Value.string), amounts, .integer index] {} old).map
    fun (_, frame) => frame.tableValues

private def loopBody := match assignFn.body with | .seq _ (.loop _ _ b) => b | _ => Stmt.skip

private theorem walk (xs : List String) (f : Frame String) (v : V)
    (dest : f.locals "species" = some .tableRef) (value : f.locals "amount" = some v) :
    ∃ last, (xs.map Value.string).foldlM (fun st x => exec loopBody (st.bind "target" x)) f = some last ∧
      ∀ key, last.tableValues key = if key ∈ xs then some v else f.tableValues key := by
  induction xs generalizing f with
  | nil => exact ⟨f,rfl,by simp⟩
  | cons x xs ih =>
    let next : Frame String := {f.bind "target" (.string x) with
      tableValues := fun k => if k = x then some v else f.tableValues k}
    have one : exec loopBody (f.bind "target" (.string x)) = some next := by
      simp [loopBody, assignFn, exec, eval, Frame.bind, dest, value, next]
    obtain ⟨last, tail, values⟩ := ih next dest value
    refine ⟨last, by simpa [one] using tail, ?_⟩
    intro k; rw [values]
    by_cases mem : k ∈ xs <;> by_cases eq : k = x <;> simp [mem, eq, next]

def bind (old : SpeciesTable) (targets xs : List String) (i : Nat)
    (convert : String → Native) (mode : String) (molar : Bool) := do
  let amounts ← prepare xs convert mode molar
  applyOptions old targets amounts i

theorem selected_amount (old : SpeciesTable) (targets xs : List String) (i : Fin xs.length)
    (convert : String → Native) (mode : String) (molar : Bool) :
    bind old targets xs i convert mode molar = some (fun s =>
      if s ∈ targets then some ((convert xs[i]).seed mode molar) else old s) := by
  let vals := xs.map fun x => (convert x).seed mode molar
  let f := initial assignFn [.tableRef, .list (targets.map Value.string), .list vals, .integer i.val] {} old
  let v := (convert xs[i]).seed mode molar
  have get : eval f (.lookup (.var "amounts") (.var "index")) = some v := by
    simp [eval, f, initial, assignFn, Frame.bind, vals, i.isLt, v]
  obtain ⟨last,run,values⟩ := walk targets (f.bind "amount" v) v rfl rfl
  unfold bind
  rw [prepared]
  let first := Stmt.assign "amount" (.lookup (.var "amounts") (.var "index"))
  let loop := Stmt.loop "target" (.var "targets") loopBody
  have firstRun : exec first f = some (f.bind "amount" v) := by
    simp [first, exec, get]
  have loopRun : exec loop (f.bind "amount" v) = some last := run
  have entire : exec assignFn.body f = some last := by
    change (exec first f >>= exec loop) = _
    rw [firstRun]; exact loopRun
  change ((exec assignFn.body f >>= fun st => some (Value.noneValue,st)).map _) = _
  rw [entire]
  exact congrArg some (funext values)

/-- For every selected option and every target identifier, the sweep writes
exactly the table obtained by compiling the selected quantity as a literal. -/
theorem literal_equivalence (old : SpeciesTable) (targets xs : List String) (i : Fin xs.length)
    (convert : String → Native) (mode : String) (molar : Bool) :
    bind old targets xs i convert mode molar = bind old targets [xs[i]] 0 convert mode molar := by
  rw [selected_amount]
  exact (selected_amount old targets [xs[i]] ⟨0, by simp⟩ convert mode molar).symm

structure Selection where
  targets : List String
  options : List String
  index : Fin options.length

/-- Substituting every selected parameter preserves the entire species table,
including species with overlapping assignments, in assignment order. -/
theorem all_selections (old : SpeciesTable) (groups : List Selection)
    (convert : String → Native) (mode : String) (molar : Bool) :
    groups.foldlM (fun st g => bind st g.targets g.options g.index convert mode molar) old =
    groups.foldlM (fun st g => bind st g.targets [g.options[g.index]] 0 convert mode molar) old := by
  congr 1
  funext st g
  exact literal_equivalence st g.targets g.options g.index convert mode molar

end MobsPySource.InitialSweeps
