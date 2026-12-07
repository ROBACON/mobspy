import PythonFragment.Extract
import PythonFragment.Semantics

/-! A wildcard parameter may supply many initial amounts. A later assignment
replaces its binding at exactly the selected identifiers, including when the
new value is a literal. The bulk update below is extracted from the compiler. -/
namespace MobsPySource.InitialBindings
open PythonFragment
abbrev V := Value String
abbrev Bindings := String → Option V

private def fn := pythonFromFile% "../../mobspy/compiler/compiler.py" "_bind_initial_parameter"
private def body := match fn.body with | .loop _ _ b => b | _ => Stmt.skip
private def encode (name : Option String) : V := name.elim .noneValue Value.string

structure Assignment where
  targets : List String
  parameter : Option String

def applyAssignment (old : Bindings) (a : Assignment) : Option Bindings :=
  (call fn [.tableRef, .list (a.targets.map Value.string), encode a.parameter] {} old).map
    fun (_, frame) => frame.tableValues

private theorem walk (xs : List String) (f : Frame String) (v : V)
    (dest : f.locals "bindings" = some .tableRef) (value : f.locals "parameter" = some v) :
    ∃ last, (xs.map Value.string).foldlM (fun st x => exec body (st.bind "target" x)) f = some last ∧
      ∀ key, last.tableValues key = if key ∈ xs then some v else f.tableValues key := by
  induction xs generalizing f with
  | nil => exact ⟨f,rfl,by simp⟩
  | cons x xs ih =>
    let next : Frame String := {f.bind "target" (.string x) with
      tableValues := fun k => if k = x then some v else f.tableValues k}
    have one : exec body (f.bind "target" (.string x)) = some next := by
      simp [body, fn, exec, eval, Frame.bind, dest, value, next]
    obtain ⟨last, tail, values⟩ := ih next dest value
    refine ⟨last, by simpa [one] using tail, ?_⟩
    intro k
    rw [values]
    by_cases mem : k ∈ xs <;> by_cases eq : k = x <;> simp [mem, eq, next]

theorem applies (old : Bindings) (a : Assignment) :
    applyAssignment old a = some (fun k => if k ∈ a.targets then some (encode a.parameter) else old k) := by
  let f := initial fn [.tableRef, .list (a.targets.map Value.string), encode a.parameter] {} old
  obtain ⟨last, run, values⟩ := walk a.targets f (encode a.parameter) rfl rfl
  change (((a.targets.map Value.string).foldlM (fun st x => exec body (st.bind "target" x)) f
    >>= fun st => some (Value.noneValue, st)).map _) = _
  rw [run]
  exact congrArg some (funext values)

private def latest (groups : List Assignment) (key : String) : Option V :=
  (groups.reverse.find? fun a => key ∈ a.targets).map fun a => encode a.parameter

/-- Process the wildcard groups before the specific groups. The last matching
specific assignment overrides every wildcard binding, even for a literal zero. -/
theorem winning_binding (wild specific : List Assignment) (old : Bindings) :
    (wild ++ specific).foldlM applyAssignment old = some (fun k =>
      (latest specific k).or ((latest wild k).or (old k))) := by
  have all (groups : List Assignment) (start : Bindings) :
      groups.foldlM applyAssignment start = some (fun k => (latest groups k).or (start k)) := by
    induction groups generalizing start with
    | nil => rfl
    | cons a rest ih =>
      rw [List.foldlM_cons, applies, Option.bind_eq_bind, Option.bind_some, ih]
      congr 1; funext k
      simp only [latest, List.reverse_cons, List.find?_append]
      cases rest.reverse.find? (fun a => decide (k ∈ a.targets)) <;>
        by_cases h : k ∈ a.targets <;> simp [h]
  rw [List.foldlM_append, all, Option.bind_eq_bind, Option.bind_some, all]

end MobsPySource.InitialBindings
