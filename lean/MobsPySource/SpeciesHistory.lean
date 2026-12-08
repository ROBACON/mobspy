import MobsPySource.ExactArithmetic
import MobsPySource.TraceTable

/-! A stage records final amounts for its own concrete species. For every other
species, the stored amount and its source stage survive the update together. -/
namespace MobsPySource.SpeciesHistory
open scoped MobsPySource.ExactArithmetic
open PythonFragment TraceTable

private abbrev V := Value String
abbrev History := String → Option (Value String)

private def amountFn := pythonFromFile% "../../mobspy/sbml/runner.py" "_last_reported_amount"
private def rememberFn := pythonFromFile% "../../mobspy/sbml/runner.py" "_remember_stage"

structure Stage where
  submitted : List (String × Rat)
  unique : (submitted.map Prod.fst).Nodup
  reported : MobsPy.StageMerge.Table
  volume : Rat
  index : Nat

private def saved (s : Stage) (key : String) (initial : Rat) : V :=
  let samples := (s.reported.lookup key).getD []
  let amount := samples.getLast?.elim initial (· * s.volume)
  .pair (.finiteFloat amount) (.integer s.index)

/-- What this stage contributes for a concrete species. An absent species
contributes no entry. A zero amount is an entry. -/
def entry (s : Stage) (key : String) := (s.submitted.lookup key).map (saved s key)

private def globals : Globals String where
  functionCall name args := if name = "_last_reported_amount" then
    (call amountFn args {arithmetic := .exact}).map Prod.fst else none

private theorem terminal (xs : List Rat) (initial volume : Rat) :
    globals.functionCall "_last_reported_amount" [numbers xs, .finiteFloat initial, .finiteFloat volume] =
      some (.finiteFloat (xs.getLast?.elim initial (· * volume))) := by
  cases xs <;> simp [globals, amountFn, call, PythonFragment.initial, exec, eval, Frame.bind,
    guard, numbers, scalar, List.getLast?_cons]

private def inputs (s : Stage) : List V :=
  [.tableRef, .table (s.submitted.map fun (k, v) => (k, .finiteFloat v)),
    encode s.reported, .finiteFloat s.volume, .integer s.index]

def record (h : History) (s : Stage) : Option History :=
  (call rememberFn (inputs s) globals h).map fun (_, f) => f.tableValues

private def body := match rememberFn.body with
  | .loopItems _ _ _ b => b
  | _ => Stmt.skip

private structure Bindings (s : Stage) (f : Frame String) : Prop where
  dest : f.locals "history" = some .tableRef
  reported : f.locals "reported" = some (encode s.reported)
  volume : f.locals "volume" = some (.finiteFloat s.volume)
  stage : f.locals "stage" = some (.integer s.index)
  unbound : f.locals "_last_reported_amount" = none
  env : f.globals = globals

private def bindRow (f : Frame String) (k : String) (x : Rat) :=
  (f.bind "key" (.string k)).bind "initial" (.finiteFloat x)

private def write (s : Stage) (f : Frame String) (k : String) (x : Rat) : Frame String :=
  {bindRow f k x with tableValues := fun q => if q = k then some (saved s k x) else f.tableValues q}

private theorem one (s : Stage) (f : Frame String) (ok : Bindings s f) (k : String) (x : Rat) :
    exec body (bindRow f k x) = some (write s f k x) := by
  have samples : ((rows s.reported).lookup k).getD (.list []) =
      numbers ((s.reported.lookup k).getD []) := by
    rw [lookup_rows]; cases s.reported.lookup k <;> rfl
  simp [body, rememberFn, exec, eval, bindRow, Frame.bind, ok.dest, ok.reported, ok.volume,
    ok.stage, ok.unbound, ok.env, encode, samples, terminal, write, saved]

private theorem walk (s : Stage) (xs : List (String × Rat)) (f : Frame String)
    (ok : Bindings s f) (distinct : (xs.map Prod.fst).Nodup) :
    ∃ last, xs.foldlM (fun st (k, x) => exec body (bindRow st k x)) f = some last ∧
      ∀ k, last.tableValues k = ((xs.lookup k).map (saved s k)).or (f.tableValues k) := by
  induction xs generalizing f with
  | nil => exact ⟨f, rfl, fun _ => rfl⟩
  | cons p xs ih =>
    obtain ⟨name, x⟩ := p
    obtain ⟨fresh, tail⟩ := List.nodup_cons.mp distinct
    let next := write s f name x
    have nextOk : Bindings s next := ⟨ok.dest, ok.reported, ok.volume, ok.stage, ok.unbound, ok.env⟩
    obtain ⟨last, ran, values⟩ := ih next nextOk tail
    refine ⟨last, ?_, ?_⟩
    · simpa only [List.foldlM_cons, one s f ok, Option.bind_eq_bind, Option.bind_some] using ran
    · intro k
      rw [values]
      by_cases eq : k = name
      · subst k
        have missing : xs.lookup name = none := by
          apply List.lookup_eq_none_iff.mpr
          intro p hp
          have mem : p.1 ∈ xs.map Prod.fst := List.mem_map.mpr ⟨p, hp, rfl⟩
          have ne : name ≠ p.1 := fun e => fresh (e ▸ mem)
          simp [ne]
        simp [missing, next, write]
      · simp [List.lookup_cons, show (k == name) = false by simpa using eq, eq, next, write]

private theorem record_correct (s : Stage) (h : History) :
    record h s = some (fun k => (entry s k).or (h k)) := by
  let f := initial rememberFn (inputs s) globals h
  have ok : Bindings s f := ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩
  obtain ⟨last, ran, values⟩ := walk s s.submitted f ok s.unique
  have loop : exec rememberFn.body f = some last := by
    change ((s.submitted.map fun p => (p.1, Value.finiteFloat p.2)).foldlM
      (fun st (k, v) => exec body ((st.bind "key" (.string k)).bind "initial" v)) f) = _
    simpa [List.foldlM_map, bindRow, Function.comp_def] using ran
  change ((exec rememberFn.body f >>= fun st => some (Value.noneValue, st)).map _) = _
  rw [loop]
  exact congrArg some (funext values)

/-- For every key and every finite sequence of stages, the extracted Python
updates leave exactly the most recent concrete entry, including its source
stage. If the species never occurs, its original history entry survives. -/
theorem last_active (stages : List Stage) (h : History) :
    stages.foldlM record h = some (fun k => (stages.reverse.findSome? (fun s => entry s k)).or (h k)) := by
  induction stages generalizing h with
  | nil => rfl
  | cons s rest ih =>
    simp only [List.foldlM_cons, record_correct, Option.bind_eq_bind, Option.bind_some, ih, List.reverse_cons,
      List.findSome?_append]
    congr 1
    funext k
    simp only [List.findSome?_cons, List.findSome?_nil]
    cases rest.reverse.findSome? (fun s => entry s k) <;> cases entry s k <;> rfl

/-- Immediately before a species returns, its history still contains the amount
and index from the last active stage, regardless of earlier history. -/
theorem recorded_before_return (prior gap : List Stage) (s : Stage) (h : History)
    (key : String) (initial last : Rat) (samples : List Rat)
    (active : s.submitted.lookup key = some initial)
    (reported : s.reported.lookup key = some samples) (terminal : samples.getLast? = some last)
    (absent : ∀ t ∈ gap, t.submitted.lookup key = none) :
    ∃ history, (prior ++ s :: gap).foldlM record h = some history ∧
      history key = some (.pair (.finiteFloat (last * s.volume)) (.integer s.index)) := by
  refine ⟨_, last_active _ _, ?_⟩
  have empty : gap.reverse.findSome? (fun t => entry t key) = none := by
    apply List.findSome?_eq_none_iff.mpr
    intro t ht
    simp [entry, absent t (List.mem_reverse.mp ht)]
  simp only [List.reverse_append, List.reverse_cons, List.findSome?_append, empty, Option.none_or]
  simp [entry, saved, active, reported, terminal]

end MobsPySource.SpeciesHistory
