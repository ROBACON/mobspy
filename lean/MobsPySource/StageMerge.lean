import MobsPySource.ExactArithmetic
import MobsPySource.TraceTable
import PythonFragment.Comprehension

/-! Source-linked correctness of the stage merge, including its boundary
decision, time offsets, dictionary keys, and species present in only one stage. -/
namespace MobsPySource.StageMerge
open scoped MobsPySource.ExactArithmetic
open PythonFragment MobsPy.StageMerge
open TraceTable (numbers rows lookup_rows)
export TraceTable (encode)
private abbrev V := Value String
private def columnFn := pythonFromFile% "../../mobspy/sbml/runner.py" "_merge_stage_column"
private def mergeFn := pythonFromFile% "../../mobspy/sbml/runner.py" "__add_simulations_data"
private def env : Globals String := {
  arithmetic := .exact, fromText := some,
  constants := fun name => if name = "END_FLAG_SPECIES_NAME" then some (.string flagName) else none,
  functionCall := fun name args =>
    if name = "_merge_stage_column" then (call columnFn args ({arithmetic := .exact} : Globals String)).map Prod.fst else none }

variable (ratio : Rat)

def mergeValues (previous incoming : V) := (call mergeFn [previous, incoming, .finiteFloat ratio] env).map Prod.fst

def run (a b : Table) := mergeValues ratio (encode a) (encode b)

private def padded (xs : List Rat) (n : Nat) (fill : Rat) :=
  if xs.isEmpty then List.replicate n fill else xs

private theorem column_call (xs ys : List Rat) (n kept : Nat) :
    env.functionCall "_merge_stage_column" [numbers xs, numbers ys, .integer n, .integer kept, .finiteFloat ratio] =
    some (numbers (padded xs n 0 ++
      (if ys.isEmpty then List.replicate kept (lastOrZero xs * ratio) else ys))) := by
  cases xs <;> cases ys <;>
    simp [env, call, columnFn, exec, initial, eval, Frame.bind, numbers, padded, lastOrZero,
      guard, scalar, List.getLast?_cons]

private theorem column_padded (t : Table) (h : aligned t) (k : String) (fill : Rat) :
    padded ((t.lookup k).getD []) (times t).length fill = column t k fill := by
  cases hx : t.lookup k with
  | none => simp [column, padded, hx]
  | some xs =>
    have len := h k xs hx
    cases xs with
    | nil => simp_all [column, padded]
    | cons => simp [column, padded, hx]

private theorem last_padded (xs : List Rat) (n : Nat) :
    lastOrZero (padded xs n 0) = lastOrZero xs := by
  cases xs with
  | nil => cases n <;> simp [padded, lastOrZero, List.getLast?_replicate]
  | cons => simp [padded]

private def startTest : Expr :=
  match mergeFn.body with
  | .seq _ (.seq _ (.seq (.assign _ value) _)) => value
  | _ => .noneLit

private theorem start_eval (f : Frame String) (p t : List Rat)
    (hp : f.locals "previous_time" = some (numbers p)) (ht : f.locals "stage_time" = some (numbers t)) :
    eval f startTest = some (.integer (skip p t)) := by
  cases p <;> cases t <;> simp [startTest, mergeFn, eval, hp, ht, numbers, skip, scalar]
  split <;> simp_all

private theorem offset_eval (f : Frame String) (xs : List Rat)
    (h : f.locals "previous_time" = some (numbers xs)) (exactMath : f.globals.arithmetic = .exact) :
    eval f (.ite (.var "previous_time") (.last (.var "previous_time")) (.floatRatio 0 1)) =
      some (.finiteFloat (lastOrZero xs)) := by
  cases xs <;> simp [eval, h, exactMath, numbers, lastOrZero, List.getLast?_cons]

private theorem times_eval (f : Frame String) (p ts : List Rat) (offset : Rat)
    (hp : f.locals "previous_time" = some (numbers p))
    (ht : f.locals "kept_time" = some (numbers ts)) (ho : f.locals "offset" = some (.finiteFloat offset))
    (exactMath : f.globals.arithmetic = .exact) :
    eval f (.add (.var "previous_time") (.flatFor "t" (.var "kept_time")
      (.singleton (.add (.var "t") (.var "offset"))))) =
      some (numbers (p ++ ts.map (· + offset))) := by
  have hh := eval_flatFor (f := f) (name := "t") (it := .var "kept_time")
    (body := .singleton (.add (.var "t") (.var "offset"))) (xs := ts) (encode := Value.finiteFloat)
    (out := fun t => [.finiteFloat (t + offset)]) (by simp [eval, ht, numbers, iterValues])
    (by intro x _; simp [eval, Frame.bind, ho, exactMath, scalar])
  rw [eval, hh]
  simp only [eval, hp, numbers, Option.bind_some, Option.bind_eq_bind]
  simp [List.map_append, List.map_map, Function.comp_def]
  exact List.map_eq_flatMap.symm

private abbrev cut (a b : Table) := skip (times a) (times b)
private abbrev kept (a b : Table) := (times b).drop (cut a b)
private def clock (a b : Table) := times a ++ (kept a b).map (· + lastOrZero (times a))

private theorem get_default (t : Table) (k : String) :
    ((rows t).lookup k).getD (numbers []) = numbers ((t.lookup k).getD []) := by
  rw [lookup_rows]; cases t.lookup k <;> rfl

private def loaded (a b : Table) :=
  ((initial mergeFn [encode a, encode b, .finiteFloat ratio] env).bind "previous_time" (numbers (times a))).bind
    "stage_time" (numbers (times b))

private def ready (a b : Table) :=
  ((((loaded ratio a b).bind "start" (.integer (cut a b))).bind "offset" (.finiteFloat (lastOrZero (times a)))).bind
    "kept_time" (numbers (kept a b))).bind "times" (numbers (clock a b))

private theorem prepare (a b : Table) (timeEntry : b.lookup "Time" = some (times b)) :
    exec mergeFn.body (initial mergeFn [encode a, encode b, .finiteFloat ratio] env) = some (ready ratio a b) := by
  let f := initial mergeFn [encode a, encode b, .finiteFloat ratio] env
  let p := f.bind "previous_time" (numbers (times a))
  have readOld : eval f (.dictGet (.var "added_data") (.stringLit "Time") .emptyList) =
      some (numbers (times a)) := congrArg some (get_default a "Time")
  have readNew : eval p (.lookup (.var "reformatted_data") (.stringLit "Time")) =
      some (numbers (times b)) := by
    change (rows b).lookup "Time" = _
    rw [lookup_rows, timeEntry]; rfl
  let f₂ := p.bind "stage_time" (numbers (times b))
  let f₃ := f₂.bind "start" (.integer (cut a b))
  let f₄ := f₃.bind "offset" (.finiteFloat (lastOrZero (times a)))
  let f₅ := f₄.bind "kept_time" (numbers (kept a b))
  have start := start_eval f₂ (times a) (times b) (by rfl) (by rfl)
  have offset := offset_eval f₃ (times a) (by rfl) (by rfl)
  have tail : eval f₄ (.sliceFrom (.var "stage_time") (.var "start")) = some (numbers (kept a b)) := by
    have nonneg : ¬ (cut a b : Int) < 0 := by omega
    simp [eval, f₄, f₃, f₂, Frame.bind, numbers, kept, nonneg]
  have tm := times_eval f₅ (times a) (kept a b) (lastOrZero (times a)) (by rfl) (by rfl) (by rfl) (by rfl)
  change exec mergeFn.body f = _
  dsimp only [startTest, mergeFn, f₂, p] at start
  dsimp only [f₃, f₂, p] at offset
  dsimp only [f₄, f₃, f₂, p] at tail
  dsimp only [f₅, f₄, f₃, f₂, p] at tm
  simp only [mergeFn, exec, readOld, Option.bind_eq_bind, Option.bind_some, Option.pure_def]
  rw [readNew]; simp only [Option.bind_some]
  rw [start]; simp only [Option.bind_some]
  rw [offset]; simp only [Option.bind_some]
  rw [tail]; simp only [Option.bind_some]
  rw [tm]
  rfl

private theorem species_result (a b : Table) (ha : aligned a) (hb : aligned b) (k : String)
    (hk : k ≠ "Time") :
    env.functionCall "_merge_stage_column" [numbers ((a.lookup k).getD []), numbers (((b.lookup k).getD []).drop (cut a b)),
      .integer (times a).length, .integer (kept a b).length, .finiteFloat (carryScale k ratio)] =
      some (numbers (joined ratio a b k)) := by
  rw [column_call]
  have hlast := last_padded ((a.lookup k).getD []) (times a).length
  rw [column_padded a ha] at hlast
  simp only [joined, before, after, ite_eq_right hk, column_padded a ha, hlast]
  cases hx : b.lookup k with
  | none => simp [column, hx, kept]
  | some xs =>
    cases xs with
    | nil =>
      have len : (times b).length = 0 := (hb k [] hx).symm
      simp [column, hx, kept, len]
    | cons x xs =>
      simp only [column, hx, Option.getD_some]
      split
      · rename_i empty
        have len := hb k (x :: xs) hx
        have noRows : (kept a b).length = 0 := by
          have short := List.isEmpty_iff_length_eq_zero.mp empty
          simpa [kept, List.length_drop, len] using short
        have dropped := List.isEmpty_iff.mp empty
        simp [noRows, dropped, cut] at *
      · rfl

private def cell : Expr := match mergeFn.result with
  | .tableFor _ _ _ body => body
  | _ => .emptyList

private theorem cell_correct (a b : Table) (ha : aligned a) (hb : aligned b) (k : String) :
    eval ((ready ratio a b).bind "key" (.string k)) cell = some (numbers (joined ratio a b k)) := by
  by_cases hk : k = "Time"
  · subst k
    change some (numbers (clock a b)) = _
    simp [clock, joined, before, after, kept]
  · have getA : ((rows a).lookup k).getD (.list []) = numbers ((a.lookup k).getD []) := get_default a k
    have getB : ((rows b).lookup k).getD (.list []) = numbers ((b.lookup k).getD []) := get_default b k
    have nonneg : ¬ (cut a b : Int) < 0 := by omega
    by_cases flag : k = flagName
    · subst k
      simpa [cell, mergeFn, eval, ready, loaded, initial, Frame.bind, encode, env, numbers,
        carryScale, hk, getA, getB, nonneg, List.map_drop, show mkRat 1 1 = 1 by decide] using species_result ratio a b ha hb flagName hk
    · simpa [cell, mergeFn, eval, ready, loaded, initial, Frame.bind, encode, env, numbers,
        carryScale, flag, hk, getA, getB, nonneg, List.map_drop] using species_result ratio a b ha hb k hk

/-- Domain and column values of the dictionary returned by the extracted Python
function. Inputs have finite numeric columns in common time units. The initial
accumulator may be empty; the incoming backend table has a Time column. -/
theorem merge_correct (a b : Table) (ha : aligned a) (hb : aligned b)
    (timeEntry : b.lookup "Time" = some (times b)) :
    run ratio a b = some (encode ((outputKeys a b).map fun k => (k, joined ratio a b k))) := by
  have h := prepare ratio a b timeEntry
  change (call mergeFn [encode a, encode b, .finiteFloat ratio] env).map Prod.fst = _
  unfold call
  rw [show (guard ([encode a, encode b, .finiteFloat ratio].length = mergeFn.params.length) : Option Unit) = some () from rfl]
  simp only [show scalarInputs env.arithmetic [encode a, encode b, .finiteFloat ratio] = some _ from rfl,
    Option.bind_eq_bind, Option.bind_some, h]
  have each := cell_correct ratio a b ha hb
  have vals : eval (ready ratio a b) mergeFn.result = some (encode ((outputKeys a b).map fun k => (k, joined ratio a b k))) := by
    have dom (t : Table) : (rows t).map Prod.fst = keys t := by simp [rows, keys, List.map_map]
    change (do
      let vals ← ((rows a).map Prod.fst ++ ((rows b).map Prod.fst).filter
        (fun k => !((rows a).map Prod.fst).contains k)).mapM fun k => do
        return (k, ← eval ((ready ratio a b).bind "key" (.string k)) cell)
      return Value.table vals) = _
    simp only [dom]
    rw [mapM_values (value := fun k => (k, numbers (joined ratio a b k))) (by intro k _; simp [each])]
    simp [encode, rows, List.map_map, Function.comp_def, outputKeys]
  rw [vals]
  rfl

/-- Look up a column of the actual returned Python dictionary. -/
def returnedColumn (a b : Table) (k : String) : Option (Value String) := do
  let .table result ← run ratio a b | none
  result.lookup k

theorem lookup_output (ks : List String) (k : String) (h : k ∈ ks) (col : String → List Rat) :
    (ks.map (fun x => (x, col x))).lookup k = some (col k) := by
  induction ks with
  | nil => simp at h
  | cons x xs ih =>
    by_cases he : k = x
    · subst k; simp
    · have ne : (k == x) = false := by simpa using he
      simp only [List.map_cons, List.lookup_cons, ne]
      exact ih (by simpa [he] using h)

/-- Every returned column obeys the same row count and index mapping. This
also identifies the timestamp and padded species value at each valid index. -/
theorem rows_correct (a b : Table) (ha : aligned a) (hb : aligned b)
    (timeEntry : b.lookup "Time" = some (times b)) (k : String) (present : k ∈ outputKeys a b) :
    ∃ xs : List Rat, returnedColumn ratio a b k = some (.list (xs.map .finiteFloat)) ∧
      xs.length = (times a).length + ((times b).length - skip (times a) (times b)) ∧
      (∀ i < (times a).length, xs[i]? = (before a k)[i]?) ∧
      (∀ j, xs[(times a).length + j]? = (after ratio a b k)[skip (times a) (times b) + j]?) := by
  refine ⟨joined ratio a b k, ?_, joined_length ratio a b ha hb k, previous_row ratio a b ha k, stage_row ratio a b ha k⟩
  simp [returnedColumn, merge_correct ratio a b ha hb timeEntry, encode, lookup_rows,
    lookup_output _ k present, numbers]

end MobsPySource.StageMerge
