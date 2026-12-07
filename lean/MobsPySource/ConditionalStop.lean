import MobsPySource.TraceTable
import PythonFragment.Comprehension

/-! The final sample of a conditional stage is its first positive event flag. -/
namespace MobsPySource.ConditionalStop
open PythonFragment MobsPy.StageMerge TraceTable
private abbrev V := Value String
private def implementation := pythonFromFile% "../../mobspy/sbml/runner.py" "_through_first_event"

def run (t : Table) (flag : String) := runValue implementation [encode t, .string flag]

/-- Retain the same prefix of every column, in its original order. -/
def takeRows (t : Table) (n : Nat) : Table := t.map fun (k, xs) => (k, xs.take n)

private def positive : Expr := .above (.var "flag") (.integer 0)
private def sliced : Expr := .tableItems "key" "values" (.var "data")
  (.sliceTo (.var "values") (.var "count"))

private theorem sliced_eq (t : Table) (n : Nat) (f : Frame String)
    (data : f.locals "data" = some (encode t)) (count : f.locals "count" = some (.integer n)) :
    eval f sliced = some (encode (takeRows t n)) := by
  simp only [sliced, eval, data, encode, Option.bind_eq_bind, Option.bind_some, rows, List.mapM_map]
  rw [mapM_values (value := fun p : String × List Rat => (p.1, numbers (p.2.take n)))]
  · simp [takeRows, List.map_map, Function.comp_def]
  · intro ⟨k, xs⟩ _
    simp [Frame.bind, count, numbers, show ¬ (n : Int) < 0 by omega]

private def scan (xs : List Rat) (n : Nat) (f : Frame String) :=
  runEnumerated "count" "flag" (fun row => eval row positive) (fun row => eval row sliced)
    (fun row => eval row .noneLit) (xs.map Value.finiteFloat) n f

private def result (t : Table) (start : Nat) : Option Nat → V
  | none => .noneValue
  | some i => encode (takeRows t (start + i))

private theorem scan_correct (t : Table) (xs : List Rat) (n : Nat) (f : Frame String)
    (data : f.locals "data" = some (encode t)) :
    scan xs n f = some (result t n (xs.findIdx? (fun x => 0 < x))) := by
  induction xs generalizing n f with
  | nil => rfl
  | cons x xs ih =>
    let row := (f.bind "count" (.integer n)).bind "flag" (.finiteFloat x)
    have readData : row.locals "data" = some (encode t) := data
    have test : eval row positive = some (.boolean (decide (0 < x))) := by
      simp [positive, eval, row, Frame.bind, scalar]
    change (do
      let .boolean matched ← eval row positive | none
      if matched then eval row sliced else scan xs (n + 1) row) = _
    rw [test]
    by_cases hit : 0 < x
    · simpa [List.findIdx?_cons, hit, result] using sliced_eq t n row readData rfl
    · have rest := ih (n + 1) row readData
      cases found : xs.findIdx? (fun x => 0 < x) <;>
        simpa [List.findIdx?_cons, hit, found, result, Nat.add_assoc, Nat.add_comm,
          Nat.add_left_comm] using rest

/-- For every finite table containing the named flag column, execution returns
Python None if no flag is positive. For a first positive flag at zero-based
index i, it returns the first i+1 samples of every column. Times may repeat. -/
theorem first_event (t : Table) (flag : String) (xs : List Rat) (present : t.lookup flag = some xs) :
    run t flag = some (match xs.findIdx? (fun x => 0 < x) with
      | none => .noneValue
      | some i => encode (takeRows t (i + 1))) := by
  let f := initial implementation [encode t, .string flag]
  have flags : eval f (.lookup (.var "data") (.var "flag_name")) = some (numbers xs) := by
    change (rows t).lookup flag = _
    rw [lookup_rows, present]; rfl
  have scanned := scan_correct t xs 1 f rfl
  have evaluated : eval f implementation.result = some (result t 1 (xs.findIdx? (fun x => 0 < x))) := by
    change eval f (.enumeratedReturn "count" "flag" (.lookup (.var "data") (.var "flag_name"))
      (.integer 1) positive sliced .noneLit) = _
    rw [eval, flags]
    simp only [numbers, Option.bind_eq_bind, Option.bind_some]
    exact scanned
  change ((eval f implementation.result >>= fun v => some (v, f)).map Prod.fst) = _
  rw [evaluated]
  cases xs.findIdx? (fun x => 0 < x) <;> simp [result, Nat.add_comm]

end MobsPySource.ConditionalStop
