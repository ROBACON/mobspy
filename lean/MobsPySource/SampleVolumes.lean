import MobsPySource.ExactArithmetic
import MobsPySource.StageMerge

/-! Source-linked per-sample volume assignment and conversion to native amounts. -/
namespace MobsPySource.SampleVolumes
open scoped MobsPySource.ExactArithmetic
open PythonFragment MobsPy.StageMerge

private abbrev V := Value String
open TraceTable (numbers)
private def appendFn := pythonFromFile% "../../mobspy/sbml/runner.py" "_merge_sample_volumes"
private def amountsFn := pythonFromFile% "../../mobspy/results/process_data.py" "_sample_amounts"

def appendValues (old mergedTime : V) (volume : Rat) :=
  runValue appendFn [old, mergedTime, .finiteFloat volume]

def appendVolumes (old : List Rat) := appendValues (numbers old)

def amounts (xs vs : V) :=
  (call amountsFn [xs, vs] ({arithmetic := .exact} : Globals String)).map Prod.fst

theorem append_correct (old ts : List Rat) (v : Rat) :
    appendVolumes old (numbers ts) v =
      some (numbers (old ++ List.replicate (ts.length - old.length) v)) := by
  simp [appendVolumes, appendValues, appendFn, runValue, call, exec, initial, eval, Frame.bind,
    guard, numbers]

theorem amounts_correct (xs vs : List Rat) (h : xs.length = vs.length) :
    amounts (numbers xs) (numbers vs) = some (numbers (List.zipWith (· * ·) xs vs)) := by
  simp [amounts, amountsFn, call, exec, initial, Frame.bind, eval, guard, h, numbers,
    List.zip_map, List.mapM_map, scalar]
  rw [mapM_values (value := fun p : Rat × Rat => Value.finiteFloat (p.1 * p.2)) (by simp)]
  simp [List.map_zip_eq_zipWith, Function.comp_def]
  rfl

/-- Run the timestamp and species parts of the Python merge, then execute the
volume assignment and the strict pairwise conversion on their returned values. -/
def reported (ratio : Rat) (a b : Table) (k : String) (old : List Rat) (v : Rat) := do
  let ts ← StageMerge.returnedColumn ratio a b "Time"
  if k = "Time" then return ts
  let cs ← StageMerge.returnedColumn ratio a b k
  amounts cs (← appendVolumes old ts v)

/-- Old rows keep their own volumes. Every retained incoming row uses the
current stage's volume, even if its timestamp equals another row's timestamp.
Concentrations and volumes are in common units. Products use exact arithmetic. -/
theorem reported_rows (ratio : Rat) (a b : Table) (ha : aligned a) (hb : aligned b)
    (timeEntry : b.lookup "Time" = some (times b))
    (clockPresent : "Time" ∈ outputKeys a b) (k : String) (species : k ≠ "Time")
    (present : k ∈ outputKeys a b) (old : List Rat) (oldSize : old.length = (times a).length)
    (v : Rat) :
    ∃ ys : List Rat, reported ratio a b k old v = some (numbers ys) ∧
      (∀ (i : Nat) (c w : Rat), (before a k)[i]? = some c → old[i]? = some w → ys[i]? = some (c * w)) ∧
      (∀ (j : Nat) (c : Rat), (after ratio a b k)[skip (times a) (times b) + j]? = some c →
        ys[(times a).length + j]? = some (c * v)) := by
  obtain ⟨ts, ht, tlen, _, _⟩ := StageMerge.rows_correct ratio a b ha hb timeEntry "Time" clockPresent
  obtain ⟨cs, hc, columnLength, prev, next⟩ := StageMerge.rows_correct ratio a b ha hb timeEntry k present
  let kept := (times b).length - skip (times a) (times b)
  let vs := old ++ List.replicate kept v
  have vlen : cs.length = vs.length := by simp [vs, kept, oldSize, columnLength]
  refine ⟨List.zipWith (· * ·) cs vs, ?_, ?_, ?_⟩
  · simp only [reported, ht, hc, Option.bind_eq_bind, Option.bind_some, ite_eq_right species]
    change (appendVolumes old (numbers ts) v >>= fun volumes => amounts (numbers cs) volumes) = _
    rw [append_correct, tlen, oldSize, Nat.add_sub_cancel_left]
    exact amounts_correct cs vs vlen
  · intro i c w hbefore hw
    have hi : i < old.length := (List.getElem?_eq_some_iff.mp hw).choose
    have hv : vs[i]? = some w := by simpa [vs, List.getElem?_append_left hi] using hw
    exact List.getElem?_zipWith_eq_some.mpr ⟨c, w, (prev i (oldSize ▸ hi)).trans hbefore, hv, rfl⟩
  · intro j c hj
    have hjlen := (List.getElem?_eq_some_iff.mp hj).choose
    rw [after_length ratio a b hb] at hjlen
    have hj' : j < kept := by dsimp [kept]; omega
    have hv : vs[(times a).length + j]? = some v := by
      rw [← oldSize]
      simp [vs, hj']
    exact List.getElem?_zipWith_eq_some.mpr ⟨c, v, (next j).trans hj, hv, rfl⟩

end MobsPySource.SampleVolumes
