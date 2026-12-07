import MobsPy.NegativeSamples
import PythonFragment.Extract
import PythonFragment.ForLoop

/-! The vectorized Python scan of COPASI's retained species samples. -/
namespace MobsPySource.NegativeSamples
open PythonFragment MobsPy.NegativeSamples

private def scan := pythonFromFile% "../../mobspy/sbml/runner.py" "_first_negative_sample"
private abbrev V := Value String
private def index (n : Nat) : V := .integer n
private def optionalIndex : Option Nat → V := fun i => (i.map index).getD .noneValue

private def maskExpr : Expr :=
  .lessThan (.columnPrefix (.var "values") (.var "first") (.var "column")) (.integer 0)
private def body : Stmt :=
  .seq (.assign "negative" maskExpr)
    (.branch (.method (.var "negative") "any")
      (.seq (.assign "first" (.truncateInt (.method (.var "negative") "argmax")))
        (.assign "first_column" (.var "column"))) .skip)

private structure Saved (f : Frame String) (m : Matrix) (pos : Position) : Prop where
  matrix : f.locals "values" = some (.numericMatrix m)
  row : f.locals "first" = some (index pos.1)
  column : f.locals "first_column" = some (optionalIndex pos.2)

private theorem step (f : Frame String) (m : Matrix) (best : Position) (saved : Saved f m best)
    (col : Nat) (valid : col < m.length) :
    ∃ next, exec body (f.bind "column" (index col)) = some next ∧
      Saved next m (checkColumn m[col] col best) := by
  let row := f.bind "column" (index col)
  let xs := m[col].take best.1
  let bits := xs.map fun x => decide (x < 0)
  let marked := row.bind "negative" (.boolVector bits)
  have readMask : eval row maskExpr = some (.boolVector bits) := by
    simp [row, maskExpr, eval, Frame.bind, saved.matrix, saved.row, index,
      listIndex_nat valid, List.getElem?_eq_getElem valid, scalar, xs, bits,
      show ¬ (best.1 : Int) < 0 by omega]
  have assigned : exec (.assign "negative" maskExpr) row = some marked := by
    simp [exec, readMask, marked]
  have checkAny : eval marked (.method (.var "negative") "any") = some (.boolean (bits.any id)) := rfl
  have anyEq : bits.any id = (xs.findIdx? (· < 0)).isSome := by
    simp [bits, List.findIdx?_isSome, List.any_map, Function.comp_def]
  cases hit : xs.findIdx? (· < 0) with
  | none =>
    have no : bits.any id = false := by simp [anyEq, hit]
    refine ⟨marked, ?_, ?_⟩
    · change (exec (.assign "negative" maskExpr) row >>= fun frame => exec (.branch _ _ _) frame) = _
      rw [assigned]
      simp only [Option.bind_eq_bind, Option.bind_some, exec, checkAny, no]
      rfl
    · unfold checkColumn
      change Saved marked m (match xs.findIdx? (· < 0) with | none => best | some j => (j, some col))
      rw [hit]
      exact ⟨saved.matrix, saved.row, saved.column⟩
  | some i =>
    have yes : bits.any id = true := by simp [anyEq, hit]
    have found := List.findIdx?_eq_some_iff_findIdx_eq.mp hit
    have nonempty : bits.isEmpty = false := by
      cases eq : bits with
      | nil => simp [eq] at yes
      | cons => rfl
    have whereAt : bits.findIdx id = i := by
      simpa [bits, List.findIdx_map, Function.comp_def] using found.2
    have pick : eval marked (.truncateInt (.method (.var "negative") "argmax")) =
        some (index i) := by
      change ((do
        guard (!bits.isEmpty)
        pure (.integer (if bits.any id then bits.findIdx id else 0) : V)) >>=
        integerConversion truncateInt) = _
      rw [nonempty, yes, whereAt]
      rfl
    let next := (marked.bind "first" (index i)).bind "first_column" (index col)
    refine ⟨next, ?_, ?_⟩
    · change (exec (.assign "negative" maskExpr) row >>= fun frame =>
        exec (.branch _ _ _) frame) = _
      rw [assigned]
      simp only [Option.bind_eq_bind, Option.bind_some, exec, checkAny, yes, pick]
      rfl
    · unfold checkColumn
      change Saved next m (match xs.findIdx? (· < 0) with | none => best | some j => (j, some col))
      rw [hit]
      exact ⟨saved.matrix, rfl, rfl⟩

/-- For every finite numeric table and every finite sequence of valid selected
column indices, Python returns a negative cell in the earliest affected retained
row, or returns (cutoff, None) when all retained selected values are nonnegative. -/
theorem first_negative_sample (m : Matrix) (cutoff : Nat) (cols : List Nat)
    (valid : ∀ c ∈ cols, c < m.length) :
    ∃ pos : Position, Correct m cutoff cols pos ∧
      runValue scan [.numericMatrix m, index cutoff, .list (cols.map index)] =
        some (.pair (index pos.1) (optionalIndex pos.2)) := by
  let args : List V := [.numericMatrix m, index cutoff, .list (cols.map index)]
  let f := ((initial scan args).bind "first" (index cutoff)).bind "first_column" .noneValue
  let inv := fun (st : Frame String) seen => ∃ pos, Saved st m pos ∧ Correct m cutoff seen pos
  have start : inv f [] := ⟨(cutoff, none), ⟨rfl, rfl, rfl⟩, initial_correct m cutoff⟩
  obtain ⟨last, ran, pos, saved, correct⟩ := exec_for_invariant (name := "column")
    (body := body) (iter := .var "columns") (xs := cols) (encode := index)
    (invariant := inv) (f := f) rfl start (by
      intro st seen h col hc
      obtain ⟨old, locals, ok⟩ := h
      obtain ⟨next, ran, updated⟩ := step st m old locals col (valid col hc)
      refine ⟨next, ran, _, updated, ?_⟩
      simpa [List.getElem?_eq_getElem (valid col hc)] using checkColumn_correct ok col)
  refine ⟨pos, correct, ?_⟩
  change ((exec (.loop "column" (.var "columns") body) f >>= fun st =>
    (eval st (.pair (.var "first") (.var "first_column")) >>= fun v => some (v, st))).map Prod.fst) = _
  rw [ran]
  simp [eval, saved.row, saved.column]

end MobsPySource.NegativeSamples
