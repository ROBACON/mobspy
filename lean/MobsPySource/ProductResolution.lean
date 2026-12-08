import MobsPySource.Combinations

/-! Distinguish an intentional sink (no product positions) from an unresolved
product (a position with no choices). Observe explicit exceptions as outcomes. -/
namespace MobsPySource.ProductResolution
open MobsPy PythonFragment Combinations

private def checked := pythonCheckedFromFile% "../../mobspy/compiler/expansion.py" "_product_combinations"

private def globals : Globals String where
  fromText := some
  toText := some
  functionCall name args := if name = "iterator_for_combinations" then exhaust args else none

private def product (name : String) : V := .table [("species", .string name)]
private def namesValue (xs : List String) : V := .list (xs.map product)
private def poolsValue (xs : List (List V)) : V := .list (xs.map Value.list)

/-- Product names model the displayed names of the source species. The successful
outcome observes the generator to exhaustion, without changing its order. -/
def run (names : List String) (pools : List (List V)) :=
  (call checked [namesValue names, poolsValue pools] globals).map Prod.fst

def rejected (message : String) : V := .pair (.string "mobspy.exceptions.ReactionError") (.string message)
def missing (name : String) := rejected ("No concrete choices for product " ++ name ++ ".")
def emitted (pools : List (List V)) : V := .pair .noneValue (.list ((assignments pools).map Value.list))

private def errorExpr := match checked.result with
  | .ite _ _ (.ite _ _ (.enumeratedReturn _ _ _ _ _ body _)) => body
  | _ => .noneLit
private def doneExpr := match checked.result with
  | .ite _ _ (.ite _ _ (.enumeratedReturn _ _ _ _ _ _ done)) => done
  | _ => .noneLit

private def scan (rest : List (String × List V)) (i : Nat) (f : Frame String) :=
  runEnumerated "index" "choices" (fun row => eval row (.logicalNot (.var "choices")))
    (fun row => eval row errorExpr) (fun row => eval row doneExpr)
    (rest.map fun r => Value.list r.2) i f

private def expected (rest : List (String × List V)) (success : V) :=
  ((rest.find? (fun row => row.2.isEmpty)).map (fun row => missing row.1)).getD success

private theorem scan_correct (rest : List (String × List V)) (prior : List String)
    (pools : List (List V)) (f : Frame String)
    (names : f.locals "products" = some (namesValue (prior ++ rest.map Prod.fst)))
    (choices : f.locals "pools" = some (poolsValue pools))
    (unbound : f.locals "iterator_for_combinations" = none) (env : f.globals = globals) :
    scan rest prior.length f = some (expected rest (emitted pools)) := by
  induction rest generalizing prior f with
  | nil =>
    simp [scan, runEnumerated, doneExpr, checked, eval, choices, unbound, env, globals,
      poolsValue, enumerates, expected, emitted]
  | cons p tail ih =>
    obtain ⟨name, xs⟩ := p
    let row := (f.bind "index" (.integer prior.length)).bind "choices" (.list xs)
    have test : eval row (.logicalNot (.var "choices")) = some (.boolean xs.isEmpty) := by cases xs <;> rfl
    change (do
      let matched ← eval row (.logicalNot (.var "choices")) >>= truthValue row
      if matched then eval row errorExpr else scan tail (prior.length + 1) row) = _
    rw [test]
    cases xs with
    | nil =>
      simp [row, errorExpr, checked, eval, Frame.bind, names, env, globals, namesValue, product,
        textOf, expected, missing, rejected, String.append_assoc]
    | cons x xs =>
      have step := ih (prior ++ [name]) row (by simpa [row, Frame.bind] using names) choices unbound env
      simpa [expected] using step

/-- For any finite ordered list of requested products and their resolved pools,
Python raises ReactionError naming the first empty position, or yields exactly
the Cartesian product. This includes duplicate choices with their multiplicity. -/
theorem resolution (rows : List (String × List V)) :
    run (rows.map Prod.fst) (rows.map Prod.snd) = some (expected rows (emitted (rows.map Prod.snd))) := by
  let f := initial checked [namesValue (rows.map Prod.fst), poolsValue (rows.map Prod.snd)] globals
  have scanned := scan_correct rows [] (rows.map Prod.snd) f rfl rfl rfl rfl
  have body : eval f checked.result = some (expected rows (emitted (rows.map Prod.snd))) := by
    let more := fun a b => Expr.above (.length (.var a)) (.length (.var b))
    have names : f.locals "products" = some (namesValue (rows.map Prod.fst)) := rfl
    have choices : f.locals "pools" = some (poolsValue (rows.map Prod.snd)) := rfl
    have left : eval f (more "products" "pools") = some (.boolean false) := by
      simp [more, eval, names, choices, namesValue, poolsValue, scalar]
    have right : eval f (more "pools" "products") = some (.boolean false) := by
      simp [more, eval, names, choices, namesValue, poolsValue, scalar]
    change eval f (.ite (more "products" "pools") _ (.ite (more "pools" "products") _ _)) = _
    rw [eval, left]
    change eval f (.ite (more "pools" "products") _ _) = _
    rw [eval, right]
    change eval f (.enumeratedReturn "index" "choices" (.var "pools") (.integer 0)
      (.logicalNot (.var "choices")) errorExpr doneExpr) = _
    simpa [eval, choices, poolsValue, List.map_map, scan, Function.comp_def] using scanned
  change ((eval f checked.result >>= fun v => some (v, f)).map Prod.fst) = _
  rw [body]; rfl

/-- A missing resolver slot reports the requested product at that position. -/
theorem too_few (names : List String) (pools : List (List V)) (short : pools.length < names.length) :
    run names pools = some (missing names[pools.length]) := by
  simp [run, call, checked, eval, exec, initial, Frame.bind, scalar, globals, guard,
    namesValue, poolsValue, product, Rat.intCast_natCast, Rat.natCast_lt_natCast, short, listIndex_nat short,
    missing, rejected, textOf, String.append_assoc]

theorem too_many (names : List String) (pools : List (List V)) (extra : names.length < pools.length) :
    run names pools = some (rejected "More product pools than requested products.") := by
  have enough : ¬ pools.length < names.length := by omega
  simp [run, call, checked, eval, exec, initial, Frame.bind, scalar, globals, guard,
    namesValue, poolsValue, Rat.intCast_natCast, Rat.natCast_lt_natCast, extra, enough, rejected]

theorem first_empty {rows : List (String × List V)} {name : String} {xs : List V}
    (first : rows.find? (fun row => row.2.isEmpty) = some (name, xs)) :
    run (rows.map Prod.fst) (rows.map Prod.snd) = some (missing name) := by
  simp [resolution, expected, first]

/-- Every valid selection is yielded, in product order and with its multiplicity.
In particular, the number of tuples is the product of the pool sizes. -/
theorem resolved (rows : List (String × List V)) (ok : ∀ r ∈ rows, r.2 ≠ []) :
    let pools := rows.map Prod.snd
    ∃ tuples : List (List V),
      run (rows.map Prod.fst) pools = some (.pair .noneValue (.list (tuples.map Value.list))) ∧
      (∀ tuple, tuple ∈ tuples ↔ Fits pools tuple) ∧ tuples.length = (pools.map List.length).prod ∧
      tuples = assignments pools := by
  have noEmpty : rows.find? (fun r => r.2.isEmpty) = none := by
    apply List.find?_eq_none.mpr
    intro r hr
    simpa using ok r hr
  refine ⟨assignments _, ?_, fun _ => mem_assignments, length_assignments _, rfl⟩
  simp [resolution, expected, noEmpty, emitted]

theorem sink : run [] [] = some (.pair .noneValue (.list [.list []])) := resolution []

end MobsPySource.ProductResolution
