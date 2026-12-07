import MobsPy.AntimonyReaction
import PythonFragment.Comprehension
import PythonFragment.Extract

/-! Run both Python renderers. The equation renderer's only global call
executes the extracted side renderer with the arguments supplied by Python. -/
namespace MobsPySource.AntimonyReactions
open PythonFragment MobsPy.AntimonyReaction

private def sideFn := pythonFromFile% "../../mobspy/model_generation.py" "_antimony_side"
private def equationFn := pythonFromFile% "../../mobspy/model_generation.py" "_antimony_equation"

private def strings : Globals String where
  fromText := some
  toText := some

private def entry (r : Term) : Value String := .pair (.integer r.1) (.string r.2)
private def entries (xs : Side) : Value String := .list (xs.map entry)
private def runSide (args : List (Value String)) := (call sideFn args strings).map Prod.fst

private theorem side_correct (xs : Side) : runSide [entries xs] = some (.string (sideText xs)) := by
  let f := initial sideFn [entries xs] strings
  let item := match sideFn.result with
    | .joinStrings _ (.mapPairs _ _ _ e) => e
    | _ => .noneLit
  let pairs := Expr.mapPairs "coefficient" "species" (.var "terms") item
  have mapped : eval f pairs = some (.list (xs.map (Value.string ∘ termText))) := by
    have readTerms : eval f (.var "terms") = some (entries xs) := rfl
    unfold pairs
    rw [eval, readTerms]
    simp only [entries, Option.bind_eq_bind, Option.bind_some, List.mapM_map]
    rw [mapM_values (value := Value.string ∘ termText)]
    · rfl
    · intro r _
      simp [entry, item, sideFn, eval, f, initial, Frame.bind,
        strings, textOf, termText, List.mapM_cons, String.append_assoc]
      rfl
  have joined : (xs.map (Value.string ∘ termText)).mapM (textOf f) = some (xs.map termText) := by
    rw [List.mapM_map]
    exact mapM_values (fun _ _ => rfl)
  have result : eval f sideFn.result = some (.string (sideText xs)) := by
    change eval f (.joinStrings " + " pairs) = _
    rw [eval, mapped]
    simp only [Option.bind_eq_bind, Option.bind_some, joined]
    rfl
  change ((eval f sideFn.result >>= fun v => some (v, f)).map Prod.fst) = _
  rw [result]
  rfl

private def globals : Globals String := { strings with
  functionCall := fun name args => if name = "_antimony_side" then runSide args else none }

private def reaction (left right : Side) : Value String := .object "ReactionData" fun
  | "reactants" => some (entries left)
  | "products" => some (entries right)
  | _ => none

def render (left right : Side) : Option String := do
  let (.string s, _) ← call equationFn [reaction left right] globals | none
  return s

theorem render_correct (xs ys : Side) : render xs ys = some (equation xs ys) := by
  let f := initial equationFn [reaction xs ys] globals
  let left := f.bind "reactants" (.string (sideText xs))
  let ready := left.bind "products" (.string (sideText ys))
  let assignSide := fun key => Stmt.assign key (.invoke "_antimony_side"
    (.singleton (.attribute (.var "reaction") key)))
  have leftOk : exec (assignSide "reactants") f = some left := by
    simp [assignSide, exec, eval, f, initial, globals, equationFn, strings, reaction,
      Frame.bind, side_correct, left]
  have rightOk : exec (assignSide "products") left = some ready := by
    simp [assignSide, exec, eval, f, initial, globals, equationFn, strings, reaction,
      Frame.bind, side_correct, left, ready]
  have body : exec equationFn.body f = some ready := by
    change exec (.seq (assignSide "reactants") (assignSide "products")) f = _
    rw [exec, leftOk]
    exact rightOk
  have result : eval ready equationFn.result = some (.string (equation xs ys)) := by
    simp [ready, left, f, equationFn, initial, globals, strings, eval, Frame.bind, textOf,
      List.mapM_cons, equation, String.append_assoc]
  change ((exec equationFn.body f >>= fun fr => eval fr equationFn.result >>= fun v =>
    some (v, fr)) >>= _) = _
  rw [body]
  change ((eval ready equationFn.result >>= fun v => some (v, ready)) >>= _) = _
  rw [result]
  rfl

/-- Reading the Python equation recovers the individual reactant and product
lists in order, for arbitrary natural coefficients, including empty sides. -/
theorem source_roundtrip (xs ys : Side) (hx : Safe xs) (hy : Safe ys) :
    (render xs ys >>= decode) = some (xs, ys) := by
  rw [render_correct]
  exact roundtrip xs ys hx hy

end MobsPySource.AntimonyReactions
