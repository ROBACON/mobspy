import MobsPySource.ReactantFactors
import PythonFragment.Comprehension

/-! Exact text emitted by the production mass-action product renderer. -/

namespace MobsPySource.MassAction
open PythonFragment CountStoichiometry ReactantFactors

def renderer : Function :=
  pythonFromFile% "../../mobspy/expressions/rate_functions.py" "_mass_action_product"

private def globals : Globals String where
  fromText := some
  toText := some
  functionCall := callCounter

def render (xs : List String) (c : String) (count : Bool) :=
  (call renderer [.list (xs.map Value.string), .string c, .boolean count] globals).map Prod.fst

def tokens (xs : List String) (c : String) (count : Bool) :=
  grouped xs ++ [c] ++ List.replicate (if count then xs.length else 1) "c1"

private def copiesBody : Expr :=
  .flatFor "_" (.rangeTo (.truncateInt (.lookup (.var "counts") (.var "name"))))
    (.singleton (.var "name"))

private def table (xs : List String) : Dictionary String := ⟨keys xs, expected (entries xs)⟩

private theorem comprehension (xs : List String) (f : Frame String)
    (readTable : f.locals "counts" = some (.dictionary (table xs))) :
    eval f (.flatFor "name" (.var "counts") copiesBody) =
      some (.list ((grouped xs).map Value.string)) := by
  unfold grouped
  simp only [List.map_flatMap, List.map_replicate]
  apply eval_flatFor (encode := Value.string)
  · simp [eval, readTable, iterValues, table]
  · intro s hs
    let named := f.bind "name" (.string s)
    have readName : named.locals "name" = some (.string s) := by simp [named, Frame.bind]
    have readCounts : named.locals "counts" = some (.dictionary (table xs)) := readTable
    let ix := fun i : Nat => Value.integer (K := String) i
    have result := eval_flatFor (f := named) (name := "_") (body := .singleton (.var "name"))
      (xs := List.range (xs.count s)) (encode := ix) (out := fun _ => [.string s])
      (it := .rangeTo (.truncateInt (.lookup (.var "counts") (.var "name"))))
    have rangeOk : (eval named (.rangeTo (.truncateInt (.lookup (.var "counts") (.var "name")))) >>=
        iterValues) = some ((List.range (xs.count s)).map ix) := by
      simp [eval, readCounts, readName, table, lookup xs s hs, integerConversion, iterValues, ix]
    have run := result rangeOk (fun i _ => by simp [eval, Frame.bind, readName])
    simpa [copiesBody, List.flatMap_def, List.map_const'] using run

private theorem joined (f : Frame String) (es : Expr) (ts : List String)
    (concrete : f.globals = globals)
    (readList : eval f es = some (.list (ts.map Value.string))) :
    eval f (.joinStrings " * " es) = some (.string (" * ".intercalate ts)) := by
  have mapped : (ts.map Value.string).mapM (textOf f) = some ts := by
    rw [List.mapM_map]
    simpa using mapM_values (xs := ts) (value := id) (run := textOf f ∘ Value.string)
      (fun x _ => by simp [textOf, concrete, globals])
  simp [eval, readList, mapped, concrete, globals]

/-- Every input list, coefficient text and choice of units returns the specified
product, including the empty reactant list. -/
theorem render_correct (xs : List String) (c : String) (count : Bool) :
    render xs c count = some (.string (" * ".intercalate (tokens xs c count))) := by
  let args := [Value.list (xs.map Value.string), .string c, .boolean count]
  let start := initial renderer args globals
  let counted := start.bind "counts" (.dictionary (table xs))
  let collected := counted.bind "factors" (.list ((grouped xs).map Value.string))
  let n := if count then xs.length else 1
  let ready := collected.bind "volume_factors" (.integer n)
  let getCounts := Stmt.assign "counts"
    (.invoke "mobspy.dsl.species_utils.count_stoichiometry" (.singleton (.var "reactants")))
  have readXs : start.locals "reactants" = some (.list (xs.map Value.string)) := rfl
  have unbound : start.locals "mobspy.dsl.species_utils.count_stoichiometry" = none := rfl
  have countCall : start.globals.functionCall "mobspy.dsl.species_utils.count_stoichiometry"
      [.list (xs.map Value.string)] = some (.dictionary (table xs)) := by
    change (runDictionary CountStoichiometry.implementation _).map Value.dictionary = _
    simpa [entries, List.map_map, Function.comp_def, Entry.value, table, keys] using
      congrArg (Option.map Value.dictionary) (count_dictionary_correct (entries xs))
  have first : exec getCounts start = some counted := by
    simp [exec, eval, getCounts, readXs, unbound, countCall, counted]
  let collect := Stmt.assign "factors" (.flatFor "name" (.var "counts") copiesBody)
  have second : exec collect counted = some collected := by
    simp [collect, exec, comprehension xs counted rfl, collected]
  let volumes := Stmt.assign "volume_factors"
    (.ite (.var "is_count") (.length (.var "reactants")) (.integer 1))
  have readMode : collected.locals "is_count" = some (.boolean count) := rfl
  have readSize : collected.locals "reactants" = some (.list (xs.map Value.string)) := rfl
  have third : exec volumes collected = some ready := by
    cases count <;> simp [volumes, exec, eval, readMode, readSize, ready, n]
  have executed : exec renderer.body start = some ready := by
    change exec (.seq getCounts (.seq collect volumes)) start = _
    simp [exec, first, second, third]
  have returned : eval ready renderer.result = some (.string (" * ".intercalate (tokens xs c count))) := by
    apply joined ready _ _ rfl
    have rf : ready.locals "factors" = some (.list ((grouped xs).map Value.string)) := rfl
    have rc : ready.locals "coefficient" = some (.string c) := rfl
    have rn : ready.locals "volume_factors" = some (.integer n) := rfl
    have lit : ready.globals.fromText "c1" = some "c1" := rfl
    simp [eval, rf, rc, rn, lit, tokens, n]
  change ((exec renderer.body start >>= fun f => eval f renderer.result >>= fun v =>
    some (v, f)).map Prod.fst) = _
  simp [executed, returned]

end MobsPySource.MassAction
