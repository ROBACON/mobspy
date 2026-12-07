import MobsPy.Identifier
import MobsPySource.Combinations
import PythonFragment.Comprehension

/-! Binding the ordered concrete occurrences of an expanded reaction to a Python
rate signature. Observe the actual constructor arguments, before executing user code. -/
namespace MobsPySource.CallableBinding
open PythonFragment MobsPy
abbrev V := Value String

structure Occurrence where
  owner : Nat
  family : String
  labels : List String

def Occurrence.species (x : Occurrence) : V := .object "Species" fun field =>
  match field with
  | "name" => some (.string x.family)
  | "identity" => some (.identity x.owner)
  | _ => none

def Occurrence.selected (x : Occurrence) : V := .list (x.species :: x.labels.map Value.string)
def Occurrence.identifier (x : Occurrence) : String :=
  if x.labels.isEmpty then x.family else Identifier.encode x.family x.labels

private def namesFn := pythonFromFile% "../../mobspy/compiler/expansion.py" "_reactant_identifiers"
private def binder := pythonFromFile% "../../mobspy/expressions/rate_functions.py" "prepare_arguments_for_callable"
private def text : V → Option String | .string s => some s | _ => none

/-- Imports are observed at their call boundary. In particular the expression
constructor records both positional arguments and all supplied named arguments. -/
private def imports : Globals String where
  fromText := some
  constants := fun s => match s with
    | "NULL_SPECIES" => some (.string "$Null")
    | "mc_Zero" => some (.object "Zero" (fun _ => none))
    | _ => none
  functionCall := fun fn args => match fn, args with
    | "Species.get_name", [.object "Species" field] => field "name"
    | "mobspy.species_names.encode_species", [.list (.string base :: labels)] =>
      return .string (Identifier.encode base (← labels.mapM text))
    | "mobspy.dsl.species_operators.Specific_Species_Operator", vs => some (.list vs)
    | _, _ => none
  keywordCall := fun fn vs kws =>
    if fn = "mobspy.expressions.evaluation.MobsPyExpression" then some (.pair (.list vs) (.list kws))
    else none

private theorem read_labels (xs : List String) : xs.mapM (text ∘ Value.string) = some xs := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp [List.mapM_cons, Function.comp_apply, text, ih]

def identifiers (xs : List Occurrence) :=
  (call namesFn [.list (xs.map Occurrence.selected)] imports).map Prod.fst

theorem identifiers_in_order (xs : List Occurrence) :
    identifiers xs = some (.list (xs.map fun x => .string x.identifier)) := by
  let f := initial namesFn [.list (xs.map Occurrence.selected)] imports
  let elt := match namesFn.result with | .flatFor _ _ b => b | _ => .noneLit
  have traversal := eval_flatFor (f := f) (name := "reactant") (it := .var "reactants")
    (body := elt) (xs := xs) (encode := Occurrence.selected)
    (out := fun x => [.string x.identifier]) (by rfl) (by
      intro x _
      obtain ⟨obj, family, labels⟩ := x
      cases labels with
      | nil => rfl
      | cons label tail =>
        have pos : (1 : Rat) < (tail.length : Rat) + 1 + 1 := by
          have h : 0 ≤ (tail.length : Rat) := Rat.natCast_nonneg
          grind
        simp [elt, namesFn, f, initial, eval, Frame.bind, Occurrence.selected,
          Occurrence.species, Occurrence.identifier, imports, scalar, read_labels, text,
          List.mapM_cons, Rat.intCast_natCast, pos])
  change ((eval f (.flatFor "reactant" (.var "reactants") elt) >>= fun v => some (v, f)).map Prod.fst) = _
  rw [traversal]
  have flat : xs.flatMap (fun x => [Value.string x.identifier]) = xs.map (fun x => Value.string x.identifier) := by
    clear traversal
    induction xs <;> simp_all
  simp [flat]

/-- The expected call for one formal parameter. Missing occurrences receive
the same null-species placeholder as an argument beyond the reaction order. -/
def expected (dim ctx : V) : Option Occurrence → V
  | none => .list [.string "$Null", .object "Zero" (fun _ => none)]
  | some x => .pair (.list [.string x.identifier, x.species]) (.list [
      .pair (.string "dimension") dim, .pair (.string "model_context") ctx,
      .pair (.string "count_in_model") (.boolean true), .pair (.string "concentration_in_model") (.boolean false),
      .pair (.string "count_in_expression") (.boolean false), .pair (.string "concentration_in_expression") (.boolean false)])

private def bindSelected (selected : V) (names : List String) (dim ctx : V) := do
  let ids ← (call namesFn [selected] imports).map Prod.fst
  (call binder [selected, ids, .list (names.map Value.string), dim, ctx] imports).map Prod.fst

def bindings (xs : List Occurrence) (names : List String) (dim ctx : V) :=
  bindSelected (.list (xs.map Occurrence.selected)) names dim ctx

private def frame (xs : List Occurrence) (names : List String) (dim ctx : V) :=
  initial binder [.list (xs.map Occurrence.selected), .list (xs.map fun x => .string x.identifier),
    .list (names.map Value.string), dim, ctx] imports

private def argument := match binder.result with | .enumeratedTable _ _ _ e => e | _ => .noneLit

private theorem one_argument (xs : List Occurrence) (names : List String) (dim ctx : V)
    (n : String) (i : Nat) :
    eval (((frame xs names dim ctx).bind "index" (.integer i)).bind "name" (.string n)) argument =
      some (expected dim ctx xs[i]?) := by
  by_cases inside : i < xs.length
  · have less : (i : Rat) < (xs.length : Rat) := Rat.natCast_lt_natCast.mpr inside
    simp [argument, binder, frame, initial, eval, Frame.bind, imports, scalar, Rat.intCast_natCast, less,
      listIndex_nat, inside, Occurrence.selected, expected]
  · have ge : ¬ (i : Rat) < (xs.length : Rat) := fun h => inside (Rat.natCast_lt_natCast.mp h)
    simp [argument, binder, frame, initial, eval, Frame.bind, imports, scalar, Rat.intCast_natCast, ge,
      List.getElem?_eq_none (Nat.le_of_not_lt inside), expected]

/-- Every distinct parameter name receives exactly the selected occurrence with
its index, preserving object identity and the complete ordered characteristic
list in the SBML identifier. Extra occurrences have no parameter to bind. -/
theorem callback_arguments (xs : List Occurrence) (names : List String) (distinct : names.Nodup)
    (dim ctx : V) :
    bindings xs names dim ctx = some (.table (names.zipIdx.map fun (name, i) =>
      (name, expected dim ctx xs[i]?))) := by
  change (identifiers xs >>= _) = _
  rw [identifiers_in_order]
  let f := frame xs names dim ctx
  let result := names.zipIdx.map fun (n,i) => (n, expected dim ctx xs[i]?)
  have keys : (result.map Prod.fst).Nodup := by
    simpa [result, List.map_map, Function.comp_def] using distinct
  change ((eval f (.enumeratedTable "index" "name" (.var "rate_function_arguments") argument) >>=
    fun v => some (v,f)).map Prod.fst) = _
  have lookup : eval f (.var "rate_function_arguments") = some (.list (names.map Value.string)) := rfl
  rw [eval.eq_def f (.enumeratedTable _ _ _ _)]
  simp only [lookup, Option.bind_eq_bind, Option.bind_some, List.zipIdx_map, List.mapM_map]
  rw [mapM_values (value := fun (p : String × Nat) => (p.1, expected dim ctx xs[p.2]?))]
  · change ((guard (result.map Prod.fst).Nodup >>= fun _ => some (.table result : V)) >>=
      fun v => some (v, f)).map Prod.fst = some (.table result)
    simp [guard, keys]
  · intro ⟨name, i⟩ _
    simp [f, one_argument]

private theorem map_assignments (f : α → β) (pools : List (List α)) :
    assignments (pools.map (List.map f)) = (assignments pools).map (List.map f) := by
  induction pools with
  | nil => rfl
  | cons p ps ih =>
    simp [assignments, crossWith, ih, List.map_flatMap, List.flatMap_map, List.map_map,
      Function.comp_def]

/-- Run the extracted Cartesian iterator, then bind each selection with the two
extracted Python helpers. Pool order and multiplicity are observable. -/
def expandedBindings (pools : List (List Occurrence)) (names : List String) (dim ctx : V) := do
  let .list rows ← Combinations.exhaust [.list (pools.map fun (p : List Occurrence) => .list (p.map Occurrence.selected))]
    | none
  rows.mapM fun selected => bindSelected selected names dim ctx

theorem expanded_callbacks (pools : List (List Occurrence)) (names : List String)
    (distinct : names.Nodup) (dim ctx : V) :
    expandedBindings pools names dim ctx = some ((assignments pools).map fun xs =>
      .table (names.zipIdx.map fun (name, i) => (name, expected dim ctx xs[i]?))) := by
  have iter := Combinations.enumerates (pools.map (List.map Occurrence.selected))
  rw [map_assignments] at iter
  simp only [List.map_map, Function.comp_def] at iter
  unfold expandedBindings
  rw [iter]
  simp only [Option.bind_eq_bind, Option.bind_some, List.mapM_map]
  apply mapM_values
  intro xs _
  exact callback_arguments xs names distinct dim ctx

end MobsPySource.CallableBinding
