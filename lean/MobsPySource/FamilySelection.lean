import MobsPy.FamilyModel
import MobsPySource.Combinations
import PythonFragment.Comprehension

/-! Selection of the stocks inheriting a reactant and of the labels on each
characteristic axis. Family identifiers represent Python species identities. -/
namespace MobsPySource.FamilySelection
open PythonFragment MobsPy
abbrev V := Value String

open FamilyModel (Stock Axis Query allowed)

private def owners := pythonFromFile% "../../mobspy/compiler/expansion.py" "_inheriting_species"
private def choices := pythonFromFile% "../../mobspy/compiler/species_strings.py" "_characteristic_choices"

private def stock (s : Stock) : V := .object "Species" fun field =>
  if field = "references" then some (.mapping fun k => if k ∈ s.ancestors then some 0 else none)
  else if field = "name" then some (.string s.name) else none

private def axis (labels : List String) : V := .object "Axis" fun field =>
  if field = "labels" then some (.list (labels.map Value.string)) else none

private def imports : Globals String where
  functionCall fn args := match fn, args with
    | "Species.get_references", [.object "Species" fields] => fields "references"
    | "Axis.get_characteristics", [.object "Axis" fields] => fields "labels"
    | "list", [.list xs] => some (.list xs)
    | _, _ => none

def selectOwners (family : String) (inventory : List Stock) :=
  (call owners [.string family, .list (inventory.map stock)] imports).map Prod.fst

theorem inheriting_species (family : String) (inventory : List Stock) :
    selectOwners family inventory =
      some (.list ((inventory.filter fun s => family ∈ s.ancestors).map stock)) := by
  let f := initial owners [.string family, .list (inventory.map stock)] imports
  let body := match owners.result with | .flatFor _ _ b => b | _ => .noneLit
  let out := fun s : Stock => if family ∈ s.ancestors then [stock s] else []
  have h := eval_flatFor (f := f) (name := "species") (it := .var "inventory")
    (body := body) (xs := inventory) (encode := stock) (out := out) (by rfl) (by
      intro s _
      by_cases mem : family ∈ s.ancestors <;> simp [body, owners, eval, Frame.bind,
        stock, imports, f, initial, mem, out])
  change ((eval f (.flatFor "species" (.var "inventory") body) >>= fun v => some (v,f)).map Prod.fst) = _
  rw [h]
  suffices inventory.flatMap out = (inventory.filter fun s => family ∈ s.ancestors).map stock by
    simp [this]
  clear h
  induction inventory with
  | nil => rfl
  | cons s rest ih => by_cases mem : family ∈ s.ancestors <;> simp [out, mem, ← ih]

def selectAxis (labels : List String) (requested : Option String) :=
  (call choices [axis labels, requested.elim .noneValue Value.string] imports).map Prod.fst

theorem characteristic_choices (labels : List String) (requested : Option String) :
    selectAxis labels requested = some (.list ((allowed labels requested).map Value.string)) := by
  cases requested <;> rfl

private def positions := pythonFromFile% "../../mobspy/compiler/expansion.py" "_reactant_positions"

theorem reactant_positions (group pool : V) (m : Nat) :
    runValue positions [group, pool, .integer m] = some
      (.pair (.list (List.replicate m group)) (.list (List.replicate m pool))) := by
  simp [runValue, positions, call, initial, exec, eval, Frame.bind, guard]

/-- Feed the choices returned by the extracted axis helper to the extracted
Cartesian iterator. Unspecified axes retain all labels in their iteration order. -/
theorem coordinates (axes : List Axis) (query : Query) :
    (do
      let pools ← axes.mapM fun a => selectAxis a.labels (query.lookup a.name)
      Combinations.exhaust [.list pools]) =
    some (.list ((assignments (axes.map fun a =>
      (allowed a.labels (query.lookup a.name)).map Value.string)).map Value.list)) := by
  have axesRead := mapM_values (xs := axes)
    (run := fun a => selectAxis a.labels (query.lookup a.name))
    (value := fun a => Value.list ((allowed a.labels (query.lookup a.name)).map Value.string))
    (fun a _ => characteristic_choices a.labels (query.lookup a.name))
  simp only [axesRead, Option.bind_eq_bind, Option.bind_some]
  simpa only [List.map_map, Function.comp_def] using Combinations.enumerates
    (axes.map fun a => (allowed a.labels (query.lookup a.name)).map Value.string)

/-- All occurrences are independent, including repeated positions of one family.
The theorem retains the input multiplicities and Cartesian order. -/
theorem occurrence_choices (pools : List (List V × Nat)) :
    let slots := pools.flatMap fun (pool, copies) => List.replicate copies pool
    Combinations.exhaust [.list (slots.map Value.list)] =
      some (.list ((assignments slots).map Value.list)) :=
  Combinations.enumerates _

end MobsPySource.FamilySelection
