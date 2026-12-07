import PythonFragment.Comprehension
import PythonFragment.Extract
import MobsPy.ParticleUnits

/-! A parameter used as a delay carries a sweep of magnitudes and one SBML
time unit. The compiler and runner select from that binding by index. -/
namespace MobsPySource.EventDelays
open PythonFragment

private def bindFn := pythonFromFile% "../../mobspy/units/parameters.py" "_delay_binding"
private def selectFn := pythonFromFile% "../../mobspy/units/parameters.py" "selected_binding"

abbrev V := Value String
private def context : V := .object "ModelUnitContext" fun _ => none

/-- Each input name denotes a declared quantity. The conversion of one literal
and the native time-unit identifier are the two operations supplied by the stage. -/
private def stage (literal : String → V) (unit : String) : Globals String where
  functionCall name args := match name, args with
    | "mobspy.units.handler.native_event_delay", [.string x, .object "ModelUnitContext" _] =>
      some (literal x)
    | "ModelUnitContext.get_sbml_time_units_id", [.object "ModelUnitContext" _] => some (.string unit)
    | _, _ => none

private def binding (xs : List String) (literal : String → V) (unit : String) :=
  (call bindFn [.list (xs.map Value.string), context] (stage literal unit)).map Prod.fst

private theorem binding_correct (xs : List String) (literal : String → V) (unit : String) :
    binding xs literal unit = some (.pair (.list (xs.map literal)) (.string unit)) := by
  let f := initial bindFn [.list (xs.map Value.string), context] (stage literal unit)
  let item := match bindFn.result with
    | .pair (.flatFor _ _ (.singleton e)) _ => e
    | _ => .noneLit
  have values := eval_map_comprehension (f := f) (it := .var "options") (name := "value")
    (body := item) (xs := xs) (encode := Value.string) (out := literal)
    (by rfl) (by intro x _; rfl)
  change ((eval f (.flatFor "value" (.var "options") (.singleton item)) >>= _) >>= _).map _ = _
  rw [values]
  rfl

def selected (xs : List String) (i : Nat) (literal : String → V) (unit : String) : Option V := do
  let .pair magnitudes label ← binding xs literal unit | none
  return (← call selectFn [magnitudes, .integer i, label] {}).1

/-- Every valid sweep index uses exactly the scalar conversion of the selected
literal, including its rounding, and retains the time unit of that same stage. -/
theorem literal_equivalence (xs : List String) (i : Fin xs.length) (literal : String → V)
    (unit : String) :
    selected xs i literal unit = some (.pair (literal xs[i]) (.string unit)) := by
  simp [selected, binding_correct, selectFn, call, initial, exec, eval, Frame.bind, i.isLt, guard]

/-- If the converter expresses physical seconds in native time units exactly,
the exported magnitude times seconds per native unit recovers the duration. -/
theorem physical_duration (xs : List String) (i : Fin xs.length) (seconds : String → Rat)
    (scale : MobsPy.ParticleUnits.Positive) (unit : String) :
    ∃ magnitude, selected xs i (fun x => .finiteFloat (seconds x / scale.val)) unit =
      some (.pair (.finiteFloat magnitude) (.string unit)) ∧ magnitude * scale.val = seconds xs[i] :=
  ⟨_, literal_equivalence .., Rat.div_mul_cancel (Rat.ne_of_gt scale.property)⟩

end MobsPySource.EventDelays
