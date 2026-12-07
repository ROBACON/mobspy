import MobsPy.AntimonyEvent
import PythonFragment.Comprehension
import PythonFragment.Extract

/-! Extract the event renderer from Python and read its output back.
The caller supplies Python's printed representation of each finite float. -/
namespace MobsPySource.AntimonyEvents
open PythonFragment MobsPy.AntimonyEvent

private def renderer := pythonFromFile% "../../mobspy/model_generation.py" "_antimony_event"

inductive Scalar where
  | formula (s : String)
  | integer (i : Int)
  | float (x : Rat)

def Scalar.value : Scalar → Value String
  | .formula s => .string s
  | .integer i => .integer i
  | .float x => .finiteFloat x

def Scalar.text (printFloat : Rat → String) : Scalar → String
  | .formula s => s
  | .integer i => toString i
  | .float x => printFloat x

structure Compiled where
  name : String
  delay : Scalar
  trigger : String
  assignments : List (String × Scalar)

def Compiled.fields (e : Compiled) (pf : Rat → String) : Event :=
  ⟨e.name, e.delay.text pf, e.trigger, e.assignments.map (fun (t,v) => (t,v.text pf))⟩

private def globals (pf : Rat → String) : Globals String where
  fromText := some
  toText := some
  formatNumber := some ∘ pf

private def encode (r : String × Scalar) : Value String := .pair (.string r.1) r.2.value

private def args (e : Compiled) : List (Value String) := [.string e.name,
  .object "EventData" fun
    | "delay" => some e.delay.value
    | "trigger" => some (.string e.trigger)
    | "assignments" => some (.list (e.assignments.map encode))
    | _ => none]

def render (e : Compiled) (pf : Rat → String) : Option String := do
  let (.string result, _) ← call renderer (args e) (globals pf) | none
  return result

theorem render_correct (e : Compiled) (pf : Rat → String) :
    render e pf = some (text (e.fields pf)) := by
  let f := initial renderer (args e) (globals pf)
  let item := match renderer.body with
    | .assign _ (.joinStrings _ (.mapPairs _ _ _ body)) => body
    | _ => .noneLit
  let formatted := fun (r : String × Scalar) => rowText (r.1, r.2.text pf)
  let bound := fun (v : Value String) => match v with
    | .pair a b => eval ((f.bind "target" a).bind "value" b) item
    | _ => none
  have one (r : String × Scalar) : bound (encode r) = some (.string (formatted r)) := by
    obtain ⟨t, v⟩ := r
    cases v <;> simp [bound, encode, formatted, item, renderer, eval, f, initial, args, globals,
      Frame.bind, Scalar.value, Scalar.text, rowText, textOf, List.mapM_cons,
      String.intercalate_cons_cons, String.append_assoc]
  have joined : (e.assignments.map (Value.string ∘ formatted)).mapM (textOf f) =
      some (e.assignments.map formatted) := by
    rw [List.mapM_map]
    exact mapM_values (fun _ _ => rfl)
  let ready := f.bind "assignments" (.string (", ".intercalate (e.assignments.map formatted)))
  let pairs := Expr.mapPairs "target" "value" (.attribute (.var "event") "assignments") item
  have mapped : eval f pairs = some (.list (e.assignments.map (Value.string ∘ formatted))) := by
    have readRows : eval f (.attribute (.var "event") "assignments") =
        some (.list (e.assignments.map encode)) := rfl
    unfold pairs
    rw [eval, readRows]
    simp only [Option.bind_eq_bind, Option.bind_some]
    rw [List.mapM_map, mapM_values (value := Value.string ∘ formatted)]
    · rfl
    · intro r _
      exact one r
  have rows : exec renderer.body f = some ready := by
    change exec (.assign "assignments" (.joinStrings ", " pairs)) f = _
    simp only [exec, eval, mapped, Option.bind_eq_bind, Option.bind_some, joined]
    rfl
  have result : eval ready renderer.result = some (.string (text (e.fields pf))) := by
    obtain ⟨name, delay, trigger, rs⟩ := e
    cases delay <;>
      simp [renderer, ready, f, initial, args, globals, eval, Frame.bind, textOf, List.mapM_cons,
        Scalar.value, Scalar.text, Compiled.fields, text, formatted, List.map_map,
        Function.comp_def, String.intercalate_cons_cons, String.append_assoc]
  change ((exec renderer.body f >>= fun fr => eval fr renderer.result >>= fun v =>
    some (v, fr)) >>= _) = _
  rw [rows]
  change ((eval ready renderer.result >>= fun v => some (v, ready)) >>= _) = _
  rw [result]
  rfl

/-- Reading the Python output recovers all compiled fields in order. The
decoder also checks the three event flags. Formulas must have balanced
parentheses and identifiers must exclude their field delimiter. -/
theorem source_roundtrip (e : Compiled) (pf : Rat → String)
    (name : ':' ∉ e.name.toList) (delay : Balanced (e.delay.text pf))
    (trigger : Balanced e.trigger) (ne : (e.fields pf).assignments ≠ [])
    (rows : ∀ r ∈ (e.fields pf).assignments, ' ' ∉ r.1.toList ∧ Balanced r.2) :
    (render e pf >>= decode) = some (e.fields pf) := by
  rw [render_correct]
  exact roundtrip (e.fields pf) name delay trigger ne rows

end MobsPySource.AntimonyEvents
