import MobsPySource.EventDelays

/-! Physical interpretation of the unit definitions shared by both exporters.
Pint supplies the scale of a whole native unit. A component in SBML denotes
(multiplier × base unit) raised to its exponent. -/
namespace MobsPySource.ExportUnits
open PythonFragment

private abbrev V := Value String
private def componentTextFn := pythonFromFile% "../../mobspy/units/export.py" "UnitComponent.antimony"
private def declarationFn := pythonFromFile% "../../mobspy/units/export.py" "ExportUnit.antimony"
private def componentsFn := pythonFromFile% "../../mobspy/units/export.py" "unit_components"
private def clocksFn := pythonFromFile% "../../mobspy/units/export.py" "clock_units"
private def spaceFn := pythonFromFile% "../../mobspy/units/export.py" "spatial_components"
private def paramFn := pythonFromFile% "../../mobspy/model_generation.py" "_antimony_parameter"

structure Component where
  kind : String
  multiplier : Rat
  exponent : Int

def Component.encode (c : Component) : V :=
  .pair (.string c.kind) (.pair (.finiteFloat c.multiplier) (.integer c.exponent))

private def componentEnv : Globals String where
  fromText := some
  functionCall
    | "UnitComponent", [.string k, .finiteFloat s, .integer p] => some (Component.encode ⟨k,s,p⟩)
    | _, _ => none

def components (k : String) (s : Rat) (p d : Int) :=
  (call componentsFn [.string k, .finiteFloat s, .integer p, .integer d] componentEnv).map Prod.fst

private def factors (k : String) (s : Rat) (p d : Int) : List Component :=
  if p = 1 then [⟨k,s,d⟩] else [⟨"dimensionless",s,d⟩, ⟨k,1,p*d⟩]

private theorem extracted (k : String) (s : Rat) (p d : Int) :
    components k s p d = some (.list ((factors k s p d).map Component.encode)) := by
  have cast : ((p : Rat) = 1) ↔ p = 1 := by exact_mod_cast Iff.rfl
  by_cases hp : p = 1 <;>
    simp [cast, components, componentsFn, call, initial, exec, eval, Frame.bind, componentEnv, scalar,
      guard, factors, hp, Component.encode, show mkRat 1 1 = 1 by decide]

/-- Evaluate factors in any reference unit system with the indicated base scales. -/
def physical (base : String → Rat) : List Component → Rat
  | [] => 1
  | c :: cs => (c.multiplier * base c.kind) ^ c.exponent * physical base cs

/-- For every positive Pint scale, reference base value and integer spatial
power, export preserves the whole native unit, including its reciprocal.
The two directions correspond to native units and inverse units such as rates. -/
theorem physical_unit (base : String → Rat) (identity : base "dimensionless" = 1)
    (k : String) (s : MobsPy.ParticleUnits.Positive) (p d : Int) (direction : d = 1 ∨ d = -1) :
    ∃ cs, components k s.val p d = some (.list (cs.map Component.encode)) ∧
      physical base cs = (s.val * (base k ^ p)) ^ d := by
  refine ⟨_, extracted .., ?_⟩
  rcases direction with rfl | rfl <;> by_cases hp : p = 1 <;>
    simp [factors, physical, hp, identity, Rat.mul_one, Rat.zpow_neg,
      Rat.inv_mul_rev, Rat.mul_comm]

/-- Changing the native unit from scale s to scale t rescales the stored
number by s/t and preserves its physical value for every spatial power. -/
theorem change_of_units (base : String → Rat) (identity : base "dimensionless" = 1)
    (k : String) (s t : MobsPy.ParticleUnits.Positive) (p : Int) (x : Rat) :
    ∃ src dst, components k s.val p 1 = some (.list (src.map Component.encode)) ∧
      components k t.val p 1 = some (.list (dst.map Component.encode)) ∧
      (x * (s.val / t.val)) * physical base dst = x * physical base src := by
  obtain ⟨src, hs, vs⟩ := physical_unit base identity k s p 1 (Or.inl rfl)
  obtain ⟨dst, ht, vt⟩ := physical_unit base identity k t p 1 (Or.inl rfl)
  refine ⟨src, dst, hs, ht, ?_⟩
  rw [vs, vt, Rat.zpow_one, Rat.zpow_one, Rat.mul_assoc, ← Rat.mul_assoc (s.val / t.val),
    Rat.div_mul_cancel (Rat.ne_of_gt t.property)]

/-- The Pint boundary. One native unit converts to the given finite magnitude
in the named reference unit. A request for another unit has no interpretation. -/
private def quantity : V := .object "Quantity" fun _ => none

private def unitEnv (reference : String) (magnitude : Rat) : Globals String where
  fromText := some
  toText := some
  functionCall
    | "Quantity.to", [_, .string unit] => if unit = reference then
        some (.object "Quantity" fun f => if f = "magnitude" then some (.finiteFloat magnitude) else none)
      else none
    | "float", [.finiteFloat x] => some (.finiteFloat x)
    | "unit_components", [.string k, .finiteFloat s, .integer p, .integer d] => components k s p d
    | "ExportUnit", [.string name, .string alias, cs] => some (.pair (.string name) (.pair (.string alias) cs))
    | _, _ => none

def clocks (name : String) (s : Rat) :=
  (call clocksFn [.string name, quantity] (unitEnv "second" s)).map Prod.fst

/-- After Pint supplies litres for a volume or metres to the indicated power
for another spatial dimension, Python attaches that scale to the correct base. -/
theorem spatial_units (p : Int) (s : Rat) :
    (call spaceFn [quantity, .integer p]
      (unitEnv (if p = 3 then "liter" else "meter ** " ++ toString p) s)).map Prod.fst =
      (if p = 3 then components "litre" s 1 1 else components "metre" s p 1) := by
  have cast : ((p : Rat) = 3) ↔ p = 3 := by exact_mod_cast Iff.rfl
  by_cases hp : p = 3 <;> simp [spaceFn, call, initial, exec, eval, Frame.bind, unitEnv, quantity,
    guard, scalar, cast, hp, textOf, List.mapM_cons, String.intercalate_cons_cons, extracted, factors]

private def bound (id alias : String) (s : Rat) (d : Int) : V :=
  .pair (.string id) (.pair (.string alias) (.list [(Component.mk "second" s d).encode]))

/-- Both writers receive the same native clock. The Antimony model-clock
identifier and the inverse-time parameter use the same seconds per native unit. -/
theorem clock_bindings (name : String) (s : Rat) :
    clocks name s = some (.pair (bound name "time_unit" s 1)
      (bound ("per_" ++ name) ("per_" ++ name) s (-1))) := by
  simp [clocks, clocksFn, call, initial, exec, eval, Frame.bind, unitEnv, quantity, guard,
    extracted, factors, bound, textOf, List.mapM_cons, String.intercalate_cons_cons]

private def textEnv (print : Rat → String) : Globals String where
  fromText := some
  toText := some
  formatNumber := some ∘ print

private def clockComponent (s : Rat) : V := .object "UnitComponent" fun
  | "kind" => some (.string "second")
  | "multiplier" => some (.finiteFloat s)
  | "exponent" => some (.integer 1)
  | _ => none

private def clockText (s : Rat) (print : Rat → String) : String :=
  if s = 1 then "second" else "(" ++ print s ++ " second)"

/-- Run the real Antimony declaration renderer on the native clock field. -/
def renderClock (s : Rat) (print : Rat → String) :=
  let clock : V := .object "ExportUnit" fun
    | "antimony_id" => some (.string "time_unit")
    | "components" => some (.list [clockComponent s])
    | _ => none
  let env := {textEnv print with functionCall := fun name args =>
    if name = "UnitComponent.antimony" then
      (call componentTextFn args (textEnv print)).map Prod.fst else none}
  (call declarationFn [clock] env).map Prod.fst

theorem clock_declaration (s : Rat) (print : Rat → String) :
    renderClock s print = some (.string ("    unit time_unit = " ++ clockText s print ++ "\n")) := by
  by_cases hs : s = 1 <;> simp [renderClock, declarationFn, componentTextFn, clockText, call,
    initial, exec, eval, Frame.bind, textEnv, clockComponent, textOf, iterValues, scalar, hs,
    List.mapM_cons, guard, String.intercalate_cons_cons, String.append_assoc] <;> simp only [← String.append_assoc] <;> rfl

def parameter (name : String) (x : Rat) (unit : String) (aliases : List (String × String))
    (print : Rat → String) :=
  (call paramFn [.string name, .finiteFloat x, .string unit,
    .table (aliases.map fun (k,v) => (k, Value.string v))] {
      fromText := some, toText := some, formatNumber := some ∘ print }).map Prod.fst

private theorem lookup_alias (xs : List (String × String)) (k : String) :
    (xs.map (fun p => (p.1, Value.string p.2))).lookup k = (xs.lookup k).map Value.string := by
  induction xs with
  | nil => rfl
  | cons p xs ih =>
    obtain ⟨a,b⟩ := p
    simp only [List.map_cons, List.lookup_cons]
    cases k == a <;> simp [ih]

theorem parameter_unit (name : String) (x : Rat) (unit : String) (aliases : List (String × String))
    (print : Rat → String) : parameter name x unit aliases print = some (.string
      ("    " ++ name ++ " = " ++ print x ++ " " ++ ((aliases.lookup unit).getD unit) ++ "\n")) := by
  cases h : aliases.lookup unit <;>
    simp [parameter, paramFn, call, initial, exec, eval, Frame.bind, guard, textOf, lookup_alias,
      h, List.mapM_cons, String.intercalate_cons_cons, String.append_assoc]

/-- At every sweep index, the compiled delay and its exported parameter have
the physical duration of the selected input. Formatting is represented by its
decimal token, whose interpretation is a serializer assumption. -/
theorem delay_in_seconds (xs : List String) (i : Fin xs.length) (seconds : String → Rat)
    (scale : MobsPy.ParticleUnits.Positive) (unit name : String) (aliases : List (String × String))
    (alias : aliases.lookup unit = some "time_unit") (print : Rat → String) :
    ∃ d, EventDelays.selected xs i (fun x => .finiteFloat (seconds x / scale.val)) unit =
        some (.pair (.finiteFloat d) (.string unit)) ∧
      clocks unit scale.val = some (.pair (bound unit "time_unit" scale.val 1)
        (bound ("per_" ++ unit) ("per_" ++ unit) scale.val (-1))) ∧
      renderClock scale.val print = some (.string ("    unit time_unit = " ++ clockText scale.val print ++ "\n")) ∧
      parameter name d unit aliases print = some (.string
        ("    " ++ name ++ " = " ++ print d ++ " time_unit\n")) ∧ d * scale.val = seconds xs[i] := by
  obtain ⟨d, picked, duration⟩ := EventDelays.physical_duration xs i seconds scale unit
  exact ⟨d, picked, clock_bindings .., clock_declaration .., by simp [parameter_unit, alias, String.append_assoc], duration⟩

end MobsPySource.ExportUnits
