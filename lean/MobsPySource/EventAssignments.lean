import MobsPy.ArithmeticRates
import PythonFragment

/-! A species on the left of an SBML event assignment takes a concentration.
Check the formula emitted by Python and recover the amount after the event. -/

namespace MobsPySource.EventAssignments
open PythonFragment MobsPy.ArithmeticRates MobsPy.ParticleUnits

private def renderer := pythonFromFile% "../../mobspy/dsl/event_functions.py" "_event_assignment_formula"

def render (species token : String) (perVolume : Bool) (volume : Rat) (additive : Bool) :=
  (call renderer [.string species, .string token, .boolean perVolume, .finiteFloat volume,
    .boolean additive] ({fromText := some, toText := some} : Globals String)).map Prod.fst

def expression (species token : String) (perVolume : Bool) (v : Rat) (additive : Bool) :
    Tree String :=
  let rhs := if perVolume || v == 1 then .atom token else .binary .div (.atom token) (.atom "c1")
  if additive then .binary .add (.atom species) rhs else rhs

theorem renders (species token : String) (perVolume additive : Bool) (v : Rat) :
    render species token perVolume v additive =
      some (.string (expression species token perVolume v additive).text) := by
  cases perVolume <;> cases additive <;> by_cases h : v = 1 <;>
    simp [render, renderer, expression, call, exec, initial, eval, Frame.bind, scalar, guard,
      textOf, Tree.text, Op.symbol, h, String.intercalate_cons_cons, String.append_assoc]

/-- At every positive volume, a native amount x contributes x to the final amount.
A native concentration x contributes x times the volume. An additive event also
preserves the amount present when the assignment executes. -/
theorem assignment_correct (species token : String) (perVolume additive : Bool)
    (v : Positive) (before x : Rat) (read : String → Option Rat)
    (compartment : read "c1" = some v.val) (target : read species = some (before / v.val))
    (input : read token = some x) :
    ∃ formula concentration,
      render species token perVolume v.val additive = some (.string formula) ∧
      Evaluates read formula concentration ∧
      concentration * v.val =
        (if additive then before else 0) + (if perVolume then x * v.val else x) := by
  have divOne (y : Rat) : y / 1 = y := by
    rw [Rat.div_def, show (1 : Rat)⁻¹ = 1 by decide +kernel, Rat.mul_one]
  let rhs := if perVolume then x else x / v.val
  let c := if additive then before / v.val + rhs else rhs
  refine ⟨_, c, renders species token perVolume additive v.val, Tree.evaluates_text _ _ ?_, ?_⟩
  · cases perVolume <;> cases additive <;> by_cases h : v.val = 1 <;>
      simp_all [expression, Tree.eval, Op.apply, rhs, c, Rat.ne_of_gt v.property]
  · cases perVolume <;> cases additive <;>
      simp [c, rhs, Rat.zero_add, Rat.add_mul, Rat.div_mul_cancel (Rat.ne_of_gt v.property)]

/-- Express the same result in particles for any positive number of particles
per native substance unit. In particular x can be a signed increment. -/
theorem particle_assignment (species token : String) (perVolume additive : Bool)
    (v particlesPerUnit : Positive) (before x : Rat) (read : String → Option Rat)
    (compartment : read "c1" = some v.val)
    (target : read species = some (before / particlesPerUnit.val / v.val))
    (input : read token = some (x / particlesPerUnit.val)) :
    ∃ formula concentration,
      render species token perVolume v.val additive = some (.string formula) ∧
      Evaluates read formula concentration ∧
      concentration * v.val * particlesPerUnit.val =
        (if additive then before else 0) + (if perVolume then x * v.val else x) := by
  obtain ⟨formula, c, emitted, evaluated, amount⟩ :=
    assignment_correct species token perVolume additive v _ _ read compartment target input
  refine ⟨formula, c, emitted, evaluated, ?_⟩
  rw [amount]
  have cancel (a : Rat) := Rat.div_mul_cancel (a := a) (Rat.ne_of_gt particlesPerUnit.property)
  have density : x / particlesPerUnit.val * v.val * particlesPerUnit.val = x * v.val := by
    rw [Rat.mul_assoc, Rat.mul_comm v.val particlesPerUnit.val, ← Rat.mul_assoc, cancel]
  cases perVolume <;> cases additive <;> simp [Rat.add_mul, Rat.zero_add, cancel, density]

end MobsPySource.EventAssignments
