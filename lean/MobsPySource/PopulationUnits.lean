import MobsPySource.ExactArithmetic
import MobsPy.ParticleUnits
import PythonFragment

/-! Initial amounts, numerical guard thresholds and literal event assignments
share this Python conversion. Pint supplies the physical magnitude and the
dimensionality of the input, and implements conversion to a compatible unit.
The target unit and the integration over the compartment are computed by Python. -/
namespace MobsPySource.PopulationUnits
open scoped MobsPySource.ExactArithmetic
open PythonFragment

private def fn := pythonFromFile% "../../mobspy/units/scaling.py" "native_population"
private def unitFn := pythonFromFile% "../../mobspy/units/scaling.py" "population_unit"
private abbrev V := Value String
abbrev Positive := MobsPy.ParticleUnits.Positive

/-- Abstract generators distinguish a native molar unit, one particle and
one native unit of compartment size (length, area or volume). -/
private def basis (label : String) : V := .unit fun u => if u = label then 1 else 0

private def input (substance density : Bool) : V := .object "Quantity" fun
  | "dimensionality" => some (.mapping fun
      | "[substance]" => if substance then some 0 else none
      | "[length]" => if density then some 0 else none
      | _ => none)
  | _ => none

/-- A physical input x is measured in particles, or particles per reference
size. A native molar unit contains P particles; a native size contains L
reference sizes. Pint rejects a target with incompatible amount or size power.
Dividing by the target scale gives the magnitude in that unit. -/
private def pint (x P L : Rat) (substance density : Bool) : Globals String where
  fromText := some
  arithmetic := .exact
  functionCall
    | "population_unit", args => (call unitFn args {fromText := some}).map Prod.fst
    | "Quantity.to", [_, .unit e] =>
      if e "amount" + e "particle" = (if substance then 1 else 0) ∧
          e "size" = (if density then -1 else 0) then
        some (.object "Quantity" fun f => if f = "magnitude" then
          some (.finiteFloat (x / (P ^ e "amount" * L ^ e "size"))) else none)
      else none
    | _, _ => none

/-- Observe the extracted function for item and molar models. The booleans
on the input describe only Pint's dimensions; Python chooses its own branches. -/
def run (x P L v : Rat) (molar substance density : Bool) :=
  (call fn [input substance density, if molar then basis "amount" else .noneValue,
    basis "particle", basis "size", .finiteFloat v] (pint x P L substance density)).map Prod.fst

private theorem numeric (x P L v : Rat) (molar substance density : Bool) :
    run x P L v molar substance density =
      some (.finiteFloat (if density then (x / ((if molar then P else 1) * L⁻¹)) * v
                          else x / (if molar then P else 1))) := by
  cases molar <;> cases substance <;> cases density <;>
    simp [run, fn, unitFn, call, initial, exec, eval, Frame.bind, pint, input, basis, scalar, guard,
      Rat.one_mul, Rat.mul_one, Rat.zpow_neg]

/-- At every positive compartment size and for every positive pair of scales,
converting the solver seed back to particles recovers the physical input
amount. A density contributes exactly one factor of physical compartment
size. The result holds with an explicit molar numerator or an implicit particle
numerator, in both item and molar models, for any signed finite magnitude. -/
theorem physical_particles (x : Rat) (P L v : Positive) (molar substance density : Bool) :
    ∃ seed, run x P.val L.val v.val molar substance density = some (.finiteFloat seed) ∧
      seed * (if molar then P.val else 1) =
        if density then x * (v.val * L.val) else x := by
  refine ⟨_, numeric .., ?_⟩
  let k := if molar then P.val else 1
  have nz : k ≠ 0 := by cases molar <;> simp [k, Rat.ne_of_gt P.property]
  change (if density then x / (k * L.val⁻¹) * v.val else x / k) * k = _
  cases density
  · exact Rat.div_mul_cancel nz
  · simp only [ite_true, Rat.div_def, Rat.inv_mul_rev, Rat.inv_inv]
    calc
      _ = (x * (v.val * L.val)) * (k⁻¹ * k) := by grind
      _ = _ := by rw [Rat.inv_mul_cancel _ nz, Rat.mul_one]

end MobsPySource.PopulationUnits
