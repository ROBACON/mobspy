import MobsPySource.ExactArithmetic
import PythonFragment
import MobsPy.ParticleUnits

/-! Exact arithmetic of literal and parameter coefficients after conversion
of their explicit dimensions by Pint. -/

namespace MobsPySource.CoefficientBinding
open scoped MobsPySource.ExactArithmetic
open PythonFragment MobsPy.ParticleUnits

def basisFn : Function := pythonFromFile% "../../mobspy/units/scaling.py" "count_rate_basis"
def factorFn : Function := pythonFromFile% "../../mobspy/units/scaling.py" "particle_rate_factor"
def literalFn : Function := pythonFromFile% "../../mobspy/units/scaling.py" "literal_rate_value"
def bindingFn : Function := pythonFromFile% "../../mobspy/units/scaling.py" "bound_value"
def referenceFn : Function := pythonFromFile% "../../mobspy/units/scaling.py" "scaled_reference"

/-- Decimal formatting is supplied by the caller. Algebra is interpreted exactly. -/
def execute (fn : Function) (args : List (Value String)) (decimal : Rat → String := toString) :=
  let env : Globals String := {
    arithmetic := .exact
    fromText := some
    toText := some
    formatNumber := fun x => some (decimal x) }
  (call fn args env).map Prod.fst

theorem basis_correct (m : Nat) (inverseTime amountRate : Bool) :
    execute basisFn [.integer m, .boolean inverseTime, .boolean amountRate] =
      some (.boolean (inverseTime || (m == 0 && amountRate))) := by
  cases inverseTime <;> cases amountRate <;> cases m <;> rfl

/-- This independent amount-unit specification also handles the empty reactant list. -/
theorem particle_factor_correct (p : Positive) (m : Nat) :
    execute factorFn [.finiteFloat p.val, .integer m] = some (.finiteFloat (p.val ^ m / p.val)) := by
  simp [execute, call, factorFn, exec, eval, initial, Frame.bind, integralExponent,
    guard, p.property, Rat.zpow_sub_one (Rat.ne_of_gt p.property), Rat.zpow_natCast, Rat.div_def]

theorem literal_correct (b f : Rat) (m : Nat) (convert : Bool) (a : Positive) :
    execute literalFn [.finiteFloat b, .finiteFloat f, .integer m, .boolean convert,
      .finiteFloat a.val] =
      some (.finiteFloat (b * (if convert then f * a.val ^ (1 - (m : Int)) else f))) := by
  cases convert with
  | false => rfl
  | true =>
    simp [execute, call, literalFn, exec, eval, initial, Frame.bind, scalar, guard, integralExponent,
      a.property]

theorem binding_correct (b : Rat) (d : Int) (items : Bool) (a : Positive) :
    execute bindingFn [.finiteFloat b, .finiteFloat (d : Rat), .boolean items, .finiteFloat a.val] =
      some (.finiteFloat (b * (if items then a.val ^ d else 1))) := by
  cases items <;> simp [execute, call, bindingFn, exec, eval, initial, Frame.bind, scalar,
    guard, integralExponent, a.property]

/-- Concrete text produced by the symbolic use site, including its parentheses. -/
theorem reference_correct (name : String) (f : Rat) (decimal : Rat → String) :
    execute referenceFn [.string name, .finiteFloat f] decimal = some (.string
      (if f = 1 then name else "((" ++ name ++ ") * " ++ decimal f ++ ")")) := by
  by_cases h : f = 1 <;> simp [execute, call, referenceFn, exec, eval, initial, Frame.bind,
    scalar, guard, textOf, h, List.mapM_cons, String.intercalate_cons_cons, String.append_assoc]

end MobsPySource.CoefficientBinding
