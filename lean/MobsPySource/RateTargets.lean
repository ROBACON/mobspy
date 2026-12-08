import MobsPySource.ParameterRates

/-! The two Python routes choose the same native Pint target. A unit here
is a monomial in formal native units. Consequently equality retains the
chosen unit scale, e.g. millimoles versus moles. -/

namespace MobsPySource.RateTargets
open PythonFragment CoefficientBinding ParameterRates MobsPy.ParticleUnits MobsPy.ParameterProduct
open MobsPy.MassAction MobsPy.StochasticMassAction

abbrev UnitPowers := String → Int

structure NativeUnits where
  time : UnitPowers
  volume : UnitPowers
  amount : UnitPowers

inductive Shape (m : Nat) where
  | particles
  | particleConcentration
  | molarConcentration
  | amountSource (zeroOrder : m = 0)

def Shape.dimensions {m : Nat} : Shape m → Dimensions
  | .particles => ⟨false, true, true⟩
  | .particleConcentration => ⟨false, m == 1, m == 1⟩
  | .molarConcentration => ⟨m != 1, m == 1, m == 1⟩
  | .amountSource _ => ⟨true, false, true⟩

def Shape.volumePower {m : Nat} : Shape m → Int
  | .particles | .amountSource _ => 0
  | .particleConcentration | .molarConcentration => (m : Int) - 1

def rateFn : Function := pythonFromFile% "../../mobspy/units/scaling.py" "rate_target"
def parameterFn : Function := pythonFromFile% "../../mobspy/units/scaling.py" "parameter_target"

def literalUnit {m : Nat} (s : Shape m) (u : NativeUnits) :=
  execute rateFn [.unit u.time, .unit u.volume, .unit (if s.dimensions.substance then u.amount else fun _ => 0),
    .integer m, .boolean (countBasis s.dimensions m)]

def parameterUnit {m : Nat} (s : Shape m) (u : NativeUnits) :=
  execute parameterFn [.unit u.time, .unit u.volume, .unit u.amount, .finiteFloat (-1),
    .finiteFloat (s.volumePower : Rat), .finiteFloat (s.dimensions.substancePower m : Rat)]

private theorem rate_target_eval (time volume amount : UnitPowers) (order : Int) (count : Bool) :
    execute rateFn [.unit time, .unit volume, .unit amount, .integer order, .boolean count] =
      some (.unit (if count then fun i => amount i - time i
        else fun i => (volume i - amount i) * (order - 1) - time i)) := by
  cases count <;> rfl

theorem same_target {m : Nat} (s : Shape m) (u : NativeUnits) :
    ∃ target, literalUnit s u = some (.unit target) ∧ parameterUnit s u = some (.unit target) := by
  let dims := s.dimensions
  let vp := s.volumePower
  refine ⟨fun i => -(u.time i) + u.volume i * vp + u.amount i * dims.substancePower m, ?_, ?_⟩
  · cases s <;> (try subst m) <;> (try by_cases hm : m = 1) <;>
      simp_all [literalUnit, rate_target_eval, countBasis, vp, dims, Shape.dimensions, Shape.volumePower,
        Dimensions.substancePower, Int.sub_mul, Int.mul_sub] <;> try funext i <;> grind
  · simp [parameterUnit, execute, call, parameterFn, exec, eval, initial, Frame.bind,
      integralExponent, guard, vp, dims]

/-- The parameter stores its original magnitude times the positive scale of
one original unit. Binding divides by that scale before asking Pint to convert. -/
theorem recover_magnitude (q : Rat) (scale : Positive) : q * scale.val / scale.val = q :=
  Rat.mul_div_cancel (Rat.ne_of_gt scale.property)

/-- For each supported declaration, replacing a literal quantity by a parameter
with that quantity preserves the deterministic extent rate and the stochastic
propensity. Conversion of a given magnitude into a given unit is abstract. -/
theorem substitution_in_native_units {xs : List String} (shape : Shape xs.length)
    (units : NativeUnits) (convert : Rat → UnitPowers → Rat) (q : Rat) (storeScale : Positive)
    (name : String) (decimal : Rat → String) (u : AmountUnit) (a : Positive) :
    ∃ target out lit sym, literalUnit shape units = some (.unit target) ∧
      parameterUnit shape units = some (.unit target) ∧
      compilePair xs name decimal u shape.dimensions a (convert q target)
        (convert (q * storeScale.val / storeScale.val) target) = some out ∧
      out.literal = lit.map (text decimal name) ∧ out.symbolic = text decimal name sym ∧
      (∀ (v : Positive) (amount : String → Rat),
        let env := symbolValue v.val amount
        optionalValue out.bound env lit = value out.bound env sym) ∧
      (∀ (p v : Positive) (n : Counts),
        let env := symbolValue v.val (amounts p n)
        let corrected := correctedFlux (ReactantFactors.reaction xs) n
        corrected (p.val * optionalValue out.bound env lit) = corrected (p.val * value out.bound env sym)) := by
  obtain ⟨target, hl, hp⟩ := same_target shape units
  obtain ⟨out, lit, sym, h⟩ := parameter_substitution xs name decimal u shape.dimensions a (convert q target)
  rw [recover_magnitude]
  exact ⟨target, out, lit, sym, hl, hp, h⟩

end MobsPySource.RateTargets
