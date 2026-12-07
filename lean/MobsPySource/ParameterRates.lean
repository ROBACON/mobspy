import MobsPy.ParameterProduct
import MobsPySource.CoefficientBinding
import MobsPySource.MassActionRates

/-! Substitution of a unit-bearing parameter for a literal mass-action
coefficient, for an arbitrary fixed model context. -/

namespace MobsPySource.ParameterRates
open MobsPy.ParticleUnits MobsPy.ParameterProduct MobsPy.StochasticMassAction
open MobsPy.MassAction PythonFragment CoefficientBinding ReactantFactors

/-- Answers supplied by dimensional analysis of an accepted quantity. -/
structure Dimensions where
  substance : Bool
  inverseTime : Bool
  amountPerTime : Bool

/-- A rate coefficient with an explicit substance dimension has power 1 − m.
The zero-order amount/time case has power one as well. -/
def Dimensions.substancePower (d : Dimensions) (m : Nat) : Int :=
  if d.substance then 1 - (m : Int) else 0

def countBasis (d : Dimensions) (m : Nat) := d.inverseTime || (m == 0 && d.amountPerTime)

def itemModel : AmountUnit → Bool
  | .items => true
  | .substance _ => false

/-- The factor left at the use site after binding all explicit dimensions. -/
def useFactor (u : AmountUnit) (d : Dimensions) (m : Nat) : Rat :=
  match u with
  | .items => 1
  | .substance p => if d.substance then 1 else p.val ^ m / p.val

private def runFactor (u : AmountUnit) (d : Dimensions) (m : Nat) : Option (Value String) :=
  match u with
  | .items => some (.finiteFloat 1)
  | .substance p => if d.substance || m == 1 then some (.finiteFloat 1)
      else execute factorFn [.finiteFloat p.val, .integer m]

private theorem factor_eq (u : AmountUnit) (d : Dimensions) (m : Nat) :
    runFactor u d m = some (.finiteFloat (useFactor u d m)) := by
  cases u with
  | items => rfl
  | substance p =>
    by_cases h : m = 1 <;> cases hs : d.substance <;>
      simp [runFactor, useFactor, h, hs, particle_factor_correct, Rat.div_def, Rat.mul_inv_cancel _ (Rat.ne_of_gt p.property)]

def parameterTerm (f : Rat) : Factor :=
  if f = 1 then .parameter else .group (.times (.group .parameter) (.number f))

private def publicGrouping (f : Rat) (t : Factor) :=
  if f = 1 then t else Factor.group t

/-- Exported kinetics strings and the parameter's assigned numerical value. -/
structure Output where
  literal : Option String
  symbolic : String
  bound : Rat

/-- Compose the extracted coefficient functions and renderer. The parameter
wrapper encloses a compound coefficient once more before passing it on.
Both inputs use the same explicit native-unit conversion from Pint. -/
def compilePair (xs : List String) (name : String) (decimal : Rat → String)
    (u : AmountUnit) (d : Dimensions) (avogadro : Positive) (literalMagnitude parameterMagnitude : Rat) : Option Output := do
  let m := xs.length
  let .boolean counts ← execute basisFn [.integer m, .boolean d.inverseTime, .boolean d.amountPerTime] | none
  let .finiteFloat f ← runFactor u d m | none
  let .finiteFloat k ← execute literalFn [.finiteFloat literalMagnitude, .finiteFloat f, .integer m,
    .boolean (itemModel u && d.substance), .finiteFloat avogadro.val] | none
  let .finiteFloat b ← execute bindingFn [.finiteFloat parameterMagnitude, .finiteFloat (d.substancePower m : Rat),
    .boolean (itemModel u), .finiteFloat avogadro.val] | none
  let .string ref ← execute referenceFn [.string name, .finiteFloat f] decimal | none
  let literal ← if k = 0 then pure none else do
    let .string t ← MassAction.render xs (decimal k) counts | none
    pure (some t)
  let .string s ← MassAction.render xs (if f = 1 then ref else "(" ++ ref ++ ")") counts | none
  return ⟨literal, s, b⟩

private def boundMagnitude (u : AmountUnit) (d : Dimensions) (a : Positive) (m : Nat) (b : Rat) :=
  b * (if itemModel u then a.val ^ d.substancePower m else 1)

private theorem literal_eq (u : AmountUnit) (d : Dimensions) (a : Positive) (m : Nat) (b : Rat) :
    b * (if itemModel u && d.substance then useFactor u d m * a.val ^ (1 - (m : Int)) else useFactor u d m) =
      boundMagnitude u d a m b * useFactor u d m := by
  cases u <;> cases hs : d.substance <;>
    simp [hs, itemModel, boundMagnitude, Dimensions.substancePower, useFactor]

/-- For every reactant list the literal and parameter laws give the same extent rate at
all amounts and positive volumes, and the same corrected propensity at all integer states.
The supplied decimal printer denotes its argument and names resolve to their declared symbols. -/
theorem parameter_substitution (xs : List String) (name : String) (decimal : Rat → String)
    (u : AmountUnit) (d : Dimensions) (a : Positive) (b : Rat) :
    ∃ (out : Output) (lit : Option (List Factor)) (sym : List Factor),
      compilePair xs name decimal u d a b b = some out ∧
      out.literal = lit.map (text decimal name) ∧ out.symbolic = text decimal name sym ∧
      (∀ (v : Positive) (amount : String → Rat),
        optionalValue out.bound (symbolValue v.val amount) lit = value out.bound (symbolValue v.val amount) sym) ∧
      (∀ (p v : Positive) (n : Counts),
        let env := symbolValue v.val (amounts p n)
        correctedFlux (reaction xs) n (p.val * optionalValue out.bound env lit) =
          correctedFlux (reaction xs) n (p.val * value out.bound env sym)) := by
  let f := useFactor u d xs.length
  let bound := boundMagnitude u d a xs.length b
  let k := bound * f
  let n := if countBasis d xs.length then xs.length else 1
  let par := publicGrouping f (parameterTerm f)
  let lit := product (grouped xs) (.number k) n
  let sym := product (grouped xs) par n
  have same (env : Variable → Rat) : value bound env lit = value bound env sym := by
    apply substitute
    by_cases h : f = 1 <;> simp [par, publicGrouping, h, Factor.value, k, parameterTerm]
  let emitted := if k = 0 then none else some lit
  have actual (env : Variable → Rat) : optionalValue bound env emitted = value bound env sym := by
    rw [← same]
    by_cases hz : k = 0 <;> simp [emitted, hz, optionalValue, lit, zero_product]
  refine ⟨⟨emitted.map (text decimal name), text decimal name sym, bound⟩, emitted, sym, ?_, rfl, rfl,
    fun v amount => actual (symbolValue v.val amount), fun p v state =>
      congrArg (fun rate => correctedFlux (reaction xs) state (p.val * rate))
        (actual (symbolValue v.val (amounts p state)))⟩
  simp only [compilePair, basis_correct, factor_eq, literal_correct, binding_correct, reference_correct,
    MassAction.render_correct, Option.bind_eq_bind, Option.bind_some, pure]
  rw [literal_eq]
  rw [← show k = boundMagnitude u d a xs.length b * useFactor u d xs.length from rfl]
  simp only [← show f = useFactor u d xs.length from rfl,
    ← show bound = b * (if itemModel u then a.val ^ d.substancePower xs.length else 1) from rfl]
  by_cases hf : f = 1 <;> by_cases hz : k = 0 <;>
    simp [emitted, lit, sym, product_text, MassAction.tokens, n, par, publicGrouping, parameterTerm,
      Factor.text, countBasis, hf, hz, String.append_assoc,
      show ∀ z : String, "((" ++ z = "(" ++ ("(" ++ z) from fun z => @String.append_assoc "(" "(" z]

end MobsPySource.ParameterRates
