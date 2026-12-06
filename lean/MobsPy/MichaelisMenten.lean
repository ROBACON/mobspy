import MobsPy.MassAction

/-! A translation validator for the single-substrate Michaelis–Menten kinetic law.
The unit of the Michaelis constant determines the substrate input. The unit
of the maximum rate independently determines the conversion to extent/time. -/

namespace MobsPy.MichaelisMenten

open MassAction (Variable SourceRateUnit symbolValue)

inductive SubstrateUnit where
  | amount
  | concentration

structure Parameters where
  substrate : String
  substrateUnit : SubstrateUnit
  maximumUnit : SourceRateUnit
  km : Rat
  vmax : Rat

/-- Arithmetic in the exported MathML fragment. Division at zero is undefined. -/
inductive Formula where
  | product (term : MassAction.Expr)
  | add (left right : Formula)
  | div (left right : Formula)
  | mul (left right : Formula)

def Formula.eval (value : Variable → Rat) : Formula → Option Rat
  | .product term => some (term.eval value)
  | .add l r => return (← l.eval value) + (← r.eval value)
  | .mul l r => return (← l.eval value) * (← r.eval value)
  | .div l r => do
    let a ← l.eval value
    let b ← r.eval value
    if b = 0 then none else some (a / b)

private def inputs (p : Parameters) : List Variable :=
  match p.substrateUnit with
  | .amount => [.species p.substrate, .compartment]
  | .concentration => [.species p.substrate]

private def checkFraction (p : Parameters) : Formula → Bool
  | .div (.product num) (.add (.product km) (.product substrate)) =>
      MassAction.checkFactors (inputs p) p.vmax num &&
      MassAction.checkFactors [] p.km km &&
      MassAction.checkFactors (inputs p) 1 substrate
  | _ => false

def check (p : Parameters) (law : Formula) : Bool :=
  match p.maximumUnit, law with
  | .amountPerTime, f => checkFraction p f
  | .concentrationPerTime, .mul f (.product v) =>
      checkFraction p f && MassAction.checkFactors [.compartment] 1 v
  | .concentrationPerTime, _ => false

/-- The substrate value in the units of Kₘ. -/
def substrateValue (unit : SubstrateUnit) (n v : Rat) : Rat :=
  match unit with
  | .amount => n
  | .concentration => n / v

private theorem substrate_correct (p : Parameters) (v : Rat) (hv : 0 < v) (amount : String → Rat) :
    ((inputs p).map (symbolValue v amount)).prod =
      substrateValue p.substrateUnit (amount p.substrate) v := by
  cases h : p.substrateUnit <;> simp [h, inputs, substrateValue, symbolValue,
    Rat.div_mul_cancel (Rat.ne_of_gt hv)]

private theorem fraction_correct (p : Parameters) (f : Formula) (ok : checkFraction p f = true)
    (value : Variable → Rat) (den : p.km + ((inputs p).map value).prod ≠ 0) :
    f.eval value = some (p.vmax * ((inputs p).map value).prod /
      (p.km + ((inputs p).map value).prod)) := by
  unfold checkFraction at ok
  split at ok
  · simp only [Bool.and_eq_true] at ok
    obtain ⟨⟨num, km⟩, substrate⟩ := ok
    simp [Formula.eval, MassAction.accepted_product num, MassAction.accepted_product km,
      MassAction.accepted_product substrate, den]
  · contradiction

/-- Every accepted expression is defined and gives the prescribed extent rate.
This holds for any positive volume and Kₘ, and any nonnegative substrate amount. -/
theorem accepted_rate (p : Parameters) (law : Formula) (ok : check p law = true)
    (v : Rat) (hv : 0 < v) (amount : String → Rat) (hn : 0 ≤ amount p.substrate)
    (hk : 0 < p.km) :
    let x := substrateValue p.substrateUnit (amount p.substrate) v
    law.eval (symbolValue v amount) = some (p.maximumUnit.extentRate (p.vmax * x / (p.km + x)) v) := by
  have hx : 0 ≤ substrateValue p.substrateUnit (amount p.substrate) v := by
    cases p.substrateUnit <;> simp only [substrateValue]
    · exact hn
    · rw [Rat.div_def]; exact Rat.mul_nonneg hn (Rat.le_of_lt (Rat.inv_pos.mpr hv))
  have den : p.km + ((inputs p).map (symbolValue v amount)).prod ≠ 0 := by
    rw [substrate_correct p v hv amount]
    grind
  unfold check at ok
  split at ok
  · rename_i h
    simpa [h, SourceRateUnit.extentRate, substrate_correct p v hv amount] using
      fraction_correct p _ ok (symbolValue v amount) den
  · rename_i f vol h
    simp only [Bool.and_eq_true] at ok
    obtain ⟨fraction, factor⟩ := ok
    simp [Formula.eval, fraction_correct p f fraction _ den, MassAction.accepted_product factor,
      h, SourceRateUnit.extentRate, substrate_correct p v hv amount, symbolValue, Rat.mul_comm]
  · contradiction

/-- At fixed substrate concentration and fixed maximum concentration rate, the
extent rate is proportional to the compartment volume. -/
theorem at_fixed_concentration (s : String) (km vmax c : Rat) (law : Formula)
    (ok : check ⟨s, .concentration, .concentrationPerTime, km, vmax⟩ law = true)
    (hk : 0 < km) (hc : 0 ≤ c) (v : Rat) (hv : 0 < v) (amount : String → Rat)
    (initial : amount s = c * v) :
    law.eval (symbolValue v amount) = some (v * (vmax * c / (km + c))) := by
  have hn : 0 ≤ amount s := initial ▸ Rat.mul_nonneg hc (Rat.le_of_lt hv)
  simpa [substrateValue, SourceRateUnit.extentRate, initial, Rat.mul_div_cancel (Rat.ne_of_gt hv)]
    using accepted_rate _ law ok v hv amount hn hk

end MobsPy.MichaelisMenten
