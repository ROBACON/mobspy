import MobsPySource.MassAction
import MobsPy.FlatProduct

/-! Rates of the product read from the extracted Python renderer. Both the
deterministic and stochastic conclusions concern the same generated law. -/

namespace MobsPySource.MassAction
open ReactantFactors MobsPy.MassAction MobsPy.RateUnits MobsPy.StochasticMassAction
open MobsPy.ParticleUnits MobsPy.FlatProduct

/-- The coefficient and the compartment have their own tokens. In SBML the
species names must be declared identifiers and the scalar token must denote k. -/
structure Names (xs : List String) (c : String) : Prop where
  coefficient : separated c ∧ c ≠ "c1"
  species : ∀ s ∈ xs, separated s ∧ s ≠ "c1" ∧ s ≠ c

/-- Read exactly the text returned by the execution of the Python function. -/
def generated (xs : List String) (c : String) (count : Bool) (k : Rat) : Option Expr := do
  let .string text ← render xs c count | none
  return read c k text

private theorem generated_checked (xs : List String) (c : String) (count : Bool) (k : Rat)
    (names : Names xs c) :
    ∃ law, generated xs c count k = some law ∧
      (if count then checkCount else check) (reaction xs).reactants k law = true := by
  refine ⟨read c k (" * ".intercalate (tokens xs c count)), ?_, ?_⟩
  · simp [generated, render_correct]
  · have h := read_checked (grouped xs) c k (if count then xs.length else 1) names.coefficient
        (fun s hs => names.species s ((grouped_perm xs).mem_iff.mp hs))
    cases count <;> simpa [tokens, checkCount, check, variables, order_eq] using h

/-- A concentration coefficient k in native units gives the deterministic extent
rate and, after stochastic correction, the propensity at every integer state. -/
theorem concentration_rates (xs : List String) (c : String) (names : Names xs c) (k : Rat) :
    ∃ law, generated xs c false k = some law ∧
      (∀ (v : Positive) (a : String → Rat), law.eval (symbolValue v.val a) =
        v.val * k * reactantProduct (reaction xs).reactants (fun s => a s / v.val)) ∧
      (∀ (p v : Positive) (n : Counts),
        correctedFlux (reaction xs) n (p.val * law.eval (symbolValue v.val (amounts p n))) =
          combinationRate (reaction xs) (countCoefficient (reaction xs) k (p.val * v.val)) *
          eligible (reaction xs) n) := by
  obtain ⟨law, run, ok⟩ := generated_checked xs c false k names
  exact ⟨law, run, accepted_rate _ _ _ ok, fun p v n =>
    accepted_concentration_propensity _ _ _ _ _ _ ok⟩

/-- A particle-count coefficient k is converted to the native amount unit
before rendering. The same text yields both the native deterministic extent
rate and the corrected propensity for every positive volume. -/
theorem count_rates (xs : List String) (c : String) (names : Names xs c) (k : Rat) (p : Positive) :
    let native := k * p.val ^ xs.length / p.val
    ∃ law, generated xs c true native = some law ∧
      (∀ (v : Positive) (a : String → Rat), law.eval (symbolValue v.val a) =
        k * reactantProduct (reaction xs).reactants (fun s => p.val * a s) / p.val) ∧
      (∀ (v : Positive) (n : Counts),
        correctedFlux (reaction xs) n (p.val * law.eval (symbolValue v.val (amounts p n))) =
          combinationRate (reaction xs) k * eligible (reaction xs) n) := by
  obtain ⟨law, run, ok⟩ := generated_checked xs c true (k * p.val ^ xs.length / p.val) names
  rw [← order_eq xs] at ok
  exact ⟨law, run, count_rate_in_native_units _ _ _ _ ok, fun v n =>
    accepted_count_propensity _ _ _ _ _ _ ok⟩

end MobsPySource.MassAction
