import MobsPy.Stoichiometry
import MobsPySource.CountStoichiometry

/-! Relate the two dictionaries computed for a reaction to the firing law on
its ungrouped rows. Dictionary iteration order plays no role in this law. -/

namespace MobsPySource.ReactionFiring

open PythonFragment MobsPy.Stoichiometry CountStoichiometry

abbrev SideInput := List (Entry String)

/-- Interpret a bare name as a row with multiplicity one. -/
def rows (side : SideInput) : Side := side.map fun e => (e.weight, e.species)

def countSide (side : SideInput) : Option (Dict String) :=
  runDict implementation [.list (side.map Entry.value)]

private theorem sum_weights (side : SideInput) (s : String) :
    (weights side s).sum = copies (rows side) s := by
  induction side with
  | nil => rfl
  | cons e es ih =>
    by_cases h : s = e.species
    · simpa [weights, rows, copies, h] using ih
    · simpa [weights, rows, copies, h, Ne.symm h] using ih

theorem expected_copies (side : SideInput) (s : String) :
    (expected side s).getD 0 = (copies (rows side) s : Int) := by
  rw [← sum_weights]
  unfold expected
  cases weights side s <;> simp

/-- Every Python execution succeeds and the dictionary lookup, with absent
species counted as zero, gives the multiplicity in the original rows. -/
theorem countSide_copies (side : SideInput) :
    ∃ d, countSide side = some d ∧ ∀ s, (d s).getD 0 = (copies (rows side) s : Int) := by
  exact ⟨expected side, count_stoichiometry_correct side, expected_copies side⟩

/-- For every state, the two returned dictionaries give both the enabling
condition and the signed change of every species after one firing. -/
theorem counted_fire_iff (reactants products : SideInput) :
    ∃ r p, countSide reactants = some r ∧ countSide products = some p ∧
      ∀ before after : State, fire ⟨rows reactants, rows products⟩ before = some after ↔
        (∀ s, (r s).getD 0 ≤ (before s : Int)) ∧
        ∀ s, (after s : Int) = before s + ((p s).getD 0 - (r s).getD 0) := by
  obtain ⟨r, hr, totalsR⟩ := countSide_copies reactants
  obtain ⟨p, hp, totalsP⟩ := countSide_copies products
  refine ⟨r, p, hr, hp, fun before after => ?_⟩
  simp only [fire_iff, Enabled, change, totalsR, totalsP, Int.ofNat_le]

end MobsPySource.ReactionFiring
