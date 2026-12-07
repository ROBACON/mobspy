import MobsPy.ReactantAvailability
import MobsPySource.StochasticRateUnits

/-! Availability for the arithmetic kinetic law emitted by the Python renderer. -/
namespace MobsPySource.ReactantAvailability

open MobsPy.ArithmeticRates MobsPy.MassAction MobsPy.ParticleUnits MobsPy.ReactantAvailability
open MobsPy.StochasticMassAction MobsPy.StochasticRateUnits MobsPySource.StochasticRateUnits

/-- In particular, A + A cannot fire at N = 1 even if the rendered law is
positive there. The conclusion holds for every defined arithmetic law. -/
theorem rendered_repeated_shortage (rs : List Reactant) (r : Reactant) (member : r ∈ rs)
    (repeated : 2 ≤ r.multiplicity) (n : Counts) (short : n r.species < r.multiplicity)
    (p v : Positive) (k : String → Rat) (x : Export) (perVolume : Bool)
    (bindings : Bindings x (state p v n k)) {h : Rat}
    (defined : x.resolved.eval (state p v n k).read = some h) :
    ∃ law q, generated x.expression x.decimal x.useAmounts perVolume = some (.string law) ∧
      ExtentValue x.read law q ∧ eventRate rs n p q = 0 := by
  obtain ⟨law, emitted, value⟩ := render_extent x _ bindings perVolume defined
  exact ⟨law, _, emitted, value, repeated_shortage rs r member repeated n short p _⟩

/-- For a product of substrate saturation factors, each singly consumed reactant
must have its own factor. Repeated reactants need no such premise. Under these
conditions a shortage of any reactant disables the rendered reaction. -/
theorem rendered_saturation_shortage (rs : List Reactant) (ss : List Substrate) (vmax : String)
    (x : Export) (shape : x.expression = saturating vmax ss) (perVolume : Bool)
    (n : Counts) (p v : Positive) (k : String → Rat) (bindings : Bindings x (state p v n k))
    (positive : ∀ s ∈ ss, 0 < k s.km)
    (covered : ∀ r ∈ rs, r.multiplicity = 1 → ∃ s ∈ ss, s.name = r.species)
    (r : Reactant) (member : r ∈ rs) (short : n r.species < r.multiplicity) :
    ∃ law q, generated x.expression x.decimal x.useAmounts perVolume = some (.string law) ∧
      ExtentValue x.read law q ∧ eventRate rs n p q = 0 := by
  obtain ⟨h, evalTree, vanishes⟩ := saturating_defined vmax ss (inputMode x.useAmounts) p v n k positive
  have defined : x.resolved.eval (state p v n k).read = some h := by
    simpa [Export.resolved, shape] using evalTree
  by_cases repeated : 2 ≤ r.multiplicity
  · exact rendered_repeated_shortage rs r member repeated n short p v k x perVolume bindings defined
  · have one : r.multiplicity = 1 := by omega
    obtain ⟨s, hs, same⟩ := covered r member one
    have zero := vanishes s hs (by rw [same]; omega)
    obtain ⟨law, emitted, value⟩ := render_extent x _ bindings perVolume defined
    refine ⟨law, _, emitted, value, ?_⟩
    cases perVolume <;> simp [extentRate, zero, eventRate, Rat.max_def]

end MobsPySource.ReactantAvailability
