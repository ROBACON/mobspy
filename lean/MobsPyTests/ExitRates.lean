import MobsPySource.ParticlePaths

/-! Regression tests for holding times, including the final observation. -/
namespace MobsPyTests.ExitRates
open MobsPy MobsPy.StochasticMassAction MobsPySource.TransitionRates MobsPySource.ParticlePaths

private def env (n : Counts) : Environment :=
  ⟨⟨1,by decide⟩, ⟨1,by decide⟩, n, fun _ => 0, fun _ => none, toString⟩

private def empty : Counts := fun _ => 0
private def oneA : Counts := fun s => if s = "A" then 1 else 0
private def oneB : Counts := fun s => if s = "B" then 1 else 0

private def unary (product : String) (law : SourceLaw) : Channel SourceLaw :=
  ⟨[⟨"A",1⟩],[(1,product)],law⟩

private def constantFive : SourceLaw := .custom false (.atom (.number (.integer 5)))

private noncomputable def terminal (cs : List (Channel SourceLaw)) (n : Counts) :=
  (pathFactors env cs sourceRate n []).map Factors.finalExit

private theorem terminal_eq (cs : List (Channel SourceLaw)) (n : Counts) :
    terminal cs n = MobsPySource.ExitRates.exitRate (env n) cs sourceRate := final_exit ..

@[simp] private theorem env_counts (n : Counts) : (env n).counts = n := rfl

-- At zero A the mass-action channel is inactive. The constant law still requests a firing.
example : terminal [unary "B" (.mass true 5)] empty = some 0 := by
  rw [terminal_eq]
  have h : sourceRate (env empty) (unary "B" (.mass true 5)) = some 0 := by decide +kernel
  simp [MobsPySource.ExitRates.exitRate, aggregate, sumRates, h, contribution, Rat.add_zero]

example : terminal [unary "B" constantFive] empty = none := by
  rw [terminal_eq]
  have h : sourceRate (env empty) (unary "B" constantFive) = some 5 := by decide +kernel
  have blocked : Stoichiometry.fire (unary "B" constantFive).reaction empty = none := rfl
  simp [MobsPySource.ExitRates.exitRate, aggregate, sumRates, contribution, h, blocked] <;> decide +kernel

-- An empty inventory is absorbing. A division by zero remains undefined
-- even when no reaction has enough reactants.
example : terminal [] empty = some 0 := by rw [terminal_eq]; rfl

private def reciprocal : Channel SourceLaw :=
  unary "B" (.custom false (.binary .div (.atom (.number (.integer 1))) (.atom (.species "A" .count))))

example : terminal [reciprocal] empty = none := by
  have undefined : sourceRate (env empty) reciprocal = none := by decide +kernel
  rw [terminal_eq]
  simp [MobsPySource.ExitRates.exitRate, aggregate, sumRates, contribution, undefined]

private theorem fires (law : SourceLaw) :
    Stoichiometry.fire (unary "B" law).reaction oneA = some oneB := by
  apply (Stoichiometry.fire_iff ..).2
  constructor <;> intro s <;>
    by_cases a : s = "A" <;> by_cases b : s = "B" <;>
    simp_all [Stoichiometry.copies, Stoichiometry.change, unary, Channel.reaction, oneA, oneB]

private theorem selfFires :
    Stoichiometry.fire (unary "A" constantFive).reaction oneA = some oneA := by
  apply (Stoichiometry.fire_iff ..).2
  constructor <;> intro s <;> by_cases a : s = "A" <;>
    simp [Stoichiometry.copies, Stoichiometry.change, unary, Channel.reaction, oneA, a]

-- Both A → B rows shorten the holding time. The positive A → A row contributes zero.
example : terminal [unary "B" constantFive, unary "A" constantFive, unary "B" constantFive] oneA =
    some 10 := by
  have q (product : String) : sourceRate (env oneA) (unary product constantFive) = some 5 := by
    change sourceRate (env oneA) (unary "B" constantFive) = some 5
    decide +kernel
  have diff : oneB ≠ oneA := fun h => by have := congrFun h "A"; contradiction
  rw [terminal_eq]
  simp [MobsPySource.ExitRates.exitRate, aggregate, sumRates, contribution, q, fires, selfFires, diff, guard]
  decide +kernel

-- The first firing is feasible. At the final state the same law is positive with no A left.
example : pathFactors env [unary "B" constantFive] sourceRate oneA [oneB] = none := by
  apply invalid_suffix
  have q : sourceRate (env oneB) (unary "B" constantFive) = some 5 := by decide +kernel
  have blocked : Stoichiometry.fire (unary "B" constantFive).reaction oneB = none := rfl
  have h := terminal_eq [unary "B" constantFive] oneB
  simp [MobsPySource.ExitRates.exitRate, aggregate, sumRates, contribution, q, blocked] at h
  change (pathFactors env _ sourceRate oneB []).map Factors.finalExit = _ at h
  cases result : pathFactors env [unary "B" constantFive] sourceRate oneB [] <;> simp_all

end MobsPyTests.ExitRates
