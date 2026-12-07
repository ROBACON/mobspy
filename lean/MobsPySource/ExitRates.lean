import MobsPySource.TransitionRates

/-! The holding-time rate of the particle state. Every channel must have a
defined nonnegative propensity, and every positive-rate channel must be able
to fire. Only firings that change the particle state shorten its holding time. -/
namespace MobsPySource.ExitRates
open MobsPy MobsPy.StochasticMassAction TransitionRates

def Valid (n : Counts) (r : Stoichiometry.Reaction) (rate : Option Rat) : Prop :=
  ∃ q, rate = some q ∧ 0 ≤ q ∧ (0 < q → ∃ t, Stoichiometry.fire r n = some t)

/-- The summand in the mathematical exit rate, used only at valid states. -/
noncomputable def weight (n : Counts) (r : Stoichiometry.Reaction) (rate : Option Rat) : Rat := by
  classical
  exact if ∃ t, Stoichiometry.fire r n = some t ∧ t ≠ n then rate.getD 0 else 0

open Classical in
private theorem exit_contribution (n : Counts) (r : Stoichiometry.Reaction) (rate : Option Rat) :
    contribution n (· ≠ n) r rate =
      (if Valid n r rate then some (weight n r rate) else none) := by
  classical
  cases rate with
  | none => simp [contribution, Valid]
  | some q =>
    by_cases zero : q = 0
    · subst q; simp [contribution, Valid, weight]
    · by_cases pos : 0 < q
      · cases fire : Stoichiometry.fire r n with
        | none => simp [contribution, Valid, zero, pos, fire]
        | some t =>
          by_cases same : t = n <;> simp [contribution, Valid, weight, zero, pos,
            Rat.le_of_lt pos, fire, same, guard]
      · have neg : ¬ 0 ≤ q := by grind
        simp [contribution, Valid, zero, pos, neg, guard] <;> rfl

noncomputable def exitRate (env : Environment) (table : List (Channel α))
    (rate : Environment → Channel α → Option Rat) :=
  aggregate env (· ≠ env.counts) table rate

/-- Defined exactly on valid states. Its value sums each state-changing channel
once, even when several channels have the same successor. -/
theorem exitRate_eq_some_iff (env : Environment) (table : List (Channel α))
    (rate : Environment → Channel α → Option Rat) (total : Rat) :
    exitRate env table rate = some total ↔
      (∀ c ∈ table, Valid env.counts c.reaction (rate env c)) ∧
      total = (table.map fun c => weight env.counts c.reaction (rate env c)).sum := by
  classical
  induction table generalizing total with
  | nil => simp [exitRate, aggregate, sumRates, eq_comm]
  | cons c cs ih =>
    change (do return (← contribution env.counts (· ≠ env.counts) c.reaction (rate env c)) +
      (← exitRate env cs rate)) = some total ↔ _
    rw [exit_contribution]
    by_cases good : Valid env.counts c.reaction (rate env c)
    · cases tail : exitRate env cs rate with
      | none =>
        have bad : ¬ ∀ x ∈ cs, Valid env.counts x.reaction (rate env x) := by
          intro h
          have := (ih _).2 ⟨h,rfl⟩
          simp [tail] at this
        simp [good, bad]
      | some q =>
        obtain ⟨ok, rfl⟩ := (ih q).1 tail
        simp [good]
        exact ⟨fun h => ⟨ok,h.symm⟩, fun h => h.2.symm⟩
    · simp [good]

theorem defined_iff (env : Environment) (table : List (Channel α))
    (rate : Environment → Channel α → Option Rat) :
    (∃ q, exitRate env table rate = some q) ↔ ∀ c ∈ table, Valid env.counts c.reaction (rate env c) :=
  ⟨fun ⟨q,h⟩ => ((exitRate_eq_some_iff _ _ _ q).1 h).1,
   fun h => ⟨_,(exitRate_eq_some_iff _ _ _ _).2 ⟨h,rfl⟩⟩⟩

private theorem weight_nonneg {n r q} (valid : Valid n r q) : 0 ≤ weight n r q := by
  obtain ⟨a,rfl,ha,_⟩ := valid
  unfold weight; split <;> simp_all

private theorem sum_nonneg_and_zero_iff {xs : List Rat} (nonneg : ∀ x ∈ xs, 0 ≤ x) :
    0 ≤ xs.sum ∧ (xs.sum = 0 ↔ ∀ x ∈ xs, x = 0) := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    have hx := nonneg x (by simp)
    obtain ⟨hs, zero⟩ := ih (fun y hy => nonneg y (by simp [hy]))
    refine ⟨Rat.add_nonneg hx hs, ?_⟩
    simp only [List.sum_cons, List.forall_mem_cons, ← zero]
    grind

/-- At a valid absorbing state every positive-rate reaction is a self-firing.
A zero-rate channel may lack reactants. An invalid channel rules out absorption. -/
theorem absorbing_iff (env : Environment) (table : List (Channel α))
    (rate : Environment → Channel α → Option Rat) :
    exitRate env table rate = some 0 ↔ ∀ c ∈ table, ∃ q, rate env c = some q ∧
      0 ≤ q ∧ (0 < q → Stoichiometry.fire c.reaction env.counts = some env.counts) := by
  classical
  rw [exitRate_eq_some_iff]
  constructor
  · rintro ⟨valid, total⟩ c hc
    have nonneg : ∀ w ∈ table.map (fun x => weight env.counts x.reaction (rate env x)), 0 ≤ w := by
      simpa only [List.forall_mem_map] using fun x hx => weight_nonneg (valid x hx)
    have zero := (sum_nonneg_and_zero_iff nonneg).2.1 total.symm _ (List.mem_map_of_mem hc)
    obtain ⟨q,hq,hn,feasible⟩ := valid c hc
    refine ⟨q,hq,hn,fun pos => ?_⟩
    obtain ⟨t,fire⟩ := feasible pos
    by_cases same : t = env.counts
    · simpa [same] using fire
    · simp [weight, fire, same, hq] at zero
      grind
  · intro h
    constructor
    · intro c hc
      obtain ⟨q,hq,hn,self⟩ := h c hc
      exact ⟨q,hq,hn,fun pos => ⟨_,self pos⟩⟩
    · suffices allZero : ∀ w ∈ table.map (fun c => weight env.counts c.reaction (rate env c)), w = 0 by
        exact ((sum_nonneg_and_zero_iff (fun w hw => by simp [allZero w hw])).2.2 allZero).symm
      intro w hw
      obtain ⟨c,hc,rfl⟩ := List.mem_map.mp hw
      obtain ⟨q,hq,hn,self⟩ := h c hc
      by_cases zero : q = 0
      · simp [weight,hq,zero]
      · have pos : 0 < q := by grind
        simp [weight,self pos]

end MobsPySource.ExitRates
