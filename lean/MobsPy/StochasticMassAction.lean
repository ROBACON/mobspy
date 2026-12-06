import MobsPy.Combinatorics
import MobsPy.ParticleUnits
import MobsPy.RateUnits

/-! Stochastic mass action in a fixed compartment. COPASI's correction to
a deterministic particle flux replaces sampling with replacement by sampling
without replacement. The theorems below specify that correction in exact
arithmetic. The runtime tests read the actual propensity from COPASI. -/

namespace MobsPy.StochasticMassAction

open MassAction RateUnits Combinatorics ParticleUnits

/-- Aggregate the multiplicity of each distinct reactant species before counting. -/
structure Reaction where
  reactants : List Reactant
  distinct : (reactants.map (·.species)).Nodup

abbrev Counts := String → Nat

private def product (rs : List Reactant) (f : Reactant → Nat) : Nat := (rs.map f).prod

def eligible (r : Reaction) (n : Counts) : Nat :=
  product r.reactants fun s => choose (n s.species) s.multiplicity

def orderings (r : Reaction) : Nat := product r.reactants fun s => factorial s.multiplicity

private def ordered (rs : List Reactant) (n : Counts) : Nat :=
  product rs fun s => falling (n s.species) s.multiplicity

private theorem ordered_eq (r : Reaction) (n : Counts) :
    ordered r.reactants n = orderings r * eligible r n := by
  obtain ⟨rs, distinct⟩ := r
  simp only [ordered, eligible, orderings, product]
  clear distinct
  induction rs with
  | nil => simp
  | cons s rs ih =>
    simp only [List.map_cons, List.prod_cons, ih]
    rw [falling_eq_factorial_choose]
    grind

/-- A zero shortage factor blocks the entire reaction, regardless of other counts. -/
private theorem ordered_pos_iff (rs : List Reactant) (n : Counts) :
    0 < ordered rs n ↔ ∀ s ∈ rs, s.multiplicity ≤ n s.species := by
  induction rs with
  | nil => simp [ordered, product]
  | cons s rs ih =>
    change 0 < falling (n s.species) s.multiplicity * ordered rs n ↔ _
    by_cases h : 0 < falling (n s.species) s.multiplicity
    · simp [Nat.mul_pos_iff_of_pos_left h, ih, (falling_pos_iff _ _).mp h]
    · have hzero : falling (n s.species) s.multiplicity = 0 := by omega
      have short : ¬s.multiplicity ≤ n s.species := fun ha => h ((falling_pos_iff _ _).mpr ha)
      simp [hzero, short]

/-- At fixed volume, the ordered-tuple coefficient for a native concentration
coefficient k. With P particles per amount unit, the conversion uses P V. -/
def countCoefficient (r : Reaction) (k capacity : Rat) : Rat :=
  k * capacity / capacity ^ order r.reactants

/-- The probability per unit time for each eligible unordered combination. -/
def combinationRate (r : Reaction) (kCount : Rat) : Rat := kCount * orderings r

/-- Correct a deterministic particle flux by the fraction of ordered samples
which use distinct particles within each species. When no sample can fire,
the propensity is zero. -/
def correctedFlux (r : Reaction) (n : Counts) (particleFlux : Rat) : Rat :=
  let samples := ordered r.reactants n
  if samples = 0 then 0 else
    particleFlux * samples / reactantProduct r.reactants (fun s => (n s : Rat))

private theorem power_product_pos (rs : List Reactant) (n : Counts)
    (available : ∀ s ∈ rs, s.multiplicity ≤ n s.species) :
    0 < reactantProduct rs (fun s => (n s : Rat)) := by
  induction rs with
  | nil => exact (by decide : (0 : Rat) < 1)
  | cons s rs ih =>
    apply Rat.mul_pos _ (ih (fun t ht => available t (List.mem_cons_of_mem _ ht)))
    change 0 < (n s.species : Rat)^s.multiplicity
    have hs := available s List.mem_cons_self
    by_cases hz : s.multiplicity = 0
    · rw [hz, Rat.pow_zero]; decide
    · have h : 0 < n s.species := by omega
      exact Rat.pow_pos (Rat.natCast_pos.mpr h)

private theorem corrected_product (r : Reaction) (n : Counts) (kCount : Rat) :
    correctedFlux r n (kCount * reactantProduct r.reactants (fun s => (n s : Rat))) =
      combinationRate r kCount * eligible r n := by
  have h := ordered_eq r n
  have hRat := congrArg (fun x : Nat => (x : Rat)) h
  simp only [Rat.natCast_mul] at hRat
  simp only [correctedFlux, combinationRate]
  split
  next hz => rw [hz] at hRat; grind
  next hn =>
    have pos := power_product_pos _ _ ((ordered_pos_iff _ _).mp (Nat.pos_of_ne_zero hn))
    have inv := Rat.mul_inv_cancel _ (Rat.ne_of_gt pos)
    simp only [Rat.div_def]
    grind

theorem insufficient_particles (r : Reaction) (n : Counts) (flux : Rat)
    (s : Reactant) (member : s ∈ r.reactants) (short : n s.species < s.multiplicity) :
    correctedFlux r n flux = 0 := by
  have hz : ordered r.reactants n = 0 := by
    by_cases h : 0 < ordered r.reactants n
    · have := (ordered_pos_iff _ _).mp h s member
      omega
    · omega
  simp [correctedFlux, hz]

def amounts (p : Positive) (n : Counts) (s : String) : Rat := nativeAmount p (n s)

/-- A count law accepted by the SBML product checker, followed by the
stochastic correction, gives c times the number of eligible combinations. -/
theorem accepted_count_propensity (r : Reaction) (n : Counts) (k : Rat)
    (p v : Positive) (law : Expr)
    (ok : checkCount r.reactants (k * p.val ^ order r.reactants / p.val) law = true) :
    correctedFlux r n (p.val * law.eval (symbolValue v.val (amounts p n))) =
      combinationRate r k * eligible r n := by
  rw [count_rate_in_native_units _ _ _ p ok, Rat.mul_comm p.val,
    Rat.div_mul_cancel (Rat.ne_of_gt p.property)]
  simp only [amounts, to_particles]
  exact corrected_product r n k

/-- The same result for a concentration coefficient k in native model units.
The physical volume, substance unit, coefficient and integer state are arbitrary. -/
theorem accepted_concentration_propensity (r : Reaction) (n : Counts) (k : Rat)
    (p v : Positive) (law : Expr) (ok : check r.reactants k law = true) :
    correctedFlux r n (p.val * law.eval (symbolValue v.val (amounts p n))) =
      combinationRate r (countCoefficient r k (p.val * v.val)) * eligible r n := by
  rw [accepted_rate _ _ _ ok]
  let c := fun s => amounts p n s / v.val
  have restore (s : String) : (p.val * v.val) * c s = (n s : Rat) := by
    unfold c
    rw [Rat.mul_assoc, Rat.mul_comm v.val, Rat.div_mul_cancel (Rat.ne_of_gt v.property),
      amounts, to_particles]
  have hs := scale_product r.reactants (p.val * v.val) c
  rw [show (fun s => (p.val * v.val) * c s) = _ from funext restore] at hs
  have inv := Rat.mul_inv_cancel _ (Rat.ne_of_gt
    (Rat.pow_pos (n := order r.reactants) (Rat.mul_pos p.property v.property)))
  apply Eq.trans _ (corrected_product r n (countCoefficient r k (p.val * v.val)))
  congr 1
  change p.val * (v.val * k * reactantProduct r.reactants c) = _
  rw [hs]
  simp only [countCoefficient, Rat.div_def]
  grind

/-- The two accepted encodings give the same firing rate at every integer state. -/
theorem counts_and_concentrations_agree (r : Reaction) (n : Counts) (k : Rat)
    (p v : Positive) (counts concentrations : Expr)
    (hc : check r.reactants k concentrations = true)
    (hn : checkCount r.reactants
      (countCoefficient r k (p.val * v.val) * p.val ^ order r.reactants / p.val) counts = true) :
    correctedFlux r n (p.val * counts.eval (symbolValue v.val (amounts p n))) =
      correctedFlux r n (p.val * concentrations.eval (symbolValue v.val (amounts p n))) := by
  rw [accepted_count_propensity _ _ _ _ _ _ hn, accepted_concentration_propensity _ _ _ _ _ _ hc]

end MobsPy.StochasticMassAction
