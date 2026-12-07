import MobsPy.ArithmeticRates
import MobsPy.StochasticMassAction

/-! Unit changes in nonlinear kinetics. Unit scales are numerical values of one old
unit in new units. Time and amount may change independently of compartment units. -/
namespace MobsPy.StochasticRateUnits
open ParticleUnits ArithmeticRates MassAction RateUnits StochasticMassAction

/-- COPASI's stochastic correction for a deterministic kinetic law. The first
copy of a species introduces no factor. Additional copies sample without
replacement. This distinction matters for custom laws that stay positive at zero. -/
def correction (rs : List Reactant) (n : Counts) : Rat :=
  (rs.flatMap fun s => (List.range s.multiplicity).map fun i =>
    if i = 0 then 1 else if i < n s.species then
      ((n s.species : Rat) - i) / n s.species else 0).prod

def eventRate (rs : List Reactant) (n : Counts) (p : Positive) (extent : Rat) :=
  max 0 (p.val * extent) * correction rs n

theorem unary_propensity (name : String) (n : Counts) (p : Positive) (q : Rat) :
    eventRate [⟨name, 1⟩] n p q = max 0 (p.val * q) := by
  simp [eventRate, correction, List.range_succ]

theorem two_copy_propensity (name : String) (n : Counts) (p : Positive) (q : Rat) :
    eventRate [⟨name, 2⟩] n p q =
      max 0 (p.val * q) * (if 1 < n name then ((n name : Rat) - 1) / n name else 0) := by
  simp [eventRate, correction, List.range_succ]

def extentRate (perVolume : Bool) (v : Positive) (h : Rat) :=
  if perVolume then h * v.val else h

/-- A derivation of the unit scale of an expression from the scales of its
leaves. Addition and subtraction require a common scale. Multiplication and
division combine the scales even when intermediate quantities have other units. -/
inductive Scales (old new : Atom → Option Rat) : Rate → Rate → Rat → Prop where
  | leaf (a b : Atom) (s : Positive) (bound : new b = (old a).map (s.val * ·)) :
      Scales old new (.atom a) (.atom b) s.val
  | add {l r l' r' s} : Scales old new l l' s → Scales old new r r' s →
      Scales old new (.binary .add l r) (.binary .add l' r') s
  | sub {l r l' r' s} : Scales old new l l' s → Scales old new r r' s →
      Scales old new (.binary .sub l r) (.binary .sub l' r') s
  | mul {l r l' r' a b} : Scales old new l l' a → Scales old new r r' b →
      Scales old new (.binary .mul l r) (.binary .mul l' r') (a*b)
  | div {l r l' r' a b} : Scales old new l l' a → Scales old new r r' b →
      Scales old new (.binary .div l r) (.binary .div l' r') (a/b)

theorem Scales.positive {old new e e' s} (derivation : Scales old new e e' s) : 0 < s := by
  induction derivation with
  | leaf a b s _ => exact s.property
  | add _ _ h _ | sub _ _ h _ => exact h
  | mul _ _ hl hr => exact Rat.mul_pos hl hr
  | div _ _ hl hr => exact Rat.mul_pos hl (Rat.inv_pos.mpr hr)

/-- Undefined divisions remain undefined under a unit change. -/
theorem Scales.eval {old new e e' s} (derivation : Scales old new e e' s) :
    e'.eval new = (e.eval old).map (s * ·) := by
  induction derivation with
  | leaf a b s h => exact h
  | @add l r l' r' s hl hr il ir | @sub l r l' r' s hl hr il ir =>
    cases a : l.eval old <;> cases b : r.eval old <;> simp [Tree.eval, il, ir, a, b, Op.apply] <;> grind
  | @mul l r l' r' sa sb hl hr il ir =>
    cases a : l.eval old <;> cases b : r.eval old <;> simp [Tree.eval, il, ir, a, b, Op.apply] <;> grind
  | @div l r l' r' sa sb hl hr il ir =>
    cases a : l.eval old with
    | none => simp [Tree.eval, il, a]
    | some x =>
      cases b : r.eval old with
      | none => simp [Tree.eval, il, ir, a, b]
      | some y =>
        have nz := Rat.ne_of_gt hr.positive
        by_cases zero : y = 0
        · simp [Tree.eval, il, ir, a, b, zero, Op.apply]
        · have scaled : sb * y ≠ 0 := by grind
          simp [Tree.eval, il, ir, a, b, Op.apply, scaled, zero, Rat.div_def, Rat.inv_mul_rev]
          grind

/-- SBML reads native concentration. Multiplying by the compartment volume
recovers native amount at every integer particle state, including in molar models. -/
def state (p v : Positive) (n : Counts) (parameters : String → Rat) : State :=
  ⟨v, amounts p n, parameters⟩

theorem species_units (s : Scale) (p p' v : Positive) (n : Counts)
    (sameParticles : p'.val * s.amount.val = p.val) (name : String) :
    amounts p' n name = s.amount.val * amounts p n name ∧
    amounts p' n name / (s.newVolume v).val = s.concentration * (amounts p n name / v.val) := by
  have ha := Rat.mul_inv_cancel _ (Rat.ne_of_gt s.amount.property)
  simp only [amounts, nativeAmount, ← sameParticles, Scale.newVolume, Scale.concentration, Rat.div_def, Rat.inv_mul_rev]
  constructor <;> grind

/-- The species-leaf premises of a unit derivation follow from the physical
state. Only the bindings of parameters and dimensioned literals come from
the unit library. -/
theorem species_scales (s : Scale) (p p' v : Positive) (n : Counts)
    (sameParticles : p'.val * s.amount.val = p.val) (name : String) (m : Mode)
    (k k' : String → Rat) :
    Scales (state p v n k).read (state p' (s.newVolume v) n k').read
      (.atom (.species name m)) (.atom (.species name m))
      (match m with | .count => s.amount.val | _ => s.concentration) := by
  obtain ⟨amount, conc⟩ := species_units s p p' v n sameParticles name
  let c : Positive := ⟨s.concentration, Rat.mul_pos s.amount.property (Rat.inv_pos.mpr s.volume.property)⟩
  cases m with
  | count => exact Scales.leaf _ _ s.amount (congrArg some amount)
  | concentration | defaultMode => exact Scales.leaf _ _ c (congrArg some conc)

/-- For either output basis the firing rate per old time unit is invariant.
The hypothesis on the full expression is a unit derivation from its leaves;
the firing rate equality itself is the conclusion. -/
theorem physical_event_rate (rs : List Reactant) (n : Counts) (s : Scale) (p p' v : Positive)
    (sameParticles : p'.val * s.amount.val = p.val)
    (perVolume : Bool) {old new : Atom → Option Rat} {e e' : Rate} {h : Rat}
    (units : Scales old new e e' ((if perVolume then s.concentration else s.amount.val) / s.time.val))
    (defined : e.eval old = some h) :
    ∃ h', e'.eval new = some h' ∧
      s.time.val * eventRate rs n p' (extentRate perVolume (s.newVolume v) h') =
        eventRate rs n p (extentRate perVolume v h) := by
  rw [units.eval, defined]
  refine ⟨_, rfl, ?_⟩
  have ht := Rat.mul_inv_cancel _ (Rat.ne_of_gt s.time.property)
  have hv := Rat.mul_inv_cancel _ (Rat.ne_of_gt s.volume.property)
  have flux : s.time.val * (p'.val * extentRate perVolume (s.newVolume v)
      (((if perVolume then s.concentration else s.amount.val) / s.time.val) * h)) =
      p.val * extentRate perVolume v h := by
    cases perVolume <;> simp [extentRate, Scale.newVolume, Scale.concentration, Rat.div_def]
      <;> grind
  unfold eventRate
  rw [← Rat.mul_assoc, ← flux]
  generalize p'.val * extentRate perVolume (s.newVolume v) _ = q
  by_cases positive : 0 ≤ q
  · have := Rat.mul_nonneg (Rat.le_of_lt s.time.property) positive
    simp [Rat.max_def, positive, this]
  · have neg : s.time.val * q < 0 := by
      have hq : q < 0 := by grind
      have := Rat.mul_lt_mul_of_pos_left hq s.time.property
      simpa using this
    have hn : ¬ 0 ≤ s.time.val * q := by grind
    simp [Rat.max_def, positive, hn]


end MobsPy.StochasticRateUnits
