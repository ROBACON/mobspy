import MobsPy.Cartesian
import MobsPy.StochasticMassAction
import MobsPy.Stoichiometry

/-! Aggregating all channels of the color-independent family sink `2A → ∅`.
The reaction table and the inventory of variants are supplied independently. -/

namespace MobsPy.BinaryFamily
open MassAction StochasticMassAction ParticleUnits

abbrev Pair := String × String

def participants (p : Pair) : List Reactant :=
  if p.1 = p.2 then [⟨p.1, 2⟩] else [⟨p.1, 1⟩, ⟨p.2, 1⟩]

def reaction (p : Pair) : StochasticMassAction.Reaction where
  reactants := participants p
  distinct := by unfold participants; split <;> simp_all

structure Channel where
  pair : Pair
  emitted : Stoichiometry.Reaction
  law : Expr

def sink (p : Pair) : Stoichiometry.Reaction := ⟨[(1, p.1), (1, p.2)], []⟩

/-- Units of the common coefficient. In count mode the source coefficient
is in particle coordinates, in concentration mode it is in native units. -/
inductive Convention where | count | concentration

def valid (unit : Convention) (k : Rat) (scale : Positive) (c : Channel) : Bool :=
  Stoichiometry.check (sink c.pair) c.emitted &&
    match unit with
    | .concentration => MassAction.check (participants c.pair) k c.law
    | .count => RateUnits.checkCount (participants c.pair) (k * scale.val ^ 2 / scale.val) c.law

def check (names : List String) (unit : Convention) (k : Rat) (scale : Positive)
    (channels : List Channel) : Bool :=
  decide (names.Nodup ∧ (channels.map Channel.pair).Perm (crossWith Prod.mk names names)) &&
    channels.all (valid unit k scale)

/-- Sum over the Cartesian square. The diagonal is counted exactly once per variant. -/
private theorem row_sum (ys : List String) (x : String → Rat) (a : String) (w d : Rat)
    (distinct : ys.Nodup) :
    (ys.map fun b => w * x a * x b - (if a = b then d * x a else 0)).sum =
      w * x a * (ys.map x).sum - (if a ∈ ys then d * x a else 0) := by
  induction ys with
  | nil => simp; decide +kernel
  | cons b ys ih =>
    obtain ⟨fresh, tail⟩ := List.nodup_cons.mp distinct
    simp only [List.map_cons, List.sum_cons, ih tail, List.mem_cons]
    by_cases eq : a = b <;> by_cases member : a ∈ ys <;> simp_all <;> grind

private theorem square_sum (xs : List String) (x : String → Rat) (w d : Rat)
    (distinct : xs.Nodup) :
    ((crossWith Prod.mk xs xs).map fun (a,b) =>
      w * x a * x b - (if a = b then d * x a else 0)).sum =
      w * (xs.map x).sum * (xs.map x).sum - d * (xs.map x).sum := by
  let total := (xs.map x).sum
  have rows (as : List String) (subset : ∀ a ∈ as, a ∈ xs) :
      ((crossWith Prod.mk as xs).map fun (a,b) =>
        w * x a * x b - (if a = b then d * x a else 0)).sum =
        (w * total - d) * (as.map x).sum := by
    induction as with
    | nil => simp [crossWith]
    | cons a as ih =>
      have mem := subset a (by simp)
      have tail := ih (fun z hz => subset z (by simp [hz]))
      simp only [crossWith, List.flatMap_cons, List.map_append, List.map_map,
        List.sum_append, List.map_cons, List.sum_cons, Function.comp_def] at tail ⊢
      rw [row_sum xs x a w d distinct, ite_eq_left mem, tail]
      dsimp [total]; grind
  have h := rows xs (by simp); dsimp [total] at h; grind

private theorem aggregate {names : List String} {cs : List Channel} {unit k scale}
    (ok : check names unit k scale cs = true) (x : String → Rat) (w d : Rat)
    (value : Channel → Rat)
    (one : ∀ c ∈ cs, valid unit k scale c = true → value c =
       w * x c.pair.1 * x c.pair.2 - (if c.pair.1 = c.pair.2 then d * x c.pair.1 else 0)) :
    (cs.map value).sum = w * (names.map x).sum * (names.map x).sum - d * (names.map x).sum := by
  obtain ⟨shape, laws⟩ := Bool.and_eq_true_iff.mp ok
  obtain ⟨distinct, pairs⟩ := of_decide_eq_true shape
  let f := fun (p : Pair) => w * x p.1 * x p.2 - (if p.1 = p.2 then d * x p.1 else 0)
  have change : cs.map value = (cs.map Channel.pair).map f := by
    rw [List.map_map]; exact List.map_congr_left fun c hc => one c hc (List.all_eq_true.mp laws c hc)
  rw [change]
  have perm := pairs.map f
  have sums {as bs : List Rat} (h : as.Perm bs) : as.sum = bs.sum := by
    induction h with
    | nil => rfl
    | cons _ _ ih => simp [ih]
    | swap => simp only [List.sum_cons]; grind
    | trans _ _ h₁ h₂ => exact h₁.trans h₂
  exact (sums perm).trans (square_sum names x w d distinct)

private theorem order_two (p : Pair) : RateUnits.order (participants p) = 2 := by
  unfold participants; split <;> rfl

/-- Prefactor when the kinetic law is evaluated on native concentrations. -/
def extentFactor (unit : Convention) (k : Rat) (scale volume : Positive) : Rat :=
  match unit with
  | .concentration => volume.val * k
  | .count => volume.val * volume.val * (k * scale.val ^ 2 / scale.val)

/-- At every concentration state, the sum of the emitted kinetic laws is the
unpartitioned second-order law at the total concentration. -/
theorem deterministic {names cs unit k scale} (ok : check names unit k scale cs = true)
    (v : Positive) (x : String → Rat) :
    (cs.map fun c => c.law.eval (fun | .compartment => v.val | .species s => x s)).sum =
    extentFactor unit k scale v * (names.map x).sum * (names.map x).sum := by
  apply Eq.trans (aggregate ok x (extentFactor unit k scale v) 0 _ ?_) (by simp; grind)
  intro c _ validLaw
  have h := (Bool.and_eq_true_iff.mp validLaw).2
  cases unit <;> simp only [participants] at h <;> split at h
  all_goals
    have e := accepted_product h (fun | .compartment => v.val | .species s => x s)
    simp_all [extentFactor, speciesFactors, RateUnits.order, List.replicate_succ]
    grind

/-- Coefficient for an ordered pair of distinct particles. -/
def particleFactor (unit : Convention) (k : Rat) (scale v : Positive) : Rat :=
  match unit with
  | .count => k
  | .concentration => k * (scale.val * v.val) / (scale.val * v.val) ^ 2

private theorem two_choices (n : Nat) :
    ((Combinatorics.factorial 2 * Combinatorics.choose n 2 : Nat) : Rat) =
      (n : Rat) * n - n := by
  rw [← Combinatorics.falling_eq_factorial_choose]
  cases n with
  | zero => decide +kernel
  | succ n => cases n <;> simp [Combinatorics.falling, Rat.natCast_add, Rat.natCast_mul] <;> grind

private theorem one_choice (n : Nat) : Combinatorics.choose n 1 = n := by
  have h := Combinatorics.falling_eq_factorial_choose n 1
  cases n <;> simpa [Combinatorics.factorial, Combinatorics.falling] using h.symm

private theorem selections (p : Pair) (n : Counts) (w : Rat) :
    combinationRate (reaction p) w * eligible (reaction p) n =
      w * (n p.1 : Rat) * n p.2 - (if p.1 = p.2 then w * n p.1 else 0) := by
  unfold combinationRate orderings eligible reaction participants
  split
  next eq =>
    change w * ((Combinatorics.factorial 2 * 1 : Nat) : Rat) *
      ((Combinatorics.choose (n p.1) 2 * 1 : Nat) : Rat) = _
    have h := two_choices (n p.1)
    simp only [Rat.natCast_mul] at h
    simp only [Nat.mul_one, ← eq]
    grind
  next ne =>
    change w * ((Combinatorics.factorial 1 * (Combinatorics.factorial 1 * 1) : Nat) : Rat) *
      ((Combinatorics.choose (n p.1) 1 * (Combinatorics.choose (n p.2) 1 * 1) : Nat) : Rat) = _
    simp [Combinatorics.factorial, one_choice, Rat.natCast_mul]; grind

/-- At every integer particle state the corrected propensities of the actual
accepted laws sum to the unpartitioned propensity, including counts 0 and 1. -/
theorem stochastic {names cs unit k scale} (ok : check names unit k scale cs = true)
    (v : Positive) (n : Counts) :
    let total := (names.map fun s => (n s : Rat)).sum
    let w := particleFactor unit k scale v
    (cs.map fun c => correctedFlux (reaction c.pair) n
      (scale.val * c.law.eval (symbolValue v.val (amounts scale n)))).sum = w * total * (total - 1) := by
  dsimp only
  apply Eq.trans (aggregate ok (fun s => (n s : Rat)) (particleFactor unit k scale v)
    (particleFactor unit k scale v) _ ?_) (by grind)
  intro c _ good
  have h := (Bool.and_eq_true_iff.mp good).2
  cases unit with
  | concentration =>
    rw [accepted_concentration_propensity (reaction c.pair) n k scale v _ h]
    simpa [countCoefficient, reaction, order_two, particleFactor] using
      selections c.pair n (particleFactor .concentration k scale v)
  | count =>
    have law : RateUnits.checkCount (reaction c.pair).reactants
        (k * scale.val ^ RateUnits.order (reaction c.pair).reactants / scale.val) c.law = true := by
      simpa [reaction, order_two] using h
    rw [accepted_count_propensity _ _ _ _ _ _ law]
    exact selections c.pair n k

/-- Each enabled emitted firing removes exactly two particles from the family. -/
theorem firing {names cs unit k scale} (ok : check names unit k scale cs = true)
    {c : Channel} (member : c ∈ cs) {n after : Stoichiometry.State}
    (fired : Stoichiometry.fire c.emitted n = some after) :
    (names.map after).sum + 2 = (names.map n).sum := by
  obtain ⟨shape, laws⟩ := Bool.and_eq_true_iff.mp ok
  obtain ⟨distinct, pairs⟩ := of_decide_eq_true shape
  have hp := pairs.mem_iff.mp (List.mem_map.mpr ⟨c, member, rfl⟩)
  obtain ⟨a, ha, b, hb, eq⟩ := mem_crossWith.mp hp
  have left : c.pair.1 ∈ names := eq ▸ ha
  have right : c.pair.2 ∈ names := eq ▸ hb
  have validLaw := List.all_eq_true.mp laws c member
  have bal := ((Stoichiometry.accepted_fire_iff (Bool.and_eq_true_iff.mp validLaw).1 n after).mp fired).2
  have sum (xs : List String) (distinctKeys : xs.Nodup) :
      (xs.map after).sum + (if c.pair.1 ∈ xs then 1 else 0) +
        (if c.pair.2 ∈ xs then 1 else 0) = (xs.map n).sum := by
    induction xs with
    | nil => simp
    | cons s xs ih =>
      obtain ⟨fresh, tail⟩ := List.nodup_cons.mp distinctKeys
      have h := ih tail
      have step := bal s
      simp only [Stoichiometry.change, sink, Stoichiometry.copies] at step
      simp only [List.map_cons, List.sum_cons, List.mem_cons]
      by_cases l : s = c.pair.1 <;> by_cases r : s = c.pair.2 <;>
        simp [l, r] at step ⊢ <;> grind
  simpa [left, right, Nat.add_assoc] using sum names distinct

end MobsPy.BinaryFamily
