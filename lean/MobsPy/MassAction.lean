import Std

/-! Deterministic mass action in a single compartment.
Species symbols in the kinetic law denote concentrations. The law gives
reaction extent per unit time. A source may be specified directly in extent/time. -/

namespace MobsPy.MassAction

inductive Variable where
  | compartment
  | species (name : String)
  deriving DecidableEq, Repr

inductive Expr where
  | literal (value : Rat)
  | var (symbol : Variable)
  | mul (left right : Expr)
  deriving Repr

def Expr.eval (value : Variable → Rat) : Expr → Rat
  | .literal k => k
  | .var x => value x
  | .mul l r => l.eval value * r.eval value

structure Reactant where
  species : String
  multiplicity : Nat
  deriving Repr

/-- Collect the numerical coefficient and the variable factors of a product. -/
private def factors : Expr → Rat × List Variable
  | .literal k => (k, [])
  | .var x => (1, [x])
  | .mul l r =>
    let (a, xs) := factors l
    let (b, ys) := factors r
    (a * b, xs ++ ys)

def speciesFactors (reactants : List Reactant) : List Variable :=
  reactants.flatMap fun r => List.replicate r.multiplicity (.species r.species)

/-- Check the coefficient and multiset of symbols in one product. -/
def checkFactors (variables : List Variable) (k : Rat) (law : Expr) : Bool :=
  let (coefficient, actual) := factors law
  decide (coefficient = k ∧ actual.Perm variables)

/-- A concentration-based law has one compartment factor in addition to its reactants. -/
def check (reactants : List Reactant) (k : Rat) (law : Expr) : Bool :=
  checkFactors (.compartment :: speciesFactors reactants) k law

local instance : Std.Associative (fun x y : Rat => x * y) := ⟨Rat.mul_assoc⟩
local instance : Std.Commutative (fun x y : Rat => x * y) := ⟨Rat.mul_comm⟩
local instance : Std.LeftIdentity (fun x y : Rat => x * y) 1 := ⟨⟩
local instance : Std.LawfulLeftIdentity (fun x y : Rat => x * y) 1 := ⟨Rat.one_mul⟩

private theorem eval_factors (e : Expr) (value : Variable → Rat) :
    e.eval value = (factors e).1 * (((factors e).2.map value).prod) := by
  induction e with
  | literal k => simp [Expr.eval, factors]
  | var x => simp [Expr.eval, factors]
  | mul l r ihl ihr =>
    simp [Expr.eval, ihl, ihr, factors, List.prod_append]
    ac_rfl

private theorem prod_perm {xs ys : List Rat} (h : xs.Perm ys) : xs.prod = ys.prod := by
  induction h with
  | nil => rfl
  | cons _ _ ih => simp [ih]
  | swap => simp only [List.prod_cons]; ac_rfl
  | trans _ _ left right => exact left.trans right

theorem accepted_product {variables : List Variable} {k : Rat} {e : Expr}
    (h : checkFactors variables k e = true) (value : Variable → Rat) :
    e.eval value = k * (variables.map value).prod := by
  have ok : (factors e).1 = k ∧ (factors e).2.Perm variables := of_decide_eq_true h
  rw [eval_factors, ok.1, prod_perm (ok.2.map value)]

theorem prod_replicate (x : Rat) (n : Nat) : (List.replicate n x).prod = x ^ n := by
  induction n with
  | zero => simp
  | succ n ih => simp [List.replicate_succ, ih, Rat.pow_succ, Rat.mul_comm]

theorem prod_species (rs : List Reactant) (value : Variable → Rat) :
    ((speciesFactors rs).map value).prod =
      (rs.map fun r => value (.species r.species) ^ r.multiplicity).prod := by
  induction rs with
  | nil => rfl
  | cons r rs ih =>
    simpa [speciesFactors, List.prod_append, prod_replicate] using
      congrArg (fun z => value (.species r.species) ^ r.multiplicity * z) ih

/-- Interpretation of concentration-valued species symbols in the emitted SBML. -/
def symbolValue (volume : Rat) (amount : String → Rat) : Variable → Rat
  | .compartment => volume
  | .species s => amount s / volume

/-- For any positive compartment volume and any assignment of amounts, an
accepted kinetic law gives V k times the product of the reactant concentrations
raised to their source stoichiometries. The empty product is one. -/
theorem accepted_rate (reactants : List Reactant) (k : Rat) (law : Expr)
    (accepted : check reactants k law = true) (volume : {v : Rat // 0 < v})
    (amount : String → Rat) :
    law.eval (symbolValue volume.val amount) = volume.val * k *
      (reactants.map fun r => (amount r.species / volume.val) ^ r.multiplicity).prod := by
  have h : (factors law).1 = k ∧
      (factors law).2.Perm (.compartment :: speciesFactors reactants) := of_decide_eq_true accepted
  rw [eval_factors, h.1, prod_perm (h.2.map (symbolValue volume.val amount))]
  simp only [List.map_cons, List.prod_cons, prod_species, symbolValue]
  ac_rfl

/-- At fixed amounts, doubling the volume divides the rate of 2 A + B by four. -/
theorem double_volume_two_one (a b : String) (k : Rat) (law : Expr)
    (accepted : check [⟨a, 2⟩, ⟨b, 1⟩] k law = true)
    (v : {v : Rat // 0 < v}) (amount : String → Rat) :
    4 * law.eval (symbolValue (2 * v.val) amount) = law.eval (symbolValue v.val amount) := by
  let doubled : {v : Rat // 0 < v} := ⟨2 * v.val, Rat.mul_pos (by decide +kernel) v.property⟩
  rw [accepted_rate _ _ _ accepted doubled amount, accepted_rate _ _ _ accepted v amount]
  simp only [doubled, List.map_cons, List.map_nil, List.prod_cons, List.prod_nil,
    Rat.mul_one, Rat.div_def, Rat.inv_mul_rev, Rat.pow_succ, Rat.pow_zero, Rat.one_mul]
  grind

/-- The two physical dimensions accepted for a unit-bearing zero-order source. -/
inductive SourceRateUnit where
  | amountPerTime
  | concentrationPerTime
  deriving DecidableEq

/-- Extent supplied per unit time, for a coefficient expressed in the model's units. -/
def SourceRateUnit.extentRate : SourceRateUnit → Rat → Rat → Rat
  | .amountPerTime, k, _ => k
  | .concentrationPerTime, k, volume => volume * k

/-- Compile a zero-order source whose coefficient has already been converted to model units. -/
def sourceLaw (unit : SourceRateUnit) (k : Rat) : Expr :=
  match unit with
  | .amountPerTime => .literal k
  | .concentrationPerTime => .mul (.literal k) (.var .compartment)

/-- Validate the actual product in SBML against the independently supplied source unit. -/
def checkSource (unit : SourceRateUnit) (k : Rat) (law : Expr) : Bool :=
  match unit with
  | .amountPerTime => checkFactors [] k law
  | .concentrationPerTime => check [] k law

/-- The volume factor distinguishes the two unit conventions even in a unit-volume fixture. -/
theorem sourceLaw_accepted_iff (declared emitted : SourceRateUnit) (k : Rat) :
    checkSource declared k (sourceLaw emitted k) = true ↔ declared = emitted := by
  cases declared <;> cases emitted <;>
    simp [sourceLaw, checkSource, check, checkFactors, factors, speciesFactors]

/-- Every accepted source law has the physical extent rate prescribed by its units,
for every positive volume and every state of the species. -/
theorem accepted_source_rate (unit : SourceRateUnit) (k : Rat) (law : Expr)
    (accepted : checkSource unit k law = true) (v : {v : Rat // 0 < v}) (amount : String → Rat) :
    law.eval (symbolValue v.val amount) = unit.extentRate k v.val := by
  cases unit with
  | amountPerTime =>
    have h : (factors law).1 = k ∧ (factors law).2.Perm [] := of_decide_eq_true accepted
    simp [eval_factors, h.1, List.perm_nil.mp h.2, SourceRateUnit.extentRate]
  | concentrationPerTime =>
    simpa [SourceRateUnit.extentRate] using accepted_rate [] k law accepted v amount

theorem sourceLaw_correct (unit : SourceRateUnit) (k : Rat)
    (v : {v : Rat // 0 < v}) (amount : String → Rat) :
    (sourceLaw unit k).eval (symbolValue v.val amount) = unit.extentRate k v.val :=
  accepted_source_rate unit k _ ((sourceLaw_accepted_iff unit unit k).mpr rfl) v amount

end MobsPy.MassAction
