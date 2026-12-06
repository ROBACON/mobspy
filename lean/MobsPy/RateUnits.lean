import MobsPy.MassAction

/-! Dimensions and changes of units for deterministic mass-action kinetics.
A scale is the numerical value of one old unit expressed in the new unit. -/

namespace MobsPy.RateUnits

open MassAction

structure Dimension where
  amount : Int
  volume : Int
  time : Int
  deriving DecidableEq

/-- Dimension of V k ∏ cᵢ^mᵢ when the multiplicities sum to m. -/
def extentDimension (m : Nat) (k : Dimension) : Dimension :=
  ⟨k.amount + m, k.volume + 1 - m, k.time⟩

/-- There is exactly one coefficient dimension that yields amount per time. -/
theorem extent_dimension_iff (m : Nat) (k : Dimension) :
    extentDimension m k = ⟨1, 0, -1⟩ ↔ k = ⟨1 - (m : Int), (m : Int) - 1, -1⟩ := by
  cases k
  simp only [extentDimension, Dimension.mk.injEq]
  omega

def order (rs : List Reactant) : Nat := (rs.map (·.multiplicity)).sum

def reactantProduct (rs : List Reactant) (c : String → Rat) : Rat :=
  (rs.map fun r => c r.species ^ r.multiplicity).prod

private theorem mul_pow (x y : Rat) (n : Nat) : (x * y)^n = x^n * y^n := by
  induction n with
  | zero => simp
  | succ n ih => simp only [Rat.pow_succ, ih]; grind

private theorem pow_add (x : Rat) (m n : Nat) : x^(m+n) = x^m * x^n := by
  induction n with
  | zero => simp
  | succ n ih => simp only [Nat.add_succ, Rat.pow_succ, ih]; grind

theorem scale_product (rs : List Reactant) (s : Rat) (c : String → Rat) :
    reactantProduct rs (fun x => s * c x) =
      s ^ order rs * reactantProduct rs c := by
  induction rs with
  | nil => simp [order, reactantProduct]
  | cons r rs ih =>
    simp only [order, reactantProduct, List.map_cons, List.prod_cons, List.sum_cons] at *
    rw [mul_pow, pow_add, ih]
    grind

/-- A law on particle numbers uses one compartment factor for each reactant copy. -/
def checkCount (rs : List Reactant) (k : Rat) (law : Expr) : Bool :=
  checkFactors (List.replicate (order rs) .compartment ++ speciesFactors rs) k law

local instance : Std.Associative (fun x y : Rat => x * y) := ⟨Rat.mul_assoc⟩
local instance : Std.LeftIdentity (fun x y : Rat => x * y) 1 := ⟨⟩
local instance : Std.LawfulLeftIdentity (fun x y : Rat => x * y) 1 := ⟨Rat.one_mul⟩

/-- At fixed amounts the count-based rate is independent of compartment volume. -/
theorem accepted_count_rate (rs : List Reactant) (k : Rat) (law : Expr)
    (accepted : checkCount rs k law = true) (v : {x : Rat // 0 < x}) (n : String → Rat) :
    law.eval (symbolValue v.val n) = k * reactantProduct rs n := by
  rw [accepted_product accepted]
  simp only [List.map_append, List.map_replicate, List.prod_append, prod_replicate,
    prod_species, symbolValue]
  change k * (v.val ^ order rs * reactantProduct rs (fun x => n x / v.val)) = _
  rw [← scale_product]
  have h (x : String) : v.val * (n x / v.val) = n x := by
    rw [Rat.mul_comm, Rat.div_mul_cancel (Rat.ne_of_gt v.property)]
  rw [show (fun x => v.val * (n x / v.val)) = n from funext h]

/-- With P particles per native amount unit, the native extent rate equals the
particle rate divided by P. This includes sources (order zero). -/
theorem count_rate_in_native_units (rs : List Reactant) (k : Rat) (law : Expr)
    (p : {x : Rat // 0 < x}) (accepted : checkCount rs (k * p.val ^ order rs / p.val) law = true)
    (v : {x : Rat // 0 < x}) (n : String → Rat) :
    law.eval (symbolValue v.val n) = k * reactantProduct rs (fun x => p.val * n x) / p.val := by
  rw [accepted_count_rate _ _ _ accepted, scale_product]
  simp only [Rat.div_def]
  grind

/-- Rewrite a concentration law in particle counts for a fixed volume. Here
amounts are measured in particles, so the count coefficient is k V / V^m. -/
theorem counts_and_concentrations_agree (rs : List Reactant) (k : Rat)
    (v : {x : Rat // 0 < x}) (counts concentrations : Expr)
    (hn : checkCount rs (k * v.val / v.val ^ order rs) counts = true)
    (hc : check rs k concentrations = true) (n : String → Rat) :
    counts.eval (symbolValue v.val n) = concentrations.eval (symbolValue v.val n) := by
  rw [accepted_count_rate _ _ _ hn, accepted_rate _ _ _ hc]
  change _ = v.val * k * reactantProduct rs (fun x => n x / v.val)
  have cancel (x : String) : v.val * (n x / v.val) = n x := by
    rw [Rat.mul_comm, Rat.div_mul_cancel (Rat.ne_of_gt v.property)]
  have split := scale_product rs v.val (fun x => n x / v.val)
  rw [show (fun x => v.val * (n x / v.val)) = n from funext cancel] at split
  rw [split]
  have hp := Rat.mul_inv_cancel _ (Rat.ne_of_gt (Rat.pow_pos (n := order rs) v.property))
  simp only [Rat.div_def]
  grind

structure Scale where
  amount : {x : Rat // 0 < x}
  volume : {x : Rat // 0 < x}
  time : {x : Rat // 0 < x}

def Scale.concentration (s : Scale) : Rat := s.amount.val / s.volume.val

/-- The factor c/(c^m t) also handles order zero without truncated subtraction. -/
def Scale.coefficient (s : Scale) (m : Nat) (k : Rat) : Rat :=
  k * s.concentration / s.concentration ^ m / s.time.val

def Scale.newVolume (s : Scale) (v : {x : Rat // 0 < x}) : {x : Rat // 0 < x} :=
  ⟨s.volume.val * v.val, Rat.mul_pos s.volume.property v.property⟩

/-- For every pair of accepted kinetic laws, changing units multiplies their
numerical extent rate by exactly amountScale/timeScale, at every state. -/
theorem accepted_rate_under_unit_change (s : Scale) (rs : List Reactant) (k : Rat)
    (old new : Expr) (ho : check rs k old = true)
    (hn : check rs (s.coefficient (order rs) k) new = true)
    (v : {x : Rat // 0 < x}) (n : String → Rat) :
    new.eval (symbolValue (s.newVolume v).val (fun x => s.amount.val * n x)) =
      (s.amount.val / s.time.val) * old.eval (symbolValue v.val n) := by
  rw [accepted_rate _ _ _ hn (s.newVolume v), accepted_rate _ _ _ ho v]
  have hc (x : String) : s.amount.val * n x / (s.newVolume v).val =
      s.concentration * (n x / v.val) := by
    simp only [Scale.newVolume, Scale.concentration, Rat.div_def, Rat.inv_mul_rev]
    grind
  change _ * _ * reactantProduct rs (fun x => s.amount.val * n x / (s.newVolume v).val) =
    _ * (_ * _ * reactantProduct rs (fun x => n x / v.val))
  rw [show (fun x => s.amount.val * n x / (s.newVolume v).val) = _ from funext hc]
  rw [scale_product]
  have pos := Rat.mul_pos s.amount.property (Rat.inv_pos.mpr s.volume.property)
  have hcpos : 0 < s.concentration := pos
  have hp : s.concentration ^ order rs ≠ 0 := Rat.ne_of_gt (Rat.pow_pos hcpos)
  have cancel := Rat.mul_inv_cancel _ hp
  have hv := Rat.mul_inv_cancel _ (Rat.ne_of_gt s.volume.property)
  simp only [Scale.coefficient, Scale.newVolume, Rat.div_def]
  generalize s.concentration ^ order rs = p at *
  simp only [Scale.concentration, Rat.div_def]
  grind

/-- An amount-per-time source already specifies the extent rate directly. -/
theorem accepted_amount_source_under_unit_change (s : Scale) (q : Rat) (old new : Expr)
    (ho : checkSource .amountPerTime q old = true)
    (hn : checkSource .amountPerTime (s.amount.val / s.time.val * q) new = true)
    (v : {x : Rat // 0 < x}) (n : String → Rat) :
    new.eval (symbolValue (s.newVolume v).val (fun x => s.amount.val * n x)) =
      (s.amount.val / s.time.val) * old.eval (symbolValue v.val n) := by
  rw [accepted_source_rate _ _ _ hn (s.newVolume v), accepted_source_rate _ _ _ ho v]
  rfl

end MobsPy.RateUnits
