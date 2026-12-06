import Std

/-! Initial amounts for a stochastic simulation in exact arithmetic.
Only an amount expressed in items may be truncated directly to a particle count. -/

namespace MobsPy.ParticleUnits

abbrev Positive := {x : Rat // 0 < x}

inductive AmountUnit where
  | items
  | substance (particlesPerUnit : Positive)

def AmountUnit.scale : AmountUnit → Rat
  | .items => 1
  | .substance p => p.val

/-- SBML initialAmount is written in the declared substance unit. On
nonnegative item inputs, floor is Python's integer truncation. -/
def AmountUnit.seed (u : AmountUnit) (amount : Rat) : Rat :=
  match u with
  | .items => amount.floor
  | .substance _ => amount

def nativeAmount (p : Positive) (particles : Nat) : Rat := particles / p.val

theorem to_particles (p : Positive) (n : Nat) : p.val * nativeAmount p n = (n : Rat) := by
  rw [nativeAmount, Rat.mul_comm, Rat.div_mul_cancel (Rat.ne_of_gt p.property)]

/-- Compiling any integer count in either representation preserves it exactly. -/
theorem seed_preserves_count (u : AmountUnit) (n : Nat) :
    u.scale * u.seed (n / u.scale) = (n : Rat) := by
  cases u with
  | items =>
    simp only [AmountUnit.scale, AmountUnit.seed, Rat.div_def, show (1 : Rat)⁻¹ = 1 by decide +kernel, Rat.mul_one, Rat.one_mul]
    change (((n : Int) : Rat).floor : Rat) = _
    rw [Rat.floor_intCast, Rat.intCast_natCast]
  | substance p => exact to_particles p n

/-- At handoff, multiply the source concentration by its volume, then convert
source amounts to target substance units. A fractional native amount survives. -/
theorem transfer_preserves_count (src dst v : Positive) (n : Nat) :
    let reported := nativeAmount src n / v.val
    dst.val * (AmountUnit.substance dst).seed
      (reported * v.val * (src.val / dst.val)) = (n : Rat) := by
  simp only [AmountUnit.seed, nativeAmount, Rat.div_mul_cancel (Rat.ne_of_gt v.property)]
  have hs := Rat.mul_inv_cancel _ (Rat.ne_of_gt src.property)
  have hd := Rat.mul_inv_cancel _ (Rat.ne_of_gt dst.property)
  simp only [Rat.div_def]
  grind

/-- Truncating in the substance unit would erase every positive count below one unit. -/
theorem truncating_substance_loses_count (p : Positive) (n : Nat)
    (positive : 0 < n) (small : (n : Rat) < p.val) :
    (nativeAmount p n).floor = 0 ∧ (n : Rat) ≠ 0 := by
  have hn := Rat.natCast_pos.mpr positive
  have hdiv : 0 < nativeAmount p n := Rat.mul_pos hn (Rat.inv_pos.mpr p.property)
  have hlt : nativeAmount p n < 1 := by
    have := Rat.mul_lt_mul_of_pos_right small (Rat.inv_pos.mpr p.property)
    simpa [nativeAmount, Rat.div_def, Rat.mul_inv_cancel _ (Rat.ne_of_gt p.property)] using this
  have lo : (0 : Int) ≤ (nativeAmount p n).floor := Rat.le_floor_iff.mpr (by grind)
  have hi : (nativeAmount p n).floor < (1 : Int) := Rat.floor_lt_iff.mpr (by grind)
  exact ⟨by omega, Rat.ne_of_gt hn⟩

end MobsPy.ParticleUnits
