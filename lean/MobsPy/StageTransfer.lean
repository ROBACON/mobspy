import Std

/-! Recovering a discrete particle count at a stage boundary.
We use rationals so that finite binary floating-point inputs, including their
rounding errors, can be represented exactly. -/

namespace MobsPy.StageTransfer

/-- Nearest integer with ties to even, as in Python's one-argument `round`.
At a midpoint, the floor of `x + 1/2` is the larger of the two candidates. -/
def roundEven (x : Rat) : Int :=
  let shifted := x + 1 / 2
  let upper := shifted.floor
  if shifted = (upper : Rat) ∧ upper % 2 = 1 then upper - 1 else upper

/-- Reconstructing an integer count with strictly less than half a copy of
error preserves it, including when the computed amount falls below the integer. -/
theorem recover_count (n : Int) (x : Rat)
    (lo : (n : Rat) - 1 / 2 < x) (hi : x < (n : Rat) + 1 / 2) :
    roundEven x = n := by
  have lower : n ≤ (x + 1 / 2).floor := Rat.le_floor_iff.mpr (by grind)
  have upper : (x + 1 / 2).floor < n + 1 := Rat.floor_lt_iff.mpr (by grind)
  have hfloor : (x + 1 / 2).floor = n := by omega
  have interior : x + 1 / 2 ≠ (n : Rat) := by grind
  simp [roundEven, hfloor, interior]

/-- The measured value differs from the exact value by at most the given radius. -/
def Within (measured exact radius : Rat) : Prop :=
  exact - radius ≤ measured ∧ measured ≤ exact + radius

private theorem Within.scale {x y e k : Rat} (h : Within x y e) (hk : 0 ≤ k) :
    Within (x * k) (y * k) (e * k) := by
  obtain ⟨lo, hi⟩ := h
  exact ⟨by simpa [Rat.sub_eq_add_neg, Rat.add_mul, Rat.neg_mul] using
           Rat.mul_le_mul_of_nonneg_right lo hk,
         by simpa [Rat.add_mul] using Rat.mul_le_mul_of_nonneg_right hi hk⟩

private theorem Within.accumulate {x y z a b : Rat} (h : Within x y a) (g : Within y z b) :
    Within x z (b + a) := by
  unfold Within at *
  grind

private theorem Within.recover {n : Nat} {x radius : Rat}
    (h : Within x (n : Rat) radius) (small : radius < 1 / 2) : roundEven x = (n : Int) := by
  obtain ⟨lo, hi⟩ := h
  apply recover_count <;> simp only [Rat.intCast_natCast] <;> grind

/-- Multiply the reported concentration by the source volume, then convert the
amount to copies in the target. Each error bound is expressed in the output
units of its step. The conversion bound may include error in the conversion factor. -/
theorem recover_after_transfer (n : Nat) {volume factor : Rat}
    (hv : 0 < volume) (hf : 0 < factor)
    {ideal reported amount copies ec ea ek : Rat}
    (count : ideal * volume * factor = (n : Rat))
    (concentration_error : Within reported ideal ec)
    (amount_error : Within amount (reported * volume) ea)
    (conversion_error : Within copies (amount * factor) ek)
    (budget : (ec * volume + ea) * factor + ek < 1 / 2) :
    roundEven copies = (n : Int) := by
  have source := amount_error.accumulate (concentration_error.scale (Rat.le_of_lt hv))
  have total := conversion_error.accumulate (source.scale (Rat.le_of_lt hf))
  rw [count] at total
  exact total.recover budget

/-- Unit roundoff for binary64 with rounding to nearest. -/
def unitRoundoff : Rat := 1 / 2 ^ 53

/-- Count-to-concentration-to-count with unchanged substance units. If division
and multiplication each satisfy the binary64 relative error bound, every count
up to 2⁵⁰ survives. The premise on division is a condition on the concentration
actually reported by the backend. -/
theorem recover_binary64_counts (n : Nat) (size : n ≤ 2 ^ 50)
    {volume concentration amount : Rat} (hv : 0 < volume)
    (division : Within concentration (n / volume) ((n / volume) * unitRoundoff))
    (multiplication : Within amount (concentration * volume)
      ((concentration * volume) * unitRoundoff)) :
    roundEven amount = (n : Int) := by
  have cancel : (n : Rat) / volume * volume = n := Rat.div_mul_cancel (by grind)
  have radius : (n / volume * unitRoundoff) * volume = (n : Rat) * unitRoundoff := by
    calc
      _ = ((n : Rat) / volume * volume) * unitRoundoff := by grind
      _ = _ := by rw [cancel]
  have scaled := division.scale (Rat.le_of_lt hv)
  rw [radius, cancel] at scaled
  have limit : (n : Rat) ≤ 2 ^ 50 := Rat.natCast_le_natCast.mpr size
  have bound := scaled.2
  have budget : (n : Rat) * unitRoundoff + (concentration * volume) * unitRoundoff < 1 / 2 := by
    unfold unitRoundoff at *
    grind
  exact (multiplication.accumulate scaled).recover budget

end MobsPy.StageTransfer
