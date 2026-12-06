import Std

/-! Reporting a concentration in a different amount unit and volume unit.
All conversion factors are exact rational numbers. The reference units here
are particles and litres. A mole contains exactly 602214076 × 10¹⁵ particles. -/

namespace MobsPy.ConcentrationUnits

structure Units where
  particlesPerAmount : {x : Rat // 0 < x}
  litresPerVolume : {x : Rat // 0 < x}

/-- Convert an amount, a volume, or a concentration given in the source units. -/
def convertAmount (src dst : Units) (a : Rat) : Rat :=
  a * (src.particlesPerAmount.val / dst.particlesPerAmount.val)

def convertVolume (src dst : Units) (v : Rat) : Rat :=
  v * (src.litresPerVolume.val / dst.litresPerVolume.val)

def convertConcentration (src dst : Units) (c : Rat) : Rat :=
  c * (src.particlesPerAmount.val / dst.particlesPerAmount.val) *
    (dst.litresPerVolume.val / src.litresPerVolume.val)

/-- Convert a native concentration in one step, or convert the amount and
volume separately and divide. Both paths give the same target value. -/
theorem convert_quotient (src dst : Units) (a : Rat) (v : {x : Rat // 0 < x}) :
    convertConcentration src dst (a / v.val) =
      convertAmount src dst a / convertVolume src dst v.val := by
  simp only [convertConcentration, convertAmount, convertVolume, Rat.div_def,
    Rat.inv_mul_rev, Rat.inv_inv]
  grind

/-- Independent specification. Express a physical amount (particles) and
volume (litres) separately in the requested units, then take their quotient. -/
def concentrationIn (units : Units) (particles litres : Rat) : Rat :=
  (particles / units.particlesPerAmount.val) / (litres / units.litresPerVolume.val)

/-- The reported concentration depends only on the physical sample and the
requested units, for every positive choice of native unit scales. -/
theorem report_invariant (native output : Units) (particles litres : Rat) (hv : 0 < litres) :
    convertConcentration native output (concentrationIn native particles litres) =
      concentrationIn output particles litres := by
  have pos : 0 < litres / native.litresPerVolume.val :=
    Rat.mul_pos hv (Rat.inv_pos.mpr native.litresPerVolume.property)
  rw [concentrationIn, convert_quotient native output _ ⟨_, pos⟩]
  have cancel (x a b : Rat) (ha : 0 < a) : x / a * (a / b) = x / b := by
    rw [Rat.div_def a b, ← Rat.mul_assoc, Rat.div_mul_cancel (Rat.ne_of_gt ha)]
    rfl
  simp [convertAmount, convertVolume, concentrationIn, cancel _ _ _ native.particlesPerAmount.property,
    cancel _ _ _ native.litresPerVolume.property]

end MobsPy.ConcentrationUnits
