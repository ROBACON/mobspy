import Std

/-! Changing coordinates between a particle rate and a concentration rate in
a fixed compartment. Concentrations are particles per native volume unit. -/

namespace MobsPy.RateCoordinates

abbrev Rate (Species : Type) := (Species → Rat) → Rat

/-- Evaluate a concentration rate at the concentrations corresponding to the
given counts, then convert its output to particles per time. -/
def inCounts {Species : Type} (v : Rat) (f : Rate Species) : Rate Species :=
  fun n => v * f (fun i => n i / v)

/-- Evaluate a particle rate at the counts corresponding to the given
concentrations, then convert its output to concentration per time. -/
def inConcentrations {Species : Type} (v : Rat) (g : Rate Species) : Rate Species :=
  fun c => g (fun i => v * c i) / v

/-- At every positive fixed volume, the conversions are inverse on all rate
functions, for any species index type. No particular kinetic form is assumed. -/
theorem round_trip {Species : Type} (v : {x : Rat // 0 < x}) (f : Rate Species) :
    inConcentrations v.val (inCounts v.val f) = f ∧
    inCounts v.val (inConcentrations v.val f) = f := by
  have hv := Rat.ne_of_gt v.property
  have left (a : Rat) : v.val * a / v.val = a := by
    rw [Rat.mul_comm, Rat.mul_div_cancel hv]
  have right (a : Rat) : v.val * (a / v.val) = a := by
    rw [Rat.mul_comm, Rat.div_mul_cancel hv]
  constructor <;> funext x <;> simp [inCounts, inConcentrations, left, right]

end MobsPy.RateCoordinates
