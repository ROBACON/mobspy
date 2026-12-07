import Init.Data.Rat.Basic

namespace PythonFragment

/-- Nearest integer with ties to even, as in Python's one-argument `round`.
At a midpoint, the floor of `x + 1/2` is the larger of the two candidates. -/
def roundEven (x : Rat) : Int :=
  let shifted := x + 1 / 2
  let upper := shifted.floor
  if shifted = (upper : Rat) ∧ upper % 2 = 1 then upper - 1 else upper

/-- Python's conversion of a finite float to an integer truncates toward zero. -/
def truncateInt (x : Rat) : Int := x.num.tdiv x.den

end PythonFragment
