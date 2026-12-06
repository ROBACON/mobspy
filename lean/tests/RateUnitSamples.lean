import Lean.Data.Json
import MobsPy.RateUnits

open Lean MobsPy.RateUnits

/-- All input coefficients have magnitude two in moles, litres and seconds. -/
private def sample (amount volume time : String) (s : Scale) : Json :=
  let coeffs := [0, 1, 2, 3].map fun m =>
    let k := s.coefficient m 2
    (k.num, k.den)
  Json.mkObj [("amount", toJson amount), ("volume", toJson volume),
              ("time", toJson time), ("coefficients", toJson coeffs)]

def main : IO Unit := do
  let one := (⟨1, by decide⟩ : {x : Rat // 0 < x})
  let thousand := (⟨1000, by decide⟩ : {x : Rat // 0 < x})
  let minute := (⟨1/60, by decide +kernel⟩ : {x : Rat // 0 < x})
  let rows := [sample "millimole" "liter" "second" ⟨thousand, one, one⟩,
               sample "mole" "milliliter" "second" ⟨one, thousand, one⟩,
               sample "millimole" "milliliter" "minute" ⟨thousand, thousand, minute⟩]
  IO.println (toJson rows).compress
