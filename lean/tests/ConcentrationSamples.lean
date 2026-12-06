import Lean.Data.Json
import MobsPy.ConcentrationUnits

/-! Exact representations of the same physical samples for the Python output-conversion test. -/

open Lean MobsPy.ConcentrationUnits

private abbrev Scale := {x : Rat // 0 < x}
private def avogadro : Nat := 602214076 * 10^15

private def amounts : List (String × Scale) :=
  [("count", ⟨1, by decide⟩),
   ("mole", ⟨avogadro, by decide +kernel⟩),
   ("micromole", ⟨avogadro / (10^6 : Rat), by decide +kernel⟩)]

private def volumes : List (String × Scale) :=
  [("liter", ⟨1, by decide⟩),
   ("milliliter", ⟨1 / 1000, by decide +kernel⟩),
   ("microliter", ⟨1 / 1000000, by decide +kernel⟩)]

private def samples (amount volume : String × Scale) : Json := Id.run do
  let units : Units := ⟨amount.2, volume.2⟩
  let values := [0, 1, 602214076].map fun n =>
    let c := concentrationIn units n (1 / 1000)
    (c.num, c.den)
  return Json.mkObj [("amount", toJson amount.1), ("volume", toJson volume.1),
                     ("values", toJson values)]

def main : IO Unit := do
  IO.println (toJson (amounts.flatMap fun a => volumes.map (samples a))).compress
