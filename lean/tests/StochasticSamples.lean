import Lean.Data.Json
import MobsPy.StochasticMassAction

open Lean MobsPy.MassAction MobsPy.StochasticMassAction

/-! Exact propensities for a concentration coefficient of 3/2, in particle
and litre units. The count coefficient is independent input to the second
compilation in the Python test. Each row describes the same physical reaction. -/

private def rows (r : Reaction) (a b : Nat) : List Json := [1, 4].map fun (v : Nat) =>
  let n : Counts := fun name => if name == "A" then a else b
  let k := countCoefficient r (3/2) v
  let rate := combinationRate r k * eligible r n
  Json.mkObj [("reactants", toJson (r.reactants.map fun s => (s.species, s.multiplicity))),
              ("a", toJson a), ("b", toJson b), ("volume", toJson v),
              ("propensity", toJson (rate.num, rate.den))]

def main : IO Unit := do
  let mixed : Reaction := ⟨[⟨"A", 2⟩, ⟨"B", 2⟩], by decide⟩
  let samples :=
    rows ⟨[], by decide⟩ 0 0 ++
    rows ⟨[⟨"A", 1⟩], by decide⟩ 3 0 ++
    rows ⟨[⟨"A", 1⟩, ⟨"B", 1⟩], by decide⟩ 2 3 ++
    rows ⟨[⟨"A", 3⟩], by decide⟩ 2 0 ++
    rows ⟨[⟨"A", 3⟩], by decide⟩ 5 0 ++
    rows mixed 4 1 ++ rows mixed 4 3
  IO.println (toJson samples).compress
