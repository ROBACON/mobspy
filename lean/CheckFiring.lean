import Lean.Data.Json
import MobsPy.Stoichiometry

/-! Validate the two lists of stoichiometries extracted from one SBML reaction.
Return its signed matrix column and the result of a firing at the supplied state. -/
open Lean MobsPy.Stoichiometry

deriving instance FromJson for Reaction

private structure Input where
  source : Reaction
  emitted : Reaction
  particles : List (String × Nat)
  deriving FromJson

def main : IO UInt32 := do
  let text ← (← IO.getStdin).readToEnd
  match Json.parse text >>= fromJson? (α := Input) with
  | .error msg =>
    (← IO.getStderr).putStrLn msg
    return 2
  | .ok i =>
    unless check i.source i.emitted do
      (← IO.getStderr).putStrLn "Reactant or product multiplicities differ."
      return 1
    let ids := i.particles.map Prod.fst
    unless ids.Nodup && (i.emitted.reactants ++ i.emitted.products).all (fun row => ids.contains row.2) do
      (← IO.getStderr).putStrLn "Supply one count per species, including every reaction participant."
      return 2
    let n : State := fun s => (i.particles.lookup s).getD 0
    let after := (fire i.emitted n).map fun a => ids.map a
    IO.println (Json.mkObj [("change", toJson (ids.map (change i.emitted))),
                            ("after", toJson after)]).compress
    return 0
