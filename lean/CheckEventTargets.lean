import MobsPy.RateJson
import MobsPySource.EventAssignments
import MobsPySource.EventTargets

open Lean MobsPy.FamilyModel MobsPy.EventTargets MobsPySource.EventTargets

deriving instance FromJson for Axis
deriving instance FromJson for Stock
deriving instance FromJson for MobsPy.EventTargets.Declaration

deriving instance FromJson for Quantity

private structure Input where
  stocks : List Stock
  declarations : List MobsPy.EventTargets.Declaration
  quantities : List (String × Quantity)
  volume : Rat
  emitted : Rows
  deriving FromJson

private def validate (i : Input) : Except String Unit := do
  unless 0 < i.volume do throw "Expected a positive compartment volume."
  unless (i.stocks.map Stock.name).Nodup && (i.quantities.map Prod.fst).Nodup do
    throw "Duplicate stock or quantity name."
  let some es := i.declarations.mapM (resolve i.stocks) | throw "Unknown stock or invalid event selector."
  unless es.all (fun e => (i.quantities.lookup e.quantity).isSome) do throw "Missing quantity."
  let formula := fun key name => ((i.quantities.lookup name).map fun q =>
    q.formula key i.volume).getD ""
  unless check es formula i.emitted do throw "Exported event targets or formulas differ."

def main : IO UInt32 := do
  match Json.parse (← (← IO.getStdin).readToEnd) >>= fromJson? >>= validate with
  | .error msg => (← IO.getStderr).putStrLn msg; return 1
  | .ok () => return 0
