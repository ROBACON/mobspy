import MobsPy.RateJson
import MobsPy.RateUnits

/-! Read a source reaction and the product expression extracted from SBML MathML. -/

open Lean MobsPy.MassAction

deriving instance FromJson for Reactant

private structure Input where
  reactants : List Reactant
  sourceUnit : Option SourceRateUnit := none
  countBased : Bool := false
  rate : Rat
  law : Expr
  deriving FromJson

def main : IO UInt32 := do
  let text ← (← IO.getStdin).readToEnd
  match Json.parse text >>= fromJson? (α := Input) with
  | .error msg =>
    (← IO.getStderr).putStrLn msg
    return 2
  | .ok input =>
    let accepted := match input.sourceUnit with
      | none =>
        let checkLaw := if input.countBased then MobsPy.RateUnits.checkCount else check
        checkLaw input.reactants input.rate input.law
      | some unit => input.reactants.isEmpty && checkSource unit input.rate input.law
    if accepted then return 0
    (← IO.getStderr).putStrLn "The kinetic law differs from the source mass-action rate."
    return 1
