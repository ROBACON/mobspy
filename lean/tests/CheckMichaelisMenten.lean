import MobsPy.RateJson
import MobsPy.MichaelisMenten

/-! Validate the MathML tree of a reaction against its source parameters. -/

open Lean MobsPy.MichaelisMenten

deriving instance FromJson for SubstrateUnit
deriving instance FromJson for Parameters
deriving instance FromJson for Formula

structure Input where
  source : Parameters
  law : Formula
  deriving FromJson

def main : IO UInt32 := do
  let text ← (← IO.getStdin).readToEnd
  match Json.parse text >>= fromJson? (α := Input) with
  | .error msg =>
    (← IO.getStderr).putStrLn msg
    return 2
  | .ok input => return if check input.source input.law then 0 else 1
