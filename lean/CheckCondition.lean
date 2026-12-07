import MobsPy.RateJson
import MobsPySource.Conditions

open Lean MobsPySource.Conditions

deriving instance FromJson for Operand
deriving instance FromJson for Comparison
deriving instance FromJson for Condition

private structure Input where
  volume : Rat
  source : Condition
  emitted : Condition
  deriving FromJson

def main : IO UInt32 := do
  let text ← (← IO.getStdin).readToEnd
  match Json.parse text >>= fromJson? (α := Input) with
  | .error msg => (← IO.getStderr).putStrLn msg; return 2
  | .ok i =>
    if h : 0 < i.volume then
      if check ⟨_, h⟩ i.source i.emitted then return 0
    (← IO.getStderr).putStrLn "Condition or compartment volume differs."
    return 1
