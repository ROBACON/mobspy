import MobsPy.BinaryFamily
import MobsPy.RateJson

open Lean MobsPy BinaryFamily

deriving instance FromJson for Stoichiometry.Reaction
deriving instance FromJson for Channel
deriving instance FromJson for Convention

private structure Input where
  variants : List String
  unit : Convention
  coefficient : Rat
  particlesPerUnit : Rat
  channels : List Channel
  deriving FromJson

def main : IO UInt32 := do
  let text ← (← IO.getStdin).readToEnd
  match Json.parse text >>= fromJson? (α := Input) with
  | .error msg =>
    (← IO.getStderr).putStrLn msg
    return 2
  | .ok i =>
    if h : 0 < i.particlesPerUnit then
      if BinaryFamily.check i.variants i.unit i.coefficient ⟨_, h⟩ i.channels then return 0
      (← IO.getStderr).putStrLn "Binary family expansion differs in channels, stoichiometry or kinetics."
      return 1
    (← IO.getStderr).putStrLn "The native amount unit must contain a positive number of particles."
    return 2
