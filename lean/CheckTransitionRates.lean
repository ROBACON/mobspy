import MobsPySource.TransitionJson

open Lean MobsPy MobsPy.ArithmeticRates MobsPySource.TransitionRates

private structure Row where
  sourceIndex : Nat
  emitted : Channel EmittedLaw
  deriving FromJson

private structure Input where
  particlesPerUnit : Rat
  source : List (Channel SourceLaw)
  rows : List Row
  deriving FromJson

private def validate (i : Input) : Bool := Id.run do
  if h : 0 < i.particlesPerUnit then
    let some pairs := i.rows.mapM (fun row => do return (← i.source[row.sourceIndex]?, row.emitted))
      | return false
    return check ⟨_, h⟩ toString i.source pairs
  return false

def main : IO UInt32 := do
  let text ← (← IO.getStdin).readToEnd
  match Json.parse text >>= fromJson? (α := Input) with
  | .error msg => (← IO.getStderr).putStrLn msg; return 2
  | .ok input =>
    if validate input then return 0
    (← IO.getStderr).putStrLn "Reaction inventory, stoichiometry or kinetic law differs."
    return 1
