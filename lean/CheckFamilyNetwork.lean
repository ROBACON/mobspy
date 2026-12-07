import MobsPySource.TransitionJson
import MobsPySource.FamilyNetwork

open Lean MobsPy MobsPy.FamilyModel MobsPySource.FamilyNetwork MobsPySource.TransitionRates

deriving instance FromJson for Axis
deriving instance FromJson for Stock
deriving instance FromJson for FamilyModel.Reactant
deriving instance FromJson for Product
deriving instance FromJson for FamilyRule
deriving instance FromJson for Amount
deriving instance FromJson for Seed

private structure FamilyInput where
  stocks : List Stock
  rules : List FamilyRule
  seeds : List Seed
  native : List (String × Rat)
  particlesPerUnit : Rat
  volume : Rat
  emitted : List (Channel EmittedLaw)
  deriving FromJson

private def validateFamily (i : FamilyInput) : Except String Unit := do
  unless validDeclarations i.stocks i.rules i.seeds do throw "Invalid source family or characteristic query."
  if hp : 0 < i.particlesPerUnit then
    if hv : 0 < i.volume then
      let scale := ⟨_,hp⟩
      unless checkInitial (expected i.stocks i.seeds scale ⟨_,hv⟩) i.native scale do
        throw "Initial particle state differs."
      let some rules := i.rules.mapM (channels i.stocks) | throw "Unmatched product."
      let source := rules.flatten
      let some rows := matchRows scale source i.emitted | throw "Unexpected reaction or kinetic law."
      unless check scale toString source rows do throw "Reaction multiplicities differ."
      return
  throw "Volume and particle scale must be positive."

def main : IO UInt32 := do
  let text ← (← IO.getStdin).readToEnd
  match Json.parse text >>= fromJson? >>= validateFamily with
  | .error msg => (← IO.getStderr).putStrLn msg; return 1
  | .ok () => return 0
