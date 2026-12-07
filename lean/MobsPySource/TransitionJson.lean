import MobsPy.RateJson
import MobsPySource.TransitionRates

open Lean MobsPy MobsPy.ArithmeticRates MobsPySource.TransitionRates

deriving instance FromJson for MassAction.Reactant
deriving instance FromJson for Op
deriving instance FromJson for Tree
deriving instance FromJson for Mode
deriving instance FromJson for Number
deriving instance FromJson for Atom
deriving instance FromJson for SourceLaw
deriving instance FromJson for EmittedLaw
deriving instance FromJson for Channel
