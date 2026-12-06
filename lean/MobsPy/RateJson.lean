import Lean.Data.Json
import MobsPy.MassAction

namespace MobsPy.RateJson

open Lean MassAction

/-- JSON carries each rational as two integers to preserve the emitted decimal exactly. -/
instance : FromJson Rat where
  fromJson? j := do
    let (n, d) ← fromJson? (α := Int × Nat) j
    if d == 0 then throw "Zero denominator in kinetic law"
    return Rat.divInt n d

deriving instance FromJson for Variable
deriving instance FromJson for Expr
deriving instance FromJson for SourceRateUnit

end MobsPy.RateJson
