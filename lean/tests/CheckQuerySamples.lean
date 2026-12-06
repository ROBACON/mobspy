import Lean.Data.Json
import MobsPy.ResultQuery

/-! Compare indexed Python query results with Lean's sum over concrete columns.
The fixture uses integer-valued trajectories so that the comparison is exact. -/

open Lean MobsPy.ResultQuery

deriving instance FromJson for SpeciesKey

structure Column where
  key : SpeciesKey
  values : List Nat
  deriving FromJson

structure DataRun where
  samples : Nat
  columns : List Column
  deriving FromJson

def DataRun.valid (r : DataRun) : Bool :=
  decide (r.columns.map Column.key).Nodup && r.columns.all (·.values.length == r.samples)

def DataRun.asRun (r : DataRun) : Run where
  species := r.columns.map Column.key
  sample := fun key t => ((r.columns.find? (·.key == key)).bind (·.values[t]?)).getD 0
  stored := fun _ => none

structure Observation where
  runIndex : Nat
  key : SpeciesKey
  trajectories : List (List Nat)
  deriving FromJson

structure Input where
  runs : List DataRun
  observations : List Observation
  deriving FromJson

def agrees (runs : List DataRun) (obs : Observation) : Bool := Id.run do
  let some r := runs[obs.runIndex]? | return false
  let [values] := obs.trajectories | return false
  if values.length != r.samples then return false
  let model := runs.map DataRun.asRun
  return (List.range r.samples).all fun t =>
    indexed model obs.runIndex obs.key t false == some [(values[t]! : Rat)]

def main : IO UInt32 := do
  let text ← (← IO.getStdin).readToEnd
  match Json.parse text >>= fromJson? (α := Input) with
  | .error msg => throw (IO.userError msg)
  | .ok input =>
    if input.runs.all DataRun.valid && input.observations.all (agrees input.runs) then return 0
    throw (IO.userError "Indexed query differs from the concrete species in the selected run")
