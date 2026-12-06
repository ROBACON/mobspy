import Lean.Data.Json
import MobsPy

/-! Read one source rule and its real compiler output as JSON on standard input. -/

open Lean MobsPy

deriving instance FromJson for Rule
deriving instance FromJson for CompiledReaction
deriving instance FromJson for CompiledModel

structure Input where
  rule : Rule
  compiled : CompiledModel
  deriving FromJson

def main : IO UInt32 := do
  let stdin ← IO.getStdin
  let input ← stdin.readToEnd
  match Json.parse input >>= fromJson? (α := Input) with
  | .error message =>
    (← IO.getStderr).putStrLn message
    return 2
  | .ok data =>
    if check data.rule data.compiled then return 0
    (← IO.getStderr).putStrLn "Compiled species or reactions differ from the unary rule."
    return 1
