import PythonFragment.Semantics

/-! Run the extracted fixture with finite Python lists and return its integer result. -/
open Lean PythonFragment

structure Probe where
  function : Function
  axes : List (List Nat)
  deriving FromJson

def main : IO Unit := do
  let input ← (← IO.getStdin).getLine
  let probe : Probe ← IO.ofExcept (Json.parse input >>= fromJson?)
  let xs := probe.axes.map fun ns => Value.list (K := String) (ns.map fun (n : Nat) => .integer n)
  let some (.integer n, _) := call probe.function [.list xs]
    | throw (IO.userError "expected an integer result")
  IO.println n
