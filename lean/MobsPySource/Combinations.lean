import MobsPy.Cartesian
import PythonFragment.Semantics
import PythonFragment.Extract

/-! Complete output of the compiler's Cartesian-product iterator on finite pools. -/
namespace MobsPySource.Combinations
open PythonFragment MobsPy
abbrev V := Value String

private def iterator := pythonYieldedFromFile% "../../mobspy/compiler/expansion.py" "iterator_for_combinations"

private def pool : V → Option (List V)
  | .list xs => some xs
  | _ => none

private def imports : Globals String where
  functionCall name args := do
    guard (name = "itertools.product")
    let pools ← args.mapM pool
    return .list ((assignments pools).map Value.list)

def exhaust (args : List V) := (call iterator args imports).map Prod.fst

/-- Each selection occurs in Cartesian-product order with its input multiplicity. -/
theorem enumerates (pools : List (List V)) :
    exhaust [.list (pools.map Value.list)] = some (.list ((assignments pools).map Value.list)) := by
  have decoded : (pools.map Value.list).mapM pool = some pools := by
    induction pools with
    | nil => rfl
    | cons xs rest ih => simp [List.mapM_cons, pool, ih]
  simp [exhaust, iterator, call, initial, eval, exec, Frame.bind, imports, guard, decoded]

end MobsPySource.Combinations
