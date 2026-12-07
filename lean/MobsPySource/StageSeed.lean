import MobsPySource.StageTransfer

/-! Selection of the initial amount passed to the next simulation stage. -/
namespace MobsPySource.StageSeed
open PythonFragment

private def classifier := pythonFromFile% "../../mobspy/types.py" "is_discrete_method"
private def seedFn := pythonFromFile% "../../mobspy/sbml/runner.py" "_stage_seed_amount"

/-- MobsPy's three discrete solvers, using their normalized public method names. -/
def discrete (method : String) : Bool :=
  decide (method = "stochastic" ∨ method = "directmethod" ∨ method = "tauleap")

private def classify (s : String) :=
  (call classifier [.string s] {toText := some}).map Prod.fst

private theorem classify_eq (s : String) : classify s = some (.boolean (discrete s)) := by
  simp [classify, classifier, call, initial, exec, eval, Frame.bind, textOf, discrete,
    guard]

private def callees : Globals String where
  functionCall
    | "mobspy.types.is_discrete_method", [.string s] => classify s
    | "_discrete_item_count", [.finiteFloat x, .boolean recover] =>
        StageTransfer.discreteItemCount x recover
    | _, _ => none

def seed (x : Rat) (source target : String) (items : Bool) :=
  (call seedFn [.finiteFloat x, .string source, .string target, .boolean items] callees).map Prod.fst

/-- For every finite amount already expressed in target units, discrete item
targets recover a discrete source by rounding to nearest-even and truncate a
continuous source toward zero. Other targets preserve the supplied amount. -/
theorem seed_eq (x : Rat) (source target : String) (items : Bool) :
    seed x source target items = some
      (if items && discrete target then
        .integer (if discrete source then roundEven x else truncateInt x)
       else .finiteFloat x) := by
  cases items <;> cases ht : discrete target <;> cases hs : discrete source <;>
    simp [seed, seedFn, call, exec, initial, eval, Frame.bind, guard, callees, classify_eq,
      StageTransfer.discrete_item_count_eq, ht, hs]

/-- A transfer between any two discrete methods preserves the intended count
when the converted amount differs from it by strictly less than half an item. -/
theorem preserves_count (source target : String) (hs : discrete source = true)
    (ht : discrete target = true) (n : Int) (x : Rat)
    (lo : (n : Rat) - 1 / 2 < x) (hi : x < (n : Rat) + 1 / 2) :
    seed x source target true = some (.integer n) := by
  rw [seed_eq]
  simp [ht, hs, MobsPy.StageTransfer.recover_count n x lo hi]

end MobsPySource.StageSeed
