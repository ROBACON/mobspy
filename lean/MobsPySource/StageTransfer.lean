import MobsPy.StageTransfer
import PythonFragment

namespace MobsPySource.StageTransfer

open PythonFragment

def implementation : Function :=
  pythonFromFile% "../../mobspy/sbml/runner.py" "_discrete_item_count"

/-- Call the runner's helper with the finite float represented exactly by `amount`. -/
def discreteItemCount (amount : Rat) (recover : Bool) : Option (Value String) :=
  runValue implementation [.finiteFloat amount, .boolean recover]

/-- The actual return expression selects nearest-even recovery for a discrete
source and truncation toward zero for a continuous source. -/
theorem discrete_item_count_eq (x : Rat) (recover : Bool) :
    discreteItemCount x recover = some (.integer (if recover then roundEven x else truncateInt x)) := by
  cases recover <;> rfl

theorem recover_count (n : Int) (x : Rat)
    (lo : (n : Rat) - 1 / 2 < x) (hi : x < (n : Rat) + 1 / 2) :
    discreteItemCount x true = some (.integer n) := by
  rw [discrete_item_count_eq]
  exact congrArg (fun i => some (.integer i : Value String)) (MobsPy.StageTransfer.recover_count n x lo hi)

/-- The same recovery holds after a change of volume or amount units when the
three error bounds propagated to the target sum to less than half a copy. -/
theorem recover_after_transfer (n : Nat) {volume factor : Rat} (hv : 0 < volume) (hf : 0 < factor)
    {ideal reported amount copies ec ea ek : Rat}
    (count : ideal * volume * factor = (n : Rat))
    (concentrationError : MobsPy.StageTransfer.Within reported ideal ec)
    (amountError : MobsPy.StageTransfer.Within amount (reported * volume) ea)
    (conversionError : MobsPy.StageTransfer.Within copies (amount * factor) ek)
    (budget : (ec * volume + ea) * factor + ek < 1 / 2) :
    discreteItemCount copies true = some (.integer n) := by
  rw [discrete_item_count_eq]
  exact congrArg (fun i => some (.integer i : Value String))
    (MobsPy.StageTransfer.recover_after_transfer n hv hf count concentrationError
      amountError conversionError budget)

/-- A bound on the backend's division error and the reconstruction's
multiplication error suffices for every count up to 2^50. -/
theorem recover_binary64_counts (n : Nat) (size : n ≤ 2 ^ 50)
    {volume concentration amount : Rat} (hv : 0 < volume)
    (division : MobsPy.StageTransfer.Within concentration (n / volume)
      ((n / volume) * MobsPy.StageTransfer.unitRoundoff))
    (multiplication : MobsPy.StageTransfer.Within amount (concentration * volume)
      ((concentration * volume) * MobsPy.StageTransfer.unitRoundoff)) :
    discreteItemCount amount true = some (.integer n) := by
  rw [discrete_item_count_eq]
  exact congrArg (fun i => some (.integer i : Value String))
    (MobsPy.StageTransfer.recover_binary64_counts n size hv division multiplication)

end MobsPySource.StageTransfer
