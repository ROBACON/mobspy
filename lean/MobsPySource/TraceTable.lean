import MobsPy.StageMerge
import PythonFragment

/-! Representation of a backend time series in the Python fragment. -/
namespace MobsPySource.TraceTable
open PythonFragment MobsPy.StageMerge

def numbers (xs : List Rat) : Value String := .list (xs.map .finiteFloat)
def rows (t : Table) : List (String × Value String) := t.map fun (k, xs) => (k, numbers xs)
def encode (t : Table) : Value String := .table (rows t)

theorem lookup_rows (t : Table) (k : String) :
    (rows t).lookup k = (t.lookup k).map numbers := by
  induction t with
  | nil => rfl
  | cons p t ih =>
    obtain ⟨key, xs⟩ := p
    change ((key, numbers xs) :: rows t).lookup k = _
    simp only [List.lookup_cons]
    cases k == key <;> simp [ih]

end MobsPySource.TraceTable
