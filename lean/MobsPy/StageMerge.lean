import Lean

/-! Row semantics for appending a relative-time stage to an accumulated trace.
A shared boundary belongs to the preceding stage. Times are in common units. -/
namespace MobsPy.StageMerge

abbrev Table := List (String × List Rat)

def times (t : Table) := (t.lookup "Time").getD []
def lastOrZero (xs : List Rat) := xs.getLast?.getD 0

/-- A zero start overlaps only when an earlier row exists. -/
def skip : List Rat → List Rat → Nat
  | _ :: _, t :: _ => if t = 0 then 1 else 0
  | _, _ => 0

def keys (t : Table) := t.map Prod.fst

def outputKeys (a b : Table) :=
  keys a ++ (keys b).filter (fun k => !(keys a).contains k)

def aligned (t : Table) : Prop :=
  ∀ k xs, t.lookup k = some xs → xs.length = (times t).length

def column (t : Table) (k : String) (fill : Rat) :=
  (t.lookup k).getD (List.replicate (times t).length fill)

/-- The preceding stage owns all its original rows. -/
def before (a : Table) (k : String) := if k = "Time" then times a else column a k 0

/-- The internal event marker is dimensionless. Species columns are concentrations. -/
def flagName := "_End_Flag_MetaSpecies"
def carryScale (k : String) (ratio : Rat) : Rat := if k = flagName then 1 else ratio

variable (ratio : Rat)

/-- Absolute timestamps, reported values, or the preceding concentration adjusted for
the incoming volume when the species disappears. A species without any preceding value starts at zero. -/
def after (a b : Table) (k : String) :=
  if k = "Time" then (times b).map (· + lastOrZero (times a))
  else column b k (lastOrZero (before a k) * carryScale k ratio)

def joined (a b : Table) (k : String) :=
  before a k ++ (after ratio a b k).drop (skip (times a) (times b))

private theorem column_length (t : Table) (h : aligned t) (k : String) (fill : Rat) :
    (column t k fill).length = (times t).length := by
  cases hx : t.lookup k with
  | none => simp [column, hx]
  | some xs => simpa [column, hx] using h k xs hx

theorem before_length (a : Table) (h : aligned a) (k : String) :
    (before a k).length = (times a).length := by
  unfold before
  split <;> simp [column_length, h]

theorem after_length (a b : Table) (h : aligned b) (k : String) :
    (after ratio a b k).length = (times b).length := by
  unfold after
  split <;> simp [column_length, h]

theorem joined_length (a b : Table) (ha : aligned a) (hb : aligned b) (k : String) :
    (joined ratio a b k).length =
      (times a).length + ((times b).length - skip (times a) (times b)) := by
  simp [joined, before_length a ha, after_length ratio a b hb]

theorem previous_row (a b : Table) (ha : aligned a) (k : String) (i : Nat)
    (hi : i < (times a).length) : (joined ratio a b k)[i]? = (before a k)[i]? := by
  apply List.getElem?_append_left
  simpa [before_length a ha] using hi

theorem stage_row (a b : Table) (ha : aligned a) (k : String) (j : Nat) :
    (joined ratio a b k)[(times a).length + j]? = (after ratio a b k)[skip (times a) (times b) + j]? := by
  simp [joined, List.getElem?_append, before_length a ha, List.getElem?_drop]
  omega

end MobsPy.StageMerge
