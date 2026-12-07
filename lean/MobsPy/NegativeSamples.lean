import Std

/-! Earliest negative sample among selected columns of a finite concentration table. -/
namespace MobsPy.NegativeSamples

abbrev Matrix := List (List Rat)
abbrev Position := Nat × Option Nat

def NegativeAt (column : List Rat) (row : Nat) : Prop :=
  ∃ x, column[row]? = some x ∧ x < 0

def checkColumn (xs : List Rat) (column : Nat) (best : Position) : Position :=
  match (xs.take best.1).findIdx? (· < 0) with
  | none => best
  | some i => (i, some column)

/-- Before the reported row every inspected column is nonnegative. A reported
position names a negative retained cell. With no hit the row is the cutoff. -/
structure Correct (m : Matrix) (cutoff : Nat) (seen : List Nat) (best : Position) : Prop where
  before : ∀ col ∈ seen, ∀ i < best.1, ¬ NegativeAt (m[col]?.getD []) i
  result : match best.2 with
    | none => best.1 = cutoff
    | some col => best.1 < cutoff ∧ col ∈ seen ∧ NegativeAt (m[col]?.getD []) best.1

/-- No alert is equivalent to nonnegativity of every inspected, retained cell. -/
theorem Correct.no_hit_iff {m : Matrix} {n : Nat} {cols : List Nat} {pos : Position}
    (ok : Correct m n cols pos) :
    pos.2 = none ↔ ∀ c ∈ cols, ∀ i < n, ¬ NegativeAt (m[c]?.getD []) i := by
  obtain ⟨row, col⟩ := pos
  cases col with
  | none =>
    have atEnd : row = n := ok.result
    subst row
    exact ⟨fun _ => ok.before, fun _ => rfl⟩
  | some col =>
    obtain ⟨inside, selected, negative⟩ := ok.result
    exact ⟨fun h => by contradiction, fun clean => (clean col selected row inside negative).elim⟩

theorem initial_correct (m : Matrix) (n : Nat) : Correct m n [] (n, none) :=
  ⟨by simp, rfl⟩

private theorem prefix_hit {xs : List Rat} {n i : Nat} (hi : i < n) :
    NegativeAt (xs.take n) i ↔ NegativeAt xs i := by
  simp [NegativeAt, List.getElem?_take_of_lt hi]

theorem checkColumn_correct {m : Matrix} {n : Nat} {seen : List Nat} {best : Position}
    (ok : Correct m n seen best) (col : Nat) :
    Correct m n (seen ++ [col]) (checkColumn (m[col]?.getD []) col best) := by
  obtain ⟨b, old⟩ := best
  let xs := m[col]?.getD []
  change Correct m n _ (checkColumn xs col (b, old))
  have bound : b ≤ n := by
    have := ok.result
    cases old with
    | none => exact Nat.le_of_eq this
    | some c => exact Nat.le_of_lt this.1
  cases h : (xs.take b).findIdx? (· < 0) with
  | none =>
    simp only [checkColumn, h]
    constructor
    · intro c member i earlier
      rcases List.mem_append.mp member with prev | new
      · exact ok.before c prev i earlier
      · have eq : c = col := by simpa using new
        subst c
        intro bad
        obtain ⟨x, hx, neg⟩ := (prefix_hit earlier).mpr bad
        have clean := List.of_findIdx?_eq_none h i
        change (xs.take b)[i]? = some x at hx
        rw [hx] at clean
        exact clean neg
    · have saved := ok.result
      cases old <;> simp_all
  | some i =>
    obtain ⟨inside, hit, earlier⟩ := List.findIdx?_eq_some_iff_getElem.mp h
    have ib : i < b := by
      rw [List.length_take] at inside
      exact Nat.lt_of_lt_of_le inside (Nat.min_le_left ..)
    simp only [checkColumn, h]
    constructor
    · intro c member j ji
      rcases List.mem_append.mp member with prev | new
      · exact ok.before c prev j (Nat.lt_trans ji ib)
      · have eq : c = col := by simpa using new
        subst c
        intro bad
        obtain ⟨y, hy, neg⟩ := (prefix_hit (Nat.lt_trans ji ib)).mpr bad
        have before := earlier j ji
        change (xs.take b)[j]? = some y at hy
        rw [List.getElem?_eq_getElem (Nat.lt_trans ji inside)] at hy
        cases hy
        simp_all
    · exact ⟨Nat.lt_of_lt_of_le ib bound, by simp,
        (prefix_hit ib).mp ⟨_, List.getElem?_eq_getElem inside, of_decide_eq_true hit⟩⟩

end MobsPy.NegativeSamples
