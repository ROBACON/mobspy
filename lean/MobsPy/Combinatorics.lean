import Std

/-! Counting ordered and unordered samples of distinct objects. -/
namespace MobsPy.Combinatorics

def factorial : Nat → Nat
  | 0 => 1
  | r + 1 => (r + 1) * factorial r

/-- Ordered selections without replacement. -/
def falling : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, r + 1 => (n + 1) * falling n r

/-- Unordered selections, by excluding or including the last object. -/
def choose : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, r + 1 => choose n (r + 1) + choose n r

theorem falling_pos_iff (n r : Nat) : 0 < falling n r ↔ r ≤ n := by
  induction n generalizing r with
  | zero => cases r <;> simp [falling]
  | succ n ih => cases r <;> simp [falling, Nat.mul_pos_iff_of_pos_left, ih]

/-- Classify an ordered selection by whether it uses the last object.
If used, that object may occupy any of the r+1 positions. -/
private theorem falling_succ (n r : Nat) :
    falling (n+1) (r+1) = falling n (r+1) + (r+1) * falling n r := by
  induction n generalizing r with
  | zero => cases r <;> simp [falling]
  | succ n ih =>
    cases r with
    | zero => simp [falling]
    | succ r =>
      have h := ih r
      simp only [falling] at h ⊢
      grind

/-- Each unordered selection has exactly r! orderings. -/
theorem falling_eq_factorial_choose (n r : Nat) :
    falling n r = factorial r * choose n r := by
  induction n generalizing r with
  | zero => cases r <;> simp [falling, factorial, choose]
  | succ n ih =>
    cases r with
    | zero => rfl
    | succ r => rw [falling_succ, ih, ih, choose, Nat.mul_add, factorial]; grind

end MobsPy.Combinatorics
