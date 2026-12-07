import Std

/-! Fully observed Cartesian products of finite iterables, in itertools.product order. -/
namespace PythonFragment

def cartesian : List (List α) → List (List α)
  | [] => [[]]
  | axis :: rest =>
    let tails := cartesian rest
    axis.flatMap fun x => tails.map (x :: ·)

@[simp] theorem cartesian_map (f : α → β) (axes : List (List α)) :
    cartesian (axes.map (List.map f)) = (cartesian axes).map (List.map f) := by
  induction axes with
  | nil => rfl
  | cons a rest ih => simp [cartesian, ih, List.map_flatMap, List.flatMap_map,
      List.map_map, Function.comp_def]

def inBounds : List Nat → List Nat → Bool
  | [], [] => true
  | n :: ns, i :: is => decide (i < n) && inBounds ns is
  | _, _ => false

private theorem prefix_count (tails : List (List Nat)) (x i : Nat) (is : List Nat) :
    (tails.map (x :: ·)).count (i :: is) = if x = i then tails.count is else 0 := by
  induction tails with
  | nil => simp
  | cons a rest ih =>
    by_cases h : x = i <;> by_cases k : a = is <;> simp_all

/-- Every in-range vector occurs exactly once; a repeated option value still
has a distinct index. The rightmost index varies fastest. -/
theorem count_indices (sizes indices : List Nat) :
    (cartesian (sizes.map List.range)).count indices =
      if inBounds sizes indices then 1 else 0 := by
  classical
  induction sizes generalizing indices with
  | nil => cases indices <;> simp [cartesian, inBounds]
  | cons n rest ih =>
    cases indices with
    | nil =>
      simp [cartesian, List.count_eq_zero, inBounds]
    | cons i is =>
      let tails := cartesian (rest.map List.range)
      simp only [List.map_cons, cartesian, List.count_flatMap, Function.comp_def]
      change ((List.range n).map (fun x => (tails.map (x :: ·)).count (i :: is))).sum = _
      simp only [prefix_count]
      have sum (xs : List Nat) : (xs.map (fun x => if x = i then tails.count is else 0)).sum =
          xs.count i * tails.count is := by
        induction xs with
        | nil => simp
        | cons a as ih' => by_cases h : a = i <;> simp_all [Nat.add_mul, Nat.add_comm]
      rw [sum]
      by_cases h : i < n <;> simp [tails, ih, inBounds, List.nodup_range.count, h]

end PythonFragment
