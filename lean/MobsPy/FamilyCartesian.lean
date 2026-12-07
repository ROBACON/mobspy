import MobsPy.Cartesian

/-! The compiler enumerates owner tuples first and characteristics second.
Flattening the owner pools before taking the product changes iteration order
but preserves every ordered selection with exactly its multiplicity. -/
namespace MobsPy

private theorem flat_congr (xs : List α) (f g : α → List β) (h : ∀ x, (f x).Perm (g x)) :
    (xs.flatMap f).Perm (xs.flatMap g) := by
  induction xs with
  | nil => rfl
  | cons x xs ih => exact (h x).append ih

private theorem separate (xs : List α) (f g : α → List β) :
    (xs.flatMap fun x => f x ++ g x).Perm (xs.flatMap f ++ xs.flatMap g) := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    simp only [List.flatMap_cons, List.append_assoc]
    exact (ih.append_left (g x) |>.trans (List.perm_append_comm_assoc _ _ _)).append_left (f x)

private theorem interchange (xs : List α) (ys : List β) (f : α → β → List γ) :
    (xs.flatMap fun x => ys.flatMap (f x)).Perm (ys.flatMap fun y => xs.flatMap (f · y)) := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    simp only [List.flatMap_cons]
    exact (ih.append_left _).trans (separate ys (f x) (fun y => xs.flatMap (f · y))).symm

theorem assignments_flatten (groups : List (List (List α))) :
    ((assignments groups).flatMap assignments).Perm (assignments (groups.map List.flatten)) := by
  induction groups with
  | nil => rfl
  | cons pools rest ih =>
    simp only [assignments, crossWith, List.map_cons, List.flatMap_assoc,
      List.flatMap_map, List.flatten_eq_flatMap, id_eq]
    apply flat_congr
    intro pool
    refine (interchange (assignments rest) pool (fun tail v => (assignments tail).map (v :: ·))).trans ?_
    apply flat_congr
    intro v
    simpa only [List.map_flatMap, Function.comp_def] using ih.map (v :: ·)

end MobsPy
