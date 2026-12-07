import Std

/-! Finite Cartesian products. An assignment chooses one value from each axis. -/

namespace MobsPy

/-- Apply `f` once to each pair in the Cartesian product. -/
def crossWith (f : α → β → γ) (xs : List α) (ys : List β) : List γ :=
  xs.flatMap fun x => ys.map (f x)

theorem mem_crossWith {f : α → β → γ} {xs : List α} {ys : List β} {z : γ} :
    z ∈ crossWith f xs ys ↔ ∃ x ∈ xs, ∃ y ∈ ys, f x y = z := by
  simp [crossWith]

/-- Distinct input pairs give distinct entries whenever the constructor retains both inputs. -/
theorem nodup_crossWith {f : α → β → γ} {xs : List α} {ys : List β}
    (distinct : ∀ {a b c d}, f a b = f c d → a = c ∧ b = d)
    (hx : xs.Nodup) (hy : ys.Nodup) : (crossWith f xs ys).Nodup := by
  apply List.pairwise_flatMap.mpr
  constructor
  · intro x _
    exact hy.map (f x) (fun _ _ h eq => h (distinct eq).2)
  · apply hx.imp
    intro x x' h u hu v hv eq
    obtain ⟨y, _, rfl⟩ := List.mem_map.mp hu
    obtain ⟨y', _, rfl⟩ := List.mem_map.mp hv
    exact h (distinct eq).1

/-- Enumerate assignments, including the single empty assignment for zero axes. -/
def assignments : List (List α) → List (List α)
  | [] => [[]]
  | axis :: rest => crossWith List.cons axis (assignments rest)

/-- The declarative specification checks each coordinate against its own axis. -/
def Fits : List (List α) → List α → Prop
  | [], [] => True
  | axis :: rest, x :: xs => x ∈ axis ∧ Fits rest xs
  | _, _ => False

theorem mem_assignments {axes : List (List α)} {xs : List α} :
    xs ∈ assignments axes ↔ Fits axes xs := by
  induction axes generalizing xs with
  | nil => cases xs <;> simp [assignments, Fits]
  | cons axis rest ih =>
    cases xs <;> simp [assignments, mem_crossWith, Fits, ih]

theorem nodup_assignments {axes : List (List α)} (h : ∀ axis ∈ axes, axis.Nodup) :
    (assignments axes).Nodup := by
  induction axes with
  | nil => simp [assignments]
  | cons axis rest ih =>
    exact nodup_crossWith List.cons.inj (h axis (by simp))
      (ih fun a ha => h a (by simp [ha]))

/-- Count combinations with multiplicity, including the empty product of sizes. -/
theorem length_assignments (axes : List (List α)) :
    (assignments axes).length = (axes.map List.length).prod := by
  induction axes with
  | nil => rfl
  | cons xs rest ih =>
    simp [assignments, crossWith, List.length_flatMap, List.map_const', List.sum_replicate_nat, ih]

end MobsPy
