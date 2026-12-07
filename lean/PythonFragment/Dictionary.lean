namespace PythonFragment

abbrev Dict (K : Type) := K → Option Int

/-- A write to an existing Python dictionary key preserves its iteration position. -/
def remember [DecidableEq K] (keys : List K) (k : K) :=
  if k ∈ keys then keys else keys ++ [k]

@[simp] theorem mem_remember [DecidableEq K] {keys : List K} {k x : K} :
    x ∈ remember keys k ↔ x ∈ keys ∨ x = k := by
  by_cases h : k ∈ keys <;> simp [remember, h] <;> grind

@[simp] theorem remember_twice [DecidableEq K] (keys : List K) (k : K) :
    remember (remember keys k) k = remember keys k := by
  by_cases h : k ∈ keys <;> simp [remember, h]

theorem nodup_remember [DecidableEq K] {keys : List K} (h : keys.Nodup) (k : K) :
    (remember keys k).Nodup := by
  by_cases mem : k ∈ keys <;> simp [remember, mem, List.nodup_append, h] <;> grind

/-- Induction in insertion order, extending a prefix at its right end. -/
theorem snocInduction {P : List α → Prop} (nil : P [])
    (snoc : ∀ xs x, P xs → P (xs ++ [x])) (xs : List α) : P xs := by
  have aux (ys : List α) : P ys.reverse := by
    induction ys with
    | nil => exact nil
    | cons x ys ih => simpa using snoc ys.reverse x ih
  simpa using aux xs.reverse

/-- Iteration order and key lookup for a returned dictionary. -/
structure Dictionary (K : Type) where
  keys : List K
  lookup : Dict K

end PythonFragment
