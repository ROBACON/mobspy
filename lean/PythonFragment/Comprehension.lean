import PythonFragment.Semantics

/-! Evaluate a comprehension from the value of its body at every input. -/

namespace PythonFragment

theorem mapM_values {xs : List α} {run : α → Option β} {value : α → β}
    (h : ∀ x ∈ xs, run x = some (value x)) : xs.mapM run = some (xs.map value) := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    simp [List.mapM_cons, h x (by simp), ih (fun y hy => h y (by simp [hy]))]

theorem eval_flatFor [DecidableEq K] {f : Frame K} {name : String} {it body : Expr}
    {xs : List α} {encode : α → Value K} {out : α → List (Value K)}
    (iter : (eval f it >>= iterValues) = some (xs.map encode))
    (each : ∀ x ∈ xs, eval (f.bind name (encode x)) body = some (.list (out x))) :
    eval f (.flatFor name it body) = some (.list (xs.flatMap out)) := by
  simp only [eval, iter, Option.bind_eq_bind, Option.bind_some, List.mapM_map]
  rw [mapM_values (value := out)]
  · rfl
  · intro x hx; simp [each x hx]

theorem eval_map_comprehension [DecidableEq K] {f : Frame K} {name : String} {it body : Expr}
    {xs : List α} {encode out : α → Value K}
    (iter : (eval f it >>= iterValues) = some (xs.map encode))
    (each : ∀ x ∈ xs, eval (f.bind name (encode x)) body = some (out x)) :
    eval f (.flatFor name it (.singleton body)) = some (.list (xs.map out)) := by
  have h := eval_flatFor (name := name) (body := .singleton body) (out := fun x => [out x]) iter (fun x hx => by
    simp [eval, each x hx])
  rw [h]
  congr 2
  clear h iter each
  induction xs with
  | nil => rfl
  | cons _ rest ih => simp_all

end PythonFragment
