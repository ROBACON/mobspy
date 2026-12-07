import PythonFragment.Semantics

/-! A prefix invariant for a Python `for` loop over a finite iterable. -/

namespace PythonFragment

/-- If the invariant holds for the empty prefix and one execution of the body
preserves it when the prefix grows by one entry, the loop terminates with the
invariant for the entire input. The encoding lets proofs describe inputs using
their own types while executing the body on Python values. -/
theorem exec_for_invariant [DecidableEq K] {name : String} {body : Stmt} {iter : Expr}
    {encode : α → Value K} {xs : List α} {invariant : Frame K → List α → Prop} {f : Frame K}
    (iterable : (eval f iter >>= iterValues) = some (xs.map encode))
    (start : invariant f [])
    (advance : ∀ st seen, invariant st seen → ∀ e ∈ xs,
      ∃ next, exec body (st.bind name (encode e)) = some next ∧ invariant next (seen ++ [e])) :
    ∃ last, exec (.loop name iter body) f = some last ∧ invariant last xs := by
  let step := fun (st : Frame K) v => exec body (st.bind name v)
  have walk (todo seen : List α) (st : Frame K) (ok : invariant st seen)
      (remaining : ∀ e ∈ todo, e ∈ xs) :
      ∃ last, (todo.map encode).foldlM step st = some last ∧ invariant last (seen ++ todo) := by
    induction todo generalizing seen st with
    | nil => exact ⟨st, rfl, by simpa using ok⟩
    | cons e es ih =>
      obtain ⟨next, one, okNext⟩ := advance st seen ok e (remaining e (by simp))
      obtain ⟨last, rest, okLast⟩ := ih (seen ++ [e]) next okNext (fun x hx => remaining x (by simp [hx]))
      refine ⟨last, ?_, by simpa using okLast⟩
      change (step st (encode e) >>= fun s => (es.map encode).foldlM step s) = some last
      rw [show step st (encode e) = some next from one]
      exact rest
  obtain ⟨last, ran, ok⟩ := walk xs [] f start (fun _ h => h)
  exact ⟨last, by simpa [exec, iterable, step] using ran, by simpa using ok⟩

end PythonFragment
