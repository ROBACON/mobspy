import PythonFragment.ForLoop

namespace PythonFragment

private theorem set_current (r : RecordValue K) (h : r.fields k = some v) : r.set k v = r := by
  cases r
  unfold RecordValue.set
  congr
  funext x
  by_cases hx : x = k <;> simp_all

/-- Syntax of iterating over a dictionary and appending (value, key) to a record field. -/
def appendRows (key table owner field : String) : Stmt :=
  .loop key (.var table) (.appendField (.var owner) field
    (.pair (.lookup (.var table) (.var key)) (.var key)))

/-- The append loop copies each dictionary entry in iteration order. Other
locals (except the loop variable) and the other fields keep their values. -/
theorem exec_appendRows [DecidableEq K] {f : Frame K} {d : Dictionary K} {r : RecordValue K}
    {key table owner field : String} (ownerNe : owner ≠ key) (tableNe : table ≠ key)
    (hasOwner : f.locals owner = some .recordRef) (tableLocal : f.locals table = some (.dictionary d))
    (hasRecord : f.record = some r) (prefixRows : List (Value K))
    (hasField : r.fields field = some (.list prefixRows))
    (amount : K → Int) (lookup : ∀ k ∈ d.keys, d.lookup k = some (amount k)) :
    ∃ last, exec (appendRows key table owner field) f = some last ∧
      (∀ n, n ≠ key → last.locals n = f.locals n) ∧
      last.record = some (r.set field (.list (prefixRows ++
        d.keys.map (fun k => .pair (.integer (amount k)) (.string k))))) := by
  let row := fun k => Value.pair (.integer (amount k)) (.string k)
  let result := fun (seen : List K) => r.set field (.list (prefixRows ++ seen.map row))
  let inv := fun (st : Frame K) seen =>
    (∀ n, n ≠ key → st.locals n = f.locals n) ∧ st.record = some (result seen)
  apply exec_for_invariant (encode := Value.string) (invariant := inv)
  · simp [eval, tableLocal, iterValues]
  · exact ⟨fun _ _ => rfl, by simpa [result, set_current r hasField] using hasRecord⟩
  · intro st seen ok k member
    obtain ⟨locals, record⟩ := ok
    have readTable := (locals table tableNe).trans tableLocal
    have readOwner := (locals owner ownerNe).trans hasOwner
    let next : Frame K := {st.bind key (.string k) with record := some (result (seen ++ [k]))}
    refine ⟨next, ?_, ?_⟩
    · simp [exec, eval, Frame.bind, ownerNe, tableNe, readOwner, readTable, record,
        result, RecordValue.set, lookup k member, next, row, List.append_assoc]
      funext name
      by_cases h : name = field <;> simp [h]
    · exact ⟨fun n hn => by simpa [next, Frame.bind, hn] using locals n hn, rfl⟩

end PythonFragment
