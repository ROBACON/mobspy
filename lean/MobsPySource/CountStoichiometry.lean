import PythonFragment

namespace MobsPySource.CountStoichiometry
open PythonFragment

def implementation : Function :=
  pythonFromFile% "../../mobspy/dsl/species_utils.py" "count_stoichiometry"

/-- The two forms accepted by the integer part of the Python interface. -/
inductive Entry (K : Type) where
  | bare (species : K)
  | weighted (multiplicity : Nat) (species : K)

def Entry.species : Entry K → K
  | .bare s | .weighted _ s => s

def Entry.weight : Entry K → Nat
  | .bare _ => 1
  | .weighted n _ => n

def Entry.value : Entry K → Value K
  | .bare s => .string s
  | .weighted n s => .pair (.integer n) (.string s)

/-- Independent lookup specification: collect exactly the matching weights.
An empty list of weights differs from a nonempty list whose sum is zero. -/
def weights [DecidableEq K] (xs : List (Entry K)) (s : K) : List Nat :=
  xs.filterMap fun e => if e.species = s then some e.weight else none

def expected [DecidableEq K] (xs : List (Entry K)) (s : K) : Option Int :=
  let ns := weights xs s
  if ns.isEmpty then none else some (ns.sum : Int)

/-- Extract the loop body by projection, so this lemma runs the actual statements. -/
private def body : Stmt :=
  match implementation.body with
  | .loop _ _ b => b
  | b => b

private def LoopInvariant [DecidableEq K] (f : Frame K) (seen : List (Entry K)) : Prop :=
  f.locals "to_return" = some .dictRef ∧ f.dict = expected seen

private theorem expected_snoc [DecidableEq K] (xs : List (Entry K)) (e : Entry K) (s : K) :
    expected (xs ++ [e]) s =
      (if s = e.species then some ((expected xs s).getD 0 + (e.weight : Int))
       else expected xs s) := by
  by_cases h : s = e.species
  · subst s
    have h : weights (xs ++ [e]) e.species = weights xs e.species ++ [e.weight] := by
      simp [weights, List.filterMap_append]
    simp only [expected, h]
    cases ns : weights xs e.species <;> simp [List.sum_append] <;> omega
  · have ne := Ne.symm h
    simp [expected, weights, h, ne]

private theorem iteration [DecidableEq K] (f : Frame K) (seen : List (Entry K))
    (ok : LoopInvariant f seen) (e : Entry K) :
    ∃ next, exec body (f.bind "e" e.value) = some next ∧ LoopInvariant next (seen ++ [e]) := by
  obtain ⟨ref, dict⟩ := ok
  have invariant (next : Frame K) (hRef : next.locals "to_return" = some .dictRef)
      (hDict : ∀ s, next.dict s = if s = e.species then
          some ((f.dict s).getD 0 + (e.weight : Int)) else f.dict s) :
      LoopInvariant next (seen ++ [e]) := by
    refine ⟨hRef, funext fun s => ?_⟩
    rw [expected_snoc, hDict, dict]
  cases e with
  | bare s =>
    cases prev : f.dict s <;>
      simp [body, implementation, Entry.value, exec, eval, Frame.bind, Frame.write, ref, prev]
    all_goals apply invariant _ <;> simp [Entry.species, Entry.weight, ref]
    all_goals intro k; by_cases eq : k = s <;> simp_all
  | weighted w s =>
    cases prev : f.dict s <;>
      simp [body, implementation, Entry.value, exec, eval, Frame.bind, Frame.write, ref, prev]
    all_goals apply invariant _ <;> simp [Entry.species, Entry.weight, ref]
    all_goals intro k; by_cases eq : k = s <;> simp_all

/-- For every finite list of built-in strings or (natural number, string)
pairs, the extracted Python body terminates. Its returned dictionary contains
each occurring key with the sum of that key's weights and no other keys. -/
theorem count_stoichiometry_correct [DecidableEq K] (xs : List (Entry K)) :
    runDict implementation [.list (xs.map Entry.value)] = some (expected xs) := by
  let f := initial implementation [.list (xs.map Entry.value)]
  have start : LoopInvariant f [] := ⟨rfl, rfl⟩
  obtain ⟨last, loop, ref, table⟩ := exec_for_invariant (name := "e") (body := body)
    (iter := .var "lst") (encode := Entry.value) (xs := xs)
    (invariant := LoopInvariant) (f := f) rfl start iteration
  have ran : exec implementation.body f = some last := loop
  have returned : call implementation [.list (xs.map Entry.value)] =
      some (.dictRef, expected xs) := by
    change (exec implementation.body f >>= fun st =>
      (st.locals "to_return" >>= fun v => some (v, st.dict))) = _
    rw [ran]
    simp [ref, table]
  rw [runDict, returned]
  rfl

end MobsPySource.CountStoichiometry
