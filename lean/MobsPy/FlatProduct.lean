import MobsPy.MassAction
import Init.Data.List.SplitOn.Lemmas

/-! Read the flat multiplication syntax emitted for a scalar rate. The
coefficient token has its supplied numerical value, the compartment is c1,
and the remaining tokens denote species. -/

namespace MobsPy.FlatProduct
open MassAction

def separated (s : String) : Prop := ' ' ∉ s.toList ∧ '*' ∉ s.toList

def tokenize (text : String) : List String :=
  ((text.toList.filter (· != ' ')).splitOn '*').map String.ofList

private theorem stripSpaces (ts : List String) (safe : ∀ s ∈ ts, separated s) :
    ((" * ".intercalate ts).toList.filter (· != ' ')) =
      ['*'].intercalate (ts.map String.toList) := by
  induction ts with
  | nil => rfl
  | cons t ts ih =>
    have ht : t.toList.filter (· != ' ') = t.toList :=
      List.filter_eq_self.mpr fun x hx => by
        have := (safe t List.mem_cons_self).1
        simp; exact fun h => this (h ▸ hx)
    cases ts with
    | nil => simp [ht]
    | cons u us =>
      have tail := ih (fun s hs => safe s (List.mem_cons_of_mem _ hs))
      rw [String.intercalate_cons_cons, String.toList_append, String.toList_append,
        List.filter_append, List.filter_append, ht, tail]
      simp [List.intercalate_cons_cons]

theorem tokenize_join (ts : List String) (ne : ts ≠ []) (safe : ∀ s ∈ ts, separated s) :
    tokenize (" * ".intercalate ts) = ts := by
  unfold tokenize
  rw [stripSpaces ts safe, List.splitOn_intercalate]
  · simp
  · intro l hl
    obtain ⟨s, hs, rfl⟩ := List.mem_map.mp hl
    exact (safe s hs).2
  · simpa

private def atom (c : String) (k : Rat) (s : String) : Expr :=
  if s = "c1" then .var .compartment else if s = c then .literal k else .var (.species s)

private def product (c : String) (k : Rat) (ts : List String) : Expr :=
  ts.foldr (fun s law => .mul (atom c k s) law) (.literal 1)

def read (c : String) (k : Rat) (text : String) : Expr := product c k (tokenize text)

private theorem prefix_factors (xs : List String) (c : String) (k : Rat) (tail : List String)
    (fresh : ∀ s ∈ xs, s ≠ "c1" ∧ s ≠ c) :
    factors (product c k (xs ++ tail)) =
      ((factors (product c k tail)).1, xs.map Variable.species ++ (factors (product c k tail)).2) := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    have hx := fresh x List.mem_cons_self
    change factors (.mul (atom c k x) (product c k (xs ++ tail))) = _
    simp [atom, hx, factors, ih (fun s hs => fresh s (List.mem_cons_of_mem _ hs))]

private theorem volume_factors (c : String) (k : Rat) (n : Nat) :
    factors (product c k (List.replicate n "c1")) = (1, List.replicate n .compartment) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [List.replicate_succ]
    change factors (.mul (atom c k "c1") (product c k _)) = _
    simp [factors, atom, ih, List.replicate_succ]

/-- Every species occurrence and exactly n compartment factors survive the
text round trip. The scalar is interpreted at k. -/
theorem read_checked (xs : List String) (c : String) (k : Rat) (n : Nat)
    (hc : separated c ∧ c ≠ "c1")
    (hs : ∀ s ∈ xs, separated s ∧ s ≠ "c1" ∧ s ≠ c) :
    checkFactors (List.replicate n .compartment ++ xs.map Variable.species) k
      (read c k (" * ".intercalate (xs ++ [c] ++ List.replicate n "c1"))) = true := by
  have safe : ∀ s ∈ xs ++ [c] ++ List.replicate n "c1", separated s := by
    intro s h
    simp only [List.mem_append, List.mem_singleton, List.mem_replicate] at h
    rcases h with ((hx | rfl) | ⟨_, rfl⟩)
    · exact (hs s hx).1
    · exact hc.1
    · unfold separated; decide
  unfold read checkFactors
  rw [tokenize_join _ (by simp) safe, List.append_assoc, prefix_factors _ _ _ _ (fun s h => (hs s h).2)]
  have coeff : factors (product c k (c :: List.replicate n "c1")) =
      (k, List.replicate n .compartment) := by
    change factors (.mul (atom c k c) (product c k _)) = _
    simp [factors, atom, hc.2, volume_factors]
  simp [coeff, List.perm_append_comm]

end MobsPy.FlatProduct
