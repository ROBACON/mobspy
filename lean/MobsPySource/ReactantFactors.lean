import MobsPySource.ReactionFiring
import MobsPy.StochasticMassAction

/-! Relate the compiler's expanded list of reactant names to the distinct
species and multiplicities used in the deterministic and stochastic laws. -/

namespace MobsPySource.ReactantFactors
open CountStoichiometry MobsPy.MassAction MobsPy.RateUnits

def entries (xs : List String) := xs.map Entry.bare

def keys (xs : List String) := speciesKeys (entries xs)

def reaction (xs : List String) : MobsPy.StochasticMassAction.Reaction where
  reactants := (keys xs).map fun s => ⟨s, xs.count s⟩
  distinct := by simpa [keys, List.map_map, Function.comp_def] using speciesKeys_nodup (entries xs)

def grouped (xs : List String) := (keys xs).flatMap fun s => List.replicate (xs.count s) s

theorem mem_keys (s : String) (xs : List String) : s ∈ keys xs ↔ s ∈ xs := by
  simp [keys, mem_speciesKeys, entries, List.map_map, Function.comp_def, Entry.species]

/-- Every iterated key has a positive integer value equal to its number of occurrences. -/
theorem lookup (xs : List String) (s : String) (h : s ∈ keys xs) :
    expected (entries xs) s = some (xs.count s : Int) := by
  have copies : MobsPy.Stoichiometry.copies (ReactionFiring.rows (entries xs)) s = xs.count s := by
    clear h
    induction xs with
    | nil => rfl
    | cons x xs ih =>
      change (if s = x then 1 else 0) + MobsPy.Stoichiometry.copies (ReactionFiring.rows (entries xs)) s = _
      rw [ih, List.count_cons]
      by_cases eq : s = x
      · subst x; simp [Nat.add_comm]
      · simp [eq, Ne.symm eq]
  have present := (expected_isSome (entries xs) s).mpr h
  have total := ReactionFiring.expected_copies (entries xs) s
  rw [copies] at total
  cases v : expected (entries xs) s <;> simp_all

private theorem count_group (ks : List String) (hd : ks.Nodup) (n : String → Nat) (s : String) :
    (ks.flatMap fun k => List.replicate (n k) k).count s = if s ∈ ks then n s else 0 := by
  induction ks with
  | nil => simp
  | cons k ks ih =>
    obtain ⟨fresh, tail⟩ := List.nodup_cons.mp hd
    by_cases h : s = k
    · subst k; simp [ih tail, fresh]
    · simp [List.count_replicate, ih tail, h, Ne.symm h]

theorem grouped_perm (xs : List String) : (grouped xs).Perm xs := by
  apply List.perm_iff_count.mpr
  intro s
  have hd : (keys xs).Nodup := speciesKeys_nodup (entries xs)
  rw [grouped, count_group _ hd]
  simp only [mem_keys]
  by_cases h : s ∈ xs <;> simp [h, List.count_eq_zero_of_not_mem]

theorem order_eq (xs : List String) : order (reaction xs).reactants = xs.length := by
  simpa [order, reaction, grouped, List.length_flatMap, List.map_map, Function.comp_def]
    using (grouped_perm xs).length_eq

theorem variables (xs : List String) :
    speciesFactors (reaction xs).reactants = (grouped xs).map Variable.species := by
  simp [speciesFactors, reaction, grouped, List.map_flatMap, List.flatMap_map]

end MobsPySource.ReactantFactors
