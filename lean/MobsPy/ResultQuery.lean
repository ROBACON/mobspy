import Std

/-! Indexed result queries for one named species family and any subset of its
characteristics. We reason pointwise in time, using exact rational sample values. -/

namespace MobsPy.ResultQuery

structure SpeciesKey where
  family : String
  labels : List String
  deriving DecidableEq, Repr

/-- A query fixes the family and may omit any number of characteristic labels. -/
def Matches (q species : SpeciesKey) : Prop :=
  species.family = q.family ∧ q.labels ⊆ species.labels
  deriving Decidable

/-- Tested separately so that a family name cannot be mistaken for a characteristic. -/
def accepts (q species : SpeciesKey) : Bool :=
  species.family == q.family && q.labels.all species.labels.contains

theorem accepts_iff {q species : SpeciesKey} : accepts q species = true ↔ Matches q species := by
  simp [accepts, Matches, List.subset_def]

structure Run where
  species : List SpeciesKey
  sample : SpeciesKey → Nat → Rat
  /-- An exact stored column, including a precomputed family total when available. -/
  stored : SpeciesKey → Option (Nat → Rat)

/-- Mathematical sum over the concrete species satisfying the query. -/
def total (r : Run) (q : SpeciesKey) (t : Nat) : Rat :=
  ((r.species.filter (fun s => decide (Matches q s))).map
    (fun s => r.sample s t)).sum

def contributors (r : Run) (q : SpeciesKey) := r.species.filter (accepts q)

/-- Each matching species occurs once, and every other species occurs zero times. -/
theorem count_contributors (r : Run) (unique : r.species.Nodup) (q s : SpeciesKey) :
    ((s ∈ r.species ∧ Matches q s) → (contributors r q).count s = 1) ∧
    (¬ (s ∈ r.species ∧ Matches q s) → (contributors r q).count s = 0) := by
  have membership : s ∈ contributors r q ↔ s ∈ r.species ∧ Matches q s := by
    simp [contributors, accepts_iff]
  rw [← membership]
  have nodup : (contributors r q).Nodup := unique.filter _
  exact ⟨nodup.count_of_mem, List.count_eq_zero.mpr⟩

/-- Query one run. An exact lookup may return the stored column. The scan sums
only concrete columns and reports an absent query when none match. -/
def query (r : Run) (q : SpeciesKey) (t : Nat) (useStored : Bool) : Option Rat :=
  match (if useStored then r.stored q else none) with
  | some column => some (column t)
  | none =>
    let keys := contributors r q
    if keys.isEmpty then none
    else some (keys.foldl (fun acc s => acc + r.sample s t) 0)

/-- Only existing stored columns are assumed consistent with the concrete data. -/
def StoredCorrect (r : Run) : Prop :=
  ∀ q column, r.stored q = some column → ∀ t, column t = total r q t

private theorem scan_total (r : Run) (q : SpeciesKey) (t : Nat) :
    (contributors r q).foldl (fun acc s => acc + r.sample s t) 0 = total r q t := by
  have pred : (fun s => accepts q s) = (fun s => decide (Matches q s)) := by
    funext s
    apply Bool.eq_iff_iff.mpr
    simp [accepts_iff]
  simp [total, contributors, pred, List.sum_eq_foldl, List.foldl_map]

theorem query_correct (r : Run) (consistent : StoredCorrect r) (q : SpeciesKey) (t : Nat)
    (existsMatch : ∃ s ∈ r.species, Matches q s) (useStored : Bool) :
    query r q t useStored = some (total r q t) := by
  obtain ⟨s, hs, hq⟩ := existsMatch
  have mem : s ∈ contributors r q := List.mem_filter.mpr ⟨hs, accepts_iff.mpr hq⟩
  have nonempty : (contributors r q).isEmpty = false := by
    cases h : contributors r q <;> simp_all
  cases useStored <;> simp [query, nonempty, scan_total]
  cases h : r.stored q with
  | none => rfl
  | some col => simp [consistent q col h t]

/-- At one sample, a successful indexed lookup returns exactly one run's value. -/
def indexed (runs : List Run) (i : Nat) (q : SpeciesKey) (t : Nat)
    (useStored : Bool) : Option (List Rat) := do
  let r ← runs[i]?
  return [← query r q t useStored]

theorem indexed_correct {runs : List Run} {i : Nat} {r : Run} (selected : runs[i]? = some r)
    (consistent : StoredCorrect r) (q : SpeciesKey) (t : Nat)
    (existsMatch : ∃ s ∈ r.species, Matches q s) (useStored : Bool) :
    indexed runs i q t useStored = some [total r q t] := by
  simp [indexed, selected, query_correct r consistent q t existsMatch useStored]

/-- A dotted name and a species object can order the same required labels
differently and take different lookup paths. Both return the same trajectory
sample when they express the same matching predicate. -/
theorem equivalent_queries {runs : List Run} {i : Nat} {r : Run}
    (selected : runs[i]? = some r) (consistent : StoredCorrect r)
    {p q : SpeciesKey} (same : ∀ s, Matches p s ↔ Matches q s)
    (existsMatch : ∃ s ∈ r.species, Matches p s) (t : Nat) (useP useQ : Bool) :
    indexed runs i p t useP = indexed runs i q t useQ := by
  obtain ⟨s, hs, hp⟩ := existsMatch
  rw [indexed_correct selected consistent p t ⟨s, hs, hp⟩,
      indexed_correct selected consistent q t ⟨s, hs, (same s).mp hp⟩]
  have predicates :
      (fun s => decide (Matches p s)) =
      (fun s => decide (Matches q s)) := by
    funext s
    apply Bool.eq_iff_iff.mpr
    simpa using same s
  simp [total, predicates]

/-- Other runs cannot affect the value, shape, or failure of an indexed lookup. -/
theorem independent_of_other_runs {xs ys : List Run} {i : Nat} (same : xs[i]? = ys[i]?)
    (q : SpeciesKey) (t : Nat) (useStored : Bool) :
    indexed xs i q t useStored = indexed ys i q t useStored := by
  simp only [indexed, same]

end MobsPy.ResultQuery
