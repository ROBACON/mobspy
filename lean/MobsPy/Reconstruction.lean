import MobsPy.ResultQuery

/-! Reconstruction of backend concentration columns for one simulation segment.
A segment is one simulation stage, including all its reporting windows. Its seed
is the actual initial state submitted for this stage, after any handoff. -/

namespace MobsPy.Reconstruction

open ResultQuery

structure Segment where
  inventory : List SpeciesKey
  volume : Rat
  initialAmount : SpeciesKey → Rat
  reported : SpeciesKey → Option (Nat → Rat)
  familyMap : SpeciesKey → Option (List SpeciesKey)

/-- Reuse a reported column; fill an omitted column with its initial concentration. -/
def concentration (d : Segment) (s : SpeciesKey) (t : Nat) : Rat :=
  match d.reported s with
  | some column => column t
  | none => d.initialAmount s / d.volume

/-- Conditions on the backend, relative to the true concentration trajectory. -/
structure Accurate (d : Segment) (truth : SpeciesKey → Nat → Rat) : Prop where
  positiveVolume : 0 < d.volume
  reportedCorrect : ∀ s ∈ d.inventory, ∀ col, d.reported s = some col → ∀ t, col t = truth s t
  omittedSeed : ∀ s ∈ d.inventory, d.reported s = none → d.initialAmount s = truth s 0 * d.volume
  omittedConstant : ∀ s ∈ d.inventory, d.reported s = none → ∀ t, truth s t = truth s 0

theorem concentration_correct {d : Segment} {truth : SpeciesKey → Nat → Rat}
    (h : Accurate d truth) {s : SpeciesKey} (hs : s ∈ d.inventory) (t : Nat) :
    concentration d s t = truth s t := by
  cases col : d.reported s with
  | some values => simpa [concentration, col] using h.reportedCorrect s hs values col t
  | none =>
    have hv : d.volume ≠ 0 := Rat.ne_of_gt h.positiveVolume
    simp [concentration, col, h.omittedSeed s hs col, Rat.mul_div_cancel hv,
      h.omittedConstant s hs col t]

/-- Family columns are sums over their mapping. An individual concrete column
has a single contributor. Missing queries are left to the result lookup. -/
def members (d : Segment) (q : SpeciesKey) : Option (List SpeciesKey) :=
  (d.familyMap q).orElse fun _ => if q ∈ d.inventory then some [q] else none

/-- The compiler lists exactly the concrete members of each stored column, in any order. -/
def ValidMapping (d : Segment) : Prop :=
  ∀ q keys, members d q = some keys →
    keys.Perm (d.inventory.filter (fun s => decide (Matches q s)))

/-- With distinct inventory keys, each matching species contributes exactly once. -/
theorem member_counts {d : Segment} (unique : d.inventory.Nodup)
    (mapping : ValidMapping d) {q : SpeciesKey} {keys : List SpeciesKey}
    (stored : members d q = some keys) (s : SpeciesKey) :
    ((s ∈ d.inventory ∧ Matches q s) → keys.count s = 1) ∧
    (¬ (s ∈ d.inventory ∧ Matches q s) → keys.count s = 0) := by
  have perm := mapping q keys stored
  have membership : s ∈ keys ↔ s ∈ d.inventory ∧ Matches q s := by
    rw [perm.mem_iff]
    simp
  have nodup : keys.Nodup := perm.nodup_iff.mpr (unique.filter _)
  rw [← membership]
  exact ⟨nodup.count_of_mem, List.count_eq_zero.mpr⟩

def asRun (d : Segment) : Run where
  species := d.inventory
  sample := concentration d
  stored := fun q => (members d q).map fun keys t =>
    keys.foldl (fun acc s => acc + concentration d s t) 0

private theorem sum_perm {xs ys : List Rat} (h : xs.Perm ys) : xs.sum = ys.sum := by
  induction h with
  | nil => rfl
  | cons _ _ ih => simp [ih]
  | swap => simp only [List.sum_cons]; grind
  | trans _ _ left right => exact left.trans right

/-- The consistency premise of the result-query theorem follows from the
membership of the mapping. No assumption about stored numerical totals is needed. -/
theorem stored_correct {d : Segment} (mapping : ValidMapping d) : StoredCorrect (asRun d) := by
  intro q col hc t
  obtain ⟨keys, hk, rfl⟩ := Option.map_eq_some_iff.mp hc
  have perm := (mapping q keys hk).map (fun s => concentration d s t)
  simpa [ResultQuery.total, asRun, List.sum_eq_foldl, List.foldl_map] using sum_perm perm

/-- At every sample, the indexed query returns the sum of the *true*
concentrations of its concrete members in that segment. -/
theorem indexed_true_total {d : Segment} {truth : SpeciesKey → Nat → Rat}
    (observations : Accurate d truth) (mapping : ValidMapping d)
    {runs : List Run} {i : Nat} (selected : runs[i]? = some (asRun d))
    (q : SpeciesKey) (t : Nat) (matchExists : ∃ s ∈ d.inventory, Matches q s) (useStored : Bool) :
    indexed runs i q t useStored =
      some [((d.inventory.filter (fun s => decide (Matches q s))).map (fun s => truth s t)).sum] := by
  rw [indexed_correct selected (stored_correct mapping) q t matchExists useStored]
  have cols := List.map_congr_left (l := d.inventory.filter (fun s => decide (Matches q s)))
    (fun s hs => concentration_correct observations (List.mem_filter.mp hs).1 t)
  simp [ResultQuery.total, asRun, cols]

end MobsPy.Reconstruction
