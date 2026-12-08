import MobsPySource.ExactArithmetic
import MobsPySource.SampleVolumes

/-! Conservation of a missing species' amount through any finite sequence of
stage merges. All table columns and volumes use the first stage's units. -/
namespace MobsPySource.InactiveSpecies
open scoped MobsPySource.ExactArithmetic
open PythonFragment MobsPy.StageMerge TraceTable
private abbrev V := Value String
private def ratioFn := pythonFromFile% "../../mobspy/sbml/runner.py" "_carry_volume_ratio"

/-- An incoming stage without the species under consideration. -/
structure Stage (k : String) where
  data : Table
  volume : Rat
  positive : 0 < volume
  alignedRows : aligned data
  clock : data.lookup "Time" = some (times data)
  absent : data.lookup k = none

/-- An accumulated table containing the species and at least one previous sample. -/
structure Trace (k : String) where
  data : Table
  volumes : List Rat
  values : List Rat
  columnEntry : data.lookup k = some values
  alignedRows : aligned data
  volumeCount : volumes.length = (times data).length
  sampled : volumes ≠ []

private def amount (s : Trace k) := lastOrZero s.values * lastOrZero s.volumes
private def counts (s : Trace k) := List.zipWith (· * ·) s.values s.volumes
private def ratio (s : Trace k) (b : Stage k) := lastOrZero s.volumes / b.volume
private def retained (s : Trace k) (b : Stage k) :=
  (times b.data).length - skip (times s.data) (times b.data)

private def volumeRatio (old : V) (v : Rat) :=
  (call ratioFn [old, .finiteFloat v] ({arithmetic := .exact} : Globals String)).map Prod.fst

private theorem ratio_correct (s : Trace k) (b : Stage k) :
    volumeRatio (numbers s.volumes) b.volume = some (.finiteFloat (ratio s b)) := by
  cases h : s.volumes with
  | nil => exact False.elim (s.sampled h)
  | cons w ws =>
    simp [volumeRatio, ratioFn, call, exec, initial, eval, Frame.bind, numbers, ratio,
      lastOrZero, h, List.getLast?_cons, scalar, guard, Rat.ne_of_gt b.positive]

private def readColumn (t : V) (k : String) : Option V := do
  let .table rows := t | none
  rows.lookup k

private theorem read_encode (t : Table) (k : String) :
    readColumn (encode t) k = (t.lookup k).map numbers := lookup_rows t k

/-- Execute the same three Python helpers used by the stage runner. The next
merge receives the table and volume list returned by the preceding merge. -/
private def step (state : V × V) (b : Stage k) : Option (V × V) := do
  let .finiteFloat r ← volumeRatio state.2 b.volume | none
  let t ← StageMerge.mergeValues r state.1 (encode b.data)
  let vs ← SampleVolumes.appendValues state.2 (← readColumn t "Time") b.volume
  return (t, vs)

def reported (s : Trace k) (stages : List (Stage k)) : Option V := do
  let (t, vs) ← stages.foldlM step (encode s.data, numbers s.volumes)
  SampleVolumes.amounts (← readColumn t k) vs

private theorem key_of_lookup {t : Table} {k : String} {xs : List Rat}
    (h : t.lookup k = some xs) : k ∈ keys t := by
  obtain ⟨a, b, rfl, _⟩ := List.lookup_eq_some_iff.mp h
  simp [keys]

private theorem column_of_member {t : Table} {k : String} (h : k ∈ keys t) :
    k ∈ outputKeys t b := List.mem_append_left _ h

private theorem clock_in_output (s : Trace k) (b : Stage k) : "Time" ∈ outputKeys s.data b.data := by
  have h := key_of_lookup b.clock
  by_cases old : "Time" ∈ keys s.data <;> simp [outputKeys, old, h]

private def merged (s : Trace k) (b : Stage k) : Table :=
  (outputKeys s.data b.data).map fun key => (key, joined (ratio s b) s.data b.data key)

private theorem time_length (s : Trace k) (b : Stage k) :
    (times (merged s b)).length = (times s.data).length + retained s b := by
  have h := StageMerge.lookup_output _ "Time" (clock_in_output s b) (joined (ratio s b) s.data b.data)
  simpa [times, merged, h, retained] using
    joined_length (ratio s b) s.data b.data s.alignedRows b.alignedRows "Time"

private def advance (s : Trace k) (b : Stage k) : Trace k where
  data := merged s b
  volumes := s.volumes ++ List.replicate (retained s b) b.volume
  values := joined (ratio s b) s.data b.data k
  columnEntry := StageMerge.lookup_output _ k (column_of_member (key_of_lookup s.columnEntry)) _
  alignedRows := by
    intro name xs found
    have mem := key_of_lookup found
    have key : name ∈ outputKeys s.data b.data := by simpa [keys, merged, List.map_map] using mem
    have eq := StageMerge.lookup_output _ name key (joined (ratio s b) s.data b.data)
    rw [show (merged s b).lookup name = _ from eq] at found
    cases found
    exact (joined_length _ _ _ s.alignedRows b.alignedRows _).trans (time_length s b).symm
  volumeCount := by simp [s.volumeCount, time_length]
  sampled := by simp [s.sampled]

private theorem step_correct (s : Trace k) (b : Stage k) :
    step (encode s.data, numbers s.volumes) b =
      some (encode (advance s b).data, numbers (advance s b).volumes) := by
  have table := StageMerge.merge_correct (ratio s b) s.data b.data s.alignedRows b.alignedRows b.clock
  change StageMerge.mergeValues _ _ _ = some (encode (merged s b)) at table
  have clock := StageMerge.lookup_output _ "Time" (clock_in_output s b) (joined (ratio s b) s.data b.data)
  change (merged s b).lookup "Time" = some _ at clock
  have timeEntry : (merged s b).lookup "Time" = some (times (merged s b)) := by simp [times, clock]
  simp only [step, ratio_correct, table, read_encode, timeEntry, Option.map_some,
    Option.bind_eq_bind, Option.bind_some]
  have vols := SampleVolumes.append_correct s.volumes (times (merged s b)) b.volume
  rw [time_length, ← s.volumeCount, Nat.add_sub_cancel_left] at vols
  rw [show SampleVolumes.appendValues _ _ _ = _ from vols]
  rfl

private theorem carried_values (s : Trace k) (b : Stage k) (species : k ≠ "Time")
    (ordinary : k ≠ flagName) :
    (advance s b).values = s.values ++ List.replicate (retained s b)
      (lastOrZero s.values * ratio s b) := by
  simp [advance, joined, before, after, column, species, ordinary, carryScale, retained,
    s.columnEntry, b.absent]

private theorem amount_preserved (s : Trace k) (b : Stage k) :
    lastOrZero s.values * ratio s b * b.volume = amount s := by
  rw [ratio, Rat.mul_assoc, Rat.div_mul_cancel (Rat.ne_of_gt b.positive)]
  rfl

private theorem latest (s : Trace k) (b : Stage k) (species : k ≠ "Time") (ordinary : k ≠ flagName) :
    amount (advance s b) = amount s := by
  unfold amount
  rw [carried_values s b species ordinary]
  change lastOrZero _ * lastOrZero (s.volumes ++ List.replicate (retained s b) b.volume) = _
  cases h : retained s b with
  | zero => simp
  | succ n => simpa [amount, lastOrZero, List.getLast?_replicate] using amount_preserved s b

private theorem appended (s : Trace k) (b : Stage k) (species : k ≠ "Time") (ordinary : k ≠ flagName) :
    counts (advance s b) = counts s ++ List.replicate (retained s b) (amount s) := by
  unfold counts
  rw [carried_values s b species ordinary]
  have size := (s.alignedRows k s.values s.columnEntry).trans s.volumeCount.symm
  change List.zipWith _ _ (s.volumes ++ List.replicate _ _) = _
  rw [List.zipWith_append size]
  simp [amount_preserved]

/-- Every originally reported count is preserved. Every newly retained sample
reports the amount at the last original sample, including after any number of
intervening stages that retain no rows. The number of appended counts is the
number of new samples in the executed merge. -/
theorem conservation (s : Trace k) (stages : List (Stage k)) (species : k ≠ "Time")
    (ordinary : k ≠ flagName) :
    reported s stages = some (numbers (counts s ++
      List.replicate ((stages.foldl advance s).volumes.length - s.volumes.length) (amount s))) := by
  have execute (start : Trace k) (bs : List (Stage k)) :
      bs.foldlM step (encode start.data, numbers start.volumes) =
      some (encode (bs.foldl advance start).data, numbers (bs.foldl advance start).volumes) := by
    induction bs generalizing start with
    | nil => rfl
    | cons b bs ih => simp [List.foldlM_cons, step_correct, ih]
  have history (start : Trace k) (bs : List (Stage k)) :
      ∃ n, (bs.foldl advance start).volumes.length = start.volumes.length + n ∧
        counts (bs.foldl advance start) = counts start ++ List.replicate n (amount start) := by
    induction bs generalizing start with
    | nil => exact ⟨0, by simp, by simp⟩
    | cons b bs ih =>
      obtain ⟨n, length, values⟩ := ih (advance start b)
      refine ⟨retained start b + n, ?_, ?_⟩
      · simpa [advance, Nat.add_assoc] using length
      · simpa [appended start b species ordinary, latest start b species ordinary,
          List.append_assoc] using values
  let final := stages.foldl advance s
  have size := (final.alignedRows k final.values final.columnEntry).trans final.volumeCount.symm
  obtain ⟨n, length, values⟩ := history s stages
  simp only [reported, execute, Option.bind_eq_bind, Option.bind_some, read_encode]
  rw [show (stages.foldl advance s).data.lookup k = _ from final.columnEntry]
  change SampleVolumes.amounts (numbers final.values) (numbers final.volumes) = _
  rw [SampleVolumes.amounts_correct _ _ size, length, Nat.add_sub_cancel_left]
  exact congrArg (fun xs => some (numbers xs)) values

end MobsPySource.InactiveSpecies
