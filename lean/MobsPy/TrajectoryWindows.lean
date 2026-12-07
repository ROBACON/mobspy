import Std

/-! A reporting boundary observes a trajectory. It cannot reset its state or
put transitions back into the pending sequence. The sequence can describe
scheduled assignments or the events of a fixed realization of a stochastic run.
Time ties retain the order of the supplied sequence. -/
namespace MobsPy.TrajectoryWindows

variable {Event State : Type} (time : Event → Rat)

private def due (endTime : Rat) (e : Event) := decide (time e ≤ endTime)

structure Cursor (Event State : Type) where
  state : State
  pending : List Event

/-- Apply the due prefix in order. The state may include the emitted trace. -/
def advance (applyEvent : State → Event → State) (endTime : Rat) (c : Cursor Event State) :
    Cursor Event State :=
  ⟨(c.pending.takeWhile (due time endTime)).foldl applyEvent c.state,
   c.pending.dropWhile (due time endTime)⟩

private theorem split_prefix (events : List Event) {a b : Rat} (h : a ≤ b) :
    events.takeWhile (due time a) ++ (events.dropWhile (due time a)).takeWhile (due time b) =
      events.takeWhile (due time b) ∧
    (events.dropWhile (due time a)).dropWhile (due time b) = events.dropWhile (due time b) := by
  induction events with
  | nil => simp
  | cons e es ih =>
    by_cases ha : time e ≤ a
    · have hb := Rat.le_trans ha h
      simp [due, ha, hb] at ih ⊢
      exact ih
    · simp [due, ha]

/-- Every transition has the same effect and the same residual queue after a
window split. No commutativity of updates is required. -/
theorem advance_twice (applyEvent : State → Event → State) (c : Cursor Event State)
    {a b : Rat} (h : a ≤ b) :
    advance time applyEvent b (advance time applyEvent a c) = advance time applyEvent b c := by
  obtain ⟨consumed, remaining⟩ := split_prefix time c.pending h
  simp only [advance, ← List.foldl_append, consumed, remaining]

/-- For any finite partition, observing intermediate deadlines before the end
gives the same state and pending transitions as a single advance to the end. -/
theorem partition_invariant (applyEvent : State → Event → State) (c : Cursor Event State)
    (boundaries : List Rat) (endTime : Rat) (bounded : ∀ t ∈ boundaries, t ≤ endTime) :
    advance time applyEvent endTime
      (boundaries.foldl (fun st t => advance time applyEvent t st) c) =
    advance time applyEvent endTime c := by
  induction boundaries generalizing c with
  | nil => rfl
  | cons t ts ih =>
    rw [List.foldl_cons, ih _ (fun u hu => bounded u (by simp [hu]))]
    exact advance_twice time applyEvent c (bounded t (by simp))

/-- For a chronological sequence, the consumed prefix contains all and only
occurrences due by the deadline, including every tied occurrence at the end. -/
theorem due_prefix (events : List Event)
    (ordered : events.Pairwise (fun e f => time e ≤ time f)) (endTime : Rat) :
    events.takeWhile (due time endTime) = events.filter (due time endTime) := by
  induction events with
  | nil => rfl
  | cons e es ih =>
    obtain ⟨lower, tail⟩ := List.pairwise_cons.mp ordered
    by_cases h : time e ≤ endTime
    · simpa [due, h] using ih tail
    · have none : es.filter (due time endTime) = [] := by
        apply List.filter_eq_nil_iff.mpr
        intro f hf
        simp only [due, decide_eq_true_eq]
        exact fun le => h (Rat.le_trans (lower f hf) le)
      have skip : due time endTime e = false := by simp [due, h]
      simp only [List.takeWhile_cons, List.filter_cons, skip, Bool.false_eq_true, ite_false, none]

/-- Observing event identities distinguishes a replay from a missed event
even if the two mistakes would cancel in the final particle counts. -/
theorem observed_events (events : List Event)
    (ordered : events.Pairwise (fun e f => time e ≤ time f))
    (boundaries : List Rat) (endTime : Rat) (bounded : ∀ t ∈ boundaries, t ≤ endTime) :
    let record := fun (seen : List Event) e => e :: seen
    let initial : Cursor Event (List Event) := ⟨[], events⟩
    let observed := boundaries.foldl (fun st t => advance time record t st) initial
    (advance time record endTime observed).state.reverse = events.filter (due time endTime) := by
  dsimp only
  rw [partition_invariant _ _ _ _ _ bounded]
  simp only [advance, due_prefix time events ordered endTime]
  simp

end MobsPy.TrajectoryWindows
