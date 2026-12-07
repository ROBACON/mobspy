import Std

/-! Integer stoichiometry for a single concrete reaction. Rows use the
compiler's (multiplicity, species) order. Split or reordered rows are allowed. -/

namespace MobsPy.Stoichiometry

abbrev Side := List (Nat × String)
abbrev State := String → Nat

structure Reaction where
  reactants : Side
  products : Side
  deriving Repr

/-- Total multiplicity of one species on one side of the reaction. -/
def copies (xs : Side) (s : String) : Nat :=
  match xs with
  | [] => 0
  | (m, t) :: rest => (if s = t then m else 0) + copies rest s

private theorem copies_absent (xs : Side) (s : String) (absent : s ∉ xs.map Prod.snd) :
    copies xs s = 0 := by
  induction xs with
  | nil => rfl
  | cons row xs ih =>
    obtain ⟨m, t⟩ := row
    simp only [List.map_cons, List.mem_cons, not_or] at absent
    simp [copies, absent.1, ih absent.2]

/-- Compare multiplicities on the union of the two finite supports. -/
def sameSide (xs ys : Side) : Bool :=
  (xs.map Prod.snd ++ ys.map Prod.snd).all fun s => copies xs s == copies ys s

theorem sameSide_iff (xs ys : Side) :
    sameSide xs ys = true ↔ ∀ s, copies xs s = copies ys s := by
  simp only [sameSide, List.all_eq_true, beq_iff_eq, List.mem_append]
  constructor
  · intro h s
    by_cases mem : s ∈ xs.map Prod.snd ∨ s ∈ ys.map Prod.snd
    · exact h s mem
    · rw [copies_absent xs s (fun h => mem (.inl h)), copies_absent ys s (fun h => mem (.inr h))]
  · exact fun h s _ => h s

def check (source emitted : Reaction) : Bool :=
  sameSide source.reactants emitted.reactants && sameSide source.products emitted.products

/-- Read reactant rows in order. A missing copy aborts the firing. -/
def consume : Side → State → Option State
  | [], n => some n
  | (m, s) :: rest, n =>
    if m ≤ n s then consume rest (fun t => if t = s then n t - m else n t) else none

/-- Only after consumption succeeds do product copies enter the state. -/
def produce : Side → State → State
  | [], n => n
  | (m, s) :: rest, n => produce rest (fun t => if t = s then n t + m else n t)

def fire (r : Reaction) (n : State) : Option State :=
  (consume r.reactants n).map (produce r.products)

private theorem consume_iff (xs : Side) (n left : State) :
    consume xs n = some left ↔ ∀ s, left s + copies xs s = n s := by
  induction xs generalizing n with
  | nil =>
    simp only [consume, Option.some.injEq, copies, Nat.add_zero]
    exact ⟨fun h s => congrFun h.symm s, fun h => (funext h).symm⟩
  | cons row xs ih =>
    obtain ⟨m, t⟩ := row
    simp only [consume, copies]
    split
    next enough =>
      rw [ih]
      constructor <;> intro h s <;> specialize h s <;> by_cases hs : s = t
      all_goals simp_all <;> omega
    next short =>
      constructor
      · intro h; contradiction
      · intro h; have := h t; simp at this; omega

private theorem produce_eq (xs : Side) (n : State) (s : String) :
    produce xs n s = n s + copies xs s := by
  induction xs generalizing n with
  | nil => simp [produce, copies]
  | cons row xs ih =>
    obtain ⟨m, t⟩ := row
    simp only [produce, ih, copies]
    split <;> omega

def Enabled (r : Reaction) (n : State) : Prop :=
  ∀ s, copies r.reactants s ≤ n s

/-- One column of the signed stoichiometry matrix. -/
def change (r : Reaction) (s : String) : Int :=
  (copies r.products s : Int) - copies r.reactants s

/-- For an enabled state, one firing has exactly this successor. The signed
identity expresses the net change without truncated natural subtraction. -/
theorem fire_iff (r : Reaction) (n after : State) :
    fire r n = some after ↔ Enabled r n ∧ ∀ s, (after s : Int) = n s + change r s := by
  constructor
  · intro h
    unfold fire at h
    cases removed : consume r.reactants n with
    | none => simp [removed] at h
    | some left =>
      simp only [removed, Option.map_some, Option.some.injEq] at h
      have balance := (consume_iff _ _ _).mp removed
      constructor
      · intro s; have := balance s; omega
      · intro s
        rw [← h, produce_eq, change]
        have := balance s
        omega
  · rintro ⟨enabled, balance⟩
    let left : State := fun s => n s - copies r.reactants s
    have removed : consume r.reactants n = some left :=
      (consume_iff _ _ _).mpr fun s => Nat.sub_add_cancel (enabled s)
    simp only [fire, removed, Option.map_some, Option.some.injEq]
    funext s
    rw [produce_eq]
    have := balance s
    have := enabled s
    simp only [change] at *
    dsimp [left]
    omega

/-- Sufficient reactants guarantee a successful firing. -/
theorem fire_of_enabled {r : Reaction} {n : State} (h : Enabled r n) :
    fire r n = some (fun s => n s - copies r.reactants s + copies r.products s) := by
  apply (fire_iff _ _ _).mpr
  refine ⟨h, fun s => ?_⟩
  have := h s
  unfold change
  omega

/-- The state transition is blocked exactly when at least one reactant is short. -/
theorem fire_none_iff (r : Reaction) (n : State) :
    fire r n = none ↔ ∃ s, n s < copies r.reactants s := by
  constructor
  · intro blocked
    by_cases h : Enabled r n
    · rw [fire_of_enabled h] at blocked; contradiction
    · simpa [Enabled] using h
  · rintro ⟨s, short⟩
    cases fired : fire r n with
    | none => rfl
    | some after =>
      have enough := ((fire_iff r n after).mp fired).1 s
      omega

/-- Translation validation: compare both sides; a common species can affect
enabling even when its matrix entry is zero. -/
theorem accepted_fire_iff {source emitted : Reaction} (ok : check source emitted = true)
    (n after : State) :
    fire emitted n = some after ↔
      Enabled source n ∧ ∀ s, (after s : Int) = n s + change source s := by
  obtain ⟨hr, hp⟩ := Bool.and_eq_true_iff.mp ok
  have hr' := (sameSide_iff _ _).mp hr
  have hp' := (sameSide_iff _ _).mp hp
  simp only [fire_iff, Enabled, change, hr', hp']

/-- Two equivalent encodings have the same outcome, including a blocked firing. -/
theorem accepted_fire {source emitted : Reaction} (ok : check source emitted = true) (n : State) :
    fire emitted n = fire source n := by
  have h (after : State) := (accepted_fire_iff ok n after).trans (fire_iff source n after).symm
  cases he : fire emitted n with
  | some a => exact ((h a).mp he).symm
  | none =>
    cases hs : fire source n with
    | none => rfl
    | some a => rw [(h a).mpr hs] at he; contradiction

end MobsPy.Stoichiometry
