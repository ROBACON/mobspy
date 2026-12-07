import Std
import Std.Data.String.ToNat

/-! Decode the irreversible reaction equations emitted by MobsPy. Whitespace
separates the coefficient from its species. A plus separates adjacent terms. -/
namespace MobsPy.AntimonyReaction

abbrev Term := Nat × String
abbrev Side := List Term

def termText (r : Term) := r.1.repr ++ " " ++ r.2
def sideText (xs : Side) := " + ".intercalate (xs.map termText)
def equation (xs ys : Side) := sideText xs ++ " => " ++ sideText ys

private def parseSide : List String → Option Side
  | [""] => some []
  | [n, s] => return [((← n.toNat?), s)]
  | n :: s :: "+" :: rest => return ((← n.toNat?), s) :: (← parseSide rest)
  | _ => none

def decode (s : String) : Option (Side × Side) := do
  let words := (s.split ' ').toList.map (·.copy)
  let [left, right] := words.splitOn "=>" | none
  return (← parseSide left, ← parseSide right)

/-- Identifiers cannot contain a blank or be the irreversible arrow token. -/
def Safe (xs : Side) := ∀ r ∈ xs, ' ' ∉ r.2.toList ∧ r.2 ≠ "=>"

private def tokens : Side → List String
  | [] => [""]
  | [r] => [r.1.repr, r.2]
  | r :: q :: rs => r.1.repr :: r.2 :: "+" :: tokens (q :: rs)

private theorem tokens_ne (xs : Side) : tokens xs ≠ [] := by
  cases xs with
  | nil => decide
  | cons r rs => cases rs <;> simp [tokens]

private theorem join_tokens (xs : Side) : " ".intercalate (tokens xs) = sideText xs := by
  induction xs with
  | nil => rfl
  | cons r rs ih =>
    cases rs with
    | nil => simp [tokens, sideText, termText]
    | cons q qs =>
      rw [tokens, String.intercalate_cons_cons, String.intercalate_cons_cons,
        String.intercalate_cons_of_ne_nil (tokens_ne _), ih]
      simp [sideText, termText, ← String.append_assoc]
      rw [String.append_assoc]
      rfl

private theorem tokens_safe (xs : Side) (safe : Safe xs) :
    ∀ w ∈ tokens xs, ' ' ∉ w.toList ∧ w ≠ "=>" := by
  have num (n : Nat) : ' ' ∉ n.repr.toList ∧ n.repr ≠ "=>" := by
    have digit := String.isNat_iff.mp (Nat.isNat_repr n)
    exact ⟨fun h => by simpa using digit.2.1 ' ' h,
      fun h => by have bad := digit.2.1 '=' (by simp [h]); simp at bad⟩
  induction xs with
  | nil => simp [tokens]
  | cons r rs ih =>
    have name := safe r (by simp)
    cases rs with
    | nil => simpa [tokens] using And.intro (num r.1) name
    | cons q qs =>
      have tail := ih (fun a ha => safe a (by simp [ha]))
      intro w hw
      simp only [tokens, List.mem_cons] at hw
      rcases hw with h | h | h | h
      · subst w; exact num _
      · subst w; exact name
      · subst w; decide
      · exact tail _ h

private theorem parse_tokens (xs : Side) : parseSide (tokens xs) = some xs := by
  induction xs with
  | nil => rfl
  | cons r rs ih =>
    cases rs with
    | nil => simp [tokens, parseSide, Nat.toNat?_repr]
    | cons q qs => simp only [tokens, parseSide, Nat.toNat?_repr, ih]; rfl

/-- Both sides survive independently, even when they share species. -/
theorem roundtrip (xs ys : Side) (hx : Safe xs) (hy : Safe ys) :
    decode (equation xs ys) = some (xs, ys) := by
  let words := tokens xs ++ "=>" :: tokens ys
  have join : " ".intercalate words = equation xs ys := by
    unfold words
    rw [String.intercalate_append_of_ne_nil (tokens_ne xs) (List.cons_ne_nil _ _),
      String.intercalate_cons_of_ne_nil (tokens_ne ys), join_tokens, join_tokens]
    simp [equation, ← String.append_assoc]
    rw [String.append_assoc]
    rfl
  have spaces : ∀ w ∈ words, ' ' ∉ w.toList := by
    intro w hw
    simp only [words, List.mem_append, List.mem_cons] at hw
    rcases hw with h | h | h
    · exact (tokens_safe _ hx _ h).1
    · subst w; decide
    · exact (tokens_safe _ hy _ h).1
  have split := String.toList_split_intercalate (c := ' ') spaces
  have noArrow (rs : Side) (safe : Safe rs) : "=>" ∉ tokens rs :=
    fun h => (tokens_safe _ safe _ h).2 rfl
  unfold decode
  rw [← join]
  change ((do
    let [l, r] := (((String.singleton ' ').intercalate words).split ' ').toList.map
      String.Slice.copy |>.splitOn "=>" | none
    return (← parseSide l, ← parseSide r)) : Option (Side × Side)) = _
  simp only [show words ≠ [] by simp [words], ↓reduceIte] at split
  rw [split, List.splitOn_append_cons_self_of_not_mem (noArrow xs hx),
    List.splitOn_eq_singleton (noArrow ys hy)]
  simp [parse_tokens]

end MobsPy.AntimonyReaction
