import Std

/-! A reader for the event declarations emitted by MobsPy. Expressions are
opaque here: nested parentheses (including function arguments) belong to
the expression. This layer checks event structure and retains the formulas. -/
namespace MobsPy.AntimonyEvent

abbrev Row := String × String

structure Event where
  name : String
  delay : String
  trigger : String
  assignments : List Row
  deriving DecidableEq, Repr

private abbrev Chars := List Char
private abbrev Field := Option (Chars × Chars)

private def prepend (c : Char) (field : Field) : Field :=
  field.map fun (v, rest) => (c :: v, rest)

private def untilChar (stop : Char) : Chars → Field
  | [] => none
  | c :: cs => if c = stop then some ([], cs) else prepend c (untilChar stop cs)

private theorem until_append (s tail : Chars) (c : Char) (h : c ∉ s) :
    untilChar c (s ++ c :: tail) = some (s, tail) := by
  induction s with
  | nil => simp [untilChar]
  | cons a xs ih =>
    simp only [List.mem_cons, not_or] at h
    simp [untilChar, Ne.symm h.1, ih h.2, prepend]

/-- Consume exactly the expected punctuation. -/
private def skip (prefix_ text : Chars) : Option Chars :=
  if prefix_.isPrefixOf text then some (text.drop prefix_.length) else none

private def depthAfter : Nat → Chars → Option Nat
  | n, [] => some n
  | n, '(' :: cs => depthAfter (n+1) cs
  | 0, ')' :: _ => none
  | n+1, ')' :: cs => depthAfter n cs
  | n, _ :: cs => depthAfter n cs

def Balanced (s : String) : Prop := depthAfter 0 s.toList = some 0

private def group : Nat → Chars → Field
  | _, [] => none
  | n, '(' :: cs => prepend '(' (group (n+1) cs)
  | 0, ')' :: cs => some ([],cs)
  | n+1, ')' :: cs => prepend ')' (group n cs)
  | n, c :: cs => prepend c (group n cs)

private theorem group_append (s rest : Chars) (n : Nat) (h : depthAfter n s = some 0) :
    group n (s ++ ')' :: rest) = some (s, rest) := by
  induction s generalizing n with
  | nil => simp [depthAfter] at h; subst n; rfl
  | cons c cs ih =>
    by_cases op : c = '('
    · subst c; exact congrArg (prepend '(') (ih _ h)
    by_cases cl : c = ')'
    · subst c; cases n with
      | zero => contradiction
      | succ n => exact congrArg (prepend ')') (ih _ h)
    · simp [depthAfter, cl] at h
      cases n <;> simp [group, cl, ih _ h, prepend]

def rowText (r : Row) := r.1 ++ " = (" ++ r.2 ++ ")"

def text (e : Event) :=
  "    " ++ e.name ++ ": at (" ++ e.delay ++ ") after (" ++ e.trigger ++
    "), t0=false, persistent=false, fromTrigger=false: " ++
    ", ".intercalate (e.assignments.map rowText) ++ "\n"

private def readRows : Nat → Chars → Option (List Row)
  | 0, _ => none
  | n+1, cs => do
    let (target, cs) ← untilChar ' ' cs
    let cs ← skip "= (".toList cs
    let (rhs, cs) ← group 0 cs
    let r := (String.ofList target, String.ofList rhs)
    if cs = ['\n'] then return [r]
    return r :: (← readRows n (← skip ", ".toList cs))

def decode (s : String) : Option Event := do
  let cs ← skip "    ".toList s.toList
  let (name, cs) ← untilChar ':' cs
  let cs ← skip " at (".toList cs
  let (delay, cs) ← group 0 cs
  let cs ← skip " after (".toList cs
  let (trigger, cs) ← group 0 cs
  let cs ← skip ", t0=false, persistent=false, fromTrigger=false: ".toList cs
  let rows ← readRows cs.length cs
  return ⟨String.ofList name, String.ofList delay, String.ofList trigger, rows⟩

private def rowChars (rs : List Row) := (", ".intercalate (rs.map rowText)).toList ++ ['\n']

private theorem rows_correct (rs : List Row) (ne : rs ≠ []) (n : Nat) (enough : rs.length ≤ n)
    (safe : ∀ r ∈ rs, ' ' ∉ r.1.toList ∧ Balanced r.2) :
    readRows n (rowChars rs) = some rs := by
  induction rs generalizing n with
  | nil => contradiction
  | cons r rs ih =>
    obtain ⟨idSafe, rhsSafe⟩ := safe r (by simp)
    cases n with
    | zero => simp at enough
    | succ n =>
      cases rs with
      | nil =>
        unfold rowChars rowText
        simp only [List.map_cons, List.map_nil, String.intercalate_singleton, String.toList_append,
          List.append_assoc]
        simp [readRows, until_append _ _ _ idSafe, skip, group_append _ _ _ rhsSafe]
      | cons q qs =>
        have tail := ih (by simp) n (by simpa using enough) (by grind)
        have split : rowChars (r :: q :: qs) =
            r.1.toList ++ ' ' :: '=' :: ' ' :: '(' :: (r.2.toList ++ ')' :: ',' :: ' ' :: rowChars (q :: qs)) := by
          simp [rowChars, rowText, String.intercalate_cons_cons, String.toList_append, List.append_assoc]
        rw [split]
        simp [readRows, until_append _ _ _ idSafe, skip, group_append _ _ _ rhsSafe, tail]

private theorem budget (rs : List Row) : rs.length ≤ (rowChars rs).length := by
  induction rs with
  | nil => simp
  | cons r rs ih => cases rs <;>
      simp_all [rowChars, rowText, String.intercalate_cons_cons, String.toList_append] <;> omega

/-- The identifiers and balanced SBML formulas in a nonempty compiled event
survive reading its Antimony declaration in the original assignment order. -/
theorem roundtrip (e : Event) (name : ':' ∉ e.name.toList) (delay : Balanced e.delay)
    (trigger : Balanced e.trigger) (ne : e.assignments ≠ [])
    (rows : ∀ r ∈ e.assignments, ' ' ∉ r.1.toList ∧ Balanced r.2) :
    decode (text e) = some e := by
  have rest := rows_correct _ ne _ (budget _) rows
  unfold text decode
  simp only [String.toList_append, List.append_assoc]
  simp [skip, until_append _ _ _ name, group_append _ _ _ delay, group_append _ _ _ trigger,
    rowChars] at rest ⊢
  rw [rest]
  rfl

end MobsPy.AntimonyEvent
