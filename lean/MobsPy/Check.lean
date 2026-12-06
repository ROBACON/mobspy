import MobsPy.UnaryRule
import MobsPy.Identifier

/-! A translation validator for the species inventory and unary reactions of one compiled model. -/

namespace MobsPy

/-- These are the fields read from MobsPy's compiled reaction table. -/
structure CompiledReaction where
  reactants : List (Nat × String)
  products : List (Nat × String)
  kinetics : String

structure CompiledModel where
  species : List String
  reactions : List CompiledReaction

structure Model where
  species : List Species
  reactions : List Reaction

/-- Interpret the SBML identifier using the coordinate order of the source model. -/
def decodeSpecies (position : Nat) (id : String) : Option Species := do
  let family :: values := Identifier.decode id | none
  guard (Identifier.encode family values == id)
  let focus ← values[position]?
  return ⟨family, values.take position, focus, values.drop (position + 1)⟩

/-- Recognize unit stoichiometries and the compiler's unary mass-action formula. -/
def decodeReaction (r : Rule) (e : CompiledReaction) : Option Reaction := do
  let [(1, src)] := e.reactants | none
  let [(1, dst)] := e.products | none
  guard (e.kinetics == s!"{src} * {r.rate} * c1")
  return ⟨← decodeSpecies r.before.length src, ← decodeSpecies r.before.length dst, r.rate⟩

def CompiledModel.decode (m : CompiledModel) (r : Rule) : Option Model := do
  return ⟨← m.species.mapM (decodeSpecies r.before.length), ← m.reactions.mapM (decodeReaction r)⟩

/-- Compare multisets. Both missing entries and extra copies are significant. -/
def check (r : Rule) (compiled : CompiledModel) : Bool :=
  match compiled.decode r with
  | none => false
  | some m => decide (r.Valid ∧ m.species.Perm r.species ∧ m.reactions.Perm r.expand)

theorem check_iff {r : Rule} {compiled : CompiledModel} :
    check r compiled = true ↔ ∃ m, compiled.decode r = some m ∧
      r.Valid ∧ m.species.Perm r.species ∧ m.reactions.Perm r.expand := by
  unfold check
  split <;> simp_all

private theorem decoded_permutations {r : Rule} {compiled : CompiledModel} {m : Model}
    (accepted : check r compiled = true) (decoded : compiled.decode r = some m) :
    r.Valid ∧ m.species.Perm r.species ∧ m.reactions.Perm r.expand := by
  simpa [decoded] using check_iff.mp accepted

/-- An accepted inventory contains exactly one copy of each concrete species. -/
theorem accepted_species_counts {r : Rule} {compiled : CompiledModel} {m : Model}
    (accepted : check r compiled = true) (decoded : compiled.decode r = some m) (s : Species) :
    (r.Contains s → m.species.count s = 1) ∧ (¬ r.Contains s → m.species.count s = 0) := by
  obtain ⟨valid, perm, _⟩ := decoded_permutations accepted decoded
  rw [List.perm_iff_count.mp perm s, ← Rule.mem_species]
  exact ⟨(r.nodup_species valid).count_of_mem, List.count_eq_zero.mpr⟩

/-- Every permitted reaction occurs once in an accepted model, every other reaction zero times. -/
theorem accepted_reaction_counts {r : Rule} {compiled : CompiledModel} {m : Model}
    (accepted : check r compiled = true) (decoded : compiled.decode r = some m)
    (e : Reaction) :
    (r.Allows e → m.reactions.count e = 1) ∧ (¬ r.Allows e → m.reactions.count e = 0) := by
  obtain ⟨valid, _, perm⟩ := decoded_permutations accepted decoded
  rw [List.perm_iff_count.mp perm e, ← Rule.mem_expand]
  exact ⟨(r.nodup_expand valid).count_of_mem,
    List.count_eq_zero.mpr⟩

end MobsPy
