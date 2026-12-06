import MobsPy.Cartesian

/-! Expansion of a unary rule on one family of species.
The axes before and after the changed coordinate can have arbitrary finite sizes. -/

namespace MobsPy

structure Species where
  family : String
  before : List String
  focus : String
  after : List String
  deriving DecidableEq, Repr

structure Reaction where
  reactant : Species
  product : Species
  rate : Nat
  deriving DecidableEq, Repr

structure Rule where
  family : String
  before : List (List String)
  axis : List String
  after : List (List String)
  source : String
  target : String
  rate : Nat

namespace Rule

/-- The arrow names two labels of the changed axis; each axis lists its labels once. -/
def Valid (r : Rule) : Prop :=
  r.source ∈ r.axis ∧ r.target ∈ r.axis ∧ 0 < r.rate ∧ r.axis.Nodup ∧
  (∀ a ∈ r.before, a.Nodup) ∧ (∀ a ∈ r.after, a.Nodup)
  deriving Decidable

/-- All species, including those which never occur in this rule. -/
def species (r : Rule) : List Species :=
  let contexts := crossWith Prod.mk (assignments r.before) (assignments r.after)
  crossWith (fun value (left, right) => Species.mk r.family left value right) r.axis contexts

def Contains (r : Rule) (s : Species) : Prop :=
  s.family = r.family ∧ Fits r.before s.before ∧ s.focus ∈ r.axis ∧ Fits r.after s.after

theorem mem_species {r : Rule} {s : Species} : s ∈ r.species ↔ r.Contains s := by
  cases s
  simp [species, Contains, mem_crossWith, mem_assignments]
  grind

theorem nodup_species {r : Rule} (valid : r.Valid) : r.species.Nodup := by
  obtain ⟨_, _, _, axis, left, right⟩ := valid
  apply nodup_crossWith _ axis
    (nodup_crossWith Prod.mk.inj (nodup_assignments left)
      (nodup_assignments right))
  intro x ctx y ctx' eq
  exact ⟨congrArg Species.focus eq, congrArg (fun s => (s.before, s.after)) eq⟩

/-- Both sides of the arrow use the same assignment on every unchanged axis. -/
def reaction (r : Rule) (left right : List String) : Reaction :=
  ⟨⟨r.family, left, r.source, right⟩, ⟨r.family, left, r.target, right⟩, r.rate⟩

def expand (r : Rule) : List Reaction :=
  crossWith r.reaction (assignments r.before) (assignments r.after)

/-- Meaning of a rule, independently of how the compiler enumerates assignments. -/
def Allows (r : Rule) (e : Reaction) : Prop :=
  Fits r.before e.reactant.before ∧ Fits r.after e.reactant.after ∧
  e.reactant.family = r.family ∧ e.reactant.focus = r.source ∧
  e.product = { e.reactant with focus := r.target } ∧ e.rate = r.rate

theorem mem_expand {r : Rule} {e : Reaction} : e ∈ r.expand ↔ r.Allows e := by
  rw [expand, mem_crossWith]
  constructor
  · rintro ⟨left, hl, right, hr, rfl⟩
    exact ⟨mem_assignments.mp hl, mem_assignments.mp hr, rfl, rfl, rfl, rfl⟩
  · rintro ⟨hl, hr, family, source, product, rate⟩
    refine ⟨_, mem_assignments.mpr hl, _, mem_assignments.mpr hr, ?_⟩
    cases e with
    | mk src dst k =>
      cases src
      simp_all [reaction]

theorem nodup_expand {r : Rule} (valid : r.Valid) : r.expand.Nodup := by
  obtain ⟨_, _, _, _, hl, hr⟩ := valid
  apply nodup_crossWith _ (nodup_assignments hl) (nodup_assignments hr)
  intro a b c d eq
  exact ⟨congrArg (fun e => e.reactant.before) eq, congrArg (fun e => e.reactant.after) eq⟩

end Rule
end MobsPy
