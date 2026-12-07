import MobsPySource.TransitionRates
import PythonFragment.Extract
import PythonFragment.Semantics

/-! Event-only species require a compatibility channel in some COPASI runs.
Its kinetic law comes from the same Python constructor for event assignments
and conditional stopping. -/
namespace MobsPySource.EventPlaceholders
open PythonFragment MobsPy MobsPySource.TransitionRates

private def constructor : PythonFragment.Function :=
  pythonFromFile% "../../mobspy/compiler/compiler.py" "_event_placeholder"

/-- Observe the arguments passed to the actual imported ReactionData constructor. -/
private def arguments (name : String) (m : Nat) :=
  let globals : Globals String := {
    fromText := some
    keywordCall := fun callee args fields =>
      if callee = "mobspy.types.ReactionData" ∧ args.isEmpty then some (.list fields) else none }
  (call constructor [.string name, .integer m] globals).map Prod.fst

private def expected (name : String) (m : Nat) (token : String) : Value String :=
  .list [.pair (.string "reactants") (.list [.pair (.integer m) (.string name)]),
         .pair (.string "products") (.list []), .pair (.string "kinetics") (.string token)]

theorem constructor_arguments (name : String) (m : Nat) :
    arguments name m = some (expected name m "0") := by rfl

/-- The token is the kinetic law passed by the Python constructor. -/
def Built (name : String) (m : Nat) (token : String) : Prop :=
  arguments name m = some (expected name m token)

def channel (name : String) (m : Nat) (token : String) : Channel EmittedLaw :=
  ⟨[⟨name, m⟩], [], .custom (.atom token)⟩

theorem zero_propensity (env : Environment) (literal : env.read "0" = some 0)
    (built : Built name m token) : emittedRate env (channel name m token) = some 0 := by
  have same := (constructor_arguments name m).symm.trans built
  have eq : "0" = token := by simpa [expected] using same
  subst token
  simp [emittedRate, channel, ArithmeticRates.Tree.eval, literal, StochasticRateUnits.eventRate,
    show max (0 : Rat) 0 = 0 by decide]

/-- Insert any number of placeholders anywhere, retaining all user channels
in their original relative order. Equal destinations may have many channels. -/
inductive AddsPlaceholders : List (Channel EmittedLaw) → List (Channel EmittedLaw) → Prop
  | nil : AddsPlaceholders [] []
  | keep : AddsPlaceholders xs ys → AddsPlaceholders (c :: xs) (c :: ys)
  | insert : Built name m token → AddsPlaceholders xs ys →
      AddsPlaceholders xs (channel name m token :: ys)

theorem rates_preserved (env : Environment) (literal : env.read "0" = some 0)
    (destinations : StochasticMassAction.Counts → Prop) (h : AddsPlaceholders xs ys) :
    aggregate env destinations ys emittedRate = aggregate env destinations xs emittedRate := by
  induction h with
  | nil => rfl
  | keep _ ih =>
    unfold aggregate at *
    simp only [List.map_cons, sumRates]
    rw [ih]
  | @insert name m token _ _ built _ ih =>
    unfold aggregate at *
    simp only [List.map_cons, sumRates, zero_propensity env literal built]
    rw [show contribution env.counts destinations (channel name m token).reaction (some 0) = some 0 by
      simp [contribution], ih]
    cases sumRates _ <;> simp [Rat.zero_add]

end MobsPySource.EventPlaceholders
