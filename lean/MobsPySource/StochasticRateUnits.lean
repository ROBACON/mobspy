import MobsPy.StochasticRateUnits
import MobsPySource.ArithmeticRates

/-! Unit-aware non-mass-action rate arithmetic in the single compartment
written by MobsPy. At this boundary Pint has resolved the input and output
units, and the renderer has identified the registered species variables. -/
namespace MobsPySource.StochasticRateUnits
open MobsPy.ArithmeticRates MobsPy.StochasticRateUnits MobsPy.StochasticMassAction
open MobsPy.ParticleUnits MobsPy.RateUnits PythonFragment
open MobsPySource.ArithmeticRates (encode argsFor depth runTree)

private def leafFn := pythonFromFile% "../../mobspy/expressions/nodes.py" "_kinetic_species_text"
private def speciesFn := pythonFromFile% "../../mobspy/expressions/nodes.py" "_sbml_species_text"
private def extentFn := pythonFromFile% "../../mobspy/expressions/nodes.py" "_extent_rate_text"

private def textEnv : Globals String where
  fromText := some
  toText := some

private def run (fn : Function) (args : List (Value String)) (env := textEnv) :=
  (call fn args env).map Prod.fst

private def species (amounts : Bool) (x : Value String) :=
  run leafFn [x, .boolean amounts] {textEnv with
    functionCall := fun callee args =>
      if callee = "_sbml_species_text" then run speciesFn args else none}

def inputMode (amounts : Bool) : Mode → Mode
  | .defaultMode => if amounts then .count else .concentration
  | m => m

private theorem leaf_correct (amounts : Bool) (name : String) (m : Mode) (d : Rat → String) :
    species amounts (encode (.atom (.species name m))) =
      some (.string (lower d (.atom (.species name (inputMode amounts m)))).text) := by
  cases amounts <;> cases m <;>
    simp [species, run, textEnv, leafFn, speciesFn, call, initial, eval, exec, Frame.bind,
      guard, encode, textOf, List.mapM_cons, Mode.name, inputMode, lower, Tree.text, Op.symbol,
      String.intercalate_cons_cons, String.append_assoc]

/-- Compose Python's tree traversal with the registered-species renderer and
the final conversion of the result to extent per native time unit. -/
def generated (e : Rate) (d : Rat → String) (useAmounts perVolume : Bool) := do
  let body ← runTree (species useAmounts) d (depth e) (argsFor e)
  run extentFn [body, .boolean perVolume]

/-- Evaluation of the two outer forms emitted by the compiler. -/
inductive ExtentValue (read : String → Option Rat) : String → Rat → Prop where
  | direct {text x} : Evaluates read text x → ExtentValue read text x
  | perVolume {text x v} : Evaluates read text x → read "c1" = some v →
      ExtentValue read ("(" ++ text ++ ")*c1") (x*v)

structure Export where
  expression : Rate
  useAmounts : Bool
  decimal : Rat → String
  read : String → Option Rat

def Export.resolved (x : Export) := resolveModes (inputMode x.useAmounts) x.expression

/-- Only numerals and bindings used in the tree and the compartment have to
agree with the source model. -/
structure Bindings (x : Export) (s : State) : Prop where
  volume : x.read "c1" = some s.volume.val
  leaves : Bound x.read s x.decimal x.resolved

theorem render_extent (x : Export) (s : State) (bindings : Bindings x s)
    (perVolume : Bool) {h : Rat} (defined : x.resolved.eval s.read = some h) :
    ∃ law, generated x.expression x.decimal x.useAmounts perVolume = some (.string law) ∧
      ExtentValue x.read law (extentRate perVolume s.volume h) := by
  have traversal := ArithmeticRates.tree_correct (species x.useAmounts) (inputMode x.useAmounts)
    x.decimal (fun name mode => leaf_correct _ name mode _) x.expression (depth x.expression) (Nat.le_refl _)
  have inner := Tree.evaluates_text (lower x.decimal x.resolved) x.read (by
    rw [lower_correct _ _ _ _ bindings.volume bindings.leaves, defined])
  let text := (lower x.decimal x.resolved).text
  cases perVolume with
  | false =>
    refine ⟨text, ?_, .direct inner⟩
    simp [generated, traversal, run, extentFn, textEnv, call, initial, exec, eval, Frame.bind,
      guard, text, Export.resolved]
  | true =>
    refine ⟨"(" ++ text ++ ")*c1", ?_, .perVolume inner bindings.volume⟩
    simp [generated, traversal, run, extentFn, textEnv, call, initial, exec, eval, Frame.bind,
      guard, text, Export.resolved, textOf, List.mapM_cons, String.intercalate_cons_cons, String.append_assoc]

/-- Two actual rendered laws, for the same integer state in two systems of
units, give the same physical propensity under the modeled COPASI correction. -/
theorem generated_unit_invariance (rs : List MobsPy.MassAction.Reactant) (n : Counts)
    (s : Scale) (p p' v : Positive) (sameParticles : p'.val * s.amount.val = p.val)
    (old new : Export) (k k' : String → Rat) (perVolume : Bool)
    (oldBindings : Bindings old (state p v n k))
    (newBindings : Bindings new (state p' (s.newVolume v) n k'))
    (units : Scales (state p v n k).read (state p' (s.newVolume v) n k').read old.resolved new.resolved
      ((if perVolume then s.concentration else s.amount.val) / s.time.val))
    {h : Rat} (defined : old.resolved.eval (state p v n k).read = some h) :
    ∃ l l' q q', generated old.expression old.decimal old.useAmounts perVolume = some (.string l) ∧
      generated new.expression new.decimal new.useAmounts perVolume = some (.string l') ∧
      ExtentValue old.read l q ∧ ExtentValue new.read l' q' ∧
      s.time.val * eventRate rs n p' q' = eventRate rs n p q := by
  obtain ⟨h', evaluated, same⟩ := physical_event_rate rs n s p p' v sameParticles perVolume units defined
  obtain ⟨l, rendered, value⟩ := render_extent old _ oldBindings perVolume defined
  obtain ⟨l', rendered', value'⟩ := render_extent new _ newBindings perVolume evaluated
  exact ⟨l, l', _, _, rendered, rendered', value, value', same⟩

end MobsPySource.StochasticRateUnits
