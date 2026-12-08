import MobsPySource.ArithmeticRates
import PythonFragment.SharedSet

/-! The shared parameter set after executing the Python builder compiler. -/
namespace MobsPySource.ParameterRegistration
open MobsPy.ArithmeticRates PythonFragment PythonFragment.SharedSet
open MobsPySource.ArithmeticRates (depth encode treeFn builderFn literalText speciesText)

private def kinetics := pythonClosureFromFile% "../../mobspy/expressions/rate_functions.py" "_builder_kinetics"

abbrev Registry := String → Option Nat

/-- Syntactic occurrences of parameter leaves, independent of the renderer. -/
def names : Rate → List String
  | .atom (.parameter k) => [k]
  | .atom _ => []
  | .binary _ l r => names l ++ names r

private def collect (registry : Registry) (e : Rate) (old : Members) : Members :=
  match e with
  | .atom (.parameter k) => match registry k with
    | some id => fun x => old x ∨ x = id
    | none => old
  | .atom _ => old
  | .binary _ l r => collect registry r (collect registry l old)

private theorem collect_iff (reg : Registry) (e : Rate) (old : Members) (x : Nat) :
    collect reg e old x ↔ old x ∨ ∃ k ∈ names e, reg k = some x := by
  induction e generalizing old with
  | atom a =>
    cases a with
    | parameter k => cases h : reg k <;> simp [collect, names, h, eq_comm]
    | number _ | species _ _ => simp [collect, names]
  | binary op l r ihl ihr =>
    simp only [collect, names, ihr, ihl, List.mem_append]
    grind

private def base (decimal : Rat → String) : Frame String :=
  { locals := fun _ => none, dict := fun _ => none,
    globals := {fromText := some, toText := some, formatNumber := fun x => some (decimal x)} }

private def context (reg : Registry) : V :=
  .object "CompilationContext" fun field => if field = "parameter_exist" then some (.mapping reg) else none

private def argsFor (e : Rate) : List V := [encode e, .callable "_builder_species", .closureRef]

private def runTree (d : Rat → String) (callback : Dispatch) : Nat → List V → Action V
  | 0, _ => failure
  | fuel + 1, args =>
    invoke treeFn args (base d) fun callee vs =>
      match callee, vs with
      | .callable "_render_tree", children => runTree d callback fuel children
      | .callable "_builder_species", [x] => StateT.lift (speciesText d x)
      | .callable "LiteralNode.render", receiver =>
        StateT.lift (literalText d receiver)
      | .closureRef, _ => callback .closureRef vs
      | _, _ => failure

def compile (reg : Registry) (d : Rat → String) (e : Rate) : Action V :=
  withClosure kinetics [encode e, .setRef, context reg] (base d) fun callback callee args =>
    match callee with
    | .callable "mobspy.expressions.nodes.render_builder_rate" =>
      invoke builderFn args (base d) fun target vs => match target with
        | .callable "_render_tree" => runTree d callback (depth e) vs
        | _ => failure
    | _ => failure

/-- Behavior of the local callback for every initial set and parameter name. -/
private def Registers (cb : Dispatch) (reg : Registry) : Prop :=
  ∀ k old, cb .closureRef [.string k] old =
    some (.string k, collect reg (.atom (.parameter k)) old)

private theorem tree_correct (e : Rate) (d : Rat → String) (reg : Registry)
    (cb : Dispatch) (hcb : Registers cb reg)
    (fuel : Nat) (enough : depth e ≤ fuel) (old : Members) :
    runTree d cb fuel (argsFor e) old = some (.string (lower d e).text, collect reg e old) := by
  induction e generalizing fuel old with
  | atom a =>
    cases fuel with
    | zero => simp [depth] at enough
    | succ f =>
      cases a with
      | number n => cases n <;> rfl
      | parameter k => exact hcb k old
      | species x m =>
        have hs := ArithmeticRates.species_correct x m d
        change StateT.lift (speciesText d (encode (.atom (.species x m)))) old = _
        rw [hs]
        rfl
  | binary op l r ihl ihr =>
    cases fuel with
    | zero => simp [depth] at enough
    | succ f =>
      have hl : runTree d cb f (argsFor l) = fun s => some (.string (lower d l).text, collect reg l s) :=
        funext (ihl f (by simp [depth] at enough; omega))
      have hr : runTree d cb f (argsFor r) = fun s => some (.string (lower d r).text, collect reg r s) :=
        funext (ihr f (by simp [depth] at enough; omega))
      unfold argsFor at hl hr
      simp [argsFor, runTree, treeFn, invoke, stmt, expr, readOnly, base, encode, eval, Frame.bind,
        liftM, monadLift, MonadLift.monadLift, bind, pure, StateT.bind, StateT.pure, StateT.lift, guard,
        hl, hr, lower, Tree.text, collect, textOf, List.mapM_cons, String.intercalate_cons_cons,
        String.append_assoc]

private theorem compile_result (reg : Registry) (d : Rat → String) (e : Rate) (old : Members) :
    compile reg d e old = some (.string (lower d e).text, collect reg e old) := by
  let captured := (((base d).bind "node" (encode e)).bind "parameters" .setRef)
    |>.bind "ctx" (context reg) |>.bind "parameter" .closureRef
  let callback : Dispatch := fun callee vs => match callee with
    | .closureRef => invoke kinetics.inner vs captured (fun _ _ => failure)
    | _ => failure
  have hc : Registers callback reg := by
    intro k s
    cases h : reg k <;>
      simp [callback, captured, kinetics, invoke, stmt, expr, readOnly, eval, Frame.bind, context,
        liftM, monadLift, MonadLift.monadLift, bind, pure, StateT.bind, StateT.pure, StateT.lift, guard, modify,
        modifyGet, collect, h]
    rfl
  exact tree_correct e d reg callback hc (depth e) (Nat.le_refl _) old

/-- Execution returns the lowered formula and registers exactly the referenced
registry objects, together with all objects already present. -/
theorem registers_exactly (reg : Registry) (d : Rat → String) (e : Rate) (old : Members) :
    ∃ finalSet, compile reg d e old = some (.string (lower d e).text, finalSet) ∧
      ∀ id, finalSet id ↔ old id ∨ ∃ k ∈ names e, reg k = some id :=
  ⟨_, compile_result reg d e old, collect_iff reg e old⟩

theorem compile_correct (reg : Registry) (d : Rat → String) (e : Rate) (old : Members)
    (s : State) (read : String → Option Rat)
    (volume : read "c1" = some s.volume.val) (bound : Bound read s d e)
    {v : Rat} (defined : e.eval s.read = some v) :
    ∃ formula finalSet, compile reg d e old = some (.string formula, finalSet) ∧
      Evaluates read formula v ∧
      ∀ id, finalSet id ↔ old id ∨ ∃ k ∈ names e, reg k = some id := by
  obtain ⟨finalSet, run, members⟩ := registers_exactly reg d e old
  refine ⟨_, finalSet, run, Tree.evaluates_text _ _ ?_, members⟩
  rw [lower_correct e s d read volume bound, defined]

end MobsPySource.ParameterRegistration
