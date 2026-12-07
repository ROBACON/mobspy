import MobsPy.ArithmeticRates
import PythonFragment

/-! Source-linked correctness of the arithmetic fragment of the Python builder
renderer. Each recursive call uses the actual child field and callback selected
by the extracted function. Fuel bounds interpreter recursion. -/

namespace MobsPySource.ArithmeticRates
open MobsPy.ArithmeticRates PythonFragment

def treeFn : Function := pythonFromFile% "../../mobspy/expressions/nodes.py" "_render_tree"
def builderFn : Function := pythonFromFile% "../../mobspy/expressions/nodes.py" "render_builder_rate"
private def builderSpeciesFn : Function := pythonFromFile% "../../mobspy/expressions/nodes.py" "_builder_species"
private def speciesFn : Function := pythonFromFile% "../../mobspy/expressions/nodes.py" "_sbml_species_text"
private def literalFn : Function := pythonFromFile% "../../mobspy/expressions/nodes.py" "LiteralNode.render"

private abbrev V := Value String
private abbrev Dispatch := String → List V → Option V

private def execute (decimal : Rat → String) (fn : Function) (args : List V) (dispatch : Dispatch) :=
  let env : Globals String := {
    fromText := some, toText := some, formatNumber := fun x => some (decimal x)
    functionCall := dispatch }
  (call fn args env).map Prod.fst

private def numberValue : Number → V
  | .integer i => .integer i | .finiteFloat x => .finiteFloat x

/-- Python objects holding exactly the fields of the supported constructors. -/
def encode : Rate → V
  | .atom (.number n) => .object "LiteralNode" fun f =>
      if f = "value" then some (numberValue n) else none
  | .atom (.parameter k) => .object "ParamRefNode" fun f =>
      if f = "name" then some (.string k) else none
  | .atom (.species x m) => .object "SpeciesRefNode" fun f =>
      if f = "species_string" then some (.string x) else if f = "mode" then some (.string m.name) else none
  | .binary op l r => .object "BinaryOpNode" fun f =>
      if f = "left" then some (encode l) else if f = "right" then some (encode r)
      else if f = "op" then some (.string op.symbol) else none

private def noCalls : Dispatch := fun _ _ => none

def speciesText (decimal : Rat → String) (node : V) : Option V :=
  execute decimal builderSpeciesFn [node] fun name args =>
    if name = "_sbml_species_text" then execute decimal speciesFn args noCalls else none

/-- Execute the extracted literal method with no external calls. -/
def literalText (decimal : Rat → String) (receiver : List (Value String)) :=
  execute decimal literalFn receiver noCalls

def runTree (species : V → Option V) (decimal : Rat → String) : Nat → List V → Option V
  | 0, _ => none
  | fuel + 1, args =>
    execute decimal treeFn args fun name vs =>
      match name, vs with
      | "_render_tree", children => runTree species decimal fuel children
      | "_builder_species", [x] => species x
      | "bindParameter", [.string k] => some (.string k)
      | "LiteralNode.render", receiver => literalText decimal receiver
      | _, _ => none

def argsFor (e : Rate) : List V :=
  [encode e, .callable "_builder_species", .callable "bindParameter"]

def depth : Rate → Nat
  | .atom _ => 1
  | .binary _ l r => max (depth l) (depth r) + 1

/-- Execute the public builder renderer. The parameter callback records the
declared parameter in Python and returns its original SBML identifier. -/
def render (decimal : Rat → String) (fuel : Nat) (e : Rate) :=
  execute decimal builderFn [encode e, .callable "bindParameter"] fun name args =>
    if name = "_render_tree" then runTree (speciesText decimal) decimal fuel args else none

theorem species_correct (x : String) (m : Mode) (d : Rat → String) :
    speciesText d (encode (.atom (.species x m))) =
      some (.string (lower d (.atom (.species x m))).text) := by
  cases m <;> simp [speciesText, execute, call, builderSpeciesFn, speciesFn, exec, eval, initial,
    Frame.bind, encode, guard, textOf, List.mapM_cons, Mode.name, lower, Tree.text, Op.symbol,
    String.intercalate_cons_cons, String.append_assoc]

/-- Execute the same Python recursion with a caller-provided species renderer.
The callback must agree on each supported species leaf. -/
theorem tree_correct (species : V → Option V) (resolve : Mode → Mode) (d : Rat → String)
    (leaf : ∀ x m, species (encode (.atom (.species x m))) =
      some (.string (lower d (.atom (.species x (resolve m)))).text))
    (e : Rate) (fuel : Nat) (enough : depth e ≤ fuel) :
    runTree species d fuel (argsFor e) = some (.string (lower d (resolveModes resolve e)).text) := by
  induction e generalizing fuel with
  | atom a =>
    cases fuel with
    | zero => simp [depth] at enough
    | succ f =>
      cases a with
      | number n => cases n <;> rfl
      | parameter k => rfl
      | species x m =>
        have result := leaf x m
        simp only [encode] at result
        simp [argsFor, runTree, execute, call, treeFn, exec, eval, initial, Frame.bind,
          guard, encode, result, resolveModes]
  | binary op l r ihl ihr =>
    cases fuel with
    | zero => simp [depth] at enough
    | succ f =>
      have hl := ihl f (by simp [depth] at enough; omega)
      have hr := ihr f (by simp [depth] at enough; omega)
      unfold argsFor at hl hr
      simp [argsFor, runTree, execute, call, treeFn, exec, eval, initial, Frame.bind,
        encode, guard, textOf, List.mapM_cons, hl, hr, resolveModes, lower, Tree.text,
        String.intercalate_cons_cons, String.append_assoc]

/-- Every sufficient recursion bound returns the concrete fully parenthesized
SBML formula for the input tree. -/
theorem renders_lowering (e : Rate) (d : Rat → String) (fuel : Nat) (enough : depth e ≤ fuel) :
    render d fuel e = some (.string (lower d e).text) := by
  have h := tree_correct (speciesText d) id d (fun x m => species_correct x m d) e fuel enough
  rw [resolveModes_id] at h
  unfold argsFor at h
  simp [render, execute, builderFn, call, exec, eval, initial, Frame.bind, guard, h]

/-- At every state with positive volume and correct symbol bindings, if the
source expression has value v, the returned formula evaluates to v. -/
theorem render_correct (e : Rate) (s : State) (decimal : Rat → String) (read : String → Option Rat)
    (volume : read "c1" = some s.volume.val) (bound : Bound read s decimal e)
    {v : Rat} (defined : e.eval s.read = some v) :
    ∃ formula, render decimal (depth e) e = some (.string formula) ∧ Evaluates read formula v := by
  refine ⟨_, renders_lowering _ _ _ (Nat.le_refl _), Tree.evaluates_text _ _ ?_⟩
  rw [lower_correct e s decimal read volume bound, defined]

end MobsPySource.ArithmeticRates
