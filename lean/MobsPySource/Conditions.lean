import MobsPySource.ExactArithmetic
import PythonFragment
import MobsPy.ParticleUnits

/-! Conditions compare native amounts in the model and concentrations in SBML.
The variant inventory and Pint's conversion into native units are inputs. -/
namespace MobsPySource.Conditions
open scoped MobsPySource.ExactArithmetic
open PythonFragment MobsPy.ParticleUnits

private def threshold := pythonFromFile% "../../mobspy/dsl/logic_operators.py" "_threshold_concentration"

def converted (x : Rat) (v : Positive) (density : Bool) : Option Rat := do
  let (value, _) ← call threshold [.finiteFloat x, .finiteFloat v.val, .boolean density]
    ({arithmetic := .exact} : Globals String)
  scalar value

theorem threshold_correct (x : Rat) (v : Positive) (density : Bool) :
    converted x v density = some (if density then x else x / v.val) := by
  have one (a : Rat) : a / 1 = a := by
    rw [Rat.div_def, show (1 : Rat)⁻¹ = 1 by decide +kernel, Rat.mul_one]
  cases density <;> by_cases h : v.val = 1 <;>
    simp [converted, threshold, call, initial, exec, eval, Frame.bind, scalar, guard,
      h, one, Rat.ne_of_gt v.property]

inductive Operand where
  | amount (x : Rat)
  | concentration (x : Rat)
  | species (name : String)
  | add (left right : Operand)
  | scale (multiplicity : Nat) (term : Operand)
  deriving DecidableEq

def Operand.native (a : String → Rat) (v : Positive) : Operand → Rat
  | .amount x => x
  | .concentration x => x * v.val
  | .species s => a s
  | .add l r => l.native a v + r.native a v
  | .scale m t => m * t.native a v

def Operand.sbml (a : String → Rat) (v : Positive) : Operand → Option Rat
  | .amount x => converted x v false
  | .concentration x => converted x v true
  | .species s => some (a s / v.val)
  | .add l r => return (← l.sbml a v) + (← r.sbml a v)
  | .scale m t => return m * (← t.sbml a v)

theorem operand_correct (t : Operand) (a : String → Rat) (v : Positive) :
    t.sbml a v = some (t.native a v / v.val) := by
  induction t with
  | amount | species => simp [Operand.sbml, Operand.native, threshold_correct]
  | concentration => simp [Operand.sbml, Operand.native, threshold_correct,
      Rat.mul_div_cancel (Rat.ne_of_gt v.property)]
  | add l r il ir => simp [Operand.sbml, Operand.native, il, ir, Rat.div_def, Rat.add_mul]
  | scale m t ih => simp [Operand.sbml, Operand.native, ih, Rat.div_def, Rat.mul_assoc]

inductive Comparison where | lt | le | gt | ge
  deriving DecidableEq

def Comparison.test : Comparison → Rat → Rat → Bool
  | .lt, x, y => decide (x < y)
  | .le, x, y => decide (x ≤ y)
  | .gt, x, y => decide (x > y)
  | .ge, x, y => decide (x ≥ y)

inductive Condition where
  | compare (op : Comparison) (left right : Operand)
  | both (left right : Condition)
  | either (left right : Condition)
  deriving DecidableEq

def Condition.eval (operand : Operand → Option Rat) : Condition → Option Bool
  | .compare op l r => return op.test (← operand l) (← operand r)
  | .both l r => return (← l.eval operand) && (← r.eval operand)
  | .either l r => return (← l.eval operand) || (← r.eval operand)

/-- Scaling both operands by the same positive factor preserves all four
comparisons, including equality at the boundary, and hence all boolean guards. -/
theorem truth_preserved (g : Condition) (a : String → Rat) (v : Positive) :
    g.eval (Operand.sbml a v) = g.eval (fun t => some (t.native a v)) := by
  induction g with
  | compare op l r =>
    have pos := Rat.inv_pos.mpr v.property
    have lt (x y : Rat) : x * v.val⁻¹ < y * v.val⁻¹ ↔ x < y := by
      exact Rat.mul_lt_mul_right pos
    have le (x y : Rat) : x * v.val⁻¹ ≤ y * v.val⁻¹ ↔ x ≤ y := by
      have := lt y x
      grind
    cases op <;> simp [Condition.eval, Comparison.test, operand_correct, Rat.div_def, lt, le]
  | both l r il ir | either l r il ir => simp [Condition.eval, il, ir]

/-- Expected parsed MathML, with all scalar literals in concentration coordinates. -/
def Operand.normalize (v : Positive) : Operand → Operand
  | .amount x => .concentration (x / v.val)
  | .concentration x => .concentration x
  | .species s => .species s
  | .add l r => .add (l.normalize v) (r.normalize v)
  | .scale m t => .scale m (t.normalize v)

def Condition.normalize (v : Positive) : Condition → Condition
  | .compare op l r => .compare op (l.normalize v) (r.normalize v)
  | .both l r => .both (l.normalize v) (r.normalize v)
  | .either l r => .either (l.normalize v) (r.normalize v)

private theorem normalize_operand (t : Operand) (a : String → Rat) (v : Positive) :
    (t.normalize v).sbml a v = t.sbml a v := by
  induction t <;> simp_all [Operand.normalize, Operand.sbml, threshold_correct]

private theorem normalize_guard (g : Condition) (a : String → Rat) (v : Positive) :
    (g.normalize v).eval (Operand.sbml a v) = g.eval (Operand.sbml a v) := by
  induction g <;> simp_all [Condition.normalize, Condition.eval, normalize_operand]

def check (v : Positive) (source emitted : Condition) := decide (emitted = source.normalize v)

/-- Validate the complete parsed trigger, including operators and parentheses.
For an accepted export its truth agrees with the source in every state. -/
theorem accepted_guard (v : Positive) (source emitted : Condition)
    (ok : check v source emitted = true) (a : String → Rat) :
    emitted.eval (Operand.sbml a v) = source.eval (fun t => some (t.native a v)) := by
  have eq : emitted = source.normalize v := of_decide_eq_true ok
  rw [eq, normalize_guard, truth_preserved]

end MobsPySource.Conditions
