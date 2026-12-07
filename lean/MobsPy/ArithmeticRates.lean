import MobsPy.ParticleUnits

/-! Exact semantics of arithmetic rates in one positive-volume compartment.
A count reference denotes the compartment amount in native substance units.
Division by zero has no value on either side of the translation. -/

namespace MobsPy.ArithmeticRates
open ParticleUnits

inductive Op where | add | sub | mul | div

def Op.symbol : Op → String
  | .add => "+" | .sub => "-" | .mul => "*" | .div => "/"

def Op.apply : Op → Rat → Rat → Option Rat
  | .add, a, b => some (a + b)
  | .sub, a, b => some (a - b)
  | .mul, a, b => some (a * b)
  | .div, a, b => if b = 0 then none else some (a / b)

inductive Tree (α : Type) where
  | atom (x : α)
  | binary (op : Op) (left right : Tree α)

def Tree.eval (read : α → Option Rat) : Tree α → Option Rat
  | .atom x => read x
  | .binary op l r => do op.apply (← l.eval read) (← r.eval read)

def Tree.text : Tree String → String
  | .atom s => s
  | .binary op l r => "(" ++ l.text ++ op.symbol ++ r.text ++ ")"

inductive Number where
  | integer (i : Int)
  | finiteFloat (value : Rat)

def Number.value : Number → Rat
  | .integer i => i | .finiteFloat x => x

def Number.text (decimal : Rat → String) : Number → String
  | .integer i => toString i | .finiteFloat x => decimal x

inductive Mode where | count | concentration | defaultMode

def Mode.name : Mode → String
  | .count => "count" | .concentration => "concentration" | .defaultMode => "default"

inductive Atom where
  | number (n : Number)
  | parameter (name : String)
  | species (name : String) (mode : Mode)

abbrev Rate := Tree Atom

/-- Bind default species references after the compiler resolves the input units. -/
def resolveModes (resolve : Mode → Mode) : Rate → Rate
  | .atom (.species x m) => .atom (.species x (resolve m))
  | .atom a => .atom a
  | .binary op l r => .binary op (resolveModes resolve l) (resolveModes resolve r)

theorem resolveModes_id (e : Rate) : resolveModes id e = e := by
  induction e with
  | atom a => cases a <;> rfl
  | binary op l r hl hr => simp [resolveModes, hl, hr]

structure State where
  volume : Positive
  amount : String → Rat
  parameter : String → Rat

def State.read (s : State) : Atom → Option Rat
  | .number n => some n.value
  | .parameter k => some (s.parameter k)
  | .species x .count => some (s.amount x)
  | .species x _ => some (s.amount x / s.volume.val)

/-- Independent SBML syntax for the same rate. Bare species are concentrations. -/
def lower (decimal : Rat → String) : Rate → Tree String
  | .atom (.number n) => .atom (n.text decimal)
  | .atom (.parameter k) => .atom k
  | .atom (.species x .count) => .binary .mul (.atom x) (.atom "c1")
  | .atom (.species x _) => .atom x
  | .binary op l r => .binary op (lower decimal l) (lower decimal r)

/-- The SBML symbol table and numeral reader need agree only on tokens used
in this expression. Names denote their declared species or parameter. -/
def Bound (read : String → Option Rat) (s : State) (decimal : Rat → String) : Rate → Prop
  | .atom (.number n) => read (n.text decimal) = some n.value
  | .atom (.parameter k) => read k = some (s.parameter k)
  | .atom (.species x _) => read x = some (s.amount x / s.volume.val)
  | .binary _ l r => Bound read s decimal l ∧ Bound read s decimal r

theorem lower_correct (e : Rate) (s : State) (decimal : Rat → String) (read : String → Option Rat)
    (volume : read "c1" = some s.volume.val) (bound : Bound read s decimal e) :
    (lower decimal e).eval read = e.eval s.read := by
  induction e with
  | atom a =>
    cases a with
    | number n => exact bound
    | parameter k => exact bound
    | species x mode =>
      cases mode <;> simp_all [lower, Tree.eval, State.read, Bound, Op.apply,
        Rat.div_mul_cancel (Rat.ne_of_gt s.volume.property)]
  | binary op l r ihl ihr =>
    simp only [lower, Tree.eval, ihl bound.1, ihr bound.2]

/-- Evaluation rules for the printed, fully parenthesized SBML arithmetic fragment. -/
inductive Evaluates (read : String → Option Rat) : String → Rat → Prop where
  | atom {token v} : read token = some v → Evaluates read token v
  | binary {l r x y v} (op : Op) : Evaluates read l x → Evaluates read r y →
      op.apply x y = some v → Evaluates read ("(" ++ l ++ op.symbol ++ r ++ ")") v

theorem Tree.evaluates_text (e : Tree String) (read : String → Option Rat) {v : Rat}
    (defined : e.eval read = some v) : Evaluates read e.text v := by
  induction e generalizing v with
  | atom token => exact .atom defined
  | binary op l r ihl ihr =>
    cases hl : l.eval read with
    | none => simp [Tree.eval, hl] at defined
    | some x =>
      cases hr : r.eval read with
      | none => simp [Tree.eval, hl, hr] at defined
      | some y =>
        exact .binary op (ihl hl) (ihr hr) (by simpa [Tree.eval, hl, hr] using defined)

end MobsPy.ArithmeticRates
