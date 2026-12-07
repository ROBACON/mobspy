import MobsPy.MassAction

/-! Syntax and meaning of a product with one bound parameter. The printer
retains grouping. Decimal tokens and species/parameter identifiers are
interpreted in their SBML environment. -/

namespace MobsPy.ParameterProduct
open MassAction

inductive Factor where
  | number (value : Rat)
  | parameter
  | variable (v : Variable)
  | times (a b : Factor)
  | group (a : Factor)

def Factor.text (decimal : Rat → String) (name : String) : Factor → String
  | .number v => decimal v
  | .parameter => name
  | .variable .compartment => "c1"
  | .variable (.species s) => s
  | .times a b => a.text decimal name ++ " * " ++ b.text decimal name
  | .group a => "(" ++ a.text decimal name ++ ")"

def Factor.value (bound : Rat) (env : Variable → Rat) : Factor → Rat
  | .number v => v
  | .parameter => bound
  | .variable v => env v
  | .times a b => a.value bound env * b.value bound env
  | .group a => a.value bound env

def product (species : List String) (c : Factor) (volumes : Nat) : List Factor :=
  species.map (fun s => .variable (.species s)) ++ [c] ++ List.replicate volumes (.variable .compartment)

def text (decimal : Rat → String) (name : String) (law : List Factor) :=
  " * ".intercalate (law.map (Factor.text decimal name))

def value (bound : Rat) (env : Variable → Rat) (law : List Factor) :=
  (law.map (Factor.value bound env)).prod

/-- An omitted zero-rate reaction contributes zero flux. -/
def optionalValue (bound : Rat) (env : Variable → Rat) : Option (List Factor) → Rat
  | none => 0
  | some law => value bound env law

theorem zero_product (xs : List String) (n : Nat) (k : Rat) (env : Variable → Rat) :
    value k env (product xs (.number 0) n) = 0 := by
  induction xs with
  | nil => simp [value, product, Factor.value]
  | cons s xs ih =>
    change env (.species s) * value k env (product xs (.number 0) n) = 0
    simp [ih]

theorem product_text (xs : List String) (c : Factor) (n : Nat) (decimal : Rat → String) (name : String) :
    text decimal name (product xs c n) =
      " * ".intercalate (xs ++ [c.text decimal name] ++ List.replicate n "c1") := by
  simp [text, product, List.map_map, Function.comp_def, Factor.text]

theorem substitute (xs : List String) (n : Nat) (a b : Factor) (k : Rat) (env : Variable → Rat)
    (same : a.value k env = b.value k env) :
    value k env (product xs a n) = value k env (product xs b n) := by
  simp [value, product, same]

end MobsPy.ParameterProduct
