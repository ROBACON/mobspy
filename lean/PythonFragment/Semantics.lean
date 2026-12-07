import PythonFragment.Syntax
import PythonFragment.Runtime
import PythonFragment.Numeric

/-! Evaluation for the supported Python fragment. Expressions are pure. A failed lookup
or unsupported operand returns `none`. Loops iterate over finite built-in lists. -/

namespace PythonFragment

private def integerConversion (convert : Rat → Int) : Value K → Option (Value K)
  | .finiteFloat x => some (.integer (convert x))
  | .integer i => some (.integer i)
  | .boolean b => some (.integer (if b then 1 else 0))
  | _ => none

def eval [DecidableEq K] (f : Frame K) : Expr → Option (Value K)
  | .var name => f.locals name
  | .integer i => some (.integer i)
  | .pair a b => return .pair (← eval f a) (← eval f b)
  | .roundInt a => eval f a >>= integerConversion roundEven
  | .truncateInt a => eval f a >>= integerConversion truncateInt
  | .isStr a => do
    let v ← eval f a
    return .boolean (match v with | .string _ => true | _ => false)
  | .missing k d => do
    let .string s ← eval f k | none
    let .dictRef ← eval f d | none
    return .boolean (f.dict s).isNone
  | .ite t a b => do
    let .boolean cond ← eval f t | none
    if cond then eval f a else eval f b

def exec [DecidableEq K] (s : Stmt) (f : Frame K) : Option (Frame K) :=
  match s with
  | .skip => some f
  | .seq a b => do exec b (← exec a f)
  | .assign name e => return f.bind name (← eval f e)
  | .unpack a b e => do
    let .pair x y ← eval f e | none
    return (f.bind a x).bind b y
  | .store d k e => do
    let .integer i ← eval f e | none
    let .dictRef ← eval f d | none
    let .string key ← eval f k | none
    return f.write key i
  | .addTo d k e => do
    let .dictRef ← eval f d | none
    let .string key ← eval f k | none
    let old ← f.dict key
    let .integer i ← eval f e | none
    return f.write key (old + i)
  | .branch t a b => do
    let .boolean cond ← eval f t | none
    if cond then exec a f else exec b f
  | .loop name it body => do
    let .list xs ← eval f it | none
    xs.foldlM (fun st v => exec body (st.bind name v)) f

def initial (fn : Function) (args : List (Value K)) : Frame K :=
  let empty : Frame K := ⟨fun _ => none, fun _ => none⟩
  let bound := (fn.params.zip args).foldl (fun f (name, value) => f.bind name value) empty
  match fn.table with
  | none => bound
  | some name => bound.bind name .dictRef

/-- Call with positional arguments, returning the Python value and final dictionary contents. -/
def call [DecidableEq K] (fn : Function) (args : List (Value K)) : Option (Value K × Dict K) := do
  guard (args.length = fn.params.length)
  let f ← exec fn.body (initial fn args)
  return (← eval f fn.result, f.dict)

/-- Observe the contents of a returned dictionary. -/
def runDict [DecidableEq K] (fn : Function) (args : List (Value K)) : Option (Dict K) := do
  let (.dictRef, d) ← call fn args | none
  return d

/-- Observe a scalar return value. -/
def runValue [DecidableEq K] (fn : Function) (args : List (Value K)) : Option (Value K) :=
  (call fn args).map Prod.fst

end PythonFragment
