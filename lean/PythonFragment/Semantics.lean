import PythonFragment.Syntax
import PythonFragment.Runtime
import PythonFragment.Numeric

/-! Evaluation for the supported Python fragment. Expressions are pure. A failed lookup
or unsupported operand returns `none`. Loops iterate over finite lists or the keys of a returned dictionary. -/

namespace PythonFragment

def integerConversion (convert : Rat → Int) : Value K → Option (Value K)
  | .finiteFloat x => some (.integer (convert x))
  | .integer i => some (.integer i)
  | .boolean b => some (.integer (if b then 1 else 0))
  | _ => none

def iterValues : Value K → Option (List (Value K))
  | .list xs => some xs
  | .range n => some ((List.range n).map fun (i : Nat) => .integer i)
  | .dictionary d => some (d.keys.map Value.string)
  | _ => none

def textOf (f : Frame K) : Value K → Option String
  | .string k => f.globals.toText k
  | _ => none

/-- Numerical projection for the exact-arithmetic interpretation of finite scalars. -/
def scalar : Value K → Option Rat
  | .finiteFloat x => some x
  | .integer i => some i
  | _ => none

def integralExponent : Value K → Option Int
  | .integer i => some i
  | .finiteFloat x => if x.den = 1 then some x.num else none
  | _ => none

/-- Early return from an enumerated list. The fallback sees the final loop bindings. -/
def runEnumerated (index value : String) (test body fallback : Frame K → Option (Value K)) :
    List (Value K) → Int → Frame K → Option (Value K)
  | [], _, f => fallback f
  | x :: xs, i, f => do
    let row := (f.bind index (.integer i)).bind value x
    let .boolean matched ← test row | none
    if matched then body row else runEnumerated index value test body fallback xs (i + 1) row

def eval [DecidableEq K] (f : Frame K) : Expr → Option (Value K)
  | .var name => f.locals name
  | .functionRef name => some (.callable name)
  | .integer i => some (.integer i)
  | .stringLit text => return .string (← f.globals.fromText text)
  | .floatRatio n d => return .finiteFloat (mkRat n d)
  | .noneLit => return .noneValue
  | .above left right => do
    let x ← eval f left >>= scalar
    let y ← eval f right >>= scalar
    return .boolean (decide (y < x))
  | .sliceTo values stop => do
    let .list xs ← eval f values | none
    let .integer i ← eval f stop | none
    return .list (xs.take (if i < 0 then (xs.length + i).toNat else i.toNat))
  | .tableItems key value table body => do
    let .table rows ← eval f table | none
    return .table (← rows.mapM fun (k, v) => do
      return (k, ← eval ((f.bind key (.string k)).bind value v) body))
  | .enumeratedReturn index value values start test body fallback => do
    let .list xs ← eval f values | none
    let .integer i ← eval f start | none
    runEnumerated index value (fun row => eval row test) (fun row => eval row body)
      (fun row => eval row fallback) xs i f
  | .emptyList => return .list []
  | .add a b => do
    let x ← eval f a
    let y ← eval f b
    match x, y with
    | .list xs, .list ys => return .list (xs ++ ys)
    | .integer i, .integer j => return .integer (i + j)
    | _, _ =>
      guard f.globals.exactArithmetic
      return .finiteFloat ((← scalar x) + (← scalar y))
  | .first a => do
    let .list xs ← eval f a | none
    xs.head?
  | .last a => do
    let .list xs ← eval f a | none
    xs.getLast?
  | .sliceFrom a start => do
    let .list xs ← eval f a | none
    let .integer i ← eval f start | none
    return .list (xs.drop (if i < 0 then (xs.length + i).toNat else i.toNat))
  | .dictGet table key fallback => do
    let .table rows ← eval f table | none
    let .string k ← eval f key | none
    let v ← eval f fallback
    return (rows.lookup k).getD v
  | .tableFor name left right body => do
    let .table l ← eval f left | none
    let .table r ← eval f right | none
    let old := l.map Prod.fst
    let keys := old ++ (r.map Prod.fst).filter (fun k => !(old.contains k))
    return .table (← keys.mapM fun k => do return (k, ← eval (f.bind name (.string k)) body))
  | .singleton value => return .list [← eval f value]
  | .concatLists a b => do
    let .list xs ← eval f a | none
    let .list ys ← eval f b | none
    return .list (xs ++ ys)
  | .divide a b => do
    let .unit x ← eval f a | none
    let .unit y ← eval f b | none
    return .unit (fun u => x u - y u)
  | .multiply a b => do
    let x ← eval f a
    let y ← eval f b
    match x, y with
    | .list xs, .integer n => return .list (List.replicate n.toNat xs).flatten
    | .unit x, .unit y => return .unit (fun u => x u + y u)
    | .integer i, .integer j => return .integer (i * j)
    | _, _ =>
      guard f.globals.exactArithmetic
      return .finiteFloat ((← scalar x) * (← scalar y))
  | .subtractInt a b => do
    let .integer x ← eval f a | none
    let .integer y ← eval f b | none
    return .integer (x - y)
  | .power a b => do
    let base ← eval f a
    let i ← eval f b >>= integralExponent
    match base with
    | .unit x => return .unit (fun u => x u * i)
    | .finiteFloat x =>
      guard f.globals.exactArithmetic
      guard (0 < x)
      return .finiteFloat (x ^ i)
    | _ => none
  | .attribute owner field => do
    let .object _ fields ← eval f owner | none
    fields field
  | .isInstance x className => do
    let .object tag _ ← eval f x | none
    return .boolean (tag == className)
  | .invoke name args => do
    let .list vs ← eval f args | none
    match f.locals name with
    | some (.callable label) => f.globals.functionCall label vs
    | none => f.globals.functionCall name vs
    | _ => none
  | .method owner name => do
    let obj ← eval f owner
    let .object tag _ := obj | none
    f.globals.functionCall (tag ++ "." ++ name) [obj]
  | .equals a b => do
    let x ← eval f a
    let y ← eval f b
    match x, y with
    | .string s, .string t => return .boolean (decide (s = t))
    | _, _ => return .boolean ((← scalar x) == (← scalar y))
  | .formatValue a => do
    match ← eval f a with
    | .string k => return .string k
    | .integer i => return .string (← f.globals.fromText (toString i))
    | .finiteFloat x => return .string (← f.globals.fromText (← f.globals.formatNumber x))
    | _ => none
  | .length value => do
    let .list xs ← eval f value | none
    return .integer xs.length
  | .rangeTo stop => do
    let .integer n ← eval f stop | none
    return .range n.toNat
  | .joinStrings sep values => do
    let .list xs ← eval f values | none
    let parts ← xs.mapM (textOf f)
    return .string (← f.globals.fromText (sep.intercalate parts))
  | .strictZipFor first second left right body => do
    let .list xs ← eval f left | none
    let .list ys ← eval f right | none
    guard (xs.length = ys.length)
    return .list (← (xs.zip ys).mapM fun (x, y) => eval ((f.bind first x).bind second y) body)
  | .flatFor name iter body => do
    let xs ← eval f iter >>= iterValues
    let lists ← xs.mapM fun v => do
      let .list ys ← eval (f.bind name v) body | none
      return ys
    return .list lists.flatten
  | .pair a b => return .pair (← eval f a) (← eval f b)
  | .lookup table key => do
    let t ← eval f table
    let .string k ← eval f key | none
    match t with
    | .table rows => rows.lookup k
    | .dictionary d => return .integer (← d.lookup k)
    | .mapping lookup => return .identity (← lookup k)
    | _ => none
  | .roundInt a => eval f a >>= integerConversion roundEven
  | .truncateInt a => eval f a >>= integerConversion truncateInt
  | .isStr a => do
    let v ← eval f a
    return .boolean (match v with | .string _ => true | _ => false)
  | .inStringSet key members => do
    let name ← eval f key >>= textOf f
    return .boolean (members.contains name)
  | .contains table key => do
    let .mapping lookup ← eval f table | none
    let .string k ← eval f key | none
    return .boolean (lookup k).isSome
  | .missing k d => do
    let .string s ← eval f k | none
    let .dictRef ← eval f d | none
    return .boolean (f.dict s).isNone
  | .ite t a b => do
    match ← eval f t with
    | .boolean cond => if cond then eval f a else eval f b
    | .list xs => if xs.isEmpty then eval f b else eval f a
    | _ => none

/-- Each empty-list keyword creates a distinct list, and scalar keywords copy
immutable values. The supported functions allocate at most one record. -/
private def initField (f : Frame K) (r : RecordValue K) : FieldInit → Option (RecordValue K)
  | .emptyList field => some (r.set field (.list []))
  | .scalar field name => do
    let v ← f.locals name
    match v with
    | .integer _ | .string _ | .finiteFloat _ | .boolean _ => return r.set field v
    | _ => none

def exec [DecidableEq K] (s : Stmt) (f : Frame K) : Option (Frame K) :=
  match s with
  | .setAdd .. => none  -- Requires the shared-set interpreter.
  | .newRecord name cls fields => do
    let declared ← f.globals.recordFields cls
    let names := fields.map fun | .emptyList k | .scalar k _ => k
    guard (f.record.isNone && names.length == declared.length && declared.all names.contains)
    let r ← fields.foldlM (initField f) ⟨cls, fun _ => none⟩
    return {f.bind name .recordRef with record := some r}
  | .appendField owner field value => do
    let .recordRef ← eval f owner | none
    let r ← f.record
    let .list xs ← r.fields field | none
    let v ← eval f value
    return { f with record := some (r.set field (.list (xs ++ [v]))) }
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
    let xs ← eval f it >>= iterValues
    xs.foldlM (fun st v => exec body (st.bind name v)) f

def initial (fn : Function) (args : List (Value K)) (globals : Globals K := {}) : Frame K :=
  let empty : Frame K := { locals := fun _ => none, dict := fun _ => none, globals }
  let bound := (fn.params.zip args).foldl (fun f (name, value) => f.bind name value) empty
  match fn.table with
  | none => bound
  | some name => bound.bind name .dictRef

/-- Call with positional arguments, returning the value together with the frame
that owns locally allocated objects. -/
def call [DecidableEq K] (fn : Function) (args : List (Value K)) (globals : Globals K := {}) :
    Option (Value K × Frame K) := do
  guard (args.length = fn.params.length)
  let f ← exec fn.body (initial fn args globals)
  return (← eval f fn.result, f)

def runDictionary [DecidableEq K] (fn : Function) (args : List (Value K)) :
    Option (Dictionary K) := do
  let (.dictRef, f) ← call fn args | none
  return ⟨f.keys, f.dict⟩

def runDict [DecidableEq K] (fn : Function) (args : List (Value K)) : Option (Dict K) :=
  (runDictionary fn args).map Dictionary.lookup

def runRecord [DecidableEq K] (fn : Function) (args : List (Value K)) (globals : Globals K) :
    Option (RecordValue K) := do
  let (.recordRef, f) ← call fn args globals | none
  f.record

/-- Observe a scalar return value. -/
def runValue [DecidableEq K] (fn : Function) (args : List (Value K)) : Option (Value K) :=
  (call fn args).map Prod.fst

end PythonFragment
