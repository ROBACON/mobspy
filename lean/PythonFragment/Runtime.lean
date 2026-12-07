import Init.Data.Rat.Basic
import PythonFragment.Dictionary

/-! Runtime values and local storage. All local dictionary references share one
mutable dictionary. A verified callee can return a fresh dictionary for read-only
iteration. Local record references share the record allocated by the function. -/

namespace PythonFragment

/-- Keys can be abstract. String literals and joining require a concrete text encoding. -/
inductive Value (K : Type) where
  /-- Formal powers of the native unit generators, including their scales. -/
  | unit (powers : String → Int)
  | integer (i : Int)
  /-- The exact numerical value of a finite Python float. -/
  | finiteFloat (x : Rat)
  | string (s : K)
  | pair (a b : Value K)
  | list (xs : List (Value K))
  | tuple (xs : List (Value K))
  | range (stop : Nat)
  | numericMatrix (columns : List (List Rat))
  | numericVector (values : List Rat)
  | boolVector (values : List Bool)
  | noneValue
  | boolean (b : Bool)
  | listRef
  | tableRef
  | readTable (get : K → Option (Value K))
  | table (rows : List (K × Value K))
  | dictionary (d : Dictionary K)
  | object (className : String) (field : String → Option (Value K))
  | callable (name : String)
  | mapping (lookup : K → Option Nat)
  | identity (id : Nat)
  | setRef
  | closureRef
  | recordRef
  | dictRef
  | intTableRef (address : Nat)

/-- Implementations of imported pure dictionary functions and plain record constructors. -/
structure Globals (K : Type) where
  /-- Opt in to exact rational arithmetic for physical-unit proofs. -/
  exactArithmetic : Bool := false
  /-- Read-only module constants in the supplied environment. -/
  constants : String → Option (Value K) := fun _ => none
  /-- Printed form of a finite scalar, supplied for proofs about formatting. -/
  formatNumber : Rat → Option String := fun _ => none
  fromText : String → Option K := fun _ => none
  toText : K → Option String := fun _ => none
  functionCall : String → List (Value K) → Option (Value K) := fun _ _ => none
  keywordCall : String → List (Value K) → List (Value K) → Option (Value K) := fun _ _ _ => none
  recordFields : String → Option (List String) := fun _ => none

structure RecordValue (K : Type) where
  className : String
  fields : String → Option (Value K)

def RecordValue.set (r : RecordValue K) (name : String) (v : Value K) : RecordValue K :=
  { r with fields := fun field => if field = name then some v else r.fields field }

structure Frame (K : Type) where
  locals : String → Option (Value K)
  dict : Dict K
  tableValues : K → Option (Value K) := fun _ => none
  nextAddress : Nat := 0
  intTables : Nat → Int → Option (Value K) := fun _ _ => none
  listValues : Option (List (Value K)) := none
  keys : List K := []
  record : Option (RecordValue K) := none
  globals : Globals K := {}

def Frame.bind (f : Frame K) (name : String) (v : Value K) : Frame K :=
  { f with locals := fun x => if x = name then some v else f.locals x }

def Frame.write [DecidableEq K] (f : Frame K) (key : K) (i : Int) : Frame K :=
  { f with dict := fun x => if x = key then some i else f.dict x, keys := remember f.keys key }

end PythonFragment
