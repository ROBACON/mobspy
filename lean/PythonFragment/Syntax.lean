import Lean

/-! Abstract syntax decoded from the Python extractor. A function may initialize a local dictionary
before executing its body and returning an expression. -/

namespace PythonFragment

open Lean (FromJson ToExpr)

inductive Expr where
  | var (name : String)
  | functionRef (name : String)
  | booleanLit (value : Bool)
  | integer (value : Int)
  | stringLit (text : String)
  | floatRatio (numerator : Int) (denominator : Nat)
  | noneLit
  | logicalNot (value : Expr)
  | above (left right : Expr)
  | lessThan (left right : Expr)
  | columnPrefix (matrix stop column : Expr)
  | sliceTo (values stop : Expr)
  | tableItems (key value : String) (table body : Expr)
  | enumeratedTable (index key : String) (values body : Expr)
  | enumeratedReturn (index value : String) (values start test body fallback : Expr)
  | emptyList
  | emptyTable
  | tableField (previous : Expr) (key : String) (value : Expr)
  | add (left right : Expr)
  | first (values : Expr)
  | last (values : Expr)
  | sliceFrom (values start : Expr)
  | dictGet (table key fallback : Expr)
  | tableFor (name : String) (left right body : Expr)
  | singleton (value : Expr)
  | concatLists (left right : Expr)
  | modulo (left right : Expr)
  | divide (left right : Expr)
  | multiply (left right : Expr)
  | subtractInt (left right : Expr)
  | power (base exponent : Expr)
  | attribute (owner : Expr) (field : String)
  | isInstance (value : Expr) (className : String)
  | invoke (name : String) (args : Expr)
  | invokeKeywords (name : String) (args keywords : Expr)
  | methodArg (owner : Expr) (name : String) (arg : Expr)
  | method (owner : Expr) (name : String)
  | equals (left right : Expr)
  | formatValue (arg : Expr)
  | length (value : Expr)
  | rangeTo (stop : Expr)
  | joinStrings (separator : String) (values : Expr)
  | asTuple (values : Expr)
  | zipDict (keys values : Expr)
  | productFor (name : String) (axes body : Expr)
  | mapPairs (first second : String) (source body : Expr)
  | strictZipFor (first second : String) (left right body : Expr)
  | flatFor (name : String) (iter body : Expr)
  | pair (left right : Expr)
  | lookup (table key : Expr)
  | roundInt (arg : Expr)
  | truncateInt (arg : Expr)
  | isNone (arg : Expr)
  | isStr (arg : Expr)
  | withoutKey (collection key : Expr)
  | inStringSet (key : Expr) (members : List String)
  | contains (table key : Expr)
  | missing (key table : Expr)
  | ite (test yes no : Expr)
  deriving FromJson, ToExpr, Inhabited

/-- Supported keyword initializers of plain data records. -/
inductive FieldInit where
  | emptyList (field : String)
  | scalar (field localName : String)
  deriving FromJson, ToExpr, Inhabited

inductive Stmt where
  | newIntTable (name : String)
  | copyList (name : String) (source : Expr)
  | newRecord (name qualifiedName : String) (fields : List FieldInit)
  | setAdd (owner value : Expr)
  | appendField (owner : Expr) (field : String) (value : Expr)
  | skip
  | seq (first rest : Stmt)
  | assign (name : String) (value : Expr)
  | unpack (first second : String) (value : Expr)
  | store (table key value : Expr)
  | addTo (table key value : Expr)
  | branch (test : Expr) (yes no : Stmt)
  | loopItems (key value : String) (table : Expr) (body : Stmt)
  | loop (name : String) (iter : Expr) (body : Stmt)
  deriving FromJson, ToExpr, Inhabited

structure Function where
  params : List String
  table : Option String
  body : Stmt
  result : Expr
  deriving FromJson, ToExpr, Inhabited

/-- A function defining one local callback before returning an expression. -/
structure ClosureFunction where
  outer : Function
  localName : String
  inner : Function
  deriving FromJson, ToExpr, Inhabited

/-- The control flow of a generator with parameter callbacks and finite input
iterables. Calls and yield points remain observable in this fragment. -/
inductive GeneratorStmt where
  | sequence (left right : GeneratorStmt)
  | forEach (name source : String) (body : GeneratorStmt)
  | invoke (callback arg : String)
  | yieldCall (callback : String)
  deriving FromJson, ToExpr, Inhabited

structure GeneratorFunction where
  params : List String
  body : GeneratorStmt
  deriving FromJson, ToExpr, Inhabited

end PythonFragment
