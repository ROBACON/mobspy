import Init.Data.Rat.Basic

/-! Runtime values, local variables and the contents of the single allocated dictionary.
Dictionary references in different local variables denote the same dictionary. -/

namespace PythonFragment

/-- String contents are abstract: this fragment only tests their type and equality. -/
inductive Value (K : Type) where
  | integer (i : Int)
  /-- The exact numerical value of a finite Python float. -/
  | finiteFloat (x : Rat)
  | string (s : K)
  | pair (a b : Value K)
  | list (xs : List (Value K))
  | boolean (b : Bool)
  | dictRef

abbrev Dict (K : Type) := K → Option Int

structure Frame (K : Type) where
  locals : String → Option (Value K)
  dict : Dict K

def Frame.bind (f : Frame K) (name : String) (v : Value K) : Frame K :=
  { f with locals := fun x => if x = name then some v else f.locals x }

def Frame.write [DecidableEq K] (f : Frame K) (key : K) (i : Int) : Frame K :=
  { f with dict := fun x => if x = key then some i else f.dict x }

end PythonFragment
