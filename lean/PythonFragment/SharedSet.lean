import PythonFragment.Semantics

/-! Calls in this fragment can mutate one shared set of object identities.
Frames contain references to the set; the store travels across recursive calls
and back to the caller. A local callback captures its enclosing frame. -/
namespace PythonFragment.SharedSet

abbrev Members := Nat → Prop
abbrev V := Value String
abbrev Action := StateT Members Option
abbrev Dispatch := V → List V → Action V

/-- Only expressions without calls may use the pure evaluator. -/
def readOnly : Expr → Bool
  | .var _ | .functionRef _ | .integer _ | .stringLit _ => true
  | .attribute x _ | .isInstance x _ => readOnly x
  | .equals x y | .lookup x y | .contains x y => readOnly x && readOnly y
  | _ => false

def expr (f : Frame String) (dispatch : Dispatch) : Expr → Action V
  | .ite t a b => do
    let .boolean cond ← expr f dispatch t | failure
    if cond then expr f dispatch a else expr f dispatch b
  | .invoke name args => do
    let callee := (f.locals name).getD (.callable name)
    let .list vs ← expr f dispatch args | failure
    dispatch callee vs
  | .method owner name => do
    let obj ← expr f dispatch owner
    let .object tag _ := obj | failure
    dispatch (.callable (tag ++ "." ++ name)) [obj]
  | .singleton x => do return .list [← expr f dispatch x]
  | .concatLists a b => do
    let .list xs ← expr f dispatch a | failure
    let .list ys ← expr f dispatch b | failure
    return .list (xs ++ ys)
  | .formatValue x => do
    let value ← expr f dispatch x
    StateT.lift (eval (f.bind "value" value) (.formatValue (.var "value")))
  | .joinStrings sep xs => do
    let values ← expr f dispatch xs
    StateT.lift (eval (f.bind "values" values) (.joinStrings sep (.var "values")))
  | e => if readOnly e then StateT.lift (eval f e) else failure

def stmt (f : Frame String) (dispatch : Dispatch) : Stmt → Action Unit
  | .skip => pure ()
  | .seq first rest => do stmt f dispatch first; stmt f dispatch rest
  | .branch t yes no => do
    let .boolean cond ← expr f dispatch t | failure
    if cond then stmt f dispatch yes else stmt f dispatch no
  | .setAdd owner value => do
    let .setRef ← expr f dispatch owner | failure
    let .identity id ← expr f dispatch value | failure
    modify fun members x => members x ∨ x = id
  | _ => failure

def invoke (fn : Function) (args : List V) (enclosing : Frame String)
    (dispatch : Dispatch) : Action V := do
  guard (args.length = fn.params.length && fn.table.isNone)
  let frame := (fn.params.zip args).foldl (fun f (n,v) => f.bind n v) enclosing
  stmt frame dispatch fn.body
  expr frame dispatch fn.result

/-- Create the local function, capture its outer bindings, and use that same
closure for every callback invocation during the enclosing return expression. -/
def withClosure (fn : ClosureFunction) (args : List V) (base : Frame String)
    (body : Dispatch → Dispatch) : Action V := do
  guard (args.length = fn.outer.params.length && fn.outer.table.isNone)
  let frame := (fn.outer.params.zip args).foldl (fun f (n,v) => f.bind n v) base
  let captured := frame.bind fn.localName .closureRef
  let localCall : Dispatch := fun callee vs => match callee with
    | .closureRef => invoke fn.inner vs captured (fun _ _ => failure)
    | _ => failure
  let dispatch := body localCall
  stmt captured dispatch fn.outer.body
  expr captured dispatch fn.outer.result

end PythonFragment.SharedSet
