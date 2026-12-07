import PythonFragment.Comprehension

/-! Observable operations of a Python generator on a finite prefix of its input.
A yielded callback is evaluated once and control suspends immediately afterwards.
The trace specifies callback order for any successful stateful interpretation;
it makes no purity assumption about the supplied callbacks. Input iterables
are independent of callback effects. Loop variables are fresh and the
extractor rejects references to them outside their loop. -/
namespace PythonFragment.Generator

inductive Input (α : Type) where
  | item (value : α)
  | items (values : List (Input α))
  | callback (name : String)

inductive Command (α : Type) where
  | invoke (callback : String) (arg : α)
  | yieldCall (callback : String)

abbrev Env (α : Type) := String → Option (Input α)
def bind (env : Env α) (name : String) (value : Input α) : Env α :=
  fun k => if k = name then some value else env k

def commands (env : Env α) : GeneratorStmt → Option (List (Command α))
  | .invoke cb arg => do
    let .callback name ← env cb | none
    let .item x ← env arg | none
    return [.invoke name x]
  | .yieldCall cb => do
    let .callback name ← env cb | none
    return [.yieldCall name]
  | .sequence left right => do return (← commands env left) ++ (← commands env right)
  | .forEach var src body => do
    let .items xs ← env src | none
    return (← xs.mapM fun x => commands (bind env var x) body).flatten

theorem forEach_commands {env : Env α} {var src : String} {body : GeneratorStmt}
    {xs : List β} {encode : β → Input α} {out : β → List (Command α)}
    (read : env src = some (.items (xs.map encode)))
    (each : ∀ x ∈ xs, commands (bind env var (encode x)) body = some (out x)) :
    commands env (.forEach var src body) = some (xs.flatMap out) := by
  simp only [commands, read, Option.bind_eq_bind, Option.bind_some, List.mapM_map, Function.comp_def]
  rw [mapM_values (value := out) each]
  rfl

def call (fn : GeneratorFunction) (args : List (Input α)) := do
  guard (args.length = fn.params.length)
  let env : Env α := (fn.params.zip args).foldl (fun env (p : String × Input α) => bind env p.1 p.2) (fun _ => none)
  commands env fn.body

end PythonFragment.Generator
