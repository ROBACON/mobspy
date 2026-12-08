import PythonFragment.Extract
import PythonFragment.Semantics
import MobsPy.EventTargets
import MobsPySource.EventAssignments

/-! Selection and precedence in one event. The resolver supplies concrete species
identifiers and the renderer supplies one formula for a target and quantity. -/
namespace MobsPySource.EventTargets
open PythonFragment MobsPy.EventTargets

abbrev V := Value String
private def writer := pythonFromFile% "../../mobspy/dsl/event_functions.py" "_write_event_assignments"

private def species (key : String) : V := .object "ConcreteSpeciesId" (fun _ => some (.string key))
private def resolver := pythonFromFile% "../../mobspy/dsl/event_functions.py" "_event_targets"
private abbrev Labels := String → Option Nat

/-- The two species constructors are imported Python operations. Keep their
inputs observable, including the owner, remaining labels and axis registry. -/
private def constructors (all one : V → Labels → V → Option V) : Globals String where
  fromText := some
  constants name := if name = "ALL_CHAR" then some (.string "all$") else none
  functionCall fn args := match fn, args with
    | "mobspy.compiler.species_strings.construct_all_species_ids", [s,.mapping labels,axes] => all s labels axes
    | "mobspy.compiler.species_strings.construct_species_id", [s,.mapping labels,axes] => one s labels axes
    | _,_ => none

theorem resolve_selectors (all one : V → (String → Option Nat) → V → Option V)
    (owner axes : V) (labels : String → Option Nat) (wild : Bool) (extra : List (String × V)) :
    let row : V := .table ([("species",owner),("characteristics",.mapping labels)] ++ extra)
    (call resolver [row,.boolean wild,axes] (constructors all one)).map Prod.fst =
      (if wild then all owner (fun k => if k = "all$" then none else labels k) axes
       else (one owner labels axes).map (fun v => .list [v])) := by
  cases wild <;> simp [call,resolver,initial,Frame.bind,eval,exec,constructors,List.lookup,guard]
  · cases one owner labels axes <;> rfl
  · cases all owner (fun k => if k = "all$" then none else labels k) axes <;> rfl

private def owner (e : Entry) : V := .object "Species" fun name =>
  match name, e.target with
  | "all", .wildcard keys => some (.list (keys.map species))
  | "default", .specific key => some (species key)
  | _, _ => none

private def readTargets (field : String) (s : V) (_ : Labels) (axes : V) : Option V :=
  match s, axes with
  | .object "Species" fields, .identity 0 => fields field
  | _,_ => none

private def encode (e : Entry) : V := .table [
  ("species", owner e),
  ("characteristics", .mapping fun k => if k = "all$" ∧ e.wildcard then some 0 else none),
  ("quantity", .string e.quantity)]

private def resolveRow (row : V) (wild : Bool) (axes : V) :=
  (call resolver [row,.boolean wild,axes] (constructors (readTargets "all") (readTargets "default"))).map Prod.fst

private theorem resolves (e : Entry) : resolveRow (encode e) e.wildcard (.identity 0) =
    some (.list (e.targets.map species)) := by
  unfold resolveRow
  rw [show encode e = .table ([("species",owner e),("characteristics", .mapping (fun k =>
    if k = "all$" ∧ e.wildcard then some 0 else none))] ++ [("quantity", .string e.quantity)]) by rfl,
    resolve_selectors]
  cases e with | mk t q => cases t <;> rfl

private def imports (render : Render) : Globals String where
  fromText := some
  constants name := if name = "ALL_CHAR" then some (.string "all$") else none
  functionCall fn args := match fn, args with
    | "_event_targets", [row,.boolean wild,axes] => resolveRow row wild axes
    | "ConcreteSpeciesId.to_sbml_id", [.object "ConcreteSpeciesId" fields] => fields "id"
    | "_event_assignment", [.string key, .string q, .identity 1, .identity 2] =>
      some (.string (render key q))
    | _, _ => none

private def args (es : List Entry) : List V :=
  [.tableRef, .list (es.map encode), .identity 0, .identity 1, .identity 2]

def run (es : List Entry) (render : Render) (key : String) :=
  (call writer (args es) (imports render)).map fun (_,f) => f.tableValues key

private def entryLoop := match writer.body with | .loop _ _ b => b | _ => .skip
private def entryBody := match entryLoop with | .loop _ _ b => b | _ => .skip
private def targetLoop := match entryBody with | .branch _ b _ => b | _ => .skip
private def targetBody := match targetLoop with | .loop _ _ b => b | _ => .skip

private abbrev mutableName (n : String) := n ∈ ["wildcard","entry","species","key"]
private def Ready (f : Frame String) (es : List Entry) (r : Render) : Prop :=
  f.globals = imports r ∧ ∀ n, ¬mutableName n → f.locals n = (initial writer (args es) (imports r)).locals n

private theorem ready_bind {f es r n} (h : Ready f es r) (temp : mutableName n) (v : V) :
    Ready (f.bind n v) es r := by
  refine ⟨h.1, fun k hk => ?_⟩
  have ne : k ≠ n := fun e => hk (e ▸ temp)
  simpa [Frame.bind, ne] using h.2 k hk

private theorem targets (f : Frame String) (es : List Entry) (r : Render)
    (e : Entry) (ids : List String) (key : String)
    (ok : Ready f es r) (row : f.locals "entry" = some (encode e)) :
    ∃ last, (ids.map species).foldlM (fun st v => exec targetBody (st.bind "species" v)) f = some last ∧
      Ready last es r ∧ last.locals "wildcard" = f.locals "wildcard" ∧
      last.tableValues key = (if key ∈ ids then some (.string (r key e.quantity)) else f.tableValues key) := by
  induction ids generalizing f with
  | nil => exact ⟨f,rfl,ok,rfl,by simp⟩
  | cons id ids ih =>
    let bound := (f.bind "species" (species id)).bind "key" (.string id)
    let next : Frame String := {bound with
      tableValues := fun k => if k = id then some (.string (r id e.quantity)) else f.tableValues k}
    have one : exec targetBody (f.bind "species" (species id)) = some next := by
      simp [targetBody, targetLoop, entryBody, entryLoop, writer, exec, eval, Frame.bind,
        next, bound, species, row, encode, ok.1, imports, ok.2 _ (by decide : ¬mutableName "assignments"),
        ok.2 _ (by decide : ¬mutableName "parameters"), ok.2 _ (by decide : ¬mutableName "ctx"),
        ok.2 _ (by decide : ¬mutableName "_event_assignment"), args, initial, List.lookup]
    have ready : Ready next es r :=
      ready_bind (ready_bind ok (by decide : mutableName "species") _) (by decide : mutableName "key") _
    obtain ⟨last,tail,good,entry,lookup⟩ := ih next ready row
    refine ⟨last, by simpa [one] using tail, good, entry, ?_⟩
    rw [lookup]
    by_cases h : key ∈ ids <;> by_cases he : key = id <;> simp_all [next]

private theorem pass (f : Frame String) (es todo : List Entry) (r : Render)
    (wild : Bool) (key : String) (old : Option String)
    (ok : Ready f es r) (phase : f.locals "wildcard" = some (.boolean wild))
    (prior : f.tableValues key = old.map (fun q => Value.string (r key q))) :
    ∃ last, (todo.map encode).foldlM (fun st v => exec entryBody (st.bind "entry" v)) f = some last ∧
      Ready last es r ∧ last.tableValues key =
        (choose wild key todo old).map (fun q => Value.string (r key q)) := by
  induction todo generalizing f old with
  | nil => exact ⟨f,rfl,ok,prior⟩
  | cons e es' ih =>
    let st := f.bind "entry" (encode e)
    have ready := ready_bind ok (by decide : mutableName "entry") (encode e)
    let test := match entryBody with | .branch t _ _ => t | _ => .noneLit
    have cond : eval st test = some (.boolean (e.wildcard == wild)) := by
      cases h : e.wildcard <;> cases wild <;>
        simp [test,st,entryBody,entryLoop,writer,eval,Frame.bind,encode,List.lookup,h,phase,ok.1,imports,
          ok.2 _ (by decide : ¬mutableName "ALL_CHAR"),args,initial]
    by_cases hit : e.wildcard = wild
    · obtain ⟨next,run,good,phasePreserved,value⟩ := targets st es r e e.targets key ready rfl
      have iterable : (eval st (match targetLoop with | .loop _ it _ => it | _ => .noneLit) >>= iterValues) =
          some (e.targets.map species) := by
        have selected := resolves e
        rw [hit] at selected
        simp [targetLoop,entryBody,entryLoop,writer,st,eval,Frame.bind,phase,ok.1,imports,selected,
          ok.2 _ (by decide : ¬mutableName "_event_targets"),
          ok.2 _ (by decide : ¬mutableName "characteristics_to_object"),args,initial,iterValues]
      have one : exec entryBody st = some next := by
        change ((eval st test >>= truthValue st) >>= _) = _
        rw [cond]; simp only [hit, beq_self_eq_true]
        change ((eval st (match targetLoop with | .loop _ it _ => it | _ => .noneLit) >>= iterValues) >>= _) = _
        rw [iterable]; exact run
      have keepPhase : next.locals "wildcard" = some (.boolean wild) := by
        -- Only the target and key loop variables can be rebound during this walk.
        exact phasePreserved.trans phase
      obtain ⟨last,tail,done,lookup⟩ := ih next (if key ∈ e.targets then some e.quantity else old)
        good keepPhase (by rw [value]; split <;> simp_all [st,Frame.bind])
      exact ⟨last, by simpa [st, one] using tail, done, by simpa [choose,Matches,hit] using lookup⟩
    · have one : exec entryBody st = some st := by
        change ((eval st test >>= truthValue st) >>= _) = _
        rw [cond]; simp [hit,exec]
      obtain ⟨last,tail,done,lookup⟩ := ih st old ready phase prior
      exact ⟨last, by simpa [st, one] using tail, done, by simpa [choose,Matches,hit] using lookup⟩

/-- Every key gets the last specific quantity if present, otherwise the last
matching wildcard, otherwise no assignment. The initial event dictionary is empty. -/
theorem selection (es : List Entry) (render : Render) (key : String) :
    run es render key = some ((choose false key es (choose true key es none)).map
      (fun q => Value.string (render key q))) := by
  let f := initial writer (args es) (imports render)
  have ok : Ready f es render := ⟨rfl,fun _ _ => rfl⟩
  have phaseRun (st : Frame String) (wild : Bool) (old : Option String)
      (good : Ready st es render) (prior : st.tableValues key = old.map (fun q => Value.string (render key q))) :
      ∃ last, exec entryLoop (st.bind "wildcard" (.boolean wild)) = some last ∧ Ready last es render ∧
        last.tableValues key = (choose wild key es old).map (fun q => Value.string (render key q)) := by
    obtain ⟨last,walk,h,val⟩ := pass (st.bind "wildcard" (.boolean wild)) es es render wild key old
      (ready_bind good (by decide : mutableName "wildcard") _) rfl prior
    refine ⟨last, ?_, h, val⟩
    change ((eval _ (.var "entries") >>= iterValues) >>= _) = _
    have input := good.2 "entries" (by decide)
    have read : (eval (st.bind "wildcard" (.boolean wild)) (.var "entries") >>= iterValues) = some (es.map encode) := by
      simp [eval,Frame.bind,input,writer,args,initial,iterValues]
    rw [read]; exact walk
  obtain ⟨mid,first,ready,wildcards⟩ := phaseRun f true none ok rfl
  obtain ⟨last,second,_,result⟩ := phaseRun mid false _ ready wildcards
  have both : exec writer.body f = some last := by
    change (exec entryLoop (f.bind "wildcard" (.boolean true)) >>= fun m =>
      exec entryLoop (m.bind "wildcard" (.boolean false)) >>= pure) = _
    rw [first]; simpa using second
  change ((exec writer.body f >>= fun st => some (Value.noneValue,st)).map _) = _
  rw [both]; exact congrArg some result

/-- Permuting unambiguous declarations preserves the result of the Python loop. -/
theorem declaration_order {xs ys : List Entry} (perm : xs.Perm ys) (render : Render) (key : String)
    (agree : ∀ w, ∀ e ∈ xs, ∀ f ∈ xs, Matches e w key → Matches f w key → e.quantity = f.quantity) :
    run xs render key = run ys render key := by
  rw [selection,selection]
  exact congrArg (fun q : Option String => some (q.map (fun x => Value.string (render key x))))
    (winner_perm perm agree)

/-- The assignments in an accepted SBML event agree with the extracted Python
loop at every species, and each target occurs at most once. -/
theorem exported {es render rows} (ok : check es render rows = true) :
    (rows.map Prod.fst).Nodup ∧ ∀ k, run es render k = some ((rows.lookup k).map Value.string) := by
  obtain ⟨names,values⟩ := checked ok
  exact ⟨names, fun k => by rw [selection,values]; simp [winner,Function.comp_def]⟩

structure Quantity where
  token : String
  perVolume : Bool
  additive : Bool

def Quantity.formula (q : Quantity) (key : String) (volume : Rat) :=
  (EventAssignments.expression key q.token q.perVolume volume q.additive).text

/-- At every selected target in an accepted export, the winning assignment
has the physical effect of its declaration. All inputs are in native units. -/
theorem winning_assignment {es rows key name} (amount : String → Quantity)
    (v : MobsPy.ParticleUnits.Positive) (before x : Rat) (read : String → Option Rat)
    (ok : check es (fun k n => (amount n).formula k v.val) rows = true)
    (wins : winner es key = some name)
    (compartment : read "c1" = some v.val) (target : read key = some (before / v.val))
    (input : read (amount name).token = some x) :
    ∃ formula c, rows.lookup key = some formula ∧ MobsPy.ArithmeticRates.Evaluates read formula c ∧
      c * v.val = (if (amount name).additive then before else 0) +
        (if (amount name).perVolume then x * v.val else x) := by
  let q := amount name
  obtain ⟨formula,c,python,evaluated,value⟩ :=
    EventAssignments.assignment_correct key q.token q.perVolume q.additive v before x read compartment target input
  rw [EventAssignments.renders] at python
  have emitted := (checked ok).2 key
  rw [wins] at emitted
  injection python with eq
  cases eq
  exact ⟨_,c,emitted,evaluated,value⟩

end MobsPySource.EventTargets
