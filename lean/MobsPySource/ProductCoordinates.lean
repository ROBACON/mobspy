import PythonFragment.Extract
import PythonFragment.Semantics

/-! Characteristic inheritance on a concrete parent. The species metadata
supplies the owner of each characteristic and each owner's one-based index. -/
namespace MobsPySource.ProductCoordinates
open PythonFragment

private abbrev V := Value String
private def inheritFn := pythonFromFile% "../../mobspy/dsl/order_operators.py" "_product_coordinates"

structure Metadata where
  family : String
  owner : String → Nat
  position : Nat → Nat  -- Zero-based among the characteristic axes.

def Metadata.axis (m : Metadata) (c : String) := m.position (m.owner c)

private def species : V := .object "Species" (fun _ => none)
private def owners (m : Metadata) : V := .mapping (fun c => some (m.owner c))
private def globals (m : Metadata) : Globals String where
  functionCall name args := match name, args with
    | "Species.get_name", [_] => some (.string m.family)
    | "Species.get_index_from_reference_dict", [_, .identity a] => some (.integer (m.position a + 1 : Nat))
    | _, _ => none

private def strings (xs : List String) : List V := xs.map Value.string

/-- Run the extracted function and observe its returned list. -/
def coordinates (m : Metadata) (parent changes : List String) : Option (List V) := do
  let (.listRef, f) ← call inheritFn [.list (species :: strings parent), .list (strings changes),
    owners m] (globals m) | none
  f.listValues

private def updated (m : Metadata) (xs changes : List String) : List String :=
  changes.foldl (fun parts c => parts.set (m.axis c) c) xs

private def loopBody := match inheritFn.body with
  | .seq _ (.seq _ (.seq _ (.loop _ _ body))) => body
  | _ => Stmt.skip

private structure Ready (m : Metadata) (xs : List String) (f : Frame String) : Prop where
  obj : f.locals "species" = some species
  owner : f.locals "owners" = some (owners m)
  dest : f.locals "product" = some .listRef
  parts : f.listValues = some (.string m.family :: strings xs)
  env : f.globals = globals m

private def afterWrite (m : Metadata) (f : Frame String) (xs : List String) (c : String) :=
  let locals := ((f.bind "characteristic" (.string c)).bind "axis" (.identity (m.owner c))).bind
    "index" (.integer (m.axis c + 1 : Nat))
  {locals with listValues := some (.string m.family :: strings (xs.set (m.axis c) c))}

private theorem write_one (m : Metadata) (xs : List String) (c : String) (f : Frame String)
    (ready : Ready m xs f) (inRange : m.axis c < xs.length) :
    exec loopBody (f.bind "characteristic" (.string c)) = some (afterWrite m f xs c) := by
  have idx : listIndex (xs.length + 1) (m.position (m.owner c) + 1 : Nat) =
      some (m.axis c + 1) := listIndex_nat (by simpa [Metadata.axis] using inRange)
  simp [loopBody, inheritFn, exec, eval, Frame.bind, ready.obj, ready.owner, ready.dest, ready.env,
    ready.parts, globals, owners, species, afterWrite, -Int.natCast_add, idx, Metadata.axis, strings, List.map_set]

private theorem walk (m : Metadata) (xs changes : List String) (f : Frame String)
    (ready : Ready m xs f) (valid : ∀ c ∈ changes, m.axis c < xs.length) :
    ∃ last, (strings changes).foldlM
        (fun st v => exec loopBody (st.bind "characteristic" v)) f = some last ∧
        Ready m (updated m xs changes) last := by
  induction changes generalizing xs f with
  | nil => exact ⟨f, rfl, ready⟩
  | cons c cs ih =>
    let next := afterWrite m f xs c
    have ok : Ready m (xs.set (m.axis c) c) next := ⟨ready.obj, ready.owner, ready.dest, rfl, ready.env⟩
    obtain ⟨last, ran, result⟩ := ih _ next ok (by simpa using fun a ha => valid a (List.mem_cons_of_mem c ha))
    refine ⟨last, ?_, result⟩
    simp only [strings, List.map_cons, List.foldlM_cons, write_one m xs c f ready (valid c (by simp)),
      Option.bind_eq_bind, Option.bind_some]
    exact ran

private theorem run (m : Metadata) (xs cs : List String) (valid : ∀ c ∈ cs, m.axis c < xs.length) :
    coordinates m xs cs = some (.string m.family :: strings (updated m xs cs)) := by
  let f := initial inheritFn [.list (species :: strings xs), .list (strings cs), owners m] (globals m)
  let start : Frame String := { (f.bind "species" species).bind "product" .listRef with
    listValues := some (.string m.family :: strings xs) }
  have ok : Ready m xs start := ⟨rfl, rfl, rfl, rfl, rfl⟩
  obtain ⟨last, walked, result⟩ := walk m xs cs start ok valid
  have body : exec inheritFn.body f = some last := by
    change ((strings cs).foldlM (fun st v => exec loopBody (st.bind "characteristic" v)) start) = _
    exact walked
  have called : call inheritFn [.list (species :: strings xs), .list (strings cs), owners m] (globals m) =
      some (.listRef, last) := by
    change (exec inheritFn.body f >>= fun st => do return (← st.locals "product", st)) = _
    rw [body]; simp [result.dest]
  simp [coordinates, called, result.parts]

/-- At each axis, return the requested replacement, or the selected parent's
original characteristic when no replacement was requested. With at most one
replacement per axis this description is independent of enumeration order. -/
theorem inheritance (m : Metadata) (parent changes : List String)
    (valid : ∀ c ∈ changes, m.axis c < parent.length) :
    ∃ parts : List String, coordinates m parent changes = some (.string m.family :: strings parts) ∧
      parts.length = parent.length ∧ ∀ i, parts[i]? =
        ((changes.reverse.find? (fun c => m.axis c == i)).or parent[i]?) := by
  refine ⟨updated m parent changes, run m parent changes valid, ?_⟩
  induction changes generalizing parent with
  | nil => simp [updated]
  | cons c cs ih =>
    have inside := valid c (by simp)
    obtain ⟨len, atIndex⟩ := ih (parent.set (m.axis c) c) (by
      simpa using fun a ha => valid a (List.mem_cons_of_mem c ha))
    refine ⟨by simpa [updated] using len, fun i => ?_⟩
    simp only [updated, List.foldl_cons, List.reverse_cons, List.find?_append] at *
    rw [atIndex, List.getElem?_set]
    cases cs.reverse.find? (fun a => m.axis a == i) <;> by_cases eq : m.axis c = i <;>
      simp [eq] <;> omega

/-- The order-independent specification for valid product queries. Each requested
characteristic appears at its own axis. Every unrequested axis retains its value. -/
theorem specified_axes (m : Metadata) (parent changes : List String)
    (valid : ∀ c ∈ changes, m.axis c < parent.length)
    (consistent : ∀ a ∈ changes, ∀ b ∈ changes, m.axis a = m.axis b → a = b) :
    ∃ parts : List String, coordinates m parent changes = some (.string m.family :: strings parts) ∧
      parts.length = parent.length ∧
      (∀ c ∈ changes, parts[m.axis c]? = some c) ∧
      (∀ i, (∀ c ∈ changes, m.axis c ≠ i) → parts[i]? = parent[i]?) := by
  obtain ⟨parts, ran, len, atIndex⟩ := inheritance m parent changes valid
  refine ⟨parts, ran, len, ?_, ?_⟩
  · intro c member
    rw [atIndex]
    cases found : changes.reverse.find? (fun a => m.axis a == m.axis c) with
    | none =>
      have absent := List.find?_eq_none.mp found c (by simpa using member)
      simp at absent
    | some a =>
      have eq := consistent a (by simpa using List.mem_of_find?_eq_some found) c member
        (by simpa using List.find?_some found)
      simp [eq]
  · intro i unchanged
    have absent : changes.reverse.find? (fun a => m.axis a == i) = none := by
      apply List.find?_eq_none.mpr
      intro c member
      simpa using unchanged c (by simpa using member)
    simp [atIndex, absent]

end MobsPySource.ProductCoordinates
