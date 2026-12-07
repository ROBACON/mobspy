import PythonFragment.Extract
import PythonFragment.Semantics

/-! Each (species, label) group has an independent cursor. The group type
is abstract: Python dictionary keys enter the model through their equality. -/
namespace MobsPySource.ProductSelection
open PythonFragment

private def nextFn := pythonFromFile% "../../mobspy/dsl/order_operators.py" "_next_reactant"

variable {G : Type} [DecidableEq G]
abbrev Pools (G : Type) := G → List (Value G)
abbrev Cursors (G : Type) := G → Option (Value G)

/-- Result of the actual selector and its caller-owned dictionary after the call. -/
def takeParent (pool : Pools G) (cursor : Cursors G) (g : G) :=
  (call nextFn [.string g, .list (pool g), .tableRef] {} cursor).map
    fun (parent, frame) => (parent, frame.tableValues)

private def expected (pool : Pools G) (past : List G) : Cursors G := fun g =>
  if g ∈ past then some (.integer (past.count g % (pool g).length : Nat)) else none

private theorem next (pool : Pools G) (past : List G) (g : G) (nonempty : 0 < (pool g).length) :
    takeParent pool (expected pool past) g =
      some ((pool g)[past.count g % (pool g).length]'(Nat.mod_lt _ nonempty),
            expected pool (past ++ [g])) := by
  let i := past.count g % (pool g).length
  have bound : i < (pool g).length := Nat.mod_lt _ nonempty
  have read : ((expected pool past g).getD (.integer 0)) = .integer i := by
    by_cases h : g ∈ past
    · simp [expected, h, i]
    · simp [expected, h, i, List.count_eq_zero.mpr h]
  have updated : (fun q => if q = g then some (Value.integer ((i+1) % (pool g).length : Nat))
      else expected pool past q) = expected pool (past ++ [g]) := by
    funext q; by_cases eq : q = g
    · subst q; simp [expected, List.count_append, i]
    · have zero : [g].count q = 0 := List.count_eq_zero.mpr (by simpa using eq)
      simp [expected, List.count_append, eq, zero]
  have remainder : ((i : Int) + 1) % (pool g).length = (((i+1) % (pool g).length : Nat) : Int) := by
    exact (Int.natCast_emod (i + 1) (pool g).length).symm
  simp [takeParent, nextFn, call, initial, exec, eval, Frame.bind, read, guard, listIndex_nat bound,
    nonempty, List.getElem?_eq_getElem bound, remainder, -Int.natCast_emod, updated]
  rfl

/-- After any finite interleaving, product group g selects its j mod m parent,
where j counts only earlier matched products in that group and m is its pool size. -/
theorem parent_after (pool : Pools G) (past : List G) (g : G)
    (available : ∀ a ∈ past, 0 < (pool a).length) (nonempty : 0 < (pool g).length) :
    (do
      let cursor ← past.foldlM (fun st a => (takeParent pool st a).map Prod.snd) (fun _ => none)
      (takeParent pool cursor g).map Prod.fst) =
      some ((pool g)[past.count g % (pool g).length]'(Nat.mod_lt _ nonempty)) := by
  have walk (xs : List G) (seen : List G) (ok : ∀ a ∈ xs, 0 < (pool a).length) :
      xs.foldlM (fun st a => (takeParent pool st a).map Prod.snd) (expected pool seen) =
        some (expected pool (seen ++ xs)) := by
    induction xs generalizing seen with
    | nil => simp
    | cons a xs ih =>
      simp only [List.foldlM_cons, next pool seen a (ok a (by simp)), Option.map_some,
        Option.bind_eq_bind, Option.bind_some]
      simpa using ih (seen ++ [a]) (fun b hb => ok b (by simp [hb]))
  have walked := walk past [] available
  simp only [List.nil_append] at walked
  rw [show (fun _ => none) = expected pool [] from rfl, walked]
  simp [next pool past g nonempty]

end MobsPySource.ProductSelection
