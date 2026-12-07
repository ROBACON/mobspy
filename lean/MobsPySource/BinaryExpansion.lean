import MobsPy.BinaryFamily
import MobsPySource.Combinations

/-! The compiler's finite product iterator. The imported `itertools.product`
has its documented Cartesian-product semantics on finite built-in pools. -/

namespace MobsPySource.BinaryExpansion
open PythonFragment MobsPy

/-- On two slots from the same family, exhausting the Python iterator yields
every ordered pair in the Cartesian square, retaining both mixed orders. -/
theorem ordered_pairs (xs : List String) :
    let variants := Value.list (xs.map (Value.string (K := String)))
    Combinations.exhaust [.list [variants, variants]] =
      some (.list ((crossWith Prod.mk xs xs).map fun (a,b) => .list [.string a, .string b])) := by
  have row (a : String) (ys : List String) :
      (ys.flatMap fun b => [Value.list [.string a, .string b]]) =
      ys.map (fun b => Value.list [.string a, .string b]) := by
    induction ys <;> simp_all
  simpa [row, assignments, crossWith, Function.comp_def, List.map_flatMap, List.flatMap_map]
    using Combinations.enumerates [xs.map Value.string, xs.map Value.string]

end MobsPySource.BinaryExpansion
