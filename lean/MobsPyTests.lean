import MobsPy
import MobsPyTests.ExitRates

/-! Regression checks for species identifiers, unary expansion, stage transfer, and result queries. -/

open MobsPy

namespace MobsPyTests

private def first := ["Thing", "a", "dot_b"]
private def second := ["Thing", "a_dot", "b"]

example : first ≠ second ∧ Identifier.legacy first = Identifier.legacy second := by decide
example : Identifier.encode "Thing" ["a", "dot_b"] ≠ Identifier.encode "Thing" ["a_dot", "b"] :=
  fun h => by have := (Identifier.injective h).2; contradiction

-- The original compiler emitted a chain of two reactions on three species for this rule.
private def ambiguousRule : Rule := ⟨"Thing", [], ["a", "a_dot"], [["b", "dot_b"]], "a", "a_dot", 2⟩

private def unary (src dst : String) : CompiledReaction :=
  ⟨[(1, src)], [(1, dst)], s!"{src} * 2 * c1"⟩

private def mergedModel : CompiledModel :=
  let lo := "Thing_dot_a_dot_b"
  let mid := "Thing_dot_a_dot_dot_b"
  let hi := "Thing_dot_a_dot_dot_dot_b"
  ⟨[lo, mid, hi], [unary lo mid, unary mid hi]⟩

#guard !check ambiguousRule mergedModel

private def rule : Rule := ⟨"Thing", [], ["red", "blue"], [["big", "small"]], "red", "blue", 2⟩

private def change (size : String) : CompiledReaction :=
  unary s!"Thing_dot_red_dot_{size}" s!"Thing_dot_blue_dot_{size}"

private def compiled : CompiledModel :=
  ⟨["Thing_dot_red_dot_big", "Thing_dot_blue_dot_big",
    "Thing_dot_red_dot_small", "Thing_dot_blue_dot_small"], [change "small", change "big"]⟩

#guard check rule compiled == true

-- The reaction count still matches when the compiler repeats one transition or changes size.
#guard check rule { compiled with reactions := [change "big", change "big"] } == false
#guard check rule { compiled with reactions := [change "small",
    { change "big" with products := [(1, "Thing_dot_blue_dot_small")] }] } == false

#guard check rule { compiled with species := compiled.species.tail } == false
#guard check rule { compiled with reactions := [change "small",
    { change "big" with kinetics := "Thing_dot_red_dot_big * 3 * c1" }] } == false
#guard check rule { compiled with reactions := [change "small",
    { change "big" with reactants := [(2, "Thing_dot_red_dot_big")] }] } == false

-- A decodable but noncanonical alias would reference an undeclared SBML species.
#guard !check rule { compiled with reactions := [change "small",
    unary "MobsPy_dot_0_Thing_sred_sbig" "Thing_dot_blue_dot_big"] }

namespace StageTransferRegression

open MobsPy.StageTransfer

-- Exact values of the two binary64 results (Python's float.as_integer_ratio).
private def concentration : Rat := 6141272219141585 / 4503599627370496
private def reconstructed : Rat := 8444249301319679 / 562949953421312

example : roundEven reconstructed = 15 := by
  apply recover_binary64_counts 15 (by decide) (volume := 11)
    (concentration := concentration) (by decide)
  all_goals unfold Within; decide +kernel

-- For a positive amount, Python's old int conversion takes the floor.
example : reconstructed.floor = 14 := by decide +kernel

-- At exactly half a copy the two neighboring counts cannot both be recovered.
example : roundEven (14 + 1 / 2) = 14 ∧ roundEven (15 + 1 / 2) = 16 := by decide +kernel

end StageTransferRegression
namespace ResultQueryRegression

open MobsPy.ResultQuery

private def family : SpeciesKey := ⟨"A", []⟩
private def red : SpeciesKey := ⟨"A", ["red"]⟩
private def blue : SpeciesKey := ⟨"A", ["blue"]⟩

private def run (redCount : Rat) : Run where
  species := [red, blue]
  sample := fun key _ => if key == red then redCount else 3
  stored := fun q => if q == family then some (fun _ => redCount + 3) else none

-- Both lookup paths must return the second run's 20, exactly once.
example : indexed [run 5, run 17] 1 family 0 true = some [20] ∧
          indexed [run 5, run 17] 1 family 0 false = some [20] := by decide +kernel

private def segment : Reconstruction.Segment where
  inventory := [red, blue]
  volume := 2
  initialAmount := fun s => if s == red then 17 else 3
  reported := fun _ => none
  familyMap := fun q => if q == family then some [blue, red] else none

-- Both columns are omitted. An amount of 20 in volume 2 gives concentration 10.
example : indexed [Reconstruction.asRun segment] 0 family 7 true = some [10] := by decide +kernel

-- Blue is now reported and can change. Red still contributes its seed divided by volume.
private def mixed : Reconstruction.Segment :=
  { segment with
    reported := fun s => if s == blue then some (fun t => 3 / 2 + (t : Rat)) else none }

example : indexed [Reconstruction.asRun mixed] 0 family 7 true = some [17] ∧
          indexed [Reconstruction.asRun mixed] 0 family 7 false = some [17] := by decide +kernel

end ResultQueryRegression
namespace MassActionRegression

open MobsPy.MassAction

private def a : Expr := .var (.species "A")
private def b : Expr := .var (.species "B")
private def v : Expr := .var .compartment
private def source : List Reactant := [⟨"A", 2⟩, ⟨"B", 1⟩]

-- The factor order differs from the source, and the coefficient is split in two.
private def law : Expr := .mul (.mul b (.literal (1 / 2))) (.mul a (.mul v (.mul (.literal 3) a)))
example : check source (3 / 2) law = true := by decide +kernel
example : check source 3 law = false := by decide +kernel
example : check source (3 / 2) (.mul law v) = false := by decide +kernel

end MassActionRegression
end MobsPyTests
