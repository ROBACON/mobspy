import Init.Data.Nat.Coprime
import PythonFragment.Extract
import PythonFragment.Comprehension

/-! Composition-wide random seeds and their assignment to COPASI repetitions. -/
namespace MobsPySource.RandomSeeds
open PythonFragment

private def constants : Globals String where
  constants
    | "MAX_NATIVE_SEED" => some (.integer (pythonIntFromFile% "../../mobspy/params/seeds.py" "MAX_NATIVE_SEED"))
    | "_STAGE_STRIDE" => some (.integer (pythonIntFromFile% "../../mobspy/params/seeds.py" "_STAGE_STRIDE"))
    | _ => none

private def stageFn := pythonFromFile% "../../mobspy/params/seeds.py" "stage_seeds"
private def repetitionFn := pythonFromFile% "../../mobspy/params/seeds.py" "solver_seed_options"

abbrev V := Value String
private def values (xs : List Int) : V := .list (xs.map Value.integer)
private def optional (xs : Option (List Int)) : V := xs.elim .noneValue values

/-- COPASI reserves zero for a system seed. BasiCO accepts signed 32-bit integers. -/
def derive (root : Int) (stage : Nat) : Int :=
  1 + (root - 1 + (stage : Int) * 2654435769) % 2147483647

/-- An explicit stage seed list takes precedence over the composition seed list. -/
def schedule (roots overrides : Option (List Int)) (stage : Nat) : Option (List Int) :=
  overrides.orElse fun _ => roots.map (List.map (derive · stage))

def planned (roots overrides : Option (List Int)) (stage : Nat) :=
  (call stageFn [optional roots, optional overrides, .integer stage] constants).map Prod.fst

theorem plan_correct (roots overrides : Option (List Int)) (stage : Nat) :
    planned roots overrides stage = some (optional (schedule roots overrides stage)) := by
  cases roots with
  | none => cases overrides <;> rfl
  | some xs =>
    cases overrides with
    | some ys => rfl
    | none =>
      let frame := initial stageFn [values xs, .noneValue, .integer stage] constants
      let body := match stageFn.result with
        | .ite _ _ (.ite _ (.flatFor _ _ (.singleton e)) _) => e
        | _ => .noneLit
      have h := eval_map_comprehension (f := frame) (it := .var "roots") (name := "seed")
        (body := body) (xs := xs) (encode := Value.integer)
        (out := fun x => Value.integer (derive x stage)) (by rfl) (by intro x _; rfl)
      change ((eval frame (.flatFor "seed" (.var "roots") (.singleton body)) >>=
        fun v => some (v, frame)).map Prod.fst) = _
      rw [h]
      simp [schedule, optional, values, Function.comp_def]


/-- Both options are necessary for the native solver to honor an explicit seed. -/
def nativeOptions (seed : Int) : V :=
  .table [("use_seed", .boolean true), ("seed", .integer seed)]

def selected (seeds : V) (i : Nat) :=
  (call repetitionFn [seeds, .integer i] {fromText := some}).map Prod.fst

theorem select_correct (xs : List Int) (i : Fin xs.length) :
    selected (values xs) i = some (nativeOptions xs[i]) := by
  simp [selected, repetitionFn, call, initial, exec, eval, Frame.bind, values, i.isLt, guard, nativeOptions]

theorem unseeded (i : Nat) : selected .noneValue i = some (.table []) := by rfl

/-- Actual Python selection after Python has planned this stage. -/
def solverOptions (roots overrides : Option (List Int)) (stage i : Nat) :=
  planned roots overrides stage >>= fun xs => selected xs i

theorem inherited (xs : List Int) (stage : Nat) (i : Fin xs.length) :
    solverOptions (some xs) none stage i = some (nativeOptions (derive xs[i] stage)) := by
  simp only [solverOptions, plan_correct, schedule, optional, Option.orElse, Option.map, Option.elim,
    Option.bind_eq_bind, Option.bind_some]
  simpa using select_correct (xs.map (derive · stage)) ⟨i, by simp⟩

theorem overridden (roots : Option (List Int)) (xs : List Int) (stage : Nat) (i : Fin xs.length) :
    solverOptions roots (some xs) stage i = some (nativeOptions xs[i]) := by
  simpa [solverOptions, plan_correct, schedule, optional] using select_correct xs i

theorem automatic (stage i : Nat) : solverOptions none none stage i = some (.table []) := by
  rw [solverOptions, plan_correct]
  exact unseeded i

/-- Workers may visit any subset of repetition indices in any order. Each
result still receives the seed of the serial run with that repetition index. -/
theorem scheduled (xs : List Int) (stage : Nat) (order : List (Fin xs.length)) :
    order.mapM (fun (i : Fin xs.length) => solverOptions (some xs) none stage i) =
      some (order.map fun i => nativeOptions (derive xs[i] stage)) :=
  mapM_values fun i _ => inherited xs stage i

theorem positive_native_seed (root : Int) (stage : Nat) :
    1 ≤ derive root stage ∧ derive root stage ≤ 2147483647 := by
  unfold derive
  omega

theorem first_stage (root : Int) (lo : 1 ≤ root) (hi : root ≤ 2147483647) :
    derive root 0 = root := by
  simp [derive, Int.emod_eq_of_lt (show 0 ≤ root - 1 by omega) (show root - 1 < 2147483647 by omega)]
  omega

/-- At a fixed stage, distinct valid roots give distinct native seeds. -/
theorem same_stage_injective (stage : Nat) {a b : Int}
    (lowerA : 1 ≤ a) (upperA : a ≤ 2147483647) (lowerB : 1 ≤ b) (upperB : b ≤ 2147483647)
    (h : derive a stage = derive b stage) : a = b := by
  unfold derive at h
  have eq := Int.emod_eq_emod_iff_emod_sub_eq_zero.mp (Int.add_left_cancel h)
  rw [Int.add_sub_add_right] at eq
  omega

private theorem cancelStride (d : Int) (divides : (2147483647 : Int) ∣ d * 2654435769) :
    (2147483647 : Int) ∣ d := by
  have coprime : Nat.Coprime 2147483647 2654435769 := by decide
  rw [← Int.natAbs_dvd_natAbs, Int.natAbs_mul] at divides
  exact Int.natAbs_dvd_natAbs.mp (coprime.dvd_of_dvd_mul_right divides)

/-- The stride is invertible modulo the number of positive native seeds.
For one root the first 2147483647 stage indices get pairwise distinct seeds. -/
theorem same_root_injective (root : Int) {a b : Nat} (ha : a < 2147483647)
    (hb : b < 2147483647) (h : derive root a = derive root b) : a = b := by
  unfold derive at h
  have eq := Int.add_left_cancel h
  have div := Int.dvd_of_emod_eq_zero (Int.emod_eq_emod_iff_emod_sub_eq_zero.mp eq)
  have both : (2147483647 : Int) ∣ ((a : Int) - b) * 2654435769 := by
    rwa [Int.sub_mul, ← Int.add_sub_add_left (root - 1)]
  have hd := Int.emod_eq_zero_of_dvd (cancelStride _ both)
  clear h eq div both
  omega

end MobsPySource.RandomSeeds
