import MobsPySource.ExactArithmetic
import MobsPy.TrajectoryWindows
import PythonFragment.Comprehension
import PythonFragment.Generator
import PythonFragment.Extract
import PythonFragment.Semantics

/-! Reporting deadlines in the Python adapter, under exact arithmetic.
The cursor theorem uses any finite ordered trace from the backend. -/
namespace MobsPySource.TrajectoryWindows
open scoped MobsPySource.ExactArithmetic
open PythonFragment

private def driver := pythonGeneratorSteps% "../../mobspy/sbml/trajectory.py" "_continued_output"

private def batches (windows : List (List Rat)) : Generator.Input Rat :=
  .items (windows.map fun w => .items (w.map Generator.Input.item))

/-- The actual Python driver calls the supplied advance callback once per
deadline in order, and yields one read after each window. At the initial
yield and at every later yield it has made no calls for the next window. -/
theorem driver_calls (windows : List (List Rat)) :
    Generator.call driver [.callback "read", .callback "advance", batches windows] =
      some (.yieldCall "read" :: windows.flatMap fun w =>
        (w.map (Generator.Command.invoke "advance")) ++ [.yieldCall "read"]) := by
  let env : Generator.Env Rat := Generator.bind
    (Generator.bind (Generator.bind (fun _ => none) "read_rows" (.callback "read"))
      "advance_to" (.callback "advance")) "windows" (batches windows)
  let inner := GeneratorStmt.forEach "deadline" "window" (.invoke "advance_to" "deadline")
  let body := GeneratorStmt.sequence inner (.yieldCall "read_rows")
  let one := fun w : List Rat =>
    Generator.commands (Generator.bind env "window" (.items (w.map Generator.Input.item))) body
  have batch (w : List Rat) : one w =
      some ((w.map (Generator.Command.invoke "advance")) ++ [.yieldCall "read"]) := by
    have advances := Generator.forEach_commands
      (env := Generator.bind env "window" (.items (w.map Generator.Input.item)))
      (var := "deadline") (src := "window") (body := .invoke "advance_to" "deadline")
      (xs := w) (encode := Generator.Input.item)
      (out := fun x => [Generator.Command.invoke "advance" x]) (by rfl) (by intros; rfl)
    have singles (xs : List Rat) : xs.flatMap (fun x => [Generator.Command.invoke "advance" x]) =
        xs.map (Generator.Command.invoke "advance") := by
      induction xs <;> simp_all
    rw [singles] at advances
    change (Generator.commands _ inner >>= fun actions =>
      some (actions ++ [.yieldCall "read"])) = _
    rw [advances]; rfl
  have observed := Generator.forEach_commands (env := env) (var := "window") (src := "windows")
    (body := body) (xs := windows) (encode := fun w => .items (w.map Generator.Input.item))
    (out := fun w => w.map (Generator.Command.invoke "advance") ++ [.yieldCall "read"])
    (by rfl) (fun w _ => batch w)
  change (Generator.commands env (.forEach "window" "windows" body) >>= fun rows =>
    some (Generator.Command.yieldCall "read" :: rows)) = _
  rw [observed]; rfl

private def fn := pythonFromFile% "../../mobspy/sbml/trajectory.py" "_report_deadline"

def deadline (start width : Rat) (i n : Nat) :=
  (call (K := String) fn [.finiteFloat start, .finiteFloat width, .integer i, .integer n]
    {arithmetic := .exact}).map Prod.fst

theorem deadline_eq (start width : Rat) (i n : Nat) (positive : 0 < n) :
    deadline start width i n = some (.finiteFloat (start + width * ((i : Rat) / n))) := by
  simp [deadline, fn, call, exec, initial, eval, Frame.bind, scalar, guard,
    Nat.ne_of_gt positive, Rat.intCast_natCast]

theorem final_deadline (start width : Rat) (n : Nat) (positive : 0 < n) :
    deadline start width n n = some (.finiteFloat (start + width)) := by
  rw [deadline_eq _ _ _ _ positive]
  have hn : (n : Rat) ≠ 0 := by exact_mod_cast (Nat.ne_of_gt positive)
  have one : (n : Rat) / n = 1 := by
    simpa using (Rat.mul_div_cancel (a := 1) hn)
  simp [one]

/-- Observing any of the Python adapter's checkpoints and then advancing to
the end of its window preserves the state and the unconsumed event queue. -/
theorem report_split {E S : Type} (time : E → Rat) (applyEvent : S → E → S)
    (c : MobsPy.TrajectoryWindows.Cursor E S) (start width : Rat) (hw : 0 ≤ width)
    (i n : Nat) (positive : 0 < n) (inside : i ≤ n) :
    ∃ t, deadline start width i n = some (.finiteFloat t) ∧
      MobsPy.TrajectoryWindows.advance time applyEvent (start + width)
        (MobsPy.TrajectoryWindows.advance time applyEvent t c) =
      MobsPy.TrajectoryWindows.advance time applyEvent (start + width) c := by
  refine ⟨_, deadline_eq _ _ _ _ positive, MobsPy.TrajectoryWindows.advance_twice _ _ _ ?_⟩
  have hn : (0 : Rat) < n := by exact_mod_cast positive
  have hi := Rat.mul_le_mul_of_nonneg_right (Rat.natCast_le_natCast.mpr inside)
    (Rat.le_of_lt (Rat.inv_pos.mpr hn))
  have fraction : (i : Rat) / n ≤ 1 := by
    simpa [Rat.div_def, Rat.mul_inv_cancel _ (Rat.ne_of_gt hn)] using hi
  apply Rat.add_le_add_left.mpr
  simpa using Rat.mul_le_mul_of_nonneg_left fraction hw

end MobsPySource.TrajectoryWindows
