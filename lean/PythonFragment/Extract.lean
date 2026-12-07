import PythonFragment.Syntax

/-! Reflect the function parsed from disk into a literal syntax tree. The
extractor and source file are tracked inputs of this Lake library. -/
open Lean Elab Term

namespace PythonFragment

/-- Embed the extractor from this library. Only the Python input path is relative
to the Lean file containing the proof. -/
private def extractor : String := include_str "extract.py"

elab "pythonFromFile% " path:str name:str : term => do
  let dir := (System.FilePath.mk (← getFileName)).parent.getD "."
  let proc ← IO.Process.output {cmd := "python3", args := #["-I", "-B",
    "-c", extractor, (dir / path.getString).toString, name.getString]}
  unless proc.exitCode == 0 do throwError "Python extraction failed: {proc.stderr}"
  match Json.parse proc.stdout >>= fromJson? (α := Function) with
  | .error msg => throwError "Invalid Python syntax tree: {msg}"
  | .ok fn => return toExpr fn

end PythonFragment
