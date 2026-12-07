# Python fragment semantics

This library describes how a small subset of Python executes. A function accepts positional arguments, optionally allocates one local dictionary with string keys and integer values, and returns a value. Local variables can refer to the same dictionary. Lookups distinguish a missing key from a key with value zero.

| Module | What it defines |
| --- | --- |
| [Syntax](Syntax.lean) | The expressions, statements and function bodies that a proof can inspect. |
| [Runtime](Runtime.lean) | Python values, local variables, and dictionary contents. |
| [Numeric](Numeric.lean) | Nearest-even rounding and truncation toward zero on the exact value of a finite float. |
| [Semantics](Semantics.lean) | How expressions evaluate, statements update a frame, and a function returns its result. |
| [ForLoop](ForLoop.lean) | A proof rule for a loop over a finite list. Prove an invariant for the empty prefix and show that executing one iteration preserves it. |
| [Extract](Extract.lean) and [extract.py](extract.py) | The Lean term `pythonFromFile%` reads a named function using CPython’s AST parser. The extractor maps supported AST nodes to the shared syntax and rejects unsupported nodes. |

## Proving another function

Add a module under [MobsPySource](../MobsPySource), import `PythonFragment`, and use `pythonFromFile%` with a path relative to the proof file. Write the expected result independently of the implementation, then prove it for the extracted function. [CountStoichiometry](../MobsPySource/CountStoichiometry.lean) shows this for a loop that sums repeated entries. [StageTransfer](../MobsPySource/StageTransfer.lean) proves properties of a scalar return value.

Import the new proof in [MobsPySource.lean](../MobsPySource.lean). If it reads another Python file, register that file as an `input_file` in [lakefile.toml](../lakefile.toml) and include it in the `needs` of `MobsPySource`. This makes a source edit recheck the proof on the next `lake build MobsPySource`.

## Extending the language

Add each new construct to the syntax, its AST translation to the extractor, and its evaluation rule to the semantics. Extend the runtime when the construct needs a new value or state. Keep lemmas about general language constructs here and properties of individual MobsPy functions alongside their source proofs.

The proof assumes that extraction and the evaluation rules agree with Python on the stated input domain. The model assumes built-in argument types, unmodified built-ins, and sufficient resources. Integers are exact. A finite float is represented by its exact rational value for the one-argument calls to `round` and `int`. Floating-point arithmetic, nonfinite floats, dictionary iteration order, and user-defined methods require further semantics.
