# Python fragment semantics

This library describes how a small subset of Python executes. A function accepts positional arguments, optionally allocates one local dictionary with string keys and integer values, and returns a value. Local variables can refer to the same dictionary. Lookups distinguish a missing key from a key with value zero. Imported pure functions can return fresh dictionaries. Their keys iterate in insertion order. A caller can allocate a plain data record and append to its fresh list fields.

| Module | What it defines |
| --- | --- |
| [Syntax](Syntax.lean) | The expressions, statements and function bodies that a proof can inspect. |
| [Runtime](Runtime.lean) | Python values, local variables, and dictionary contents. |
| [Dictionary](Dictionary.lean) and [DictionaryLoop](DictionaryLoop.lean) | Insertion order and the rule for copying dictionary entries to a record field. |
| [Numeric](Numeric.lean) | Nearest-even rounding and truncation toward zero on the exact value of a finite float. |
| [Semantics](Semantics.lean) | How expressions evaluate, statements update a frame, and a function returns its result. |
| [SharedSet](SharedSet.lean) | Evaluation of ordered calls with a single shared set of object identities. A local function captures its enclosing bindings, and `set.add` updates the caller’s set. |
| [ForLoop](ForLoop.lean) | A proof rule for a loop over a finite list. Prove an invariant for the empty prefix and show that executing one iteration preserves it. |
| [Comprehension](Comprehension.lean) | Evaluation of nested comprehensions over finite lists, dictionary keys and integer ranges. Each generator binds its target locally. |
| [Extract](Extract.lean) and [extract.py](extract.py) | The Lean term `pythonFromFile%` reads a named function using CPython’s AST parser. The term `pythonDataclassFields%` reads the fields of a supported dataclass. The extractor maps supported AST nodes to the shared syntax and rejects unsupported nodes. |

## Proving another function

Add a module under [MobsPySource](../MobsPySource), import `PythonFragment`, and use `pythonFromFile%` with a path relative to the proof file. Write the expected result independently of the implementation, then prove it for the extracted function. [CountStoichiometry](../MobsPySource/CountStoichiometry.lean) shows this for a loop that sums repeated entries. [StageTransfer](../MobsPySource/StageTransfer.lean) proves properties of a scalar return value.

[ConstructReaction](../MobsPySource/ConstructReaction.lean) links a caller to a verified Python function. The extractor resolves the callee’s import alias. The caller supplies its implementation in `Globals` and uses its theorem at the call site. The record model assumes a generated dataclass initializer and fully supplied keyword arguments.

[ArithmeticRates](../MobsPySource/ArithmeticRates.lean) verifies a recursive renderer. It represents the supported concrete node classes by their class names and read-only fields. A call through a function argument uses the supplied callable, and a method call uses the receiver’s class. The proof links each relevant call to its extracted function body and shows that a recursion bound equal to the input tree’s depth suffices.

[ParameterRegistration](../MobsPySource/ParameterRegistration.lean) uses `pythonClosureFromFile%` to extract a function with one local callback and its enclosing return expression. The interpreter supports a read-only registry and a set whose elements have stable hashing and equality. A natural number represents each distinct set element. Each recursive call receives the set left by the preceding call.

[StageMerge](../MobsPySource/StageMerge.lean) uses read-only column dictionaries, list indexing and slicing, list truth tests, and a dictionary comprehension over the keys of a union. The comprehension visits keys in insertion order, starting with the left dictionary. It evaluates one value per key. A finite float literal is decoded from its exact integer ratio.

[SampleVolumes](../MobsPySource/SampleVolumes.lean) uses a list comprehension over two lists with `zip(..., strict=True)`. The interpreter binds both elements for each pair and rejects inputs with unequal lengths. The comprehension body here is pure.

[StageSeed](../MobsPySource/StageSeed.lean) checks a string against a set literal of strings. For built-in strings this membership test depends only on equality with a literal member.

[ConditionalStop](../MobsPySource/ConditionalStop.lean) uses an early return from an enumerated list, a finite numeric comparison, and a dictionary comprehension that slices each column. The loop evaluates the return expression only for the first matching row. If it exhausts the list, evaluation continues with the last loop bindings.

Import the new proof in [MobsPySource.lean](../MobsPySource.lean). If it reads another Python file, register that file as an `input_file` in [lakefile.toml](../lakefile.toml) and include it in the `needs` of `MobsPySource`. This makes a source edit recheck the proof on the next `lake build MobsPySource`.

## Extending the language

Add each new construct to the syntax, its AST translation to the extractor, and its evaluation rule to the semantics. Extend the runtime when the construct needs a new value or state. Keep lemmas about general language constructs here and properties of individual MobsPy functions alongside their source proofs.

The proof assumes that extraction and the evaluation rules agree with Python on the stated input domain. The model assumes built-in argument types, unmodified built-ins and module bindings, and sufficient resources. Integers are exact. A finite float is represented by its exact rational value for the one-argument calls to `round` and `int`. Unit-scaling proofs opt into exact rational multiplication and integer powers of positive scalars. This abstracts floating-point rounding, underflow and overflow. Formal unit products retain the exponents of each native unit generator. The printed form of a scalar is supplied by the caller. Nonfinite values, mutation of an imported dictionary and dynamic class hierarchies require further semantics.
