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
| [Generator](Generator.lean) | Ordered callback calls and yield points in a generator with nested loops. The proof can inspect every finite prefix of a reporting schedule. |
| [ForLoop](ForLoop.lean) | A proof rule for a loop over a finite list. Prove an invariant for the empty prefix and show that executing one iteration preserves it. |
| [Comprehension](Comprehension.lean) | Evaluation of nested comprehensions over finite lists, dictionary keys and integer ranges. Each generator binds its target locally and evaluates its filters in order. A false filter skips that iteration. The expression fragment also supports identity comparison with `None`. |
| [Extract](Extract.lean) and [extract.py](extract.py) | The Lean term `pythonFromFile%` reads a named function using CPython’s AST parser. The term `pythonDataclassFields%` reads the fields of a supported dataclass. The extractor maps supported AST nodes to the shared syntax and rejects unsupported nodes. |

The event-target proof iterates a two-element tuple in order and compares boolean values. For a finite set of string labels, `set(labels) - {key}` preserves membership at every other label and removes `key`. [Event target selection](../MobsPySource/EventTargets.lean)

[Cartesian](Cartesian.lean) models the order of fully consumed finite products. A tuple comprehension produces an immutable tuple, and a strict zip of unique string keys with an equally long iterable produces their dictionary. The sweep proof uses these operations to associate the selected indices with each stage and the reported parameter values.

The extractor checks CPython’s static module bindings before treating names such as `len` and `zip` as built-ins. It rejects ambiguous imports, including a modeled call reached through a wildcard import. This assumes ordinary Python module initialization with the standard built-ins and no dynamic rebinding through reflection or monkey-patching. The differential tests execute accepted examples in CPython and Lean and check that shadowed names are rejected. [Name-resolution tests](../tests/test_fragment_names.py)

## Proving another function

Add a module under [MobsPySource](../MobsPySource), import `PythonFragment`, and use `pythonFromFile%` with a path relative to the proof file. Write the expected result independently of the implementation, then prove it for the extracted function. [CountStoichiometry](../MobsPySource/CountStoichiometry.lean) shows this for a loop that sums repeated entries. [StageTransfer](../MobsPySource/StageTransfer.lean) proves properties of a scalar return value.

[ConstructReaction](../MobsPySource/ConstructReaction.lean) links a caller to a verified Python function. The extractor resolves the callee’s import alias. The caller supplies its implementation in `Globals` and uses its theorem at the call site. The record model assumes a generated dataclass initializer and fully supplied keyword arguments.

[ArithmeticRates](../MobsPySource/ArithmeticRates.lean) verifies a recursive renderer. It represents the supported concrete node classes by their class names and read-only fields. A call through a function argument uses the supplied callable, and a method call uses the receiver’s class. The proof links each relevant call to its extracted function body and shows that a recursion bound equal to the input tree’s depth suffices.

[ParameterRegistration](../MobsPySource/ParameterRegistration.lean) uses `pythonClosureFromFile%` to extract a function with one local callback and its enclosing return expression. The interpreter supports a read-only registry and a set whose elements have stable hashing and equality. A natural number represents each distinct set element. Each recursive call receives the set left by the preceding call.

[CallableBinding](../MobsPySource/CallableBinding.lean) builds an ordered dictionary from `enumerate(names)` with distinct built-in string keys. The interpreter evaluates the body at each zero-based index and records calls to imported constructors with their positional and named arguments, including boolean literals. Functions with literal `None` defaults can be extracted for calls that supply every argument.

[StageMerge](../MobsPySource/StageMerge.lean) uses read-only column dictionaries, list indexing and slicing, list truth tests, and a dictionary comprehension over the keys of a union. The comprehension visits keys in insertion order, starting with the left dictionary. It evaluates one value per key. A finite float literal is decoded from its exact integer ratio.

[SampleVolumes](../MobsPySource/SampleVolumes.lean) uses a list comprehension over two lists with `zip(..., strict=True)`. The interpreter binds both elements for each pair and rejects inputs with unequal lengths. The comprehension body here is pure.

[AntimonyEvents](../MobsPySource/AntimonyEvents.lean) uses a string separator’s `join` method on a finite, pure generator over a list of pairs. Evaluation unpacks each pair into the generator’s two local variables and preserves iteration order.

[StageSeed](../MobsPySource/StageSeed.lean) checks a string against a set literal of strings. For built-in strings this membership test depends only on equality with a literal member.

[ConditionalStop](../MobsPySource/ConditionalStop.lean) uses an early return from an enumerated list, a finite numeric comparison, and a dictionary comprehension that slices each column. The loop evaluates the return expression only for the first matching row. If it exhausts the list, evaluation continues with the last loop bindings.

[NegativeSamples](../MobsPySource/NegativeSamples.lean) reads a column prefix from a numeric matrix and compares each element with a scalar. On a boolean vector, `any()` tests for a true element and `argmax()` returns the first true index, or zero for a nonempty all-false vector. Empty vectors have no maximum. Entries represent finite floats exactly for comparison with zero.

[SpeciesHistory](../MobsPySource/SpeciesHistory.lean) iterates over a read-only dictionary with `items()` and writes pairs to a separate mutable dictionary supplied by the caller. All references to the writable dictionary share its lookup state across calls.

[StageRestore](../MobsPySource/StageRestore.lean) reads a history dictionary by lookup and writes to a separate caller-owned dictionary. Each local integer-keyed dictionary gets a fresh address, so writes are visible through aliases. A guarded `continue` skips the remaining statements of the current iteration. The fragment also reads pairs by integer index and evaluates `str.lower()` for ASCII method names.

[BinaryExpansion](../MobsPySource/BinaryExpansion.lean) observes the fully exhausted sequence of a finite generator whose only statement delegates with `yield from`. A call `f(*xs)` supplies the elements of a built-in list as positional arguments. The proof models the sequence returned by the imported `itertools.product` on finite pools. Generator suspension, external mutation between yields and exception timing are outside this observation.

[ProductSelection](../MobsPySource/ProductSelection.lean) uses integer remainder with a positive divisor, integer indexing of built-in lists, and `get` on a caller-owned dictionary. [ProductCoordinates](../MobsPySource/ProductCoordinates.lean) allocates one shallow list copy and writes through its reference. The frame holds the copied elements, including writes through aliases. Integer indices are normalized and bounds checked. The interpretation supplies the species name and characteristic-to-axis metadata for the two read-only species methods. The proof admits any finite enumeration of the requested characteristics.

[ProductResolution](../MobsPySource/ProductResolution.lean) checks a pure guarded function that either returns a value or explicitly raises a named, imported exception with one message argument. The checked-function extractor records which terminal statement executed and its value or message. Calls in guards and messages are assumed to complete normally on the stated inputs. The finite iterator is observed to exhaustion.

Import the new proof in [MobsPySource.lean](../MobsPySource.lean). If it reads another Python file, register that file as an `input_file` in [lakefile.toml](../lakefile.toml) and include it in the `needs` of `MobsPySource`. This makes a source edit recheck the proof on the next `lake build MobsPySource`.

## Extending the language

Add each new construct to the syntax, its AST translation to the extractor, and its evaluation rule to the semantics. Extend the runtime when the construct needs a new value or state. Keep lemmas about general language constructs here and properties of individual MobsPy functions alongside their source proofs.

The proof assumes that extraction and the evaluation rules agree with Python on the stated input domain. The model assumes built-in argument types, unmodified built-ins and module bindings, and sufficient resources. Integers are exact. A finite float is represented by its exact rational value for the one-argument calls to `round` and `int`. Unit-scaling proofs opt into exact rational multiplication, division by nonzero scalars, and integer powers of positive scalars. This abstracts floating-point rounding, underflow and overflow. Formal unit products retain the exponents of each native unit generator. The printed form of a scalar is supplied by the caller. Nonfinite values, mutation of an imported dictionary and dynamic class hierarchies require further semantics.

[RandomSeeds](../MobsPySource/RandomSeeds.lean) reads integer constants from their Python declarations and evaluates dictionary literals with distinct string keys. Entries are evaluated in source order.
