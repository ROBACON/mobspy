# Proving a MobsPy function

Add a module under [MobsPySource](.), import `PythonFragment`, and use `pythonFromFile%` with a path relative to the proof file. Write the expected result independently of the implementation, then prove it for the extracted function. [CountStoichiometry](CountStoichiometry.lean) shows this for a loop that sums repeated entries. [StageTransfer](StageTransfer.lean) proves properties of a scalar return value.

[ConstructReaction](ConstructReaction.lean) links a caller to a verified Python function. The extractor resolves the callee’s import alias. The caller supplies its implementation in `Globals` and uses its theorem at the call site. The record model assumes a generated dataclass initializer and fully supplied keyword arguments.

[ArithmeticRates](ArithmeticRates.lean) verifies a recursive renderer. It represents the supported concrete node classes by their class names and read-only fields. A call through a function argument uses the supplied callable, and a method call uses the receiver’s class. The proof links each relevant call to its extracted function body and shows that a recursion bound equal to the input tree’s depth suffices.

[ParameterRegistration](ParameterRegistration.lean) uses `pythonClosureFromFile%` to extract a function with one local callback and its enclosing return expression. The interpreter supports a read-only registry and a set whose elements have stable hashing and equality. A natural number represents each distinct set element. Each recursive call receives the set left by the preceding call.

[CallableBinding](CallableBinding.lean) builds an ordered dictionary from `enumerate(names)` with distinct built-in string keys. The interpreter evaluates the body at each zero-based index and records calls to imported constructors with their positional and named arguments, including boolean literals. Functions with literal `None` defaults can be extracted for calls that supply every argument.

[StageMerge](StageMerge.lean) uses read-only column dictionaries, list indexing and slicing, list truth tests, and a dictionary comprehension over the keys of a union. The comprehension visits keys in insertion order, starting with the left dictionary. It evaluates one value per key. A finite float literal is decoded from its exact integer ratio.

[SampleVolumes](SampleVolumes.lean) uses a list comprehension over two lists with `zip(..., strict=True)`. The interpreter binds both elements for each pair and rejects inputs with unequal lengths. The comprehension body here is pure.

[AntimonyEvents](AntimonyEvents.lean) uses a string separator’s `join` method on a finite, pure generator over a list of pairs. Evaluation unpacks each pair into the generator’s two local variables and preserves iteration order.

[StageSeed](StageSeed.lean) checks a string against a set literal of strings. For built-in strings this membership test depends only on equality with a literal member.

[ConditionalStop](ConditionalStop.lean) uses an early return from an enumerated list, a finite numeric comparison, and a dictionary comprehension that slices each column. The loop evaluates the return expression only for the first matching row. If it exhausts the list, evaluation continues with the last loop bindings.

[NegativeSamples](NegativeSamples.lean) reads a column prefix from a numeric matrix and compares each element with a scalar. On a boolean vector, `any()` tests for a true element and `argmax()` returns the first true index, or zero for a nonempty all-false vector. Empty vectors have no maximum. Entries represent finite floats exactly for comparison with zero.

[SpeciesHistory](SpeciesHistory.lean) iterates over a read-only dictionary with `items()` and writes pairs to a separate mutable dictionary supplied by the caller. All references to the writable dictionary share its lookup state across calls.

[StageRestore](StageRestore.lean) reads a history dictionary by lookup and writes to a separate caller-owned dictionary. Each local integer-keyed dictionary gets a fresh address, so writes are visible through aliases. A guarded `continue` skips the remaining statements of the current iteration. The fragment also reads pairs by integer index and evaluates `str.lower()` for ASCII method names.

[BinaryExpansion](BinaryExpansion.lean) observes the fully exhausted sequence of a finite generator whose only statement delegates with `yield from`. A call `f(*xs)` supplies the elements of a built-in list as positional arguments. The proof models the sequence returned by the imported `itertools.product` on finite pools. Generator suspension, external mutation between yields and exception timing are outside this observation.

[ProductSelection](ProductSelection.lean) uses integer remainder with a positive divisor, integer indexing of built-in lists, and `get` on a caller-owned dictionary. [ProductCoordinates](ProductCoordinates.lean) allocates one shallow list copy and writes through its reference. The frame holds the copied elements, including writes through aliases. Integer indices are normalized and bounds checked. The interpretation supplies the species name and characteristic-to-axis metadata for the two read-only species methods. The proof admits any finite enumeration of the requested characteristics.

[ProductResolution](ProductResolution.lean) checks a pure guarded function that either returns a value or explicitly raises a named, imported exception with one message argument. The checked-function extractor records which terminal statement executed and its value or message. Calls in guards and messages are assumed to complete normally on the stated inputs. The finite iterator is observed to exhaustion.

Import the new proof in [MobsPySource.lean](../MobsPySource.lean). If it reads another Python file, register that file as an `input_file` in [lakefile.toml](../lakefile.toml) and include it in the `needs` of `MobsPySource`. This makes a source edit recheck the proof on the next `lake build MobsPySource`.

[RandomSeeds](RandomSeeds.lean) reads integer constants from their Python declarations and evaluates dictionary literals with distinct string keys. Entries are evaluated in source order.
