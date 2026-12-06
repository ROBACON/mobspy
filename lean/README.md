# Verification in MobsPy

The aim is to check that compiling a MobsPy model preserves the meaning of its rules. For each feature we verify, we describe that meaning in Lean independently of the Python compiler. A checker compares the compiler’s output with the specification. Lean proves what follows whenever the checker accepts, and regression tests run the checker on real MobsPy output.

## Current state

**Unary rule expansion.** When a rule changes `red` to `blue`, each red species should turn into the blue species with exactly the same values on every other axis. Counting reactions alone misses an expansion that sends a small red species to a large blue one.

For one family of species, one unary rule, and a positive integer rate, Lean proves that an accepted compiler output contains each possible species exactly once and each permitted reaction exactly once. Every other species and reaction has count zero. The number of axes and the number of labels per axis are arbitrary. The theorem assumes the Python test passes the source rule and the compiled species and reaction tables faithfully to the checker.

**Species identifiers.** Lean proves that decoding an encoded species name recovers its family and every characteristic in order. Consequently, distinct species have distinct SBML identifiers. The original compiler gave `Thing.a.dot_b` and `Thing.a_dot.b` the same identifier. The compiler now preserves both names. [Encoding proof](MobsPy/Identifier.lean) · [Regression examples](MobsPyTests.lean)

**Deterministic mass-action rates.** For any finite list of reactants, let $n_s$ be the amount of species $s$, $m_s$ its stoichiometry, $V>0$ the compartment volume, and $k$ the concentration-based rate constant in model units. Lean proves that an accepted kinetic law gives the reaction rate $V k \prod_s (n_s/V)^{m_s}$ in exact rational arithmetic. For $2A+B$, Lean also proves that doubling the volume at fixed amounts divides the rate by four.

A zero-order source can specify either an amount per time or a concentration per time. Lean proves that an amount rate $q$ gives extent rate $q$ at every positive volume, and a concentration rate $r$ gives extent rate $Vr$. The proof covers both the source-law construction and every expression accepted by the checker. A bare numeric source uses the concentration-based convention.

The Python test reads the kinetic law from exported SBML. For unit-bearing sources it determines the rate dimension and reference coefficient directly from the original Pint quantity. The checker rejects an extra or missing volume factor even when the numeric coefficients agree. A simulation regression checks that after one second in 3 L, 1 mol/s produces 1 mol and 1 mol/(L·s) produces 3 mol. [Rate proof](MobsPy/MassAction.lean) · [SBML regression tests](tests/test_mass_action.py)

**Units of mass-action coefficients.** For total reactant multiplicity $m$, Lean proves that a concentration-based coefficient gives amount per time exactly when its units are $(V/A)^{m-1}/T$. Changing the amount, volume and time units by arbitrary positive rational factors preserves the physical extent rate of every accepted law. A direct amount-per-time source obeys the same change of units. For a coefficient specified per unit time on particle numbers, Lean proves that the deterministic rate at fixed amounts is independent of volume and gives the particle rate divided by the number of particles per native amount unit.

For any rate function $f$ in particles per volume per time, the equivalent particle rate is $V f(N/V)$, with division componentwise. Lean proves that converting a rate to the other representation and back returns the original function at every positive fixed volume. For mass action it also proves that the accepted expressions agree for every state when the count coefficient is $k V^{1-m}$. For a binary reaction this is $k/V$.

The regression compiles reactions of orders zero through three, including $2A+B$, and checks the exported MathML against coefficients computed in Lean. Other tests reject a unary coefficient in mol/s and compare simulations in different units. The theorems use exact rationals. Pint parsing, floating-point conversion, and the stochastic backend’s propensity calculation are tested separately or remain outside these guarantees. [Change of coordinates](MobsPy/RateCoordinates.lean) · [Mass-action unit proofs](MobsPy/RateUnits.lean) · [SBML checks](tests/test_mass_action.py) · [Simulation regressions](../tests/test_mass_action_units.py)

**Stochastic mass action at small counts.** For a reaction consuming $m_s$ particles of each species $s$ from a state with $N_s$ particles, Lean proves that the corrected propensity of an accepted product law is $c\prod_s \binom{N_s}{m_s}$. Here $c=k_{\rm count}\prod_s m_s!$ is the rate per unordered combination. For a concentration coefficient $k$, $k_{\rm count}=k(PV)^{1-\sum_s m_s}$, where $P$ is the number of particles per native amount unit and $V$ is the compartment volume in native units. Both encodings give the same propensity at every integer state. A shortage of any reactant gives zero. The proof models COPASI’s correction from sampling with replacement to sampling without replacement. A Python test reads the actual initial propensity under both stochastic methods and compares it with Lean predictions, including $3A$ and $2A+2B$. [Proof](MobsPy/StochasticMassAction.lean) · [Backend comparison](tests/test_stochastic_propensity.py) · [COPASI’s stochastic interpretation](https://copasi.org/Support/User_Manual/The_Model_in_COPASI/Stochastic_Interpretation_of_the_Model/)

**Stochastic initial amounts.** Four particles supplied as $4/N_{\mathrm A}$ mol must enter the solver as four particles. The old compiler truncated the fractional number of moles to zero, as did a stochastic stage handoff. Lean proves that initial serialization and molar stage transfer preserve every integer count in exact arithmetic, and that whole-unit truncation erases every positive count smaller than one native unit. Runtime regressions check the particle numbers and propensities for item, mole and millimolar inputs, and follow four particles across a volume change. MobsPy configures COPASI with the same Avogadro constant it uses for unit conversion. [Proof](MobsPy/ParticleUnits.lean) · [Regression tests](../tests/test_stochastic_mass_action.py)

**Michaelis–Menten kinetics.** For a substrate amount $n$ in a fixed volume $V>0$, the substrate value $x$ is $n/V$ when $K_m$ is a concentration, and $n$ when $K_m$ is an amount. For every $K_m>0$ and $n\ge0$, Lean proves that an accepted SBML expression has a nonzero denominator and gives $v_{\max} x/(K_m+x)$ in the declared rate units. A maximum specified per unit volume adds one factor of $V$ to the extent rate. Consequently, when both inputs are concentration-based, tripling the volume at fixed concentration triples the extent rate.

The checker reads the emitted MathML for all four unit combinations. A separate regression measures the initial deterministic particle flux and the initial propensity under COPASI’s stochastic and direct methods. The stochastic test covers a single-substrate reaction consuming one item per firing. The Lean theorem concerns the kinetic law in exact arithmetic. [Proof](MobsPy/MichaelisMenten.lean) · [SBML checks](tests/test_michaelis_menten.py) · [Simulation regressions](../tests/test_units_with_rates.py)

**Concentration output units.** A model with 602,214,076 particles in 1 mL must report the same concentration as one with that many particles in 0.001 L. Both concentrations are $10^{-12}$ mol/L. In exact rational arithmetic, Lean proves that converting a native concentration equals converting the amount and volume separately and then dividing. For every positive physical volume and every positive pair of amount and volume unit scales, the reported value depends only on the physical sample and the requested units.

A Python test compares the output converter against exact values from Lean for all 81 pairs of native and requested units formed from counts, moles, and micromoles with litres, millilitres, and microlitres. Public simulation tests exercise both particle-to-molar and molar-to-particle reporting. [Proof](MobsPy/ConcentrationUnits.lean) · [Python–Lean check](tests/test_concentration_units.py) · [Simulation regressions](../tests/test_units_handling.py)

**Discrete counts between stages.** If reconstructing a shared species’ count from its concentration gives an error strictly below half a copy, rounding recovers the original integer exactly. Lean tracks the error through multiplication by the source volume and conversion to target count units. For unchanged count units, counts up to `2^50` survive if the reported concentration and the subsequent multiplication each have relative error at most `2^-53`. Establishing that the backend meets these bounds in every run remains open. [Stage-transfer proof](MobsPy/StageTransfer.lean)

For the regression with 15 copies in volume 11, Lean checks both error bounds using the exact binary64 values and shows that rounding gives 15 while truncation gives 14. The Python regression checks the count through two composed simulations. [Lean example](MobsPyTests.lean) · [Python regression](../tests/test_model_state.py)

**Indexed result queries.** Asking for family `A` in run 1 should return one trajectory. If that run has 17 red and 3 blue copies at a sample, the answer is 20. Lean proves that every successful indexed lookup for a known family and a matching set of labels agrees with the sum over its matching concrete species at each valid sample. The proof assumes unique concrete keys and that any stored column used for an exact lookup agrees with those species. Equivalent name and object queries agree, and changing another run cannot affect the answer. Sums in the theorem use exact arithmetic. A live test compares Python results at every sample of two integer-valued runs with the Lean reference sum. [Result-query proof](MobsPy/ResultQuery.lean) · [Python–Lean check](tests/test_query_samples.py)

**Reconstructing omitted columns.** A simulation stage, or one chunk of a conditional stage, can inherit amounts from the preceding segment. If the backend omits a constant species, the runner fills its column with the amount actually submitted to that segment divided by its compartment volume. Lean proves that every reconstructed concentration equals the true concentration at every sample, provided the volume is positive, reported values are accurate, and each omitted species starts at the submitted amount and stays constant.

For any family or label query with a match, Lean then proves that both lookup paths give the sum of the true concentrations. This requires the compiler’s mapping to list the matching concrete species with the same multiplicities as the inventory. With distinct inventory keys, each matching species contributes exactly once. The result holds for arbitrary rational values and any finite inventory. Python regression tests exercise the backend and the stage handoff. Floating-point error in the reported concentrations and sums is outside this proof. [Reconstruction proof](MobsPy/Reconstruction.lean) · [Python regressions](../tests/test_model_state.py)

## Reading the expansion proof

- [UnaryRule.lean](MobsPy/UnaryRule.lean) defines which species belong to a family and which transitions a rule allows. Its proofs use the shared [Cartesian product library](MobsPy/Cartesian.lean).
- [Check.lean](MobsPy/Check.lean) decodes the compiled rows and proves the two counting theorems, `accepted_species_counts` and `accepted_reaction_counts`. The decoder recognizes unit stoichiometries and MobsPy’s emitted unary rate formula.

## Running the checks

From this directory, run `lake build && lake test`. The proof library uses only the pinned Lean toolchain. With the MobsPy test environment active, run `python -m pytest tests/test_compiler.py` here to check live Python compilations that change the first, middle, and last axis, and the original collision model.

To check exported kinetic laws, run `python -m pytest tests/test_mass_action.py tests/test_michaelis_menten.py` here.

To run the stage-transfer regression from this directory, use `python -m pytest ../tests/test_model_state.py -k stage_transfer_recovers`.

To run the omitted-column regressions here, use `python -m pytest ../tests/test_model_state.py -k omitted_columns`.

To check indexed result queries against live simulation output, run `python -m pytest tests/test_query_samples.py` here.

To check reported concentration units against exact Lean values, run `python -m pytest tests/test_concentration_units.py` here.

From the repository root, run `python -m pytest tests/test_stochastic_mass_action.py lean/tests/test_stochastic_propensity.py` to check stochastic initial amounts and propensities.
