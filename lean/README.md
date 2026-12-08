# Verification in MobsPy

## Overview

The aim is to check that a MobsPy rule means the same thing after compilation and that the runner preserves particle counts as a simulation progresses. Some proofs execute selected Python functions in Lean. Others compare an exported reaction or event with an independent specification and prove what follows when the checker accepts. Lake tracks the Python sources and rebuilds affected proofs when they change. [Python fragment and assumptions](https://github.com/BioDisCo/language-semantics/tree/python-lean-v0.2.0/python-lean) · [Writing a MobsPy source proof](MobsPySource/README.md) · [Index of source proofs](MobsPySource.lean)

Unit and rate proofs generally select `arithmetic := .exact` and assume positive volumes. This profile computes on rational inputs without floating-point rounding. Given Pint’s scale for one native unit, Lean checks that the shared SBML and Antimony definition preserves physical size for integer powers and reciprocal units. It also checks the Antimony clock declaration and selected delay parameters. Rounding claims state their error bounds. Regression tests exercise Pint and the file formats and solvers at these boundaries. [Export unit proofs](MobsPySource/ExportUnits.lean)

## What Lean checks

### Species and reactions

Family expansion produces the expected concrete channels. Matched products inherit the selected reactant’s unchanged characteristics. Repeated reactants retain their full multiplicity. For an accepted reaction, Lean checks both which particle states enable it and how one firing changes every count. [Family expansion](MobsPySource/FamilyNetwork.lean) · [Product inheritance](MobsPySource/ProductCoordinates.lean) · [Reaction construction](MobsPySource/ConstructReaction.lean)

### Rates, units and stochastic trajectories

Mass-action rates use the correct volume factors for count and concentration inputs. A shortage of any reactant gives zero stochastic mass-action propensity. For custom arithmetic laws, Lean checks parameter and species references, grouping and conversion to extent per time. A custom law consuming one copy of a species can still give a positive propensity at zero. [Mass action](MobsPySource/MassActionRates.lean) · [Custom rate units](MobsPySource/StochasticRateUnits.lean) · [Reactant availability](MobsPySource/ReactantAvailability.lean)

For accepted event-free, fixed-volume networks with defined, feasible rates, Lean checks the initial particle state and the jump and holding-time rate factors along every finite particle path. COPASI’s sampling algorithm is outside this theorem. [Transition rates](MobsPySource/TransitionRates.lean) · [Particle paths](MobsPySource/ParticlePaths.lean)

### Initial values, sweeps and seeds

For explicit quantities, Lean checks the Python conversion from an amount or a density to the solver’s native amount. For every positive compartment size and unit scale, converting that amount back to particles gives the original particle count, or the input density times the physical compartment size. This assumes Pint supplies correct dimensions and conversion factors. Input and output use the same Python function to choose the native unit. [Population units](MobsPySource/PopulationUnits.lean)

Specific initial assignments take precedence over wildcards. Swept initial amounts agree with the corresponding literals. Each run uses the selected parameter indices in every stage and reports the matching values. Explicit and inherited random seeds go to the intended stage and repetition. [Initial amounts](MobsPySource/InitialSweeps.lean) · [Sweep planner](MobsPySource/ExecutionPlan.lean) · [Seeds](MobsPySource/RandomSeeds.lean)

### Events and export

Lean checks guard truth, delay units, assignment targets and the effect of absolute and incremental assignments. Compatibility reactions for event-only species have zero rate. Reading the emitted Antimony declarations back recovers the reaction sides and the event fields covered by the renderer. [Guards](MobsPySource/Conditions.lean) · [Assignments](MobsPySource/EventTargets.lean) · [Compatibility reactions](MobsPySource/EventPlaceholders.lean) · [Antimony reactions](MobsPySource/AntimonyReactions.lean) · [Antimony events](MobsPySource/AntimonyEvents.lean)

### Stages and results

The conditional-stop helper retains the first positive flag’s row. Stage joins preserve row alignment and use each sample’s own volume. A species last observed at $n/V$ particles per unit volume in a discrete item-based stage returns with $n$ particles after any number of absent stages. Lean also checks reconstruction of omitted constant species and sums over family members in a selected run. [Stopping](MobsPySource/ConditionalStop.lean) · [Reporting windows](MobsPySource/TrajectoryWindows.lean) · [Sample volumes](MobsPySource/SampleVolumes.lean) · [Returning species](MobsPySource/StageRestore.lean) · [Family queries](MobsPy/ResultQuery.lean)

## Known backend issues

With `python-copasi` 4.49.312, two simultaneous events can leave one assignment pending and stall both the direct method and LSODA. COPASI Build 313 fixed the reproduced case. **TODO.** Raise MobsPy’s minimum `python-copasi` version and refresh `uv.lock` once an official wheel includes the fix. [Upstream fix](https://github.com/copasi/COPASI/commit/f2bc9238c65d6f5b6170de8cedbba4f9ed5a602a) · [Backend regression](../tests/test_copasi_simultaneous_events.py)

libAntimony 3.3.0 preserves the exported length and area units, but sets the compartment’s SBML `spatialDimensions` attribute to 3 on readback. Direct SBML export retains the model’s spatial dimension. [libAntimony serializer](https://github.com/sys-bio/antimony/blob/v3.3.0/src/module-sbml.cpp#L2476-L2522)

## Running the checks

From `lean/`, run `lake build && lake test`. With MobsPy’s test dependencies installed, run `python -m pytest tests/` from the same directory for the Python comparisons and mutation tests. The latter deliberately alter a temporary copy of the source and check that the corresponding proof fails.
