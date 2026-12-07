"""The ensemble seed must reach every stage of a composed stochastic run."""

import pytest
from joblib import parallel_config

from mobspy import BaseSpecies, Simulation, Zero
from mobspy.exceptions import ParameterError
from mobspy.sbml.trajectory import _options


def birth_stage():
    a = BaseSpecies(["A"])
    Zero >> a @ 15
    a(0)
    stage = Simulation(a)
    stage.duration = 1
    stage.step_size = 0.1
    stage.simulation_method = "directmethod"
    return stage


def run(chain, *, jobs=1, **options):
    chain.run(jobs=jobs, save_data=False, plot_data=False, level=0, **options)
    return chain.results.to_dict()["data"]


def test_composition_seeds_every_stage_and_repeats_identically():
    stage = birth_stage()
    chain = stage + stage
    roots = [21, 22, 23, 24, 25, 26]
    first = run(chain, seeds=roots, repetitions=len(roots))
    options = [
        [_options(None, settings, 1, i)["seed"] for i in range(len(roots))]
        for settings in chain._plan.settings
    ]
    assert options[0] == roots
    assert options[1] == [506952122 + root for root in roots]
    assert all(len(row["Time"]) > 2 and row["Time"][-1] == 2 for row in first)
    assert first == run(chain, jobs=2)
    assert stage._runtime_parameters["seeds"] is None
    assert run(chain, seeds=list(reversed(roots))) == first[::-1]


@pytest.mark.slow
def test_seeded_chain_matches_in_separate_processes():
    stage = birth_stage()
    chain = stage + stage
    serial = run(chain, seeds=[17, 18, 19, 20], repetitions=4)
    with parallel_config(backend="loky"):
        assert run(chain, jobs=2) == serial


def test_stage_overrides_win_including_first_and_can_be_reused():
    stage = birth_stage()
    # Create separate simulation configurations for the same compiled reaction.
    middle, last = Simulation(stage.model), Simulation(stage.model)
    stage.seeds, last.seeds = [67, 68], [89, 90]
    chain = stage + middle + last
    chain.seeds = [17, 18]
    run(chain, repetitions=2, duration=[1, 1, 1], simulation_method="stochastic")
    assert [s.seeds for s in chain._plan.settings] == [
        (67, 68),
        (506952139, 506952140),
        (89, 90),
    ]
    assert middle._runtime_parameters["seeds"] is None
    chain.seeds = None
    run(chain)
    assert [s.seeds for s in chain._plan.settings] == [(67, 68), None, (89, 90)]


def test_nested_seed_scopes_keep_their_stage_indices():
    stage = birth_stage()
    pair = stage + stage
    pair.seeds = [21]
    chain = stage + pair + stage
    run(chain, seeds=[17])
    assert [s.seeds for s in chain._plan.settings] == [
        (17,),
        (21,),
        (506952143,),
        (1520856383,),
    ]
    assert stage._runtime_parameters["seeds"] is None


def test_later_override_must_cover_all_repetitions():
    first = birth_stage()
    last = Simulation(first.model)
    first.repetitions = 2
    last.seeds = [5]
    with pytest.raises(ParameterError, match="number of repetitions"):
        run(first + last)


@pytest.mark.parametrize("seeds", [[0], [-1], [2147483648], [1.5], [True], [7, 8]])
def test_invalid_ensemble_seeds_raise_before_running(seeds):
    stage = birth_stage()
    with pytest.raises(ParameterError, match=r"[Ss]eeds"):
        run(stage + stage, seeds=seeds)
