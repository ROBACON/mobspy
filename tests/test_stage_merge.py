"""Sample provenance at the boundary between two backend time series."""

import pandas as pd
import pytest

from mobspy import BaseSpecies, Simulation, Zero, u
from mobspy.constants import END_FLAG_SPECIES_NAME
from mobspy.exceptions import SimulationError
from mobspy.results.process_data import convert_data_to_desired_unit
from mobspy.sbml import runner
from mobspy.sbml.runner import __add_simulations_data as merge
from mobspy.types import SampledTimeSeries


@pytest.mark.parametrize(
    ("previous", "stage", "expected"),
    [
        (
            {"Time": [0], "A": [7], "B": [4]},
            {"Time": [0, 1], "A": [70, 9], "C": [30, 3]},
            {"Time": [0, 1], "A": [7, 9], "B": [4, 4], "C": [0, 3]},
        ),
        (
            {"Time": [0, 2], "A": [1, 2]},
            {"Time": [0.5, 1.5], "B": [3, 4]},
            {"Time": [0, 2, 2.5, 3.5], "A": [1, 2, 2, 2], "B": [0, 0, 3, 4]},
        ),
        (
            {"Time": [], "A": []},
            {"Time": [0, 1], "B": [3, 4]},
            {"Time": [0, 1], "A": [0, 0], "B": [3, 4]},
        ),
        (
            {"Time": [0, 2], "A": [1, 2]},
            {"Time": [0], "A": [99], "B": [20]},
            {"Time": [0, 2], "A": [1, 2], "B": [0, 0]},
        ),
        (
            {"Time": [0], "A": [7]},
            {"Time": [], "B": []},
            {"Time": [0], "A": [7], "B": [0]},
        ),
        ({}, {"Time": [0], "A": [7]}, {"Time": [0], "A": [7]}),
    ],
)
def test_stage_rows(previous, stage, expected):
    assert merge(previous, stage, volume_ratio=1.0) == expected


@pytest.mark.slow
def test_zero_duration_stage_preserves_initial_sample():
    a, b = BaseSpecies(["A", "B"])
    a(7)
    a >> Zero @ 0.1
    b(3)
    b >> Zero @ 0.1
    first, second = Simulation(a), Simulation(b)
    first.duration, second.duration = 0, 1
    chain = first + second
    chain.run(jobs=1, plot_data=False, save_data=False, output_concentration=True)
    time, old_species, new_species = (chain.fres[key] for key in ("Time", "A", "B"))
    assert len(time) == len(old_species) == len(new_species)
    assert (time[0], old_species[0], new_species[0]) == (0, 7, 0)
    assert time[-1] == pytest.approx(1)
    assert new_species[-1] > 0


@pytest.mark.parametrize(
    "volumes", [(1, 3, 6), (1 * u.liter, 3000 * u.mL, 6 * u.liter)]
)
def test_counts_keep_the_stage_volume_at_repeated_times(volumes):
    a, b, catalyst = BaseSpecies(["A", "B", "Catalyst"])
    a + catalyst >> catalyst @ 1
    b >> Zero @ 1
    a(12)
    b(10)
    stages = [Simulation(a | b | catalyst) for _ in range(3)]
    for stage, volume, duration in zip(stages, volumes, (1, 0, 1), strict=True):
        stage.volume, stage.duration = volume, duration
    chain = stages[0] + stages[1] + stages[2]
    chain.run(jobs=1, plot_data=False, save_data=False, output_concentration=False)
    assert chain.fres["Time"].count(1.0) >= 2
    assert chain.fres["A"] == pytest.approx([12] * len(chain.fres["Time"]))


@pytest.mark.parametrize("as_concentration", [False, True])
def test_conditional_volume_change_uses_actual_stage_end(as_concentration):
    a, b, catalyst = BaseSpecies(["A", "B", "Catalyst"])
    a + catalyst >> catalyst @ 1
    b >> Zero @ 1
    a(12)
    b(10)
    first, second = Simulation(a | b | catalyst), Simulation(a | b | catalyst)
    first.volume, second.volume = 3, 6
    first.duration, second.duration = b <= 8, 1
    chain = first + second
    chain.run(
        jobs=1, plot_data=False, save_data=False, output_concentration=as_concentration
    )
    values = chain.fres["A"]
    if as_concentration:
        assert values[0] == pytest.approx(4)
        assert values[-1] == pytest.approx(2)
    else:
        assert values == pytest.approx([12] * len(chain.fres["Time"]))


def test_backend_samples_can_skip_stages():
    data = {"Time": [0.0, 2.5], "A": [12.0, 2.0]}
    assert convert_data_to_desired_unit(data, [1, 2, 3], [1, 3, 6])["A"] == [12, 12]


def test_backend_can_disambiguate_volumes_at_shared_time():
    data = {"Time": [1.0, 1.0], "A": [12.0, 4.0]}
    with pytest.raises(SimulationError, match="per-row volumes"):
        convert_data_to_desired_unit(data, [1, 2], [1, 3])
    samples = SampledTimeSeries(data, [1, 3])
    assert convert_data_to_desired_unit(samples, [], []) == {
        "Time": [1, 1],
        "A": [12, 12],
    }
    with pytest.raises(ValueError, match="one compartment volume per sample"):
        SampledTimeSeries(data, [1])


def test_conditional_runner_keeps_first_flagged_row(monkeypatch):
    """The backend reports a transient flag at a repeated time."""
    calls = 0

    def time_course(*_args):
        nonlocal calls
        calls += 1
        assert calls == 1, "The runner restarted after the flag had fired"
        yield pd.DataFrame(
            {"A": [9, 8, 7, 6], END_FLAG_SPECIES_NAME: [0, 0, 1, 0]},
            index=[0.0, 0.5, 0.5, 1.0],
        )

    monkeypatch.setattr(runner, "trajectory_windows", time_course)
    a = BaseSpecies(["A"])
    a(9)
    a >> Zero @ 1
    stage = Simulation(a)
    stage.duration = a <= 7
    stage.run(jobs=1, plot_data=False, save_data=False)
    assert stage.fres["Time"] == [0.0, 0.5, 0.5]
    assert stage.fres["A"] == [9, 8, 7]


@pytest.mark.parametrize(
    ("flags", "expected"),
    [([], None), ([-1, 0], None), ([1, 1], 1), ([0, 0, 0.125], 3)],
)
def test_conditional_chunk_prefix(flags, expected):
    data = {"Time": list(range(len(flags))), "flag": flags}
    result = runner._through_first_event(data, "flag")
    if expected is None:
        assert result is None
    else:
        assert result == {key: values[:expected] for key, values in data.items()}


def test_empty_conditional_chunk_reports_failure(monkeypatch):
    empty = pd.DataFrame(columns=["A", END_FLAG_SPECIES_NAME])
    monkeypatch.setattr(
        runner, "trajectory_windows", lambda *_args: (x for x in [empty])
    )
    a = BaseSpecies(["A"])
    a(9)
    a >> Zero @ 1
    stage = Simulation(a)
    stage.duration = a <= 7
    with pytest.raises(SimulationError, match="Conditional stage returned no samples"):
        stage.run(jobs=1, plot_data=False, save_data=False)


@pytest.mark.parametrize("concentration", [False, True])
def test_inactive_species_keeps_its_amount_across_stages(concentration):
    a, b, catalyst = BaseSpecies(["A", "B", "Catalyst"])
    a(12)
    b(30)
    a + catalyst >> catalyst @ 1
    b >> Zero @ 1
    first, second, third = Simulation(a | catalyst), Simulation(b), Simulation(b)
    first.volume, second.volume, third.volume = 3 * u.L, 6000 * u.mL, 2 * u.L
    first.duration = second.duration = third.duration = 1
    chain = first + second + third
    chain.run(
        jobs=1, plot_data=False, save_data=False, output_concentration=concentration
    )
    times = chain.fres["Time"]
    volumes = [3 if t <= 1 else 6 if t <= 2 else 2 for t in times]
    expected = (
        [12 / volume for volume in volumes] if concentration else [12] * len(times)
    )
    assert chain.fres["A"] == pytest.approx(expected)


def test_stage_without_retained_samples_keeps_last_volume():
    data = {"Time": [0, 1], "A": [4, 4], END_FLAG_SPECIES_NAME: [1, 1]}
    volumes = [3, 3]
    for stage_time, volume in [([0], 24), ([0, 1], 6)]:
        ratio = runner._carry_volume_ratio(volumes, volume)
        data = merge(data, {"Time": stage_time}, ratio)
        volumes = runner._merge_sample_volumes(volumes, data["Time"], volume)
    assert volumes == [3, 3, 6]
    assert data["A"] == [4, 4, 2]
    assert data[END_FLAG_SPECIES_NAME] == [1, 1, 1]
