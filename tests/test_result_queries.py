"""Public result lookups must agree across runs, species objects and strings."""

import pytest

from mobspy import BaseSpecies, ModelParameters, Simulation
from mobspy.exceptions import ValidationError
from mobspy.results.time_series import MobsPyTimeSeries, SimulationResults


def test_indexed_queries_in_parameter_sweep():
    A = BaseSpecies(["A"])
    initial = ModelParameters([5, 17])
    A.red >> A.blue @ 1
    A.red(initial)
    A.blue(3)
    sim = Simulation(A)
    sim.run(duration=1, jobs=1, plot_data=False, output_concentration=False)

    results = sim.results
    for i, initial_total in enumerate((8, 20)):
        run = results[i]
        total = [
            red + blue for red, blue in zip(run["A.red"], run["A.blue"], strict=True)
        ]
        assert total[0] == initial_total
        for key in ("A", A):
            [trajectory] = results[key, i]
            assert trajectory == pytest.approx(total)
        for key in ("A.red", A.red):
            assert results[key, i] == [run["A.red"]]
        assert results["Time", i] == [run["Time"]]

    assert results["A", -1] == [results[1]["A"]]
    with pytest.raises(IndexError):
        _ = results["A", 2]
    assert sim.fres[A] == sim.fres["A"] == results[0]["A"]


def test_partial_queries_match_family_and_characteristics_separately():
    A = BaseSpecies(["A"])
    # The second family has a characteristic named A. Its values must not
    # contribute to queries for the family A.
    columns = {
        "Time": [0, 1],
        "A": [20, 22],
        "A.red.big": [7, 9],
        "A.red.small": [10, 8],
        "A.blue.small": [3, 5],
        "Other.A.red": [100, 200],
    }
    run = MobsPyTimeSeries(
        {"data": columns, "params": {"unit_x": None, "unit_y": None}, "models": []}
    )
    results = SimulationResults([run])
    for key in ("A.red", A.red):
        assert results[key, 0] == [[17, 17]]
    assert results["A", 0] == results[A, 0] == [[20, 22]]
    assert results["red", 0] == [[117, 217]]
    assert results["small.red.A", 0] == [[10, 8]]
    with pytest.raises(ValidationError, match="was not found"):
        _ = results[A.green, 0]
