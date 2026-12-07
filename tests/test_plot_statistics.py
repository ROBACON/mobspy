"""Ensemble statistics for runs with different observations."""

from mobspy.plot.statistics import average_plus_standard_deviation, standard_deviation
from mobspy.results.time_series import MobsPyTimeSeries, SimulationResults


def test_statistics_when_only_one_run_reaches_the_last_sample():
    data = [
        {"Time": [0, 1, 2], "A": [2, 4, 8]},
        {"Time": [0, 1], "A": [4, 8]},
        {"Time": [0, 1, 2], "B": [9, 9, 9]},
    ]
    runs = SimulationResults(
        [
            MobsPyTimeSeries(
                {"data": run, "params": {"unit_x": None, "unit_y": None}, "models": []}
            )
            for run in data
        ]
    )
    mean, upper, lower = average_plus_standard_deviation("A", runs)
    assert mean == [3, 6, 8]
    assert standard_deviation("A", runs, mean) == [1, 2, 0]
    assert upper == [4, 8, 8]
    assert lower == [2, 4, 8]
