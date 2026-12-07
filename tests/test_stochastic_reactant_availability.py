"""Trace particle counts through exhaustion under both exact stochastic methods."""

import pandas as pd
import pytest
from scipy.constants import N_A

from mobspy import BaseSpecies, Simulation, SimulationError, Zero, u
from mobspy.constants import END_FLAG_SPECIES_NAME
from mobspy.expressions.rate_builder import RateExpression, species_ref
from mobspy.sbml import runner


@pytest.fixture(params=["directmethod", "stochastic"])
def method(request):
    return request.param


def trajectory(model, method):
    sim = Simulation(model)
    sim.run(
        simulation_method=method,
        seeds=[17],
        duration=10,
        step_size=0.1,
        plot_data=False,
        save_data=False,
        output_concentration=False,
        jobs=1,
    )
    return sim.results


@pytest.mark.parametrize("initial", [0, 1, 2, 3])
@pytest.mark.parametrize("saturating", [False, True])
def test_two_copies_stop_at_zero_or_one(method, initial, saturating):
    a, c = BaseSpecies(["A", "C"])
    x = species_ref(a, mode="count")
    rate = 20 * x / (1 + x) if saturating else RateExpression(5)
    (a + a) >> c @ rate
    a(initial)
    result = trajectory(a | c, method)
    counts, products = result["A"][0], result["C"][0]
    assert (counts[0], products[0]) == (initial, 0)
    assert (counts[-1], products[-1]) == (initial % 2, initial // 2)
    assert all(
        n >= 0 and n + 2 * p == initial for n, p in zip(counts, products, strict=True)
    )


@pytest.mark.parametrize(("initial_a", "initial_b"), [(5, 1), (1, 5)])
def test_two_saturation_factors_stop_when_either_species_runs_out(
    method, initial_a, initial_b
):
    a, b, c = BaseSpecies(["A", "B", "C"])
    x, y = species_ref(a, mode="count"), species_ref(b, mode="count")
    (a + b) >> c @ (20 * x / (1 + x) * y / (1 + y))
    a(initial_a)
    b(initial_b)
    result = trajectory(a | b | c, method)
    rows = list(zip(result["A"][0], result["B"][0], result["C"][0], strict=True))
    assert rows[0] == (initial_a, initial_b, 0)
    assert rows[-1] == (initial_a - 1, initial_b - 1, 1)
    assert all(
        min(a, b) >= 0 and a + c == initial_a and b + c == initial_b for a, b, c in rows
    )


@pytest.mark.parametrize(
    "mixed", [False, True], ids=["constant-unary", "missing-substrate"]
)
def test_negative_particle_count_raises(method, mixed):
    """Both exact solvers fire past exhaustion for these laws."""
    a, b, c = BaseSpecies(["A", "B", "C"])
    if mixed:
        x = species_ref(a, mode="count")
        (a + b) >> c @ (20 * x / (1 + x))
        a(5)
    else:
        b >> c @ RateExpression(5)
    b(1)
    with pytest.raises(
        SimulationError,
        match=r"negative particle count for 'B' \(-\d+ particles at solver time",
    ):
        trajectory(a | b | c, method)


def test_positive_constant_custom_law_can_run(method):
    b, c = BaseSpecies(["B", "C"])
    b >> c @ RateExpression(5)
    b(1000)
    result = trajectory(b | c, method)
    assert 0 < result["B"][0][-1] < 1000


def test_reports_first_negative_concrete_count_in_native_time(monkeypatch):
    # Concentrations are in mol/L. A negative observable is not a particle count.
    sample = 1 / (2 * N_A)
    table = pd.DataFrame(
        {
            "A": [sample, 0, -sample],
            "B_dot_free": [sample, -2 * sample, sample],
            "observable": [-5, -5, -5],
        },
        index=[0.0, 0.25, 0.5],
    )
    monkeypatch.setattr(
        runner, "trajectory_windows", lambda *_args: (x for x in [table])
    )
    a, b = BaseSpecies(["A", "B"])
    a(1 / N_A * u.mole)
    b.free(1 / N_A * u.mole)
    a >> b.free @ 1
    sim = Simulation(a | b)
    with pytest.raises(
        SimulationError, match=r"'B\.free' \(-2 particles at solver time 0\.25 minute\)"
    ):
        sim.run(
            duration=1 * u.minute,
            volume=2 * u.liter,
            simulation_method="tauleap",
            plot_data=False,
            save_data=False,
            output_concentration=True,
            jobs=1,
        )


def test_conditional_run_checks_only_requested_samples(monkeypatch):
    table = pd.DataFrame(
        {"A": [1, 0, -1], END_FLAG_SPECIES_NAME: [0, 1, 1]}, index=[0.0, 0.1, 0.2]
    )
    monkeypatch.setattr(
        runner, "trajectory_windows", lambda *_args: (x for x in [table])
    )
    a = BaseSpecies(["A"])
    a(1)
    a >> Zero @ 1
    sim = Simulation(a)
    sim.duration = a <= 0
    sim.run(simulation_method="directmethod", plot_data=False, save_data=False, jobs=1)
    assert sim.fres["A"] == [1, 0]
