"""Conditions read native amounts or concentrations consistently with event assignments."""

import pytest
from scipy.constants import N_A

from mobspy import BaseSpecies, Simulation, u


@pytest.mark.parametrize("method", ["directmethod", "stochastic"])
@pytest.mark.parametrize("volume", [1, 2])
@pytest.mark.parametrize("case", ["count", "density", "strict", "compound"])
def test_count_and_concentration_guards(method, volume, case):
    a, marker, inert = BaseSpecies(["A", "Marker", "Inert"])
    a.red(0), a.blue(0)
    inert >> a.red @ 1
    sim = Simulation(a | marker | inert)
    sim.volume = volume * u.liter
    sim.simulation_method = method
    sim.at(1, {a.red: 4, a.blue: 6})
    conditions = {
        "count": (a >= 8, True),
        "density": (a >= 8 / u.liter, volume == 1),
        "strict": (a > 10, False),
        "compound": (((2 * a.red + a.blue >= 14) & (a.red < a.blue)) | (a >= 20), True),
    }
    guard, expected = conditions[case]
    sim.when(guard, {marker: 1})
    sim.run(
        duration=2, jobs=1, plot_data=False, save_data=False, output_concentration=False
    )
    assert sim.fres[marker][-1] == int(expected)


@pytest.mark.parametrize("method", ["directmethod", "stochastic"])
def test_stopping_condition_shares_the_event_renderer(method):
    a, marker, inert = BaseSpecies(["A", "Marker", "Inert"])
    inert >> a @ 1
    sim = Simulation(a | marker | inert)
    sim.volume = 2000 * u.milliliter
    sim.simulation_method = method
    sim.at(1, {a: 10})
    sim.at(2, {a: 40_000, marker: 1})
    sim.duration = a >= 8 * u.mole / N_A
    sim.initial_conditional_duration = 3
    sim.run(jobs=1, plot_data=False, save_data=False, output_concentration=False)
    assert sim.fres[a][-1] == 10
    assert sim.fres[marker][-1] == 0


def test_reusing_a_concentration_guard_across_volumes():
    a, marker, inert = BaseSpecies(["A", "Marker", "Inert"])
    inert >> a @ 1
    threshold = a >= 8 / u.liter
    for volume, expected in [(1, 1), (2, 0), (1, 1)]:
        sim = Simulation(a | marker | inert)
        sim.volume = volume * u.liter
        sim.at(1, {a: 10})
        sim.when(threshold, {marker: 1})
        sim.run(
            duration=2,
            jobs=1,
            plot_data=False,
            save_data=False,
            output_concentration=False,
        )
        assert sim.fres[marker][-1] == pytest.approx(expected)
