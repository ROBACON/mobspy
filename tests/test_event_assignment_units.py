"""Read the amounts after a timed event with no enabled reaction channels."""

import pytest
from scipy.constants import N_A

from mobspy import All, BaseSpecies, Delta, ModelParameters, Simulation, set_counts, u


@pytest.mark.parametrize("method", ["directmethod", "stochastic"])
@pytest.mark.parametrize("volume", [0.5, 1, 2, 4])
@pytest.mark.parametrize("parameterized", [False, True])
def test_particle_and_concentration_assignments(method, volume, parameterized):
    a, b, c, d, e, inert = BaseSpecies(["A", "B", "C", "D", "E", "Inert"])
    inert >> a @ 1
    for target in (a, b, c, d, e):
        target(10)
    amount, concentration = 3, 2 / u.liter
    decrement = -3
    if parameterized:
        q = ModelParameters(amount)
        density = ModelParameters(concentration)
        step = ModelParameters(decrement)
        amount, concentration, decrement = q, density, step
    sim = Simulation(a | b | c | d | e | inert)
    sim.volume = volume * u.liter
    sim.simulation_method = method
    sim.at(
        1,
        {
            a: amount,
            b: Delta(decrement),
            c: concentration,
            d: Delta(concentration),
            e: Delta(amount),
        },
    )
    sim.run(
        duration=2, jobs=1, plot_data=False, save_data=False, output_concentration=False
    )
    for target, final in [
        (a, 3),
        (b, 7),
        (c, 2 * volume),
        (d, 10 + 2 * volume),
        (e, 13),
    ]:
        trace = sim.results[target][0]
        assert trace[0] == pytest.approx(10)
        assert trace[-1] == pytest.approx(final)


@pytest.mark.parametrize("method", ["directmethod", "stochastic"])
def test_wildcard_assignment_and_specific_override(method):
    a, inert = BaseSpecies(["A", "Inert"])
    a.red(10), a.blue(4)
    inert >> a.red @ 1
    sim = Simulation(a | inert)
    sim.volume = 2 * u.liter
    sim.simulation_method = method
    with sim.event_time(1):
        set_counts({All[a]: 3, a.red: 2 / u.liter})
    sim.run(
        duration=2, jobs=1, plot_data=False, save_data=False, output_concentration=False
    )
    assert sim.results["A.red"][0][-1] == pytest.approx(4)
    assert sim.results["A.blue"][0][-1] == pytest.approx(3)


@pytest.mark.parametrize("method", ["directmethod", "stochastic"])
@pytest.mark.parametrize("parameterized", [False, True])
def test_molar_event_in_millilitres(method, parameterized):
    a, b, inert = BaseSpecies(["A", "B", "Inert"])
    particle = u.mole / N_A
    a(10 * particle), b(10 * particle)
    inert >> a @ 1
    sim = Simulation(a | b | inert)
    sim.volume = 2000 * u.milliliter
    sim.simulation_method = method
    amount, concentration = 3 * particle, 2 * particle / u.liter
    if parameterized:
        q = ModelParameters(amount)
        density = ModelParameters(concentration)
        amount, concentration = q, density
    sim.at(1, {a: amount, b: Delta(concentration)})
    sim.run(
        duration=2,
        jobs=1,
        plot_data=False,
        save_data=False,
        output_concentration=False,
        unit_y=u.mole,
    )
    assert sim.results[a][0][-1] * N_A == pytest.approx(3)
    assert sim.results[b][0][-1] * N_A == pytest.approx(14)
