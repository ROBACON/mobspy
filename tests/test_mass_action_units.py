"""Reaction-order regressions through the public compiler and solver."""

import math

import pytest

from mobspy import BaseSpecies, ModelParameters, Simulation, Zero, u
from mobspy.exceptions import UnitError


@pytest.mark.parametrize("initial", [1 * u.mole, 1000 * u.millimole])
@pytest.mark.parametrize("form", ["quantity", "parameter", "expression", "callback"])
def test_unary_rejects_amount_per_time(initial, form):
    A = BaseSpecies(["A"])
    A(initial)
    q = 1 * u.mole / u.second
    k = ModelParameters(q)
    rates = {"quantity": q, "parameter": k, "expression": 2 * k, "callback": lambda: k}
    with pytest.raises(UnitError, match="order 1"):
        A >> Zero @ rates[form]
        Simulation(A).compile()


@pytest.mark.parametrize("initial", [1 * u.mole, 1000 * u.millimole])
def test_unary_inverse_time_is_independent_of_amount_unit(initial):
    A = BaseSpecies(["A"])
    A(initial)
    A >> Zero @ (1 / u.second)
    sim = Simulation(A)
    sim.duration = 0.001 * u.second
    sim.run(jobs=1, plot_data=False, output_concentration=False, unit_y=u.mole)
    assert sim.fres["A"][-1] == pytest.approx(math.exp(-0.001), rel=1e-8)


@pytest.mark.parametrize("duration", [1 * u.second, u.minute / 60])
def test_literal_in_parameter_expression_uses_model_time(duration):
    A = BaseSpecies(["A"])
    k = ModelParameters(1)
    A(1 * u.mole)
    A >> Zero @ (k * (1 / u.minute))
    sim = Simulation(A)
    sim.duration = duration
    sim.run(jobs=1, plot_data=False, output_concentration=False, unit_y=u.mole)
    assert sim.fres["A"][-1] == pytest.approx(math.exp(-1 / 60), rel=1e-7)


@pytest.mark.parametrize("volume", [1, 3])
@pytest.mark.parametrize("basis", ["counts", "concentration"])
def test_binary_particle_rate_at_fixed_counts(volume, basis):
    A, B, C = BaseSpecies(["A", "B", "C"])
    A(10)
    B(10)
    rate = 0.01 / u.second
    if basis == "concentration":
        rate = rate * (volume * u.liter)
    A + B >> C @ rate
    sim = Simulation(A | B | C)
    sim.volume = volume * u.liter
    sim.duration = 1 * u.second
    sim.run(jobs=1, plot_data=False, output_concentration=False)
    assert sim.fres["A"][-1] == pytest.approx(10 / 1.1, rel=1e-6)


def test_wrong_molar_power_for_repeated_reactants():
    A, B = BaseSpecies(["A", "B"])
    with pytest.raises(UnitError, match="order 3"):
        2 * A + B >> Zero @ (1 * u.liter / (u.mole * u.second))
        Simulation(A | B).compile()


@pytest.mark.parametrize("order", [0, 1, 2, 3])
def test_particle_coefficients_in_molar_models(order):
    from scipy.constants import N_A

    from mobspy.units.model_context import ModelUnitContext

    ur = u.unit_registry_object
    context = ModelUnitContext(substance_unit=ur.millimole)
    particles_per_millimole = N_A / 1000
    expected = 2 * particles_per_millimole ** (order - 1)
    count_value, _, count_law = context.convert_rate(2 / u.second, order)
    assert count_law
    assert count_value == pytest.approx(expected, rel=1e-12, abs=0)
    if order != 1:
        # Dropping the particle unit from a concentration coefficient leaves
        # its volume power explicit. It still uses concentration kinetics.
        rate = 2 * u.liter ** (order - 1) / u.second
        concentration_value, _, count_law = context.convert_rate(rate, order)
        assert not count_law
        assert concentration_value == pytest.approx(expected, rel=1e-12, abs=0)
