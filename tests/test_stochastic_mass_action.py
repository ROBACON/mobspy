"""Small-copy-number regressions for stochastic mass action."""

import pytest
from scipy.constants import N_A

from mobspy import BaseSpecies, Simulation, u

from .stochastic_rates import initial_propensity


@pytest.mark.parametrize("method", ["stochastic", "directmethod"])
@pytest.mark.parametrize("amount_unit", ["item", "mole", "millimolar"])
@pytest.mark.parametrize(
    ("particles", "expected"), [(0, 0), (1, 0), (2, 2), (3, 6), (4, 12)]
)
def test_pair_propensity(method, amount_unit, particles, expected):
    counts = {"A": particles}
    for rate in (1 / u.second, 3 * u.liter / u.second):
        observed = initial_propensity([("A", 2)], counts, rate, 3, method, amount_unit)
        assert observed == pytest.approx(expected, rel=1e-12, abs=0)


@pytest.mark.parametrize("method", ["stochastic", "directmethod"])
def test_four_particles_survive_molar_stage_transfer(method):
    A, B, C = BaseSpecies(["A", "B", "C"])
    A((4 / N_A) * u.mole)
    A + C >> B @ (1 / u.second)
    first, second = Simulation(A | B | C), Simulation(A | B | C)
    first.volume, second.volume = 3 * u.liter, 5 * u.liter
    first.duration = second.duration = 0.001
    first.simulation_method = second.simulation_method = method
    chain = first + second
    chain.run(jobs=1, plot_data=False, output_concentration=False, unit_y=u.mole)
    assert [n * N_A for n in chain.fres["A"]] == pytest.approx(
        [4] * len(chain.fres["Time"])
    )


@pytest.mark.parametrize(
    ("reactants", "expected"), [([], 1.5), ([("A", 2), ("B", 1)], 18)]
)
def test_parameter_preserves_molar_model_propensity(reactants, expected):
    for parameterized in (False, True):
        rate = initial_propensity(
            reactants,
            {"A": 3, "B": 2},
            90 / u.minute,
            3,
            "directmethod",
            "mole",
            parameterized=parameterized,
        )
        assert rate == pytest.approx(expected, rel=1e-12, abs=0)
