"""Read the individual propensities after SBML export and stochastic import."""

from collections import Counter

import pytest
from scipy.constants import N_A

from mobspy import BaseSpecies, ModelParameters, Simulation, u
from mobspy.expressions.rate_builder import RateExpression
from tests.stochastic_rates import channel_rates


def test_rescale_a_model_quantity():
    volume = (2 * u.liter).to(u.milliliter)
    assert volume.magnitude == 2000
    assert (volume / 2).to("liter").magnitude == 1


@pytest.mark.parametrize("method", ["directmethod", "stochastic"])
@pytest.mark.parametrize("n", [0, 1, 2, 4])
@pytest.mark.parametrize(
    ("litres", "volume", "particle", "duration", "seconds"),
    [
        (2, 2 * u.liter, 1, 1 * u.second, 1),
        (2, 2000 * u.milliliter, u.mole / N_A, 1 * u.minute, 60),
        (5, 5000 * u.milliliter, (1e6 / N_A) * u.micromole, 1 * u.second, 1),
    ],
)
@pytest.mark.parametrize("per_volume", [False, True])
@pytest.mark.parametrize("concentration_input", [False, True])
def test_mixed_channel_units(
    method,
    n,
    litres,
    volume,
    particle,
    duration,
    seconds,
    per_volume,
    concentration_input,
):
    a, b, c = BaseSpecies(["A", "B", "C"])
    # K is one particle, or one particle per litre. Vmax is 3 events/s,
    # or 3 particles/(L s). The two choices are independent of native units.
    km = ModelParameters(particle / u.liter if concentration_input else particle)
    maximum = ModelParameters(
        3 * particle / (u.liter * u.second) if per_volume else 3 * particle / u.second
    )
    2 * a >> b @ (0.25 * u.liter / u.second)
    2 * a >> c @ (lambda left, right: maximum * left / (km + left))
    a(n * particle)
    sim = Simulation(a | b | c)
    sim.volume = volume
    sim.duration = duration
    sim.simulation_method = method

    rows = channel_rates(sim, method)
    assert Counter(row for row, _ in rows) == Counter(
        [((("A", 2),), (("B", 1),)), ((("A", 2),), (("C", 1),))]
    )
    actual = {products[0][0]: value for (_, products), value in rows}
    substrate = n / litres if concentration_input else n
    custom = (3 * litres if per_volume else 3) * substrate / (1 + substrate)
    correction = (n - 1) / n if n >= 2 else 0
    assert actual["C"] == pytest.approx(custom * correction * seconds, abs=1e-12)
    assert actual["B"] == pytest.approx(
        0.25 * n * (n - 1) / litres * seconds, abs=1e-12
    )


@pytest.mark.parametrize("method", ["directmethod", "stochastic"])
@pytest.mark.parametrize(
    ("copies", "count", "flux", "expected"),
    [
        (1, 0, 5, 5),
        (2, 0, 5, 0),
        (2, 1, 5, 0),
        (2, 2, 5, 2.5),
        (3, 4, 5, 1.875),
        (2, 4, -5, 0),
    ],
)
def test_custom_rate_is_corrected_only_for_repeated_copies(
    method, copies, count, flux, expected
):
    a, b = BaseSpecies(["A", "B"])
    copies * a >> b @ RateExpression(flux)
    a(count)
    sim = Simulation(a | b)
    sim.simulation_method = method
    [(_, value)] = channel_rates(sim, method)
    assert value == pytest.approx(expected)
