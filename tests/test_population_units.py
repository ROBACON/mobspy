"""Public runs must count the same particles in item and molar models."""

import pytest
from scipy.constants import N_A

from mobspy import BaseSpecies, ModelParameters, Simulation, u


@pytest.mark.parametrize("method", ["deterministic", "directmethod", "stochastic"])
@pytest.mark.parametrize("molar_model", [False, True])
@pytest.mark.parametrize("symbolic", [False, True])
@pytest.mark.parametrize("density", [False, True])
def test_particle_density_through_initial_value_guard_and_event(
    method, molar_model, symbolic, density
):
    a, reference, inert, marker = BaseSpecies(["A", "Reference", "Inert", "Marker"])
    reference(10 * u.mole / N_A if molar_model else 10)
    inert + a >> inert @ 1
    initial = 6 / u.liter
    replacement = 4 / u.liter
    if symbolic:
        initial_value = ModelParameters(initial)
        next_value = ModelParameters(replacement)
        initial, replacement = initial_value, next_value
    a(initial)
    sim = Simulation(a | reference | inert | marker)
    sim.volume = 2000 * u.mL
    sim.duration = 2 * u.minute
    # The initial 12 particles exceed this physical threshold. The later 8 do not.
    sim.when(a > 5 / u.liter, {marker: 1 * u.particle})
    sim.at(60 * u.second, {a: replacement})
    sim.run(
        simulation_method=method,
        jobs=1,
        plot_data=False,
        save_data=False,
        output_concentration=density,
        unit_x=u.second,
        unit_y=u.count / u.liter if density else u.count,
    )
    times = sim.fres["Time"]
    assert times[-1] == pytest.approx(120)
    divisor = 2 if density else 1
    assert sim.fres[a][0] == pytest.approx(12 / divisor)
    assert sim.fres[a][-1] == pytest.approx(8 / divisor)
    assert sim.fres[marker][-1] == pytest.approx(1 / divisor)


def test_scaled_dimensionless_population_uses_its_physical_magnitude():
    a, inert = BaseSpecies(["A", "Inert"])
    a(3000 * u.mL / u.L)
    inert + a >> inert @ 1
    sim = Simulation(a | inert)
    sim.run(duration=1, jobs=1, plot_data=False, save_data=False, unit_y=u.count)
    assert sim.fres[a][0] == pytest.approx(3)
