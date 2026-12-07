"""Event-only species and the conditional stop flag have zero particle flux."""

import libsbml
import pytest

from mobspy import BaseSpecies, Simulation, Zero
from mobspy.constants import END_FLAG_SPECIES_NAME
from tests.stochastic_rates import channel_rates


@pytest.mark.parametrize("conditional", [False, True])
@pytest.mark.parametrize("method", ["deterministic", "stochastic"])
def test_event_only_time_course(method, conditional):
    marker = BaseSpecies(["Marker"])
    marker(10)
    sim = Simulation(marker)
    sim.at(2, {marker: 4})
    sim.duration = marker <= 4 if conditional else 4
    sim.initial_conditional_duration = 1
    sim.run(
        simulation_method=method,
        step_size=1,
        output_event=True,
        output_concentration=False,
        save_data=False,
        plot_data=False,
        jobs=1,
    )
    times, counts = sim.fres["Time"], sim.fres["Marker"]
    assert times[-1] == pytest.approx(2 if conditional else 4)
    assert (counts[0], counts[-1]) == (10, 4)
    assert all(n == 10 for t, n in zip(times, counts, strict=True) if t < 2)
    assert all(n == 4 for t, n in zip(times, counts, strict=True) if t > 2)


def test_event_channels_have_exactly_zero_propensity():
    a, marker = BaseSpecies(["A", "Marker"])
    a >> Zero @ 2
    a(3), marker(10)
    sim = Simulation(a | marker)
    sim.simulation_method = "stochastic"
    sim.at(2, {marker: 4})
    sim.duration = marker <= 4
    doc = libsbml.readSBMLFromString(sim.generate_sbml()[0])
    for rxn in doc.getModel().getListOfReactions():
        if rxn.getReactant(0).getSpecies() in {"Marker", END_FLAG_SPECIES_NAME}:
            assert libsbml.formulaToL3String(rxn.getKineticLaw().getMath()) == "0"
    observed = channel_rates(sim, "directmethod")
    expected = [
        (((("A", 1),), ()), 6),
        (((("Marker", 1),), ()), 0),
        ((((END_FLAG_SPECIES_NAME, 10),), ()), 0),
    ]
    assert sorted(observed) == sorted(expected)
