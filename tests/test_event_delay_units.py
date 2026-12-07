"""Duration parameters must use the model clock for every sweep entry."""

import libsbml
import pytest

from mobspy import BaseSpecies, ModelParameters, Simulation, u
from mobspy.dsl.session_context import reset_session
from mobspy.exceptions import EventError


def marker_model(clock, delay, *, symbolic, conditional=False):
    reset_session()
    marker, gate = BaseSpecies(["Marker", "Gate"])
    gate(1)
    if symbolic:
        wait = ModelParameters(delay)
        delay = wait
    sim = Simulation(marker | gate)
    sim.duration = 4 * clock
    if conditional:
        sim.when(gate >= 1, {marker: 1}, delay=delay)
    else:
        sim.at(delay, {marker: 1})
    return sim


def exported_delay(xml, symbolic):
    doc = libsbml.readSBMLFromString(xml)
    model = doc.getModel()
    math = model.getEvent(0).getDelay().getMath()
    if symbolic:
        assert math.isName()
        parameter = model.getParameter(math.getName())
        assert parameter.getUnits() == model.getTimeUnits()
        doc.checkConsistency()
        assert not any(
            "units returned by the <delay>" in doc.getError(i).getMessage()
            for i in range(doc.getNumErrors())
        )
        return parameter.getValue()
    return float(libsbml.formulaToL3String(math))


@pytest.mark.parametrize("method", ["deterministic", "stochastic"])
@pytest.mark.parametrize("clock", [u.second, u.minute])
@pytest.mark.parametrize("conditional", [False, True])
def test_sweep_delay_matches_literals(clock, conditional, method):
    options = [value * u.second for value in (0, 0.5, 2)]
    sim = marker_model(clock, options, symbolic=True, conditional=conditional)
    for xml, value in zip(sim.generate_sbml(), options, strict=True):
        literal = marker_model(clock, value, symbolic=False, conditional=conditional)
        (reference,) = literal.generate_sbml()
        assert exported_delay(xml, True) == pytest.approx(value.to(clock).magnitude)
        assert exported_delay(xml, True) == pytest.approx(
            exported_delay(reference, False)
        )
    sim.run(
        simulation_method=method,
        step_size=1,
        output_event=True,
        unit_x=u.second,
        save_data=False,
        plot_data=False,
        jobs=1,
    )
    for times, counts, value in zip(
        sim.results["Time"], sim.results["Marker"], options, strict=True
    ):
        first = next(t for t, n in zip(times, counts, strict=True) if n == 1)
        assert first == pytest.approx(value.to(u.second).magnitude)


def test_update_rebinds_every_delay_in_the_stage_clock():
    sim = marker_model(u.minute, 3 * u.second, symbolic=True)
    sim.compile()
    sim.update_model(["wait", [30 * u.second, 90 * u.second]])
    assert [exported_delay(xml, True) for xml in sim.generate_sbml()] == [0.5, 1.5]
    sim.update_model(["wait", [0, 2]])
    assert [exported_delay(xml, True) for xml in sim.generate_sbml()] == [0, 2]


@pytest.mark.parametrize("value", [1 / u.second, 1 * u.liter, -1])
@pytest.mark.parametrize("symbolic", [False, True])
def test_invalid_delay_rejected(value, symbolic):
    sim = marker_model(u.second, value, symbolic=symbolic)
    with pytest.raises(EventError, match="event delay"):
        sim.compile()


def test_invalid_sweep_update_keeps_previous_delay():
    sim = marker_model(u.minute, 30 * u.second, symbolic=True)
    sim.compile()
    with pytest.raises(EventError, match="event delay"):
        sim.update_model(["wait", [30 * u.second, -1 * u.second]])
    (xml,) = sim.generate_sbml()
    assert exported_delay(xml, True) == 0.5
