"""Read the public Antimony export back through libAntimony."""

import basico
import libsbml
import pytest

from mobspy import BaseSpecies, Delta, ModelParameters, Simulation
from mobspy.sbml.runner import copasi_model

from .antimony_export import read_export


def event_fields(xml):
    doc = libsbml.readSBMLFromString(xml)
    return {
        e.getId(): (
            libsbml.formulaToL3String(e.getTrigger().getMath()),
            libsbml.formulaToL3String(e.getDelay().getMath())
            if e.isSetDelay()
            else None,
            e.getTrigger().getInitialValue(),
            e.getTrigger().getPersistent(),
            e.getUseValuesFromTriggerTime(),
            [
                (a.getVariable(), libsbml.formulaToL3String(a.getMath()))
                for a in e.getListOfEventAssignments()
            ],
        )
        for e in doc.getModel().getListOfEvents()
    }


def model(delay, *, cancel=False):
    gate, marker = BaseSpecies(["Gate", "Marker"])
    sim = Simulation(gate | marker)
    sim.at(3, {gate: 1})
    sim.when(gate >= 1, {marker: Delta(1)}, delay=delay)
    sim.at(4, {gate: 0 if cancel else 1, marker: 3})
    return sim


@pytest.mark.parametrize("delay", [0, 2, 7])
def test_export_preserves_event_fields(delay):
    wait = ModelParameters(delay)
    sim = model(wait)
    assert event_fields(read_export(sim)) == event_fields(sim.generate_sbml()[0])


@pytest.mark.parametrize("method", ["deterministic", "directMethod"])
@pytest.mark.parametrize("cancel", [False, True])
def test_conditional_delay_at_execution(method, cancel):
    sim = model(2, cancel=cancel)
    with copasi_model(read_export(sim)) as backend:
        species = next(
            s for s in backend.getModel().getMetabolites() if s.getSBMLId() == "Marker"
        )
        out = basico.run_time_course_with_output(
            ["Time", str(species.getValueReference().getCN())],
            7,
            automatic=False,
            step_number=7,
            model=backend,
            method=method,
        )
        assert out.iloc[:, 0].tolist() == list(range(8))
        assert out.iloc[:, 1].tolist() == [0, 0, 0, 0, 3] + [3 if cancel else 4] * 3
