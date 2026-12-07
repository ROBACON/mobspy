"""Check whether the installed COPASI wheel drains simultaneous event assignments."""

import json
import subprocess
import sys
from importlib.metadata import version
from pathlib import Path

import pytest


def _observe(xml, method):
    import COPASI

    backend = COPASI.CRootContainer.addDatamodel()
    assert backend.importSBMLFromString(xml)
    task = backend.getTask("Time-Course")
    assert task.setMethodType(getattr(COPASI.CTaskEnum, f"Method_{method}"))
    problem = task.getProblem()
    problem.setDuration(1.0)
    problem.setStepNumber(1)
    problem.setTimeSeriesRequested(True)
    assert task.initializeRaw(COPASI.CCopasiTask.OUTPUT_UI)
    assert task.processTrajectory(True)
    series = task.getTimeSeries()
    columns = [series.getTitles().index(name) for name in ("Time", "Count", "Density")]

    def last():
        return [series.getData(series.getRecordedSteps() - 1, col) for col in columns]

    at_event = last()
    pending = task.getMathContainer().getProcessQueueExecutionTime() == 1
    # Capture the fault at the boundary, before asking a stuck solver to continue.
    if (
        version("python-copasi") in {"4.46.300", "4.48.311", "4.49.312"}
        and pending
        and at_event[0] == 1
        and sorted(at_event[1:]) == [0, 1]
    ):
        return at_event, None
    assert task.processStep(2.0)
    task.output(COPASI.COutputInterface.DURING)
    return at_event, last()


@pytest.mark.parametrize("method", ["directMethod", "deterministic"])
@pytest.mark.parametrize(
    "combined", [False, True], ids=["separate-guards", "one-event"]
)
def test_simultaneous_marker_assignments(method, combined):
    from mobspy import BaseSpecies, Simulation, u

    a, count, density, inert = BaseSpecies(["A", "Count", "Density", "Inert"])
    a.red(0), a.blue(0)
    inert >> a.red @ 1
    sim = Simulation(a | count | density | inert)
    sim.volume = 1 * u.liter
    sim.simulation_method = method.lower()
    sim.at(1, {a.red: 4, a.blue: 6})
    if combined:
        sim.when(a >= 8, {count: 1, density: 1})
    else:
        sim.when(a >= 8, {count: 1})
        sim.when(a >= 8 / u.liter, {density: 1})
    (xml,) = sim.generate_sbml()
    result = subprocess.run(
        [sys.executable, str(Path(__file__).resolve()), method],
        input=xml,
        capture_output=True,
        text=True,
        timeout=30,
        check=True,
    )
    at_event, final = json.loads(result.stdout)
    if final is None and not combined:
        pytest.xfail(
            f"COPASI {version('python-copasi')} stranded one marker at {at_event} (issue 3368)"
        )
    assert final == [2, 1, 1]


if __name__ == "__main__":
    print(json.dumps(_observe(sys.stdin.read(), sys.argv[1])))
