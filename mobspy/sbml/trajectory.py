"""One backend trajectory per simulation stage, with incremental reporting."""

from __future__ import annotations

from collections.abc import Callable, Generator, Iterable
from math import isfinite
from typing import TYPE_CHECKING, Any

from mobspy.exceptions import SimulationError
from mobspy.lazy_import import LazyImporter
from mobspy.params.seeds import solver_seed_options
from mobspy.types import RunSettings

if TYPE_CHECKING:
    import pandas as pd

basico = LazyImporter("basico")


def _report_deadline(start: float, width: float, index: int, steps: int) -> float:
    return start + width * (index / steps)


def _options(
    model: Any, params: RunSettings, duration: float, index: int
) -> dict[str, Any]:
    method = params.simulation_method.lower()
    if (
        params.with_events or params.conditional_duration is not None
    ) and method == "stochastic":
        method = "directmethod"
    options: dict[str, Any] = {
        "model": model,
        "method": method,
        "start_time": params.start_time,
        "r_tol": params.r_tol,
        "a_tol": params.a_tol,
        "output_event": params.output_event,
    }
    options.update(solver_seed_options(params.seeds, index))
    if params.step_size is not None:
        options.update(
            automatic=False, step_number=max(1, int(duration / params.step_size))
        )
    return options


def _new_rows(series: Any, rows: range) -> pd.DataFrame:
    """Keep native row order, including event rows with the same timestamp."""
    import pandas as pd  # noqa: PLC0415

    return pd.DataFrame(
        {
            name: [series.getConcentrationData(row, col) for row in rows]
            for col, name in enumerate(series.getTitles())
        }
    ).set_index("Time")


def trajectory_windows(
    model: Any, params: RunSettings, index: int
) -> Generator[pd.DataFrame]:
    """Yield disjoint batches on one stage clock. Close on early stop."""
    width = params.conditional_duration
    if width is None:
        yield basico.run_time_course(
            params.duration, **_options(model, params, params.duration, index)
        )
        return
    if not isfinite(width) or width <= 0:
        raise SimulationError(
            "A conditional simulation needs a positive finite initial duration"
        )
    # start_time controls observation. Integration always starts at model time zero.
    width = max(width, params.start_time)
    model.getModel().compileIfNecessary()
    # BasiCO's public run_time_course finalizes the output handler when it returns.
    # Reuse its configuration and keep the task open while more output is requested.
    task, _ = basico.task_timecourse._setup_timecourse(
        (width,), _options(model, params, width, index)
    )
    if not task.initializeRaw(basico.COPASI.CCopasiTask.OUTPUT_UI):
        raise SimulationError("Could not initialize the COPASI time course")
    try:
        task.setCallBack(basico.callbacks.get_default_handler())
        if not task.processTrajectory(True):
            raise SimulationError("Could not start the COPASI time course")

        def advance_to(deadline: float) -> None:
            if not task.processStep(deadline):
                raise SimulationError(f"COPASI could not advance to time {deadline}")
            task.output(basico.COPASI.COutputInterface.DURING)

        series = task.getTimeSeries()
        first = 0

        def read_rows() -> pd.DataFrame:
            nonlocal first
            rows = range(first, series.getRecordedSteps())
            first = rows.stop
            return _new_rows(series, rows)

        problem = task.getProblem()
        steps = 1 if problem.getAutomaticStepSize() else max(1, problem.getStepNumber())
        windows = _reporting_windows(width, steps, params.step_size)
        yield from _continued_output(read_rows, advance_to, windows)
    finally:
        task.restore(False)


def _continued_output(
    read_rows: Callable[[], pd.DataFrame],
    advance_to: Callable[[float], None],
    windows: Iterable[Iterable[float]],
) -> Generator[pd.DataFrame]:
    """Read the completed window, then advance the same solver on demand."""
    yield read_rows()
    for window in windows:
        for deadline in window:
            advance_to(deadline)
        yield read_rows()


def _reporting_windows(
    first_end: float, steps: int, step_size: float | None
) -> Generator[Iterable[float]]:
    end = width = first_end
    while True:
        width *= 2
        if not isfinite(width):
            raise SimulationError("The simulation clock exceeded its finite range")
        if step_size is not None:
            steps = max(1, int(width / step_size))
        yield _deadlines(end, width, steps)
        end = _report_deadline(end, width, steps, steps)


def _deadlines(start: float, width: float, steps: int) -> Generator[float]:
    previous = start
    for i in range(1, steps + 1):
        deadline = _report_deadline(start, width, i, steps)
        if not isfinite(deadline) or deadline <= previous:
            raise SimulationError(
                "The simulation clock cannot advance to the next output time"
            )
        yield deadline
        previous = deadline
