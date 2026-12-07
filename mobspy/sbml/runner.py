"""Execute compiled SBML models via BasiCO/COPASI with parallel run support."""

from __future__ import annotations

import contextlib
from collections.abc import Generator
from copy import deepcopy
from threading import RLock
from typing import TYPE_CHECKING, Any

from joblib import Parallel, delayed
from scipy.constants import N_A

import mobspy.sbml.builder as sbml_builder
from mobspy.constants import END_FLAG_SPECIES_NAME
from mobspy.exceptions import SimulationError
from mobspy.lazy_import import LazyImporter as ipm_LazyImporter
from mobspy.mobspy_logging import get_logger
from mobspy.types import (
    ConcreteSpeciesId,
    RunSettings,
    SampledTimeSeries,
    SBMLModelData,
    is_discrete_method,
)
from mobspy.units.transfer import amount_factor, normalize_time_series

if TYPE_CHECKING:
    import pandas as pd

    from mobspy.types import CompiledModelDict

_logger = get_logger(__name__)
basico = ipm_LazyImporter("basico")
_copasi_lock = RLock()


@contextlib.contextmanager
def copasi_model(sbml: str) -> Generator[Any, None, None]:
    """Load SBML with the particle-to-mole conversion used by MobsPy."""
    # COPASI keeps a process-wide registry. Hold the lock through cleanup.
    with _copasi_lock:
        model = basico.model_io.load_model_from_string(sbml)
        try:
            native = model.getModel()
            # Preserve the physical concentrations declared in the SBML.
            native.setAvogadro(N_A, basico.COPASI.CCore.Framework_Concentration)
            yield model
        finally:
            if model is not None:
                with contextlib.suppress(Exception):
                    basico.model_io.remove_datamodel(model)


def simulate(
    jobs: int,
    list_of_params: list[RunSettings],
    models: list[CompiledModelDict],
) -> list[dict[str, list[float]]]:
    """Run SBML models via BasiCO and return time-series data."""
    return job_execution(list_of_params, models, jobs)


def job_execution(
    params: list[RunSettings],
    models: list[CompiledModelDict],
    jobs: int,
) -> list[dict[str, list[float]]]:
    """Execute simulation repetitions in parallel via joblib."""

    def __single_run(packed: int) -> dict[str, list[float]]:
        i = packed

        added_data: dict[str, list[float]] = {}
        sample_volumes: list[float] = []
        reformatted_data: dict[str, list[float]] = {}
        for j, (sim_par, template) in enumerate(zip(params, models, strict=True)):
            # Keep each stage's seed private to this repetition and its restarts.
            model = deepcopy(template)
            if j > 0:
                prev_mc = getattr(models[j - 1], "model_context", None)
                sbml_str = __sbml_new_initial_values(
                    reformatted_data,
                    model,
                    sim_par,
                    previous_stage=params[j - 1],
                    source_model_context=prev_mc,
                )
            else:
                sbml_str = __sbml_new_initial_values({}, model, sim_par)

            # Use the same compartment size as the SBML writer.
            volume = model.parameters_for_sbml.get("volume", (1.0, ""))[0]
            source, target = model.model_context, models[0].model_context
            output_volume = float(volume)
            if source is not None and target is not None:
                output_volume = float(
                    (volume * source.volume_unit).to(target.volume_unit).magnitude
                )
            end_condition_not_satisfied = True
            if sim_par.conditional_duration is not None:
                duration = sim_par.conditional_duration
            else:
                duration = sim_par.duration

            while end_condition_not_satisfied:
                with copasi_model(sbml_str) as basico_model:
                    data = __run_time_course(basico_model, duration, sim_par, i)

                reported = reformat_time_series(data)
                if sim_par.conditional_duration is None:
                    end_condition_not_satisfied = False
                else:
                    if not reported["Time"]:
                        raise SimulationError("Conditional stage returned no samples")
                    finished = _through_first_event(reported, END_FLAG_SPECIES_NAME)
                    if finished is not None:
                        reported = finished
                        end_condition_not_satisfied = False

                reformatted_data = __remap_species(
                    reported,
                    model.mappings,
                    {
                        name: amount / volume
                        for name, amount in model.species_for_sbml.items()
                    },
                )
                if end_condition_not_satisfied:
                    # Seed the next chunk only after reconstructing the one just run.
                    sbml_str = __sbml_new_initial_values(reported, model, sim_par)
                    duration *= 2

                normalized = normalize_time_series(reformatted_data, source, target)
                added_data = __add_simulations_data(added_data, normalized)
                sample_volumes = _merge_sample_volumes(
                    sample_volumes, added_data["Time"], output_volume
                )

        return SampledTimeSeries(added_data, sample_volumes)

    worker_count = (
        min(jobs, params[0].repetitions) if jobs > 0 else params[0].repetitions
    )
    parallel_data: list[dict[str, list[float]]] = Parallel(
        n_jobs=worker_count, prefer="threads"
    )(  # pyright: ignore[reportAssignmentType]  # joblib returns Any
        delayed(__single_run)(i) for i in range(params[0].repetitions)
    )

    if not parallel_data:
        raise SimulationError(
            "The parallel model has not produced an output. "
            "Try adding ('sequential': True) to parameters"
        )

    return parallel_data


def __run_time_course(
    basico_model: Any,
    duration: float,
    params: RunSettings,
    index: int,
) -> pd.DataFrame:
    method = params.simulation_method.lower()
    if (
        params.with_events or params.conditional_duration is not None
    ) and method == "stochastic":
        method = "directmethod"

    kargs: dict[str, Any] = {
        "model": basico_model,
        "method": method,
        "start_time": params.start_time,
        "r_tol": params.r_tol,
        "a_tol": params.a_tol,
        "output_event": params.output_event,
    }

    if params.seeds is not None:
        kargs["use_seed"] = True
        kargs["seed"] = params.seeds[index]

    if params.step_size is not None:
        kargs["automatic"] = False
        kargs["step_number"] = int(duration / params.step_size)

    return basico.run_time_course(duration, **kargs)


def reformat_time_series(
    data: pd.DataFrame,
) -> dict[str, list[float]]:
    """Convert a BasiCO DataFrame to a plain dict of lists."""
    data_dict: dict[str, list[float]] = {"Time": data.index.tolist()}

    for key in data:
        data_dict[ConcreteSpeciesId.from_sbml_id(key).to_display()] = list(data[key])

    return data_dict


def _through_first_event(
    data: dict[str, list[float]], flag_name: str
) -> dict[str, list[float]] | None:
    """Return all columns through the first positive flag, or None to continue."""
    for count, flag in enumerate(data[flag_name], start=1):
        if flag > 0:
            return {key: values[:count] for key, values in data.items()}
    return None


def _discrete_item_count(value: float, recover_integer: bool) -> int:
    """Recover a discrete source count, or truncate a continuous source amount."""
    return round(value) if recover_integer else int(value)


def _stage_seed_amount(
    value: float, source_method: str, target_method: str, target_uses_items: bool
) -> float:
    """Choose the seed in target substance units after the stage transfer."""
    if target_uses_items and is_discrete_method(target_method):
        return _discrete_item_count(value, is_discrete_method(source_method))
    return value


def __sbml_new_initial_values(
    data: dict[str, list[float]],
    model: CompiledModelDict,
    sim_para: RunSettings,
    previous_stage: RunSettings | None = None,
    source_model_context: Any = None,
) -> str:
    """Update this stage's private seed and serialize the same amounts to SBML."""
    species_for_sbml = model.species_for_sbml

    # BasiCO returns concentrations (amount/volume) when
    # hasOnlySubstanceUnits=False. Multiply by compartment volume
    # to recover amounts for species_for_sbml (used as initialAmount).
    # `data` comes from whichever model last produced it, which may differ
    # from `model` (the one being seeded) when concatenating simulations
    # with different volumes; the source context supplies its compartment volume.
    source = source_model_context or model.model_context
    _vol = source.resolved_volume_magnitude if source is not None else sim_para.volume

    target_method = sim_para.simulation_method.lower()
    # Conditional restarts continue the current stage.
    previous_method = (previous_stage or sim_para).simulation_method.lower()
    target_uses_items = (
        model.model_context is None or model.model_context.substance_unit is None
    )
    for key in data:
        if key == "Time":
            continue
        parts = key.split(".")
        sbml_key = ConcreteSpeciesId(
            base=parts[0], characteristics=tuple(parts[1:])
        ).to_sbml_id()
        if sbml_key not in species_for_sbml:
            continue
        try:
            final_val = list(data[key])[-1] * _vol
            if source_model_context is not None and model.model_context is not None:
                final_val *= amount_factor(source_model_context, model.model_context)
            species_for_sbml[sbml_key] = _stage_seed_amount(
                final_val, previous_method, target_method, target_uses_items
            )
        except KeyError:
            _logger.debug(
                "Species '%s' not found in species_for_sbml during "
                "initial value update; skipping",
                sbml_key,
            )

    if previous_stage is not None and END_FLAG_SPECIES_NAME in species_for_sbml:
        species_for_sbml[END_FLAG_SPECIES_NAME] = 0

    # Extract model_context if available (for proper SBML unit declarations)
    model_context = getattr(model, "model_context", None)

    return sbml_builder.build(
        SBMLModelData(
            species_for_sbml=species_for_sbml,
            parameters_for_sbml=model.parameters_for_sbml,
            reactions_for_sbml=model.reactions_for_sbml,
            events_for_sbml=model.events_for_sbml,
            assignments_for_sbml=model.assignments_for_sbml,
        ),
        model_context=model_context,
    )


def _merge_sample_volumes(
    previous: list[float], merged_time: list[float], volume: float
) -> list[float]:
    """Assign the current volume to exactly the rows appended by the stage merge."""
    return previous + [volume] * (len(merged_time) - len(previous))


def _merge_stage_column(
    previous: list[float], stage: list[float], previous_size: int, start: int, kept: int
) -> list[float]:
    """Pad a new species with zeros and carry a missing species forward."""
    prefix = previous if previous else [0.0] * previous_size
    last = previous[-1] if previous else 0.0
    return prefix + (stage[start:] if stage else [last] * kept)


def __add_simulations_data(
    added_data: dict[str, list[float]],
    reformatted_data: dict[str, list[float]],
) -> dict[str, list[float]]:
    """Append a stage, keeping the previous sample at a shared boundary."""
    previous_time = added_data.get("Time", [])
    stage_time = reformatted_data["Time"]
    start = 1 if previous_time and stage_time and stage_time[0] == 0 else 0
    offset = previous_time[-1] if previous_time else 0.0
    kept_time = stage_time[start:]
    times = previous_time + [t + offset for t in kept_time]
    return {
        key: times
        if key == "Time"
        else _merge_stage_column(
            added_data.get(key, []),
            reformatted_data.get(key, []),
            len(previous_time),
            start,
            len(kept_time),
        )
        for key in added_data | reformatted_data
    }


def __remap_species(
    data: dict[str, Any],
    mapping: dict[str, list[str]],
    species_not_mapped: dict[str, float],
) -> dict[str, Any]:
    mapped_data: dict[str, Any] = {"Time": data["Time"]}
    T = range(len(data["Time"]))  # noqa: N806  # legacy DSL variable convention

    # copy over all unmapped ones
    for k in data:  # noqa: PLC0206  # iterating dict keys directly
        mapped_data[k] = data[k]

    dot_species_not_mapped: dict[str, float] = {}
    for key in species_not_mapped:  # noqa: PLC0206  # iterating dict keys directly
        dot_key = ConcreteSpeciesId.from_sbml_id(key).to_display()
        dot_species_not_mapped[dot_key] = species_not_mapped[key]

    # 1st pass with sum mappings
    for group in mapping:  # noqa: PLC0206  # iterating dict keys directly
        the_mapping = mapping[group]
        mapped_data[group] = []

        try:
            # check if is a list -> sum
            if isinstance(the_mapping, list):
                this_run: list[float] = []
                runs_not_returned_by_basico: dict[str, list[float]] = {}
                for t in T:
                    mapping_sum: float = 0
                    for spe in the_mapping:
                        try:
                            mapping_sum = mapping_sum + data[spe][t]
                        except KeyError:
                            mapping_sum = mapping_sum + dot_species_not_mapped[spe]
                            try:
                                runs_not_returned_by_basico[spe] += [
                                    dot_species_not_mapped[spe]
                                ]
                            except KeyError:
                                runs_not_returned_by_basico[spe] = [
                                    dot_species_not_mapped[spe]
                                ]
                    this_run.append(mapping_sum)
                for spe in runs_not_returned_by_basico:  # noqa: PLC0206
                    mapped_data[spe] = runs_not_returned_by_basico[spe]
                mapped_data[group] = this_run

        except IndexError as e:
            raise SimulationError(
                f'run: remap_species: error when remapping "{the_mapping}".'
                + "Possible fix: All runs must have the same time"
            ) from e

        except TypeError as e:
            _logger.warning(
                "Copasi removes A >> A species from"
                " reaction calculations and does"
                " not provide an output"
            )
            _logger.warning(
                "Please check the output data to see if this is the problem"
            )
            raise SimulationError(
                "TypeError while mapping simulation results. "
                "This may be caused by A >> A identity reactions."
            ) from e

    return mapped_data
