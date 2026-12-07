"""
mobspy.results.process_data.py

Handles converting the output data from a simulation into desired-units or concentration
"""

from __future__ import annotations

from bisect import bisect_left
from collections.abc import Mapping, Sequence
from itertools import accumulate, pairwise
from typing import Any

from scipy.constants import N_A

from mobspy.exceptions import SimulationError
from mobspy.types import SampledTimeSeries
from mobspy.units.registry import u


def extract_time_and_volume_list(
    list_of_params: Sequence[Mapping[str, Any]],
) -> tuple[list[float], list[float], bool]:
    """Return volumes, cumulative end times, and whether change times are known."""
    volumes = [p["volume"] for p in list_of_params]
    ends = list(accumulate(p["duration"] for p in list_of_params))
    changes = [i for i, (old, new) in enumerate(pairwise(volumes)) if old != new]
    if not changes:
        return [volumes[0]], [ends[-1]], True
    # Conditional duration matters only if a later stage changes the volume.
    known = all(p["_end_condition"] is None for p in list_of_params[: changes[-1] + 1])
    return volumes, ends, known


def convert_data_to_desired_unit(  # noqa: PLR0913  # complex function signature
    data: dict[str, list[float]],
    time_list: list[float],
    volume_list: list[float],
    unit_x: str | None = None,
    unit_y: str | None = None,
    output_concentration: bool = False,
    model_context: Any = None,
) -> dict[str, list[float]]:
    """Converts the simulation output data from the MobsPy standard units
    to the desired units specified by the user

    Args:
        data: Resulting data from a MobsPy simulation execution.
        time_list: List of times where the volume changes (single simulation: only one).
        volume_list: List of volumes changes (single simulation: only one).
        unit_x: Unit that the user desires the time in, defaults to dimensionless
            (None).
        unit_y: Unit that the user desires the y axis to be in (Concentration or
            counts).
        output_concentration: Decide if output should be a concentration or count.


    Returns:
        Input data converted to the desired units.
    """
    ur = u.unit_registry_object
    converted_data = {key: list(values) for key, values in data.items()}

    if unit_x is not None:
        # BasiCO returns time in the SBML model's time unit
        time_unit = model_context.time_unit if model_context is not None else ur.second
        converted_data["Time"] = [
            (time * time_unit).to(unit_x).magnitude  # pyright: ignore[reportAttributeAccessIssue]  # pint method
            for time in data["Time"]
        ]

    if not output_concentration:
        # BasiCO/COPASI always reports species trajectories as a concentration
        # (amount / declared compartment volume), never as raw counts. Recover
        # counts by multiplying back by the volume at each point in time.
        converted_data = convert_concentration_to_counts(
            data, converted_data, volume_list, time_list
        )

    if unit_y is not None:
        _apply_unit_y_conversion(
            converted_data,
            unit_y,
            output_concentration,
            model_context,
            ur,
        )

    return converted_data


def _multiply_data_by_factor(
    converted_data: dict[str, list[float]],
    factor: float,
) -> None:
    """Scale all non-Time species data by a constant factor."""
    for key in list(converted_data):
        if key == "Time":
            continue
        converted_data[key] = [count * factor for count in converted_data[key]]


def _apply_unit_y_conversion(
    converted_data: dict[str, list[float]],
    unit_y: str,
    output_concentration: bool,
    model_context: Any,
    ur: Any,
) -> None:
    """Apply substance/concentration unit conversion on the y-axis data."""
    substance = model_context.substance_unit if model_context is not None else None
    volume = model_context.volume_unit if model_context is not None else ur.liter
    source = 1 * (substance if substance is not None else ur.dimensionless)
    target_is_molar = "[substance]" in ur.get_dimensionality(unit_y)
    if substance is None and target_is_molar:
        source *= ur.mole / N_A
    elif substance is not None and not target_is_molar:
        source *= N_A / ur.mole

    if output_concentration:
        source /= volume
    _multiply_data_by_factor(converted_data, source.to(unit_y).magnitude)


def convert_concentration_to_counts(
    data: dict[str, list[float]],
    converted_data: dict[str, list[float]],
    volume_list: list[float],
    time_list: list[float],
) -> dict[str, Any]:
    """
    Converts output data from concentration (as reported by BasiCO/COPASI) back to
    raw counts, according to the simulation volume.

    Args:
        data: Simulation data, expressed as concentration (amount / declared volume).
        converted_data: Data converted to requested units.
        volume_list: List of volumes of all simulations (more than one if concatenated).
        time_list: List of durations of each simulation (to check for respective volume
            in results).
    """
    if isinstance(data, SampledTimeSeries):
        volumes = data.sample_volumes
    else:
        volumes = _volumes_from_schedule(data["Time"], time_list, volume_list)
    return {
        key: converted_data["Time"]
        if key == "Time"
        else _sample_amounts(values, volumes)
        for key, values in data.items()
    }


def _sample_amounts(concentrations: list[float], volumes: list[float]) -> list[float]:
    return [c * v for c, v in zip(concentrations, volumes, strict=True)]


def _volumes_from_schedule(
    samples: list[float], ends: list[float], volumes: list[float]
) -> list[float]:
    """Compatibility for backends that return only a concentration table."""
    if len(volumes) == 1:
        return [volumes[0]] * len(samples)
    changes = {
        end
        for end, old, new in zip(ends[:-1], volumes[:-1], volumes[1:], strict=True)
        if old != new
    }
    if any(t == u and t in changes for t, u in pairwise(samples)):
        raise SimulationError(
            "Repeated samples at a volume change require per-row volumes "
            "from the backend (SampledTimeSeries)"
        )
    return [volumes[min(bisect_left(ends, t), len(volumes) - 1)] for t in samples]
