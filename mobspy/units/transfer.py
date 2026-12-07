"""Unit conversion between independently compiled simulation stages."""

from __future__ import annotations

from scipy.constants import N_A

from mobspy.constants import END_FLAG_SPECIES_NAME
from mobspy.types import RawTimeSeries
from mobspy.units.model_context import ModelUnitContext


def particles_per_amount(context: ModelUnitContext | None) -> float:
    """Number of particles in one native substance unit (one in an item model)."""
    if context is None or context.substance_unit is None:
        return 1.0
    return float((1 * context.substance_unit).to("mole").magnitude) * float(N_A)


def amount_factor(source: ModelUnitContext, target: ModelUnitContext) -> float:
    """Number of target substance units per source substance unit."""
    return particles_per_amount(source) / particles_per_amount(target)


def normalize_time_series(
    data: RawTimeSeries,
    source: ModelUnitContext | None,
    target: ModelUnitContext | None,
) -> RawTimeSeries:
    """Express a stage's native output in the first stage's unit system."""
    if source is None or target is None:
        return {name: list(values) for name, values in data.items()}
    time_factor = float((1 * source.time_unit).to(target.time_unit).magnitude)
    concentration_factor = amount_factor(source, target) * float(
        (1 * target.volume_unit).to(source.volume_unit).magnitude
    )
    return {
        name: [
            value * (time_factor if name == "Time" else concentration_factor)
            for value in values
        ]
        if name != END_FLAG_SPECIES_NAME
        else list(values)
        for name, values in data.items()
    }
