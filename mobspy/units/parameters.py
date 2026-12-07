"""Resolve symbolic parameter values without changing their declarations."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from pint import Quantity
from scipy.constants import N_A

from mobspy.dsl.mobspy_parameters import initial_quantity_options
from mobspy.exceptions import ParameterError
from mobspy.mobspy_logging import get_logger
from mobspy.units.handler import convert_counts, native_event_delay
from mobspy.units.model_context import ModelUnitContext
from mobspy.units.scaling import bound_value, parameter_target
from mobspy.units.validation import real_magnitude

if TYPE_CHECKING:
    from mobspy.dsl.mobspy_parameters import Internal_Parameter_Constructor


_logger = get_logger(__name__)


def _native_amounts(
    options: tuple[Any, ...],
    volume: float,
    dimension: int | None,
    context: ModelUnitContext | None,
) -> list[int | float]:
    return [convert_counts(option, volume, dimension, context) for option in options]


def _initial_amounts(
    native: list[int | float], rate_type: str, molar: bool
) -> list[int | float]:
    if rate_type == "deterministic" or molar:
        return native
    return [int(value) for value in native]


def initial_amounts(
    quantity: Any,
    volume: float,
    dimension: int | None,
    context: ModelUnitContext | None,
    rate_type: str,
) -> list[int | float]:
    """Bind each literal quantity once, in this stage's native substance units."""
    options = initial_quantity_options(quantity)
    native = _native_amounts(options, volume, dimension, context)
    amounts = _initial_amounts(
        native, rate_type, context is not None and context.substance_is_molar
    )
    if native != amounts:
        _logger.warning("The stochastic simulation truncates fractional item counts")
    return amounts


def assign_initial_amounts(
    species: dict[str, int | float],
    targets: set[str] | list[str],
    amounts: list[int | float],
    index: int,
) -> None:
    amount = amounts[index]
    for target in targets:
        species[target] = amount


def parameter_values(
    parameter: Internal_Parameter_Constructor,
    context: ModelUnitContext | None,
    *,
    counts: bool = False,
) -> list[float]:
    """Resolve a sweep into model units, or initial amounts for count bindings."""
    values = (
        list(parameter.value)
        if isinstance(parameter.value, (tuple, list))
        else [parameter.value]
    )
    if not values:
        raise ParameterError(f"Parameter {parameter.name!r} has an empty sweep")
    if counts:
        ctx = context or ModelUnitContext()
        return [
            real_magnitude(v)
            for v in _native_amounts(
                initial_quantity_options(parameter),
                ctx.resolved_volume_magnitude,
                ctx.dimension,
                ctx,
            )
        ]
    if not parameter.has_units():
        return [real_magnitude(value) for value in values]
    ctx = context or ModelUnitContext()
    quantities = [
        Quantity(value / parameter.conversion_factor, parameter.original_unit)
        for value in values
    ]
    return [parameter_magnitude(value, ctx) for value in quantities]


def _delay_binding(
    options: tuple[Any, ...], context: ModelUnitContext
) -> tuple[list[int | float], str]:
    return [
        native_event_delay(value, context) for value in options
    ], context.get_sbml_time_units_id()


def selected_binding(
    values: list[int | float], index: int, unit: str
) -> tuple[int | float, str]:
    """Select one native value while retaining its SBML unit."""
    return values[index], unit


def parameter_binding(
    parameter: Internal_Parameter_Constructor,
    context: ModelUnitContext | None,
    *,
    is_event_delay: bool,
) -> tuple[list[int | float], str]:
    """Bind the values and unit together for compilation and model updates."""
    if is_event_delay:
        return _delay_binding(
            initial_quantity_options(parameter), context or ModelUnitContext()
        )
    unit = (
        f"per_{context.get_sbml_time_units_id()}"
        if context is not None
        else "dimensionless"
    )
    return parameter_values(parameter, context), unit


def parameter_magnitude(value: Quantity, context: ModelUnitContext) -> float:
    """Express a physical scalar in the units used by a compiled expression."""
    dimensions = dict(value.dimensionality)
    if set(dimensions) - {"[time]", "[length]", "[substance]"}:
        raise ParameterError(f"Unsupported parameter dimensions: {value}")
    length = real_magnitude(dimensions.get("[length]", 0))
    substance = real_magnitude(dimensions.get("[substance]", 0))
    time = real_magnitude(dimensions.get("[time]", 0))
    if length and not context.dimension:
        raise ParameterError("A spatial parameter requires a spatial model")
    target = parameter_target(
        context.time_unit,
        context.volume_unit,
        context.substance_unit or context.time_unit._REGISTRY.mole,
        time,
        length / (context.dimension or 1),
        substance,
    )
    magnitude = real_magnitude(value.to(target).magnitude)
    return bound_value(magnitude, substance, context.substance_unit is None, N_A)
