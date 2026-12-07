"""Scalar unit conversions after Pint has resolved the explicit dimensions."""

from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from pint import Quantity, Unit


def population_unit(
    substance_unit: Unit | None,
    particle: Unit,
    volume_unit: Unit,
    molar: bool,
    density: bool,
) -> Unit:
    """Native unit for an explicitly unit-bearing population, on input and output."""
    amount = particle if substance_unit is None else substance_unit
    numerator = amount if molar else amount / particle
    return numerator / volume_unit if density else numerator


def native_population(
    quantity: Quantity,
    substance_unit: Unit | None,
    particle: Unit,
    volume_unit: Unit,
    volume: float,
) -> float:
    """Convert either representation to the amount used to initialize the solver."""
    dims = quantity.dimensionality
    density = "[length]" in dims
    target = population_unit(
        substance_unit, particle, volume_unit, "[substance]" in dims, density
    )
    value = quantity.to(target).magnitude
    return value * volume if density else value  # type: ignore[no-any-return]


def rate_target(
    time: Unit, volume: Unit, amount: Unit, order: int, count_basis: bool
) -> Unit:
    """Native unit for the explicit dimensions of a mass-action coefficient."""
    return amount / time if count_basis else (volume / amount) ** (order - 1) / time


def parameter_target(  # noqa: PLR0913  # Each native unit has its own power.
    time: Unit,
    volume: Unit,
    amount: Unit,
    time_power: float,
    volume_power: float,
    substance_power: float,
) -> Unit:
    """Native unit of a parameter with the given dimensional powers."""
    return time**time_power * volume**volume_power * amount**substance_power


def count_rate_basis(order: int, inverse_time: bool, amount_per_time: bool) -> bool:
    """An explicit amount per time is a count law only for a source."""
    return inverse_time or (order == 0 and amount_per_time)


def particle_rate_factor(particles_per_amount: float, order: int) -> float:
    """Supply the implicit particle power of a rate in a substance-based model."""
    return particles_per_amount ** (order - 1)


def literal_rate_value(
    magnitude: float, factor: float, order: int, moles_to_items: bool, avogadro: float
) -> float:
    """Convert the explicit mole power once for a literal in an item model."""
    if moles_to_items:
        factor = factor * avogadro ** (1 - order)
    return magnitude * factor


def bound_value(
    magnitude: float, substance_power: float, item_model: bool, avogadro: float
) -> float:
    """Bind the explicit substance dimension once, including for non-rate parameters."""
    return magnitude * (avogadro**substance_power if item_model else 1)


def scaled_reference(expression: str, factor: float) -> str:
    """Apply the remaining use-site scale to a bound parameter or expression."""
    return expression if factor == 1 else f"(({expression}) * {factor})"
