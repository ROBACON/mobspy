"""Model units shared by the SBML and Antimony writers."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

import libsbml

from mobspy.units.validation import real_magnitude

if TYPE_CHECKING:
    from pint import Quantity

    from mobspy.units.model_context import ModelUnitContext


@dataclass(frozen=True)
class UnitComponent:
    """One SBML unit factor, interpreted as (multiplier * kind) ** exponent."""

    kind: str
    multiplier: float
    exponent: int

    def antimony(self) -> str:
        base = self.kind if self.multiplier == 1 else f"({self.multiplier} {self.kind})"
        return base if self.exponent == 1 else f"{base}^{self.exponent}"


def unit_components(
    kind: str, scale: float, power: int, direction: int
) -> list[UnitComponent]:
    """Encode (scale * kind**power)**direction. Reciprocal units use direction -1."""
    if power == 1:
        return [UnitComponent(kind, scale, direction)]
    return [
        UnitComponent("dimensionless", scale, direction),
        UnitComponent(kind, 1.0, power * direction),
    ]


@dataclass(frozen=True)
class ExportUnit:
    sbml_id: str
    antimony_id: str
    components: list[UnitComponent]

    def write_sbml(self, model: Any) -> None:
        if libsbml.UnitKind_isValidUnitKindString(
            self.sbml_id, model.getLevel(), model.getVersion()
        ):
            return
        definition = model.createUnitDefinition()
        definition.setId(self.sbml_id)
        for component in self.components:
            unit = definition.createUnit()
            unit.setKind(libsbml.UnitKind_forName(component.kind))
            unit.setMultiplier(component.multiplier)
            unit.setScale(0)
            unit.setExponent(component.exponent)

    def antimony(self) -> str:
        factors = " * ".join(c.antimony() for c in self.components)
        return f"    unit {self.antimony_id} = {factors}\n"


def clock_units(clock: str, native: Quantity) -> tuple[ExportUnit, ExportUnit]:
    """Bind the model clock and its reciprocal to the same Pint conversion."""
    seconds = float(native.to("second").magnitude)
    rate = f"per_{clock}"
    return (
        ExportUnit(clock, "time_unit", unit_components("second", seconds, 1, 1)),
        ExportUnit(rate, rate, unit_components("second", seconds, 1, -1)),
    )


def spatial_components(native: Quantity, dimension: int) -> list[UnitComponent]:
    """The scale of a whole area or volume already includes the length power."""
    if dimension == 3:  # noqa: PLR2004  # Litres measure three-dimensional space.
        return unit_components("litre", float(native.to("liter").magnitude), 1, 1)
    return unit_components(
        "metre", float(native.to(f"meter ** {dimension}").magnitude), dimension, 1
    )


def export_units(context: ModelUnitContext) -> list[ExportUnit]:
    """Resolve the scale of one whole native unit with Pint, once per definition."""
    clock = context.get_sbml_time_units_id()
    amount = context.get_sbml_substance_units_id()
    if context.substance_unit is None:
        substance = unit_components("item", 1.0, 1, 1)
    else:
        moles = float((1 * context.substance_unit).to("mole").magnitude)
        substance = unit_components("mole", moles, 1, 1)

    size = 1 * context.volume_unit
    dimension = int(real_magnitude(size.dimensionality["[length]"]))
    spatial_id = context.get_sbml_volume_units_id()
    spatial_name = {1: "length", 2: "area", 3: "volume"}.get(dimension, spatial_id)
    return [
        *clock_units(clock, 1 * context.time_unit),
        ExportUnit(amount, "substance", substance),
        ExportUnit(spatial_id, spatial_name, spatial_components(size, dimension)),
    ]
