"""Build and validate SBML events from user-defined triggers and assignments."""

from __future__ import annotations

from re import split as re_split
from typing import TYPE_CHECKING, Any

from mobspy.constants import ALL_CHAR
from mobspy.exceptions import EventError
from mobspy.types import CompilationContext, Delta, EventData, SimulationEventData
from mobspy.units.handler import convert_counts as uh_convert_counts
from mobspy.units.handler import native_event_delay
from mobspy.units.scaling import scaled_reference

if TYPE_CHECKING:
    from mobspy.types import ConcreteSpeciesId, EventsForSbml

from pint import Quantity

from mobspy.compiler.species_strings import (
    construct_all_species_ids as ssg_construct_all_species_ids,
)
from mobspy.compiler.species_strings import (
    construct_species_id as ssg_construct_species_id,
)
from mobspy.dsl.mobspy_parameters import (
    Internal_Parameter_Constructor as mp_Mobspy_Parameter,
)


def format_event_dictionary_for_sbml(  # noqa: PLR0913  # complex function signature
    species_for_sbml: dict[str, int | float],
    event_list: list[SimulationEventData],
    characteristics_to_object: dict[str, Any],
    meta_species_to_simulate: Any,
    parameters_in_events: set[mp_Mobspy_Parameter],
    ctx: CompilationContext,
) -> tuple[EventsForSbml, set[str]]:
    """
    Creates events_for_sbml dictionary for sbml file construction
    on the sbml_simulator/sbml_writer.py

    Args:
        species_for_sbml: {'species_string': count, ....}.
        event_list:  [{'species':'meta_species_object', 'characteristics':['list of
            characteristics'], 'quantity': number or pint object}.
        characteristics_to_object: {'characteristic':'meta_species_object', .....}.
        volume: Simulation volume for unit conversion.
        dimension: Dimension of the system 2D, 3D, 4D, e.


    Returns:
        Event dictionary for the sbml file construction.
    """
    species_in_events: set[str] = set()

    reformed_event_list = _build_reformed_event_list(
        event_list,
        characteristics_to_object,
        meta_species_to_simulate,
        parameters_in_events,
        ctx,
    )

    events_for_sbml = _assemble_events_for_sbml(
        reformed_event_list,
        species_for_sbml,
        species_in_events,
        parameters_in_events,
    )

    return events_for_sbml, species_in_events


def _build_reformed_event_list(
    event_list: list[SimulationEventData],
    characteristics_to_object: dict[str, Any],
    meta_species_to_simulate: Any,
    parameters_in_events: set[mp_Mobspy_Parameter],
    ctx: CompilationContext,
) -> list[SimulationEventData]:
    """Process events into reformed event list with resolved species keys."""
    reformed_event_list: list[SimulationEventData] = []

    for ev in event_list:
        if isinstance(ev.trigger, str) and ev.trigger != "true":
            raise EventError(
                f"Event trigger must be a condition object, got string: {ev.trigger!r}"
            )
        if not ev.event_counts:
            continue

        converted_time: Any = ev.event_time
        if isinstance(ev.event_time, (int, float, Quantity)):
            converted_time = native_event_delay(ev.event_time, ctx.model_context)

        event_dictionary: dict[str, int | float | str] = {}

        assert isinstance(ev.event_counts, list)  # noqa: S101  # compiler input before expansion
        _write_event_assignments(
            event_dictionary,
            ev.event_counts,
            characteristics_to_object,
            parameters_in_events,
            ctx,
        )

        if isinstance(ev.trigger, str):
            reformed_event_list.append(
                SimulationEventData(
                    event_time=converted_time,
                    event_counts=event_dictionary,
                    trigger=ev.trigger,
                )
            )
        else:
            for e in ev.trigger.operation:  # pyright: ignore[reportGeneralTypeIssues]
                if isinstance(e, dict) and e["object"] not in meta_species_to_simulate:
                    raise EventError(
                        f"Meta species {e['object']} was used"
                        " in an event but is not in the model"
                    )
            reformed_event_list.append(
                SimulationEventData(
                    event_time=converted_time,
                    event_counts=event_dictionary,
                    trigger=ev.trigger.generate_string(
                        characteristics_to_object, ctx, to_sort=True
                    ),
                )
            )

    return reformed_event_list


def _event_assignment_formula(
    species: str, value: str, per_volume: bool, volume: int | float, additive: bool
) -> str:
    """Assign a native concentration to an SBML species in compartment c1."""
    concentration = value if per_volume or volume == 1 else f"({value}/c1)"
    return f"({species}+{concentration})" if additive else concentration


def _event_assignment(
    species: str,
    quantity: Any,
    parameters: set[mp_Mobspy_Parameter],
    ctx: CompilationContext,
) -> str:
    if isinstance(quantity, str):
        # String expressions already use SBML species and parameter coordinates.
        for token in re_split(r", |-|!|\*|\+|/|\)|\(| ", quantity):
            name = token.strip()
            if name in ctx.parameter_exist:
                parameters.add(ctx.parameter_exist[name])
        return quantity

    additive = isinstance(quantity, Delta)
    value = quantity.value if additive else quantity
    if isinstance(value, mp_Mobspy_Parameter):
        parameters.add(value)
        units = Quantity(1, value.original_unit) if value.has_units() else 1
        # Validate the declared units even though the value remains symbolic.
        uh_convert_counts(units, 1, ctx.dimension, model_context=ctx.model_context)
        token = value.name
        if isinstance(units, Quantity) and ctx.model_context is not None:
            token = scaled_reference(
                token, ctx.model_context.particle_parameter_factor(units)
            )
    else:
        units = value
        # At unit volume this converts units while preserving an amount or
        # concentration's numerical basis. The renderer handles volume once.
        token = str(
            uh_convert_counts(value, 1, ctx.dimension, model_context=ctx.model_context)
        )
    per_volume = isinstance(units, Quantity) and "[length]" in units.dimensionality
    return _event_assignment_formula(species, token, per_volume, ctx.volume, additive)


def _event_targets(
    entry: dict[str, Any], wildcard: bool, characteristics_to_object: dict[str, Any]
) -> list[ConcreteSpeciesId]:
    if wildcard:
        return ssg_construct_all_species_ids(
            entry["species"],
            set(entry["characteristics"]) - {ALL_CHAR},
            characteristics_to_object,
        )
    return [
        ssg_construct_species_id(
            entry["species"], entry["characteristics"], characteristics_to_object
        )
    ]


def _write_event_assignments(
    assignments: dict[str, int | float | str],
    entries: list[dict[str, Any]],
    characteristics_to_object: dict[str, Any],
    parameters: set[mp_Mobspy_Parameter],
    ctx: CompilationContext,
) -> None:
    """Apply wildcard defaults first, then overwrite them with specific assignments."""
    for wildcard in (True, False):
        for entry in entries:
            if (ALL_CHAR in entry["characteristics"]) == wildcard:
                for species in _event_targets(
                    entry, wildcard, characteristics_to_object
                ):
                    key = species.to_sbml_id()
                    assignments[key] = _event_assignment(
                        key, entry["quantity"], parameters, ctx
                    )


def _assemble_events_for_sbml(
    reformed_event_list: list[SimulationEventData],
    species_for_sbml: dict[str, int | float],
    species_in_events: set[str],
    parameters_in_events: set[mp_Mobspy_Parameter],
) -> dict[str, EventData]:
    """Convert reformed events into the final events_for_sbml dict."""
    events_for_sbml: dict[str, EventData] = {}
    for i, event in enumerate(reformed_event_list):
        assert isinstance(event.event_counts, dict)  # noqa: S101  # type narrowing
        assignments: list[tuple[str, str | int | float]] = []
        for key in event.event_counts:
            if key in species_for_sbml:
                assignments.append((key, str(event.event_counts[key])))
                species_in_events.add(key)
            else:
                raise EventError(
                    f"Species '{key}' used in an event assignment "
                    "but it is not in the compiled model. "
                    "If using inheritance, list child species "
                    "explicitly in Simulation(), e.g. "
                    "Simulation(ChildA | ChildB) instead of "
                    "Simulation(Parent)."
                )

        assignments.sort()

        if isinstance(event.event_time, mp_Mobspy_Parameter):
            for par in event.event_time._parameter_set:
                parameters_in_events.add(par)

        events_for_sbml["e" + str(i)] = EventData(
            trigger=event.trigger,
            delay=str(event.event_time),
            assignments=assignments,
        )

    return events_for_sbml
