"""
Model generation module: SBML and Antimony export from compiled MobsPy models.

Provides the ModelGenerationMixin class that adds generate_sbml(), generate_antimony(),
and compose_sbml() capabilities to the Simulation class.
"""

from __future__ import annotations

import re
from dataclasses import replace
from random import randint as rd_randint
from typing import TYPE_CHECKING, Any

from mobspy.exceptions import SBMLError
from mobspy.mobspy_logging import get_logger
from mobspy.sbml.builder import build as sbml_build
from mobspy.types import (
    ConcreteModel,
    EventData,
    ReactionData,
    SBMLModelData,
    SpeciesDict,
)
from mobspy.units.export import export_units
from mobspy.units.model_context import ModelUnitContext

if TYPE_CHECKING:
    from mobspy.types import (
        CompiledModelDict,
        ParameterSweepList,
        SBMLModelDict,
        SimulationBackend,
        SimulationParameters,
    )

_logger = get_logger(__name__)


def _antimony_units(sbml_data: SBMLModelDict) -> tuple[str, dict[str, str]]:
    definitions = export_units(sbml_data.model_context or ModelUnitContext())
    # Antimony shares a namespace between unit definitions and model symbols.
    symbols = set(sbml_data.species_for_sbml) | set(sbml_data.parameters_for_sbml)
    symbols.update(sbml_data.reactions_for_sbml)
    symbols.update(sbml_data.events_for_sbml)
    aliases = {}
    declarations = []
    for unit in definitions:
        name = unit.antimony_id
        declaration = unit
        if name == unit.sbml_id and name in symbols:
            while name in symbols:
                name = "_" + name
            declaration = replace(unit, antimony_id=name)
        aliases[unit.sbml_id] = name
        declarations.append(declaration.antimony())
        symbols.add(name)
    return "".join(declarations) + "    unit extent = substance\n", aliases


def _antimony_species_block(sbml_data: SBMLModelDict, units: dict[str, str]) -> str:
    """Initialize each species by amount in the compiled compartment."""
    parameters = sbml_data.parameters_for_sbml
    size, unit = parameters.get("volume", parameters.get("_vol", (1, "dimensionless")))
    lines = [f"    compartment c1 = {size}\n", f"    c1 has {units.get(unit, unit)}\n"]
    for name, amount in sbml_data.species_for_sbml.items():
        lines.append(f"    species {name} in c1\n")
        lines.append(f"    {name} = {amount} / c1\n")
    return "".join(lines)


def _antimony_parameter(
    name: str, magnitude: float, unit: str, aliases: dict[str, str]
) -> str:
    label = aliases.get(unit, unit)
    return f"    {name} = {magnitude} {label}\n"


def _antimony_parameters_block(sbml_data: SBMLModelDict, units: dict[str, str]) -> str:
    return "".join(
        _antimony_parameter(name, value, unit, units)
        for name, (value, unit) in sbml_data.parameters_for_sbml.items()
        if name != "volume"
    )


def _antimony_assignments_block(sbml_data: SBMLModelDict) -> str:
    """Format assignment rules for Antimony."""
    result = ""
    if sbml_data.assignments_for_sbml:
        for assign_data in sbml_data.assignments_for_sbml.values():
            result += f"    {assign_data.species} := {assign_data.expression}\n"
    return result


def _antimony_side(terms: list[tuple[float | int, str]]) -> str:
    return " + ".join(f"{coefficient} {species}" for coefficient, species in terms)


def _antimony_equation(reaction: ReactionData) -> str:
    reactants = _antimony_side(reaction.reactants)
    products = _antimony_side(reaction.products)
    return f"{reactants} => {products}"


def _antimony_reactions_block(sbml_data: SBMLModelDict) -> str:
    """Format reactions for Antimony."""
    return "".join(
        f"    {name}: {_antimony_equation(reaction)}; {reaction.kinetics}\n"
        for name, reaction in sbml_data.reactions_for_sbml.items()
    )


def _antimony_event(name: str, event: EventData) -> str:
    assignments = ", ".join(
        f"{target} = ({value})" for target, value in event.assignments
    )
    return (
        f"    {name}: at ({event.delay}) after ({event.trigger}), "
        f"t0=false, persistent=false, fromTrigger=false: {assignments}\n"
    )


def _antimony_events_block(sbml_data: SBMLModelDict) -> str:
    """Preserve the trigger, delay and execution-time assignments of each SBML event."""
    return "".join(
        _antimony_event(name, event)
        for name, event in sbml_data.events_for_sbml.items()
    )


def _compose_reactions(
    new_sbml_file: SBMLModelDict,
    i: int,
    flag_species_name: str,
    current_sbml_reaction: dict[str, ReactionData],
) -> None:
    """Gate each reaction's kinetics by the flag species for simulation *i*."""
    for reaction in current_sbml_reaction.values():
        new_reaction = ReactionData(
            reactants=reaction.reactants,
            products=reaction.products,
            kinetics="0"
            if reaction.kinetics == "0"
            else (
                "("
                + re.sub(r"\bvolume\b", f"_vol{i}", reaction.kinetics)
                + ") * "
                + flag_species_name
            ),
        )
        reaction_number = len(new_sbml_file.reactions_for_sbml)
        new_sbml_file.reactions_for_sbml["reaction_" + str(reaction_number)] = (
            new_reaction
        )


def _compose_parameters(
    new_sbml_file: SBMLModelDict,
    sim_index: int,
    sim_sbml: CompiledModelDict,
) -> None:
    """Copy parameters into the composite model.

    Renames volume per simulation index.
    """
    for par in sim_sbml.parameters_for_sbml:
        if par == "volume":
            new_sbml_file.parameters_for_sbml["_vol" + str(sim_index)] = (
                sim_sbml.parameters_for_sbml[par]
            )
        else:
            new_sbml_file.parameters_for_sbml[par] = sim_sbml.parameters_for_sbml[par]


def generate_sbml_strings(
    sbml_data_list: list[list[Any]],
) -> list[str]:
    """Generate SBML XML strings from compiled model data.

    Standalone function that does not require a Simulation instance.

    Args:
        sbml_data_list: Nested list of SBMLModelData (parameter sweeps).

    Returns:
        List of SBML XML strings.
    """
    results: list[str] = []
    for parameter_sweep in sbml_data_list:
        for sbml_data in parameter_sweep:
            model_ctx = getattr(sbml_data, "model_context", None)
            results.append(
                sbml_build(
                    SBMLModelData(
                        species_for_sbml=sbml_data.species_for_sbml,
                        parameters_for_sbml=sbml_data.parameters_for_sbml,
                        reactions_for_sbml=sbml_data.reactions_for_sbml,
                        events_for_sbml=sbml_data.events_for_sbml,
                        assignments_for_sbml=sbml_data.assignments_for_sbml,
                    ),
                    model_context=model_ctx,
                )
            )
    return results


def generate_antimony_strings(
    sbml_data_list: list[list[Any]],
    model_name: str | None = None,
) -> list[str]:
    """Generate Antimony model strings from compiled model data.

    Standalone function that does not require a Simulation instance.

    Args:
        sbml_data_list: Nested list of SBMLModelData (parameter sweeps).
        model_name: Optional model name (random if None).

    Returns:
        List of Antimony model strings.
    """
    results: list[str] = []
    for parameter_sweep in sbml_data_list:
        for sbml_data in parameter_sweep:
            if model_name is None:
                antimony_model = f"model mobspy_{rd_randint(0, 100000)} \n"  # noqa: S311  # non-crypto random
            else:
                antimony_model = f"model {model_name} \n"

            declarations, units = _antimony_units(sbml_data)
            antimony_model += declarations
            antimony_model += _antimony_species_block(sbml_data, units)
            antimony_model += _antimony_parameters_block(sbml_data, units)
            antimony_model += _antimony_assignments_block(sbml_data)
            antimony_model += _antimony_reactions_block(sbml_data)
            antimony_model += _antimony_events_block(sbml_data)
            antimony_model += "end"
            results.append(antimony_model)
    return results


def _compiled_model_to_concrete(
    model_data: CompiledModelDict | SBMLModelData,
) -> ConcreteModel:
    """Convert a CompiledModel or SBMLModelData to a ConcreteModel."""
    return ConcreteModel(
        species=SpeciesDict(model_data.species_for_sbml),
        parameters=dict(model_data.parameters_for_sbml),
        reactions=dict(model_data.reactions_for_sbml),
        events=dict(model_data.events_for_sbml),
        assignments=dict(model_data.assignments_for_sbml),
        unit_context=getattr(model_data, "model_context", None),
    )


class ModelGenerationMixin:
    """Mixin providing SBML and Antimony model generation for Simulation."""

    # Attributes provided by Simulation
    sbml_data_list: ParameterSweepList
    if TYPE_CHECKING:

        @property
        def _list_of_parameters(self) -> list[SimulationParameters]: ...
        @property
        def _backend(self) -> SimulationBackend: ...
        @property
        def _species_for_sbml(self) -> dict[str, Any] | None: ...

    def compile(self, verbose: bool = True) -> Any:
        """Provided by Simulation at runtime."""
        ...

    def _assemble_multi_simulation_structure(self) -> None:
        """Provided by Simulation at runtime."""
        ...

    def compose_sbml(self) -> list[list[SBMLModelDict]]:
        """Merge concatenated simulations into single SBML models using flag species."""
        self._check_compose_convertible()

        return [
            [self._compose_single_chain(multi_sims)]
            for multi_sims in self.sbml_data_list
        ]

    def _check_compose_convertible(self) -> None:
        """Raise if the simulation chain cannot be composed into a single SBML."""
        if len(self._list_of_parameters) == 1:
            raise SBMLError(
                "Single simulations cannot generate a composed sbml or antimony string"
            )
        first = self.sbml_data_list[0][0]
        for model in self.sbml_data_list[0][1:]:
            if model.model_context != first.model_context:
                raise SBMLError(
                    "A single composed export requires identical units and volumes. "
                    "Use generate_sbml() for individual stages or run() to convert "
                    "units between stages."
                )
            if model.assignments_for_sbml != first.assignments_for_sbml:
                raise SBMLError(
                    "A single composed export requires identical assignment rules "
                    "across stages. Export the stages separately."
                )
        for i in range(len(self._list_of_parameters)):
            if self._list_of_parameters[i]["_end_condition"] is not None:
                raise SBMLError(
                    "Composite Simulations with conditional "
                    "duration cannot be converted to "
                    "sbml or antimony"
                )

    def _compose_single_chain(
        self, multi_sims: list[CompiledModelDict]
    ) -> SBMLModelDict:
        """Compose one chain of simulations into a single SBML model."""
        new_sbml_file: SBMLModelDict = SBMLModelData()
        initial_sim = multi_sims[0]

        new_sbml_file.species_for_sbml = dict(initial_sim.species_for_sbml)
        _compose_parameters(new_sbml_file, 0, initial_sim)
        new_sbml_file.parameters_for_sbml["volume"] = initial_sim.parameters_for_sbml[
            "volume"
        ]
        new_sbml_file.model_context = initial_sim.model_context
        new_sbml_file.assignments_for_sbml = dict(initial_sim.assignments_for_sbml)
        _compose_reactions(new_sbml_file, 0, "_SFS_0", initial_sim.reactions_for_sbml)
        self._compose_event(
            new_sbml_file,
            "_SFS_0",
            "_SFS_1",
            0,
            self._list_of_parameters[0]["duration"],
            initial_sim,
        )

        # Carry over user-defined events from the initial simulation,
        # gated by _SFS_0
        for ev_name, ev_data in initial_sim.events_for_sbml.items():
            if ev_name == "end_event":
                continue
            gate = f"(({ev_data.trigger}) && (_SFS_0 > 0))"
            gated_event = EventData(
                trigger=gate,
                delay=ev_data.delay,
                assignments=list(ev_data.assignments),
            )
            event_number = len(new_sbml_file.events_for_sbml)
            new_sbml_file.events_for_sbml["e" + str(event_number)] = gated_event

        self._compose_subsequent_sims(new_sbml_file, multi_sims)

        for i in range(len(multi_sims)):
            new_sbml_file.species_for_sbml["_SFS_" + str(i)] = 0
        new_sbml_file.species_for_sbml["_SFS_0"] = initial_sim.parameters_for_sbml[
            "volume"
        ][0]

        return new_sbml_file

    def _compose_event(  # noqa: PLR0913  # each param identifies a distinct composition element
        self,
        new_sbml_file: SBMLModelDict,
        pre_spe: str,
        next_spe: str,
        simulation_index: int,
        cul_duration: float | int,
        sim_sbml: CompiledModelDict,
    ) -> None:
        """Create a time- or condition-triggered event for the next simulation phase."""
        transition_assignments: list[tuple[str, str | int | float]] = [
            (pre_spe, 0),
            (next_spe, 1),
        ]
        if self._list_of_parameters[simulation_index]["_end_condition"] is None:
            event_name = "e" + str(len(new_sbml_file.events_for_sbml))
            event = EventData(
                trigger="true",
                delay=cul_duration,
                assignments=transition_assignments,
            )
            new_sbml_file.events_for_sbml[event_name] = event
        else:
            end_event = sim_sbml.events_for_sbml.get("end_event")
            if end_event is None:
                raise SBMLError(
                    "Expected 'end_event' not found in simulation "
                    f"with end condition at index {simulation_index}"
                )
            event_name = "e" + str(len(new_sbml_file.events_for_sbml))
            event = EventData(
                trigger=end_event.trigger,
                delay=0,
                assignments=transition_assignments,
            )
            new_sbml_file.events_for_sbml[event_name] = event

    def _compose_a_sim(  # noqa: PLR0913  # complex function signature
        self,
        new_sbml_file: SBMLModelDict,
        i: int,
        sim_sbml: CompiledModelDict,
        pre_spe: str,
        next_spe: str,
        cul_duration: float | int,
        skip_end_event: bool,
    ) -> None:
        """Integrate one simulation's components into the composite model."""
        _compose_parameters(new_sbml_file, i, sim_sbml)
        offset = cul_duration - self._list_of_parameters[i]["duration"]
        shifted_reactions = {
            name: ReactionData(
                reactants=reaction.reactants,
                products=reaction.products,
                kinetics=re.sub(r"\btime\b", f"(time - {offset})", reaction.kinetics),
            )
            for name, reaction in sim_sbml.reactions_for_sbml.items()
        }
        _compose_reactions(new_sbml_file, i, pre_spe, shifted_reactions)
        if not skip_end_event:
            self._compose_event(
                new_sbml_file, pre_spe, next_spe, i, cul_duration, sim_sbml
            )

        for spe in sim_sbml.species_for_sbml:
            if spe[0] == "_" or spe in new_sbml_file.species_for_sbml:
                continue
            # Existing species retain the preceding stage's final amount.
            # Only species introduced at this stage receive their initial amount.
            volume = sim_sbml.parameters_for_sbml["volume"][0]
            new_count = sim_sbml.species_for_sbml[spe] / volume
            if spe not in new_sbml_file.species_for_sbml:
                new_sbml_file.species_for_sbml[spe] = 0
            event_number = len(new_sbml_file.events_for_sbml)
            spe_event = EventData(
                trigger=f"_SFS_{i!s} > 0",
                delay=0,
                assignments=[(spe, new_count)],
            )
            new_sbml_file.events_for_sbml["e" + str(event_number)] = spe_event

        # Carry over user-defined events from subsequent simulations,
        # gated by the simulation's flag species
        for ev_name, ev_data in sim_sbml.events_for_sbml.items():
            if ev_name == "end_event":
                continue
            trigger = re.sub(r"\btime\b", f"(time - {offset})", ev_data.trigger)
            gate = f"(({trigger}) && (_SFS_{i!s} > 0))"
            gated_event = EventData(
                trigger=gate,
                delay=ev_data.delay,
                assignments=list(ev_data.assignments),
            )
            event_number = len(new_sbml_file.events_for_sbml)
            new_sbml_file.events_for_sbml["e" + str(event_number)] = gated_event

    def _compose_subsequent_sims(
        self,
        new_sbml_file: SBMLModelDict,
        multi_sims: list[CompiledModelDict],
    ) -> None:
        """Iterate over all simulations after the first and compose them."""
        cul_duration: float | int = 0
        skip_end_event = False
        for i, sim_sbml in enumerate(multi_sims):
            if i == 0:
                cul_duration = self._list_of_parameters[i]["duration"]
                continue
            cul_duration = cul_duration + self._list_of_parameters[i]["duration"]
            if i == len(multi_sims) - 1:
                skip_end_event = True

            pre_spe = "_SFS_" + str(i)
            next_spe = "_SFS_" + str(i + 1)
            self._compose_a_sim(
                new_sbml_file,
                i,
                sim_sbml,
                pre_spe,
                next_spe,
                cul_duration,
                skip_end_event,
            )

    def parse_volume_name_for_antimony(self) -> list[list[SBMLModelDict]]:
        """Rename 'volume' to '_vol' in reaction kinetics for Antimony compatibility."""
        new_sims = []
        for multi_sims in self.sbml_data_list:
            chain = []
            for sim_sbml in multi_sims:
                parameters = dict(sim_sbml.parameters_for_sbml)
                parameters["_vol"] = parameters.pop("volume")
                reactions = {
                    name: ReactionData(
                        reactants=reaction.reactants,
                        products=reaction.products,
                        kinetics=re.sub(r"\bvolume\b", "_vol", reaction.kinetics),
                    )
                    for name, reaction in sim_sbml.reactions_for_sbml.items()
                }
                chain.append(
                    SBMLModelData(
                        species_for_sbml=dict(sim_sbml.species_for_sbml),
                        parameters_for_sbml=parameters,
                        model_context=sim_sbml.model_context,
                        reactions_for_sbml=reactions,
                        events_for_sbml=dict(sim_sbml.events_for_sbml),
                        assignments_for_sbml=dict(sim_sbml.assignments_for_sbml),
                    )
                )
            new_sims.append(chain)
        return new_sims

    def generate_sbml(self, compose: bool = False) -> list[str]:
        """Generate SBML strings from the current stored models.

        Args:
            compose: Join composite simulations into a single SBML.

        Returns:
            List of SBML XML strings.
        """
        if self._species_for_sbml is None:
            self.compile(verbose=False)
        self._assemble_multi_simulation_structure()

        data = self.compose_sbml() if compose else self.sbml_data_list
        results: list[str] = []
        for parameter_sweep in data:
            for model_data in parameter_sweep:
                concrete = _compiled_model_to_concrete(model_data)
                results.append(self._backend.generate_model(concrete))
        return results

    def generate_antimony(
        self, compose: bool = False, model_name: str | None = None
    ) -> list[str]:
        """Generate Antimony model strings from the current stored models.

        Args:
            compose: Join composite simulations into a single SBML.
            model_name: Desired name of the model.
        """
        if self._species_for_sbml is None:
            self.compile(verbose=False)
        self._assemble_multi_simulation_structure()

        data = self.compose_sbml() if compose else self.parse_volume_name_for_antimony()
        return generate_antimony_strings(data, model_name=model_name)
