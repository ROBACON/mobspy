"""Build execution plans without modifying source models or configuration."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import replace
from itertools import product
from typing import Any

from mobspy.constants import SBML_LOCATION
from mobspy.exceptions import ParameterError
from mobspy.types import ConcreteModel, ExecutionPlan, RunSettings, SpeciesDict
from mobspy.units.parameters import (
    assign_initial_amounts,
    initial_amounts,
    selected_binding,
)


def build_execution_plan(
    models: Sequence[ConcreteModel], parameters: Sequence[dict[str, Any]]
) -> ExecutionPlan:
    """Expand shared parameters into independent compiled model variants."""
    names, options = _sweep_options(models)
    stages, settings = _plan_stages(models, parameters)
    return _expand_plan(names, options, stages, settings)


def _sweep_options(
    models: Sequence[ConcreteModel],
) -> tuple[list[str], dict[str, list[int | float]]]:
    values: dict[str, list[int | float]] = {}
    for model in models:
        for name, info in model.parameters_used.items():
            raw = info.object.value if info.object is not None else info.values
            options = raw if isinstance(raw, list) else [raw]
            if not options:
                raise ParameterError(f"Parameter {name!r} has an empty sweep")
            if name in values and values[name] != options:
                raise ParameterError(
                    f"Shared parameter {name!r} has different values across stages"
                )
            values[name] = list(options)
    return sorted(values), values


def _plan_stages(
    models: Sequence[ConcreteModel], parameters: Sequence[dict[str, Any]]
) -> tuple[list[tuple[ConcreteModel, str]], tuple[RunSettings, ...]]:
    stages = [
        (
            model,
            params.get("rate_type") or params.get("simulation_method", "deterministic"),
        )
        for model, params in zip(models, parameters, strict=True)
    ]
    settings = tuple(RunSettings.from_parameters(p) for p in parameters)
    return stages, settings


def _expand_plan(
    names: list[str],
    options: dict[str, list[int | float]],
    stages: list[tuple[ConcreteModel, str]],
    settings: tuple[RunSettings, ...],
) -> ExecutionPlan:
    axes = [range(len(options[name])) for name in names]
    runs = [
        _plan_run(stages, dict(zip(names, indices, strict=True)), options)
        for indices in product(*axes)
    ]
    return ExecutionPlan(
        models=tuple(chain for chain, _ in runs),
        settings=settings,
        parameter_values=tuple(report for _, report in runs),
    )


def _plan_run(
    stages: list[tuple[ConcreteModel, str]],
    selected: dict[str, int],
    options: dict[str, list[int | float]],
) -> tuple[tuple[ConcreteModel, ...], dict[str, int | float]]:
    chain = tuple(_with_parameters(model, selected, mode) for model, mode in stages)
    report = {name: options[name][index] for name, index in selected.items()}
    return chain, report


def _with_parameters(
    model: ConcreteModel, selected: dict[str, int], rate_type: str
) -> ConcreteModel:
    species = SpeciesDict(model.species)
    parameters = dict(model.parameters)
    for name, info in model.parameters_used.items():
        values = info.values if isinstance(info.values, list) else [info.values]
        index = selected[name]
        if SBML_LOCATION in info.used_in:
            unit = parameters.get(name, (0, "dimensionless"))[1]
            parameters[name] = selected_binding(values, index, unit)
        targets = info.used_in - {SBML_LOCATION}
        if targets:
            amounts = info.initial_amounts
            if amounts is None:
                # Concrete models constructed without compiled initial-amount metadata.
                quantity = info.object if info.object is not None else values[index]
                volume = model.parameters.get("volume", (1, "dimensionless"))[0]
                amounts = initial_amounts(
                    quantity,
                    volume,
                    None,
                    model.unit_context,
                    "deterministic" if rate_type == "lsoda" else rate_type,
                )
                if info.object is None:
                    index = 0
            assign_initial_amounts(species, targets, amounts, index)
    return replace(model, species=species, parameters=parameters)
