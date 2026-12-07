"""Type definitions for MobsPy.

Provides dataclasses and type aliases used throughout the
MobsPy package for structured, type-safe data access.
"""

from __future__ import annotations

import warnings
from collections.abc import Callable
from copy import copy
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any, Literal, Protocol, TypeAlias, runtime_checkable

from pint import Quantity

from mobspy.species_names import decode_species, encode_species, normalize_species_key

if TYPE_CHECKING:
    from mobspy.dsl.mobspy_parameters import Internal_Parameter_Constructor
    from mobspy.expressions.nodes import ExprNode
    from mobspy.units.model_context import ModelUnitContext

ParameterObject: TypeAlias = "Internal_Parameter_Constructor"

RateValue: TypeAlias = "int | float | Quantity | str | Callable[..., Any] | ExprNode"


class SpeciesArg(Protocol):
    """Type of arguments passed to rate functions.

    Rate function arguments support:
    - Characteristic checks: ``if r.alive:``
    - Identity checks: ``if r.is_a(ChildSpecies):``
    - Arithmetic (builds expression tree): ``r * 0.5``, ``r ** 2``

    Examples::

        def death_rate(r: SpeciesArg) -> RateValue:
            if r.is_a(FastCell):
                return 0.1
            return 0.01

        A >> Zero @ (lambda r: 0.5 * r if r.alive else 0.1 * r)
    """

    def is_a(self, reference: Any) -> bool:
        """Check if this species inherits from reference."""
        ...

    def __bool__(self) -> bool:
        """True if the species has all queried characteristics."""
        ...

    def __getattr__(self, name: str) -> SpeciesArg:
        """Query a characteristic (e.g. ``r.alive``)."""
        ...

    def __mul__(self, other: Any) -> Any:
        """Multiply (builds rate expression)."""
        ...

    def __rmul__(self, other: Any) -> Any:
        """Right multiply (builds rate expression)."""
        ...

    def __truediv__(self, other: Any) -> Any:
        """Divide (builds rate expression)."""
        ...

    def __add__(self, other: Any) -> Any:
        """Add (builds rate expression)."""
        ...

    def __sub__(self, other: Any) -> Any:
        """Subtract (builds rate expression)."""
        ...

    def __pow__(self, other: Any) -> Any:
        """Power (builds rate expression)."""
        ...


SimulationMethod = Literal[
    "deterministic",
    "stochastic",
    "hybrid",
    "hybridode45",
    "hybridlsoda",
    "tauleap",
    "directmethod",
    "sde",
    "lsoda",
]


def is_discrete_method(method: str) -> bool:
    """Whether a normalized method name selects a discrete particle solver."""
    return method in {"stochastic", "directmethod", "tauleap"}


# --- Simulation backend protocol ---


@runtime_checkable
class SimulationBackend(Protocol):
    """Protocol for pluggable simulation backends.

    The default backend is ``SBMLBackend`` which generates SBML
    and runs simulations via BasiCO/COPASI. Custom backends can
    be passed to ``Simulation(model, backend=my_backend)``.

    Backends receive a :class:`ConcreteModel` (the backend-agnostic
    IR produced by the compiler).
    """

    def generate_model(self, model: ConcreteModel) -> str:
        """Generate a model string from the backend-agnostic IR."""
        ...

    def run(
        self,
        plan: ExecutionPlan,
        jobs: int = -1,
    ) -> BackendResults:
        """Return concentrations for each sweep and repetition.

        Supply SampledTimeSeries with per-row volumes when a changing
        compartment cannot be identified uniquely from the sample times.
        """
        ...


# --- Species dict with dot-notation support ---


class SpeciesDict(dict[str, int | float]):
    """Map SBML identifiers to counts, accepting dotted species names on lookup."""

    @staticmethod
    def _normalize_str(key: str) -> str:
        return normalize_species_key(key)

    def __contains__(self, key: object) -> bool:
        if isinstance(key, str):
            return super().__contains__(self._normalize_str(key))
        return super().__contains__(key)

    def __getitem__(self, key: str) -> int | float:
        return super().__getitem__(self._normalize_str(key))

    def get(self, key: str, default: int | float | None = None) -> int | float | None:  # type: ignore[override]  # DSL overload
        return super().get(self._normalize_str(key), default)


# --- SBML data structures (compiler -> builder -> sbml_writer) ---


@dataclass
class ReactionData:
    """Single reaction in SBML format.

    Examples:
        >>> r = ReactionData()
        >>> r.reactants
        []
        >>> r.kinetics
        ''
    """

    reactants: list[tuple[float | int, str]] = field(default_factory=list)
    products: list[tuple[float | int, str]] = field(default_factory=list)
    kinetics: str = ""

    def __str__(self) -> str:
        """Backward-compatible dict-style string representation."""
        return str({"re": self.reactants, "pr": self.products, "kin": self.kinetics})


@dataclass
class EventData:
    """Single event in SBML format."""

    trigger: str = ""
    delay: str | float | int = "0"
    assignments: list[tuple[str, str | int | float]] = field(default_factory=list)

    def __str__(self) -> str:
        """Backward-compatible dict-style string representation."""
        return str(
            {
                "trigger": self.trigger,
                "delay": self.delay,
                "assignments": self.assignments,
            }
        )


@dataclass
class AssignmentData:
    """Single assignment in SBML format."""

    species: str = ""
    expression: str = ""

    def __str__(self) -> str:
        """Backward-compatible dict-style string representation."""
        return str({"species": self.species, "expression": self.expression})


@dataclass
class ParameterUsedInfo:
    """Metadata for a parameter tracked during compilation."""

    name: str = ""
    values: float | int | list[float | int] = 0
    used_in: set[str] = field(default_factory=set)
    object: Any = None
    # Native initial amounts, indexed in the same order as the parameter values.
    initial_amounts: list[int | float] | None = None
    is_event_delay: bool = False

    def __post_init__(self) -> None:
        # Keep the declared sweep in the same snapshot as its native bindings.
        if self.object is not None:
            self.object = copy(self.object)
            if isinstance(self.object.value, list):
                self.object.value = list(self.object.value)


# --- Composite structures ---


@dataclass
class SBMLModelData:
    """Data passed to builder.build() / sbml_writer.

    Mutable: used as a builder during simulation composition.
    """

    species_for_sbml: dict[str, int | float] = field(default_factory=dict)
    parameters_for_sbml: dict[str, tuple[float | int, str]] = field(
        default_factory=dict
    )
    reactions_for_sbml: dict[str, ReactionData] = field(default_factory=dict)
    events_for_sbml: dict[str, EventData] = field(default_factory=dict)
    assignments_for_sbml: dict[str, AssignmentData] = field(default_factory=dict)

    model_context: ModelUnitContext | None = None

    # Deprecated: use attribute access instead
    def __getitem__(self, key: str) -> Any:
        warnings.warn(
            f'SBMLModelData["{key}"] is deprecated, use .{key} instead.',
            DeprecationWarning,
            stacklevel=2,
        )
        return getattr(self, key)

    def __setitem__(self, key: str, value: Any) -> None:
        warnings.warn(
            f'SBMLModelData["{key}"] = ... is deprecated, use .{key} = ... instead.',
            DeprecationWarning,
            stacklevel=2,
        )
        setattr(self, key, value)


@dataclass
class CompiledModel:
    """Full compiled model stored in _list_of_models.

    Examples:
        >>> m = CompiledModel()
        >>> m.species_for_sbml
        {}
    """

    species_for_sbml: dict[str, int | float] = field(default_factory=SpeciesDict)
    parameters_for_sbml: dict[str, tuple[float | int, str]] = field(
        default_factory=dict
    )
    reactions_for_sbml: dict[str, ReactionData] = field(default_factory=dict)
    events_for_sbml: dict[str, EventData] = field(default_factory=dict)
    assignments_for_sbml: dict[str, AssignmentData] = field(default_factory=dict)
    species_not_mapped: dict[str, int | float] = field(default_factory=dict)
    mappings: dict[str, list[str]] = field(default_factory=dict)
    assigned_species: list[str] = field(default_factory=list)
    model_context: ModelUnitContext | None = None

    def __post_init__(self) -> None:
        if not isinstance(self.species_for_sbml, SpeciesDict):
            self.species_for_sbml = SpeciesDict(self.species_for_sbml)

    # Deprecated: use attribute access instead
    def __getitem__(self, key: str) -> Any:
        warnings.warn(
            f'CompiledModel["{key}"] is deprecated, use .{key} instead.',
            DeprecationWarning,
            stacklevel=2,
        )
        return getattr(self, key)

    def __setitem__(self, key: str, value: Any) -> None:
        warnings.warn(
            f'CompiledModel["{key}"] = ... is deprecated, use .{key} = ... instead.',
            DeprecationWarning,
            stacklevel=2,
        )
        setattr(self, key, value)

    def __contains__(self, key: str) -> bool:
        return hasattr(self, key)

    def items(self) -> list[tuple[str, Any]]:
        """Dict-like items() for backward compat."""
        return [
            (f.name, getattr(self, f.name)) for f in self.__dataclass_fields__.values()
        ]


@dataclass
class SimulationEventData:
    """Internal event data collected during event context."""

    event_time: Any = 0.0
    event_counts: list[dict[str, Any]] | dict[str, Any] = field(default_factory=list)
    trigger: str = ""


class TimeSeriesDataDict:
    """Data structure passed to MobsPyTimeSeries constructor."""

    def __init__(
        self,
        data: dict[str, list[float]] | None = None,
        params: SimulationParameters | Any | None = None,
        models: list[CompiledModel] | None = None,
    ) -> None:
        self.data: dict[str, list[float]] = data or {}
        self.params: SimulationParameters | Any | None = params
        self.models: list[CompiledModel] = models or []

    def __getitem__(self, key: str) -> Any:
        return getattr(self, key)

    def __setitem__(self, key: str, value: Any) -> None:
        setattr(self, key, value)


# --- Simulation parameters ---
# Kept as TypedDict because it's used as a loose config bag with
# optional keys, comment keys, and dict-spread patterns.

from typing import TypedDict  # noqa: E402  # deferred import after lazy setup


class SimulationParameters(TypedDict):
    """Parameters dict used throughout Simulation (from default_reader)."""

    volume: float | int
    repetitions: int
    level: int
    rate_type: str | None
    simulation_method: str
    method: str | None
    start_time: float | int
    duration: float | int
    r_tol: float
    a_tol: float
    jobs: int
    output_dir: str
    output_file: str | None
    output_event: bool
    unit_x: str | None
    unit_y: str | None
    skip_expression_check: bool
    output_concentration: bool
    save_data: bool
    plot_data: bool
    plot_type: str | None
    _continuous_simulation: bool
    _end_condition: str | None
    _with_event: bool
    absolute_output_file: str
    initial_conditional_duration: float | int
    step_size: float | None
    seeds: list[int] | None


# --- Type aliases ---

SpeciesForSbml = dict[str, int | float]
ParameterValue = tuple[float | int, str]
ParametersForSbml = dict[str, ParameterValue]
ReactionsForSbml = dict[str, ReactionData]
EventsForSbml = dict[str, EventData]
AssignmentsForSbml = dict[str, AssignmentData]
MappingsForSbml = dict[str, list[str]]
ParametersUsed = dict[str, ParameterUsedInfo]
ParameterSweepList = list[list[CompiledModel]]
SimParams = SimulationParameters

RawTimeSeries: TypeAlias = dict[str, list[float]]


class SampledTimeSeries(dict[str, list[float]]):
    """Backend concentrations and the compartment volume of each retained row.

    Volumes and concentrations use the same (first-stage) volume unit.
    Metadata is separate from the public species columns.
    """

    def __init__(self, data: RawTimeSeries, sample_volumes: list[float]) -> None:
        super().__init__(data)
        if len(sample_volumes) != len(data["Time"]):
            raise ValueError("Expected one compartment volume per sample")
        self.sample_volumes = sample_volumes


BackendResults: TypeAlias = list[list[RawTimeSeries]]


@dataclass(frozen=True)
class RunSettings:
    """Resolved numeric execution settings, independent of plotting and the DSL."""

    duration: float = 60
    volume: float = 1
    repetitions: int = 1
    simulation_method: str = "deterministic"
    start_time: float = 0
    r_tol: float = 1e-8
    a_tol: float = 1e-10
    step_size: float | None = None
    seeds: tuple[int, ...] | None = None
    output_event: bool = False
    with_events: bool = False
    conditional_duration: float | None = None

    @classmethod
    def from_parameters(cls, params: dict[str, Any]) -> RunSettings:
        """Capture an execution-only copy of normalized simulation parameters."""
        return cls(
            duration=float(params["duration"]),
            volume=float(params["volume"]),
            repetitions=params["repetitions"],
            simulation_method=params["simulation_method"],
            start_time=float(params["start_time"]),
            r_tol=params["r_tol"],
            a_tol=params["a_tol"],
            step_size=params["step_size"],
            seeds=tuple(params["seeds"]) if params["seeds"] is not None else None,
            output_event=params["output_event"],
            with_events=params["_with_event"],
            conditional_duration=float(params["initial_conditional_duration"])
            if params["_continuous_simulation"]
            else None,
        )


@dataclass(frozen=True)
class ExecutionPlan:
    """A sweep of model chains and the settings for each stage.

    Backends receive only this compiled input. They must not mutate models or
    settings; each repetition starts from the same initial state. Output times
    and concentrations use the first stage's unit system across a chain.
    """

    models: tuple[tuple[ConcreteModel, ...], ...]
    settings: tuple[RunSettings, ...]
    parameter_values: tuple[dict[str, int | float], ...] = ()

    def __post_init__(self) -> None:
        if not self.models or not self.settings:
            raise ValueError("An execution plan requires at least one model and stage")
        if any(len(chain) != len(self.settings) for chain in self.models):
            raise ValueError("Each model chain must match the execution settings")
        if self.parameter_values and len(self.parameter_values) != len(self.models):
            raise ValueError("Each sweep must have its own parameter values")


# Backward compat aliases for the old TypedDict names
SBMLModelDict = SBMLModelData
CompiledModelDict = CompiledModel


@dataclass(frozen=True)
class Delta:
    """Additive event assignment.

    Usage:
        S.at(10, {A: Delta(100)})   # A += 100 at t=10
        S.at(10, {A: Delta(-50)})   # A -= 50 at t=10
    """

    value: int | float | Quantity | Internal_Parameter_Constructor


# --- Compiler result ---


@dataclass(frozen=True)
class CompilerResult:
    """Structured result from Compiler.compile().

    Immutable: the compiler produces it once, consumers only read.
    """

    species_for_sbml: dict[str, int | float] = field(default_factory=SpeciesDict)
    reactions_for_sbml: dict[str, ReactionData] = field(default_factory=dict)
    parameters_for_sbml: dict[str, tuple[float | int, str]] = field(
        default_factory=dict
    )
    mappings_for_sbml: dict[str, list[str]] = field(default_factory=dict)
    model_str: str = ""
    events_for_sbml: dict[str, EventData] = field(default_factory=dict)
    assigned_species: list[str] = field(default_factory=list)
    parameters_used: dict[str, ParameterUsedInfo] = field(default_factory=dict)
    parameter_object_dict: dict[str, Any] = field(default_factory=dict)
    assignments_for_sbml: dict[str, AssignmentData] = field(default_factory=dict)
    has_mole: bool = False
    model_context: ModelUnitContext | None = None

    def to_compiled_model(
        self,
        species_not_mapped: dict[str, int | float],
        mappings: dict[str, list[str]],
    ) -> CompiledModel:
        """Create a CompiledModel from compiler output."""
        return CompiledModel(
            species_for_sbml=dict(self.species_for_sbml),
            parameters_for_sbml=dict(self.parameters_for_sbml),
            reactions_for_sbml=dict(self.reactions_for_sbml),
            events_for_sbml=dict(self.events_for_sbml),
            assignments_for_sbml=dict(self.assignments_for_sbml),
            species_not_mapped=dict(species_not_mapped),
            mappings=dict(mappings),
            assigned_species=list(self.assigned_species),
            model_context=self.model_context,
        )

    # Keep old name as alias
    def to_compiled_model_dict(
        self,
        species_not_mapped: dict[str, int | float],
        mappings: dict[str, list[str]],
    ) -> CompiledModel:
        """Backward compat alias for to_compiled_model."""
        return self.to_compiled_model(species_not_mapped, mappings)

    def to_concrete_model(self) -> ConcreteModel:
        """Convert to the backend-agnostic ConcreteModel IR."""
        return ConcreteModel.from_compiler_result(self)


# --- Backend-agnostic intermediate representation ---


@dataclass(frozen=True)
class ConcreteModel:
    """Backend-agnostic IR of a fully compiled MobsPy model.

    Produced by ``compile_model()``, consumed by backends.
    The container is frozen; updates to its mappings belong to its owning
    simulation. Execution backends must treat it as read-only. Field names are
    intentionally free of backend-specific terminology (no ``_for_sbml``).
    """

    species: dict[str, int | float] = field(default_factory=SpeciesDict)
    reactions: dict[str, ReactionData] = field(default_factory=dict)
    parameters: dict[str, tuple[float | int, str]] = field(default_factory=dict)
    events: dict[str, EventData] = field(default_factory=dict)
    assignments: dict[str, AssignmentData] = field(default_factory=dict)
    mappings: dict[str, list[str]] = field(default_factory=dict)
    assigned_species: tuple[str, ...] = ()
    parameters_used: dict[str, ParameterUsedInfo] = field(default_factory=dict)
    parameter_objects: dict[str, Any] = field(default_factory=dict)
    model_string: str = ""
    has_mole: bool = False
    unit_context: ModelUnitContext | None = None

    def to_compiler_result(self) -> CompilerResult:
        """Bridge to CompilerResult for backward compatibility."""
        return CompilerResult(
            species_for_sbml=SpeciesDict(self.species),
            reactions_for_sbml=dict(self.reactions),
            parameters_for_sbml=dict(self.parameters),
            mappings_for_sbml=dict(self.mappings),
            events_for_sbml=dict(self.events),
            assignments_for_sbml=dict(self.assignments),
            assigned_species=list(self.assigned_species),
            parameters_used=dict(self.parameters_used),
            parameter_object_dict=dict(self.parameter_objects),
            model_str=self.model_string,
            has_mole=self.has_mole,
            model_context=self.unit_context,
        )

    def to_compiled_model(
        self,
        species_not_mapped: dict[str, int | float],
        mappings: dict[str, list[str]],
    ) -> CompiledModel:
        """Create a CompiledModel for downstream consumption."""
        return CompiledModel(
            species_for_sbml=dict(self.species),
            parameters_for_sbml=dict(self.parameters),
            reactions_for_sbml=dict(self.reactions),
            events_for_sbml=dict(self.events),
            assignments_for_sbml=dict(self.assignments),
            species_not_mapped=species_not_mapped,
            mappings=mappings,
            assigned_species=list(self.assigned_species),
            model_context=self.unit_context,
        )

    @classmethod
    def from_compiler_result(cls, result: CompilerResult) -> ConcreteModel:
        """Construct from a legacy CompilerResult."""
        return cls(
            species=SpeciesDict(result.species_for_sbml),
            reactions=dict(result.reactions_for_sbml),
            parameters=dict(result.parameters_for_sbml),
            events=dict(result.events_for_sbml),
            assignments=dict(result.assignments_for_sbml),
            mappings=dict(result.mappings_for_sbml),
            assigned_species=tuple(result.assigned_species),
            parameters_used=dict(result.parameters_used),
            parameter_objects=dict(result.parameter_object_dict),
            model_string=result.model_str,
            has_mole=result.has_mole,
            unit_context=result.model_context,
        )


# --- Compiler phase result types ---
#
# Each phase of the compilation pipeline returns a typed, frozen
# result. This makes the data flow explicit and each phase
# independently testable.


@dataclass(frozen=True)
class SpeciesSetupResult:
    """Phase result: validated meta-species enumerated into concrete species."""

    species: dict[str, int | float]
    mappings: dict[str, list[str]]
    names_used: frozenset[str]

    def __post_init__(self) -> None:
        if not isinstance(self.species, SpeciesDict):
            object.__setattr__(self, "species", SpeciesDict(self.species))


@dataclass(frozen=True)
class VolumeResolutionResult:
    """Phase result: resolved volume, dimension, and volume parameter."""

    volume: int | float
    dimension: int
    volume_parameter: tuple[float | int, str]


@dataclass(frozen=True)
class CountAssignmentResult:
    """Phase result: initial counts assigned to concrete species."""

    assigned_species: tuple[str, ...]
    parameters_in_counts: frozenset[ParameterObject]


@dataclass(frozen=True)
class ReactionExpansionResult:
    """Phase result: meta-reactions expanded into concrete reactions."""

    reactions: dict[str, ReactionData]
    parameters_in_reactions: frozenset[ParameterObject]


@dataclass(frozen=True)
class EventBuildResult:
    """Phase result: events compiled with phantom reactions added."""

    events: dict[str, EventData]
    parameters_in_events: frozenset[ParameterObject]


@dataclass
class CompilationContext:
    """Shared context threaded through compiler helper methods.

    Groups parameters that are always passed together during
    compilation: volume, dimension, model type, unit context,
    and the parameter registry.
    """

    volume: int | float = 1
    dimension: int | None = 3
    type_of_model: str = "deterministic"
    model_context: Any = None  # ModelUnitContext | None
    parameter_exist: dict[str, Any] = field(default_factory=dict)
    skip_expression_check: bool = False
    continuous_sim: bool = False
    ending_condition: Any = None
    event_dictionary: list[Any] | None = None


@dataclass
class CountAccumulator:
    """Mutable state accumulated while assigning initial species counts."""

    species_for_sbml: dict[str, int | float] = field(default_factory=dict)
    assigned_species: list[str] = field(default_factory=list)
    initial_parameters: dict[str, str | None] = field(default_factory=dict)
    parameters_in_counts: set[Any] = field(default_factory=set)
    parameters_used: dict[str, Any] = field(default_factory=dict)


@dataclass(frozen=True)
class RenderContext:
    """Flags controlling how species references are resolved to SBML strings."""

    count_in_model: bool = True
    concentration_in_model: bool = False
    count_in_expression: bool = True
    concentration_in_expression: bool = False


# ---------------------------------------------------------------------------
# Structured IR types (replace string-encoded species IDs)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class CharacteristicValue:
    """A single characteristic belonging to a specific parent species."""

    name: str
    parent_name: str

    def __str__(self) -> str:
        return self.name


@dataclass(frozen=True)
class ConcreteSpeciesId:
    """Structured identifier for a concrete species (after expansion).

    Replaces the ``_dot_``-encoded strings used internally.  The
    encoding now only happens at the SBML serialization boundary
    via ``to_sbml_id()``.

    Examples:
        >>> sid = ConcreteSpeciesId("A", ("alive",))
        >>> sid.to_sbml_id()
        'A_dot_alive'
        >>> str(sid)
        'A.alive'
    """

    base: str
    characteristics: tuple[str, ...] = ()

    def to_sbml_id(self, separator: str = "_dot_") -> str:
        """Serialize to an SBML-compatible species identifier."""
        return encode_species((self.base, *self.characteristics), separator)

    def to_display(self) -> str:
        """Human-readable dotted form."""
        if not self.characteristics:
            return self.base
        return self.base + "." + ".".join(self.characteristics)

    @classmethod
    def from_sbml_id(cls, sbml_id: str, separator: str = "_dot_") -> ConcreteSpeciesId:
        """Parse from an SBML-encoded species string."""
        parts = decode_species(sbml_id, separator)
        if len(parts) == 1:
            return cls(base=parts[0])
        return cls(base=parts[0], characteristics=tuple(parts[1:]))

    def __str__(self) -> str:
        return self.to_display()


@dataclass(frozen=True)
class CharacteristicQuery:
    """Structured query over characteristics (replaces string-set queries).

    Used during reaction expansion to match concrete species against
    meta-species characteristic constraints.
    """

    include: frozenset[str] = frozenset()
    exclude: frozenset[str] = frozenset()
    match_all: bool = False

    @classmethod
    def from_legacy_set(cls, chars: set[str] | str) -> CharacteristicQuery:
        """Convert from legacy string-set representation.

        Interprets ``all$``, ``not$``, and ``std$`` markers.
        """
        from mobspy.constants import (  # noqa: PLC0415  # circular import avoidance
            ALL_CHAR,
            NOT_CHAR,
            STD_CHAR,
        )

        if isinstance(chars, str):
            if chars == STD_CHAR:
                return cls()
            if chars == ALL_CHAR:
                return cls(match_all=True)
            return cls(include=frozenset({chars}))

        include: set[str] = set()
        exclude: set[str] = set()
        match_all = False
        for c in chars:
            if c == ALL_CHAR:
                match_all = True
            elif c in (NOT_CHAR, STD_CHAR):
                pass
            elif c.startswith(NOT_CHAR):
                exclude.add(c.removeprefix(NOT_CHAR))
            else:
                include.add(c)

        return cls(
            include=frozenset(include),
            exclude=frozenset(exclude),
            match_all=match_all,
        )
