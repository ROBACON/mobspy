"""Rate assignment and mass-action kinetics construction for reactions.

Handles rate_assignment to the reactions:
    The passing of arguments to be executed by the user
    supplied rate function. The construction of mass action
    kinetics. Handles the different types of rates supplied
    by the user.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

from pint import Quantity

from mobspy.constants import NULL_SPECIES
from mobspy.dsl.mobspy_parameters import (
    Internal_Parameter_Constructor as mp_Mobspy_Parameter,
)
from mobspy.dsl.species_constructors import Zero as mc_Zero
from mobspy.dsl.species_operators import (
    Specific_Species_Operator as mbe_Specific_Species_Operator,
)
from mobspy.dsl.species_utils import (
    count_stoichiometry as mcu_count_string_dictionary,
)
from mobspy.exceptions import CompilationError
from mobspy.expressions.evaluation import (
    ExpressionDefiner as mbe_ExpressionDefiner,
)
from mobspy.expressions.evaluation import (
    MobsPyExpression as mbe_MobsPyExpression,
)
from mobspy.expressions.nodes import ExprNode, render_builder_rate
from mobspy.expressions.rate_builder import RateExpression
from mobspy.mobspy_logging import get_logger
from mobspy.types import CompilationContext
from mobspy.units.handler import convert_rate as uh_convert_rate
from mobspy.units.model_context import ModelUnitContext

_logger = get_logger(__name__)

_RateFunction = (
    int | float | Quantity | str | Callable[..., Any] | mbe_ExpressionDefiner | None
)


def extract_reaction_rate(  # noqa: PLR0913  # complex function signature
    combination_of_reactant_species: list[dict[str, Any]],
    reactant_string_list: list[str],
    reaction_rate_function: _RateFunction,
    function_rate_arguments: list[str] | None,
    parameters_in_reaction: set[mp_Mobspy_Parameter],
    ctx: CompilationContext,
) -> tuple[str | int, set[mp_Mobspy_Parameter]]:
    """Return the reaction rate string for model construction.

    Does a different action depending on the type of the
    reaction_rate_function (we consider constants as
    functions). It passes the rate as a string expression
    in MobsPy standard units.

    Args:
        function_rate_arguments: List of strings of the function rate argument ex:['r1',
            'r2', ....].
        combination_of_reactant_species: Meta-species currently being used in this
            reaction.
        reactant_string_list: List of species strings in order they appear in the
            reaction.
        reaction_rate_function: Rate stored in the reaction object.
        dimension: System dimension (for the rate conversion).


    Returns:
        The reaction kinetics as a string for SBML.
    """
    dimension = ctx.dimension
    model_context = ctx.model_context
    parameter_exist = ctx.parameter_exist

    if isinstance(reaction_rate_function, (int, float, Quantity)):
        reaction_rate_function, dimension, is_count = uh_convert_rate(
            reaction_rate_function,
            len(reactant_string_list),
            dimension,
            model_context=model_context,
        )

        if reaction_rate_function == 0:
            return 0, parameters_in_reaction
        reaction_rate_string = basic_kinetics_string(
            reactant_string_list,
            reaction_rate_function,  # pyright: ignore[reportArgumentType]
            is_count=is_count,
        )

    elif isinstance(reaction_rate_function, mbe_ExpressionDefiner) and parameter_exist:
        parameters_in_reaction = parameters_in_reaction.union(
            reaction_rate_function._parameter_set
        )
        reaction_rate_string = _symbolic_kinetics(
            reactant_string_list, reaction_rate_function, model_context
        )

    elif function_rate_arguments is not None:
        return _process_callable_rate(
            combination_of_reactant_species,
            reactant_string_list,
            reaction_rate_function,
            function_rate_arguments,
            parameters_in_reaction,
            ctx,
        )
    elif reaction_rate_function is None:
        raise CompilationError(
            "There is a reaction rate missing for the "
            "following reactants: \n" + str(reactant_string_list)
        )
    elif isinstance(reaction_rate_function, ExprNode):
        reaction_rate_string = _builder_kinetics(
            reaction_rate_function, parameters_in_reaction, ctx
        )
    elif isinstance(reaction_rate_function, str):
        import warnings  # noqa: PLC0415  # circular import avoidance

        warnings.warn(
            "String rate expressions bypass MobsPy's unit conversion. "
            "Ensure the rate is in the model's internal unit system "
            "(seconds, counts). Consider using the rate builder API "
            "(species_ref, param_ref) instead.",
            stacklevel=4,
        )
        if "**" in reaction_rate_function:
            warnings.warn(
                "String rate contains '**' (Python exponentiation). "
                "SBML uses '^' for exponentiation. "
                "Did you mean: "
                f"'{reaction_rate_function.replace('**', '^')}'?",
                stacklevel=4,
            )
        reaction_rate_string = reaction_rate_function
    else:
        _logger.debug(str(type(reaction_rate_function)))
        raise CompilationError(
            f"The {type(reaction_rate_function)},"
            f" from {reaction_rate_function} is not supported"
        )

    return reaction_rate_string, parameters_in_reaction


def _builder_kinetics(
    node: ExprNode, parameters: set[mp_Mobspy_Parameter], ctx: CompilationContext
) -> str:
    def parameter(name: str) -> str:
        if name in ctx.parameter_exist:
            parameters.add(ctx.parameter_exist[name])
        return name

    return render_builder_rate(node, parameter)


def _process_callable_rate(  # noqa: PLR0913  # complex function signature
    combination_of_reactant_species: list[dict[str, Any]],
    reactant_string_list: list[str],
    reaction_rate_function: _RateFunction,
    function_rate_arguments: list[str],
    parameters_in_reaction: set[mp_Mobspy_Parameter],
    ctx: CompilationContext,
) -> tuple[str | int, set[mp_Mobspy_Parameter]]:
    """Process a callable rate function and return (rate_string, parameters)."""
    dimension = ctx.dimension
    model_context = ctx.model_context

    # Expression mode is already active here via the surrounding
    # ``Unit_Context_Setter`` in reaction expansion, so bare Species inside the
    # lambda body get wrapped as MobsPyExpressions. A zero-arg lambda yields an
    # empty argument list and is simply called with no arguments.
    arguments = prepare_arguments_for_callable(
        combination_of_reactant_species,
        reactant_string_list,
        function_rate_arguments,
        dimension,
        model_context=model_context,
    )
    rate = reaction_rate_function(**arguments)  # type: ignore[operator, misc]

    rate, dimension, is_count = uh_convert_rate(
        rate,
        len(reactant_string_list),
        dimension,
        model_context=model_context,
    )

    if rate == 0:
        return 0, parameters_in_reaction

    if isinstance(rate, (int, float)):
        reaction_rate_string = basic_kinetics_string(
            reactant_string_list,
            rate,
            is_count=is_count,
        )
    elif isinstance(rate, str):
        reaction_rate_string = rate.replace("$", "")
    elif isinstance(rate, mbe_MobsPyExpression):
        reaction_rate_string, parameters_in_reaction = _process_expression_rate(
            rate,
            reactant_string_list,
            parameters_in_reaction,
            ctx,
        )
    elif isinstance(rate, mp_Mobspy_Parameter):
        parameters_in_reaction.add(rate)
        reaction_rate_string = _symbolic_kinetics(
            reactant_string_list, rate, model_context
        )
    elif isinstance(rate, (ExprNode, RateExpression)):
        node = rate.node if isinstance(rate, RateExpression) else rate
        reaction_rate_string = _builder_kinetics(node, parameters_in_reaction, ctx)
    elif rate is None:
        raise CompilationError(
            "There is a reaction rate missing for the "
            "following reactants: \n" + str(reactant_string_list)
        )
    else:
        raise CompilationError(
            f"The rate function {reaction_rate_function},"
            " returned a non-valid value. \n"
            "Only int, floats, str, and ExprNode are accepted"
        )

    return reaction_rate_string, parameters_in_reaction


def _process_expression_rate(
    rate: mbe_MobsPyExpression,
    reactant_string_list: list[str],
    parameters_in_reaction: set[mp_Mobspy_Parameter],
    ctx: CompilationContext,
) -> tuple[str, set[mp_Mobspy_Parameter]]:
    """Convert a MobsPyExpression rate to a string."""
    if len(rate._expression_variables) > 0:
        reaction_rate_string, _ = rate.generate_string_operation(
            skip_check=ctx.skip_expression_check,
            dimension=ctx.dimension,
        )
    else:
        reaction_rate_string = _symbolic_kinetics(
            reactant_string_list, rate, ctx.model_context
        )
    return reaction_rate_string, parameters_in_reaction.union(rate._parameter_set)


def _symbolic_kinetics(
    reactants: list[str],
    rate: mbe_ExpressionDefiner,
    model_context: ModelUnitContext | None,
) -> str:
    coefficient = str(rate)
    is_count = False
    if isinstance(rate._unit_count_op, Quantity) and not rate._expression_variables:
        context = model_context or ModelUnitContext()
        coefficient, is_count = context.symbolic_rate(
            coefficient, rate._unit_count_op, len(reactants)
        )
    return basic_kinetics_string(reactants, coefficient, is_count=is_count)


def basic_kinetics_string(
    reactants: list[str],
    reaction_rate: int | float | str | mbe_ExpressionDefiner,
    *,
    is_count: bool = False,
) -> str:
    """Construct mass-action kinetics string.

    Species symbols are concentrations (SBML hasOnlySubstanceUnits=False).
    Concentration-based laws gain a factor of compartment volume ``c1``.
    A zero-order source given in amount/time already measures extent/time.

    Args:
        reactants: List of reactants in MobsPy str format.
        reaction_rate: Reaction constant.
        is_count: Whether the converted scalar is expressed in count or amount units.

    Returns:
        Mass action kinetics expression for the reaction.
    """
    coefficient = str(reaction_rate)
    if not isinstance(reaction_rate, (int, float)) and not coefficient.isidentifier():
        # A supplied sum or quotient is one factor of the kinetic law.
        try:
            float(coefficient)
        except ValueError:
            coefficient = f"({coefficient})"
    return _mass_action_product(reactants, coefficient, is_count)


def _mass_action_product(reactants: list[str], coefficient: str, is_count: bool) -> str:
    """Render a product with one species factor per copy, in first-occurrence order."""
    counts = mcu_count_string_dictionary(reactants)
    factors = [name for name in counts for _ in range(int(counts[name]))]
    volume_factors = len(reactants) if is_count else 1
    return " * ".join(factors + [coefficient] + ["c1"] * volume_factors)


def stochastic_string(reactant_name: str, number: int) -> str:
    """Return stochastic string for mass action kinetics.

    For instance the reaction 2A -> 3A would imply
    A*(A-1)/2. It only does so for one reactant, so it
    must be called for all reactants in the reaction.

    Args:
        reactant_name: Species string involved in the reaction.
        number: Stoichiometry (number of times it appears).

    Returns:
        The mass action kinetics string expression for only that species.
    """
    to_return_string: str = ""
    for i in range(number):
        if i == 0:
            to_return_string = reactant_name
        else:
            to_return_string += f" * ({reactant_name} - {i})/{i + 1}"

    return to_return_string


def deterministic_string(reactant_name: str, number: int) -> str:
    """Return deterministic string for mass action kinetics.

    For instance the reaction 2A -> 3A would imply A*A.
    It only does so for one reactant, so it must be called
    for all reactants in the reaction.

    Args:
        reactant_name: Species string involved in the reaction.
        number: Stoichiometry (number of times it appears).

    Returns:
        The mass action kinetics string expression for only that species.
    """
    to_return_string = ""
    for i in range(number):
        if i == 0:
            to_return_string = reactant_name
        else:
            to_return_string += f" * {reactant_name}"
    return to_return_string


def prepare_arguments_for_callable(
    combination_of_reactant_species: list[dict[str, Any]],
    reactant_string_list: list[str],
    rate_function_arguments: list[str],
    dimension: int | None,
    model_context: ModelUnitContext | None = None,
) -> dict[str, mbe_MobsPyExpression | mbe_Specific_Species_Operator]:
    """Prepare arguments for the rate function.

    Creates objects of the Specific_Species_Operator class
    for a given reaction.

    Args:
        combination_of_reactant_species: Meta-species involved
            in the reaction.
        reactant_string_list: Species strings involved in the
            reaction.
        rate_function_arguments: Arguments received by the rate
            function.

    Returns:
        Dictionary with arguments for a rate function.
    """
    argument_dict: dict[
        str,
        mbe_MobsPyExpression | mbe_Specific_Species_Operator,
    ] = {}

    if rate_function_arguments is not None:
        i = 0
        for i, (species, reactant_string) in enumerate(
            zip(
                combination_of_reactant_species,
                reactant_string_list,
                strict=False,
            )
        ):
            try:
                species = species["object"]  # noqa: PLW2901  # intentional
                argument_dict[rate_function_arguments[i]] = mbe_MobsPyExpression(
                    reactant_string,
                    species,
                    dimension=dimension,
                    model_context=model_context,
                    count_in_model=True,
                    concentration_in_model=False,
                    count_in_expression=False,
                    concentration_in_expression=False,
                )
            except IndexError:
                continue

        fill_start = len(argument_dict)
        for idx in range(fill_start, len(rate_function_arguments)):
            argument_dict[rate_function_arguments[idx]] = mbe_Specific_Species_Operator(
                NULL_SPECIES, mc_Zero
            )

    return argument_dict
