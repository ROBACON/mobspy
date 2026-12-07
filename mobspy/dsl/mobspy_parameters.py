"""Define and manage symbolic parameters for use in reaction rates and sweeps."""

from __future__ import annotations

import linecache
import sys
from typing import Any

from mobspy.exceptions import ParameterError
from mobspy.mobspy_logging import get_logger

_logger = get_logger(__name__)
from pint import Quantity  # noqa: E402  # deferred import after lazy setup

from mobspy.expressions.evaluation import (  # noqa: E402  # deferred import
    ExpressionDefiner as me_ExpressionDefiner,
)
from mobspy.expressions.evaluation import (  # noqa: E402  # deferred import
    QuantityConverter as me_QuantityConverter,
)
from mobspy.expressions.nodes import (  # noqa: E402  # deferred import after lazy setup
    ParamRefNode,
)


class Internal_Parameter_Constructor(me_ExpressionDefiner, me_QuantityConverter):  # noqa: N801  # legacy API name
    """Constructor called by ModelParameters to create a model parameter.

    Not a simulation parameter. The user is not supposed to create
    parameters using this object.
    """

    class _ParameterStackDescriptor:
        """Descriptor that redirects class-level access to the session."""

        def __get__(
            self,
            obj: Any,
            objtype: type | None = None,
        ) -> dict[str, Internal_Parameter_Constructor]:
            from mobspy.dsl.session_context import get_session  # noqa: PLC0415

            return get_session().parameter_stack

        def __set__(self, obj: Any, value: Any) -> None:
            from mobspy.dsl.session_context import get_session  # noqa: PLC0415

            get_session().parameter_stack = value

    parameter_stack = _ParameterStackDescriptor()

    def __init__(self, name: str, value: Any) -> None:
        self._generate_necessary_attributes()

        temp_set = set()
        temp_set.add(self)
        self.name = name
        self.parameter_stack[name] = self

        self._ms_active = True

        self._operation = ParamRefNode(name)
        self._parameter_set.add(self)

        self.process_value(value)

    def unit_process(self, value: Quantity) -> tuple[float | int, Any]:
        """Convert a Pint quantity to MobsPy standard units.

        Returns:
            Tuple of (converted magnitude, original unit).
        """
        converted = self.convert_received_unit(value)
        self.value = converted.magnitude

        self.original_magnitude = value.magnitude
        original = getattr(value, "q_object", value)
        basis = original._REGISTRY.Quantity(1, str(value.units))
        self.conversion_factor = self.convert_received_unit(basis).magnitude
        self.original_unit = value.units

        # Keep the declared dimensions for expression inference. The model being
        # compiled decides whether moles are represented as substance or items.
        self._unit_count_op = original
        self._unit_conc_op = original
        self._unit_operation = converted
        self._has_units = True

        return self.value, self.original_unit

    def process_value(self, value: Any) -> None:
        """Store the parameter value, converting units if present."""
        if isinstance(value, (list, tuple)):
            unit = value[0].units if value and isinstance(value[0], Quantity) else None
            if any(
                (v.units if isinstance(v, Quantity) else None) != unit for v in value
            ):
                raise ParameterError("MobsPy parameters must all be the same unit")
            self.original_value = tuple(value)
            if unit is not None:
                self.value = [self.unit_process(v)[0] for v in value]
                return
            self.value = list(value)
        else:
            self.original_value = value
            if isinstance(value, Quantity):
                self.unit_process(value)
                return
            self.value = value

        self._unit_count_op = 1
        self._unit_conc_op = 1
        self.conversion_factor = 1
        self._has_units = False

    def convert_to_original_unit(self) -> None:
        """Converts from MobsPy standard unit to the original unit."""
        if self.has_units():
            self.set_value(self.value / self.conversion_factor * self.original_unit)  # pyright: ignore[reportOperatorIssue]

    def rename(self, new_name: str) -> None:
        """Renames a parameter, checking name availability via the parameter stack."""
        if new_name in self.parameter_stack:
            _logger.warning(
                " MobsPy uses a parameter dictionary with parameter"
                " names as keys and the respective object as value"
                " to keep track of created parameters. As there is"
                " a parameter with this name already in the stack,"
                " the old will be deleted and replaced by this one."
            )

        del self.parameter_stack[self.name]
        self.parameter_stack[new_name] = self
        self.name = new_name

    def set_value(self, new_value: Any) -> Internal_Parameter_Constructor:
        """
        Sets value of parameter
        """

        # Direct setters receive standard-unit magnitudes (e.g. from estimation).
        def declared(value: Any) -> Any:
            if self.has_units() and not isinstance(value, Quantity):
                return value / self.conversion_factor * self.original_unit
            return value

        self.original_value = (
            tuple(declared(v) for v in new_value)
            if isinstance(new_value, (list, tuple))
            else declared(new_value)
        )
        self.value = list(new_value) if isinstance(new_value, tuple) else new_value
        return self

    def has_units(self) -> bool:
        """
        Check if is a unit based parameter or not
        """
        return self._has_units

    def update_value(self, new_value: Any) -> None:
        """Replace the parameter value and reprocess units."""
        temp_set = set()
        temp_set.add(self)

        self._ms_active = True

        self._parameter_set.add(self)

        self.process_value(new_value)

    def get_name(self) -> str:
        """Return the parameter name."""
        return self.name

    def __str__(self) -> str:
        return str(self._operation)


def initial_quantity_options(quantity: Any) -> tuple[Any, ...]:
    """The quantities a literal model would receive at each sweep index."""
    if isinstance(quantity, Internal_Parameter_Constructor):
        original = quantity.original_value
        if isinstance(original, (tuple, list)):
            if not original:
                raise ParameterError(f"Parameter {quantity.name!r} has an empty sweep")
            return tuple(original)
        return (original,)
    return (quantity,)


def ModelParameters(  # noqa: N802  # legacy DSL method name
    *args: Any,
) -> Internal_Parameter_Constructor | list[Internal_Parameter_Constructor]:
    """
    Creates ModelParameters. Like meta-species, it uses the
    variable names as parameter names
    """
    frame = sys._getframe(1)
    code_line = linecache.getline(frame.f_code.co_filename, frame.f_lineno).rstrip("\n")
    separated_line = code_line.split("=", maxsplit=1)[0].replace(" ", "")
    parameter_variable_names = separated_line.split(",")

    if len(args) != len(parameter_variable_names):
        raise ParameterError(
            "You must provide an initial value for every parameter variable declared"
        )

    if len(parameter_variable_names) > 1:
        parameters_to_return: (
            Internal_Parameter_Constructor | list[Internal_Parameter_Constructor]
        ) = [
            Internal_Parameter_Constructor(p, v)
            for p, v in zip(parameter_variable_names, args, strict=False)
        ]
    else:
        parameters_to_return = Internal_Parameter_Constructor(
            parameter_variable_names[0], args[0]
        )

    return parameters_to_return
