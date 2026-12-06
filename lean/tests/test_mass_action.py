"""Check the MathML in exported SBML against the source mass-action reaction."""

# ruff: noqa: S101  # Assertions specify the expected SBML and checker results.

import json
import subprocess
from fractions import Fraction

import pytest
from pint import Quantity
from sbml_rates import (
    LEAN,
    MATH,
    declared_symbols,
    exported_model,
    expression,
    kinetic_math,
    rational,
)

from mobspy import u


@pytest.fixture(scope="module")
def checker():
    subprocess.run(["lake", "build", "checkMassAction"], cwd=LEAN, check=True)  # noqa: S607
    return LEAN / ".lake/build/bin/checkMassAction"


def check_export(checker, model, reactants, rate, *, count_based=False):
    compartment, compartment_id, species = declared_symbols(model)
    law = expression(kinetic_math(model), compartment_id, species)
    data = {
        "reactants": [{"species": name, "multiplicity": n} for name, n in reactants],
        "law": law,
        "countBased": count_based,
    }
    if isinstance(rate, Quantity):
        # This fixture declares moles, litres, and seconds. Use Pint directly on
        # the original user quantity, independently of the compiler's classification.
        assert not reactants
        assert model.get("extentUnits") == "mole"
        assert model.get("timeUnits") == "second"
        assert compartment.get("units") == "liter"
        rate = u.unit_registry_object.Quantity(rate.magnitude, str(rate.units))
        if rate.check("[substance] / [time]"):
            data["sourceUnit"] = "amountPerTime"
            rate = rate.to("mole/second").magnitude
        else:
            data["sourceUnit"] = "concentrationPerTime"
            rate = rate.to("mole/liter/second").magnitude
    data["rate"] = rational(Fraction(str(rate)))
    return subprocess.run(  # noqa: S603
        [checker], input=json.dumps(data), text=True, capture_output=True, check=False
    )


@pytest.mark.parametrize(
    ("reactants", "rate"),
    [
        ([], 3),
        ([("A", 1)], 0.125),
        ([("A", 2)], 5),
        ([("B", 1), ("A", 1)], 1e-8),
        ([("A", 2), ("B", 1)], 0.0625),
    ],
)
def test_exported_rate(checker, reactants, rate):
    model = exported_model(reactants, rate)
    result = check_export(checker, model, reactants, rate)
    assert result.returncode == 0, result.stderr


@pytest.mark.parametrize("factor", ["A", "c1"])
def test_missing_factor_is_rejected(checker, factor):
    reactants, rate = [("A", 2), ("B", 1)], 0.0625
    model = exported_model(reactants, rate)
    root = kinetic_math(model)
    # Multiplication by one removes a factor regardless of the product's grouping.
    node = next(ci for ci in root.iter(f"{MATH}ci") if ci.text.strip() == factor)
    node.tag = f"{MATH}cn"
    node.text = "1"
    result = check_export(checker, model, reactants, rate)
    assert result.returncode == 1, result.stderr


@pytest.mark.parametrize("per_volume", [False, True])
def test_exported_source_rate_units(checker, per_volume):
    amount_rate = 60 * u.mole / u.minute
    concentration_rate = amount_rate / u.liter
    source, other = (
        (concentration_rate, amount_rate)
        if per_volume
        else (amount_rate, concentration_rate)
    )
    model = exported_model([], source, initial_amount=0 * u.mole)
    result = check_export(checker, model, [], source)
    assert result.returncode == 0, result.stderr
    # The same coefficient with the opposite volume dependence must be rejected.
    mismatch = check_export(checker, model, [], other)
    assert mismatch.returncode == 1, mismatch.stderr


def test_unit_changes_preserve_exported_mass_action(checker):
    samples = subprocess.run(
        ["lake", "env", "lean", "--run", "tests/RateUnitSamples.lean"],  # noqa: S607
        cwd=LEAN,
        check=True,
        capture_output=True,
        text=True,
    )
    stoichiometries = [[], [("A", 1)], [("A", 2)], [("A", 2), ("B", 1)]]
    for row in json.loads(samples.stdout):
        for order, reactants in enumerate(stoichiometries):
            coefficient = 2 * (u.liter / u.mole) ** (order - 1) / u.second
            model = exported_model(
                reactants,
                coefficient,
                initial_amount=0 * getattr(u, row["amount"]),
                volume_unit=getattr(u, row["volume"]),
                time_unit=getattr(u, row["time"]),
            )
            compartment, _, _ = declared_symbols(model)
            assert model.get("extentUnits") == row["amount"]
            assert compartment.get("units") == row["volume"]
            assert model.get("timeUnits") == row["time"]
            expected = Fraction(*row["coefficients"][order])
            result = check_export(checker, model, reactants, expected)
            assert result.returncode == 0, (row, order, result.stderr)


@pytest.mark.parametrize(
    "reactants", [[], [("A", 1)], [("A", 2)], [("A", 2), ("B", 1)]]
)
def test_particle_number_rate(checker, reactants):
    model = exported_model(reactants, 2 / u.second)
    result = check_export(checker, model, reactants, 2, count_based=True)
    assert result.returncode == 0, result.stderr
    if sum(n for _, n in reactants) != 1:
        assert check_export(checker, model, reactants, 2).returncode == 1
