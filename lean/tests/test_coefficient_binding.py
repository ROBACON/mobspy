"""Compare bound and literal coefficients in the actual exported SBML."""

import math

import pytest
from sbml_rates import MATH, SBML, exported_model, kinetic_math, number
from scipy.constants import N_A

from mobspy import u


def evaluate_product(node, symbols):
    if node.tag == f"{MATH}cn":
        return float(number(node))
    if node.tag == f"{MATH}ci":
        return symbols[node.text.strip()]
    op, *args = node
    assert node.tag == f"{MATH}apply"  # noqa: S101
    assert op.tag == f"{MATH}times"  # noqa: S101
    return math.prod(evaluate_product(arg, symbols) for arg in args)


@pytest.mark.parametrize("reactants", [[], [("A", 1)], [("A", 2), ("B", 1)]])
@pytest.mark.parametrize("model_unit", ["item", "mole", "millimole"])
@pytest.mark.parametrize(
    "basis", ["count", "particle_concentration", "molar_concentration"]
)
def test_parameter_substitution(reactants, model_unit, basis):
    order = sum(m for _, m in reactants)
    q = 90 / u.minute
    p = {"item": 1, "mole": N_A, "millimole": N_A / 1000}[model_unit]
    initial = 0 if model_unit == "item" else 0 * getattr(u, model_unit)
    if basis == "particle_concentration":
        q = q * u.liter ** (order - 1)
    elif basis == "molar_concentration":
        q = q * (u.liter / u.mole) ** (order - 1)
    for parameterized in [False, True]:
        model = exported_model(
            reactants, q, initial_amount=initial, parameterized=parameterized
        )
        assert model.get("extentUnits") == model_unit  # noqa: S101
        values = {
            el.get("id"): float(el.get("value"))
            for el in model.findall(f"{SBML}listOfParameters/{SBML}parameter")
        }
        law = kinetic_math(model)
        if parameterized:
            assert any(n.text.strip() == "k" for n in law.iter(f"{MATH}ci"))  # noqa: S101
        # A and B have native amounts 2 and 5. Vary V at fixed amounts to test
        # whether each law has the right number of compartment factors.
        for volume in [2, 7]:
            symbols = dict(values, c1=volume, A=2 / volume, B=5 / volume)
            observed = evaluate_product(law, symbols)
            particles = {"A": 2 * p, "B": 5 * p}
            copies = math.prod(particles[s] ** m for s, m in reactants)
            per_count = 1.5
            if basis != "count":
                capacity = volume if basis == "particle_concentration" else N_A * volume
                per_count *= capacity ** (1 - order)
            expected = per_count * copies / p
            assert observed == pytest.approx(expected, rel=1e-12, abs=0)  # noqa: S101


@pytest.mark.parametrize("model_unit", ["item", "mole", "millimole"])
def test_parameter_amount_source(model_unit):
    initial = 0 if model_unit == "item" else 0 * getattr(u, model_unit)
    q = 90 * u.millimole / u.minute
    expected = {"item": 0.0015 * N_A, "mole": 0.0015, "millimole": 1.5}[model_unit]
    for parameterized in [False, True]:
        model = exported_model(
            [], q, initial_amount=initial, parameterized=parameterized
        )
        values = {
            p.get("id"): float(p.get("value"))
            for p in model.findall(f"{SBML}listOfParameters/{SBML}parameter")
        }
        rate = evaluate_product(kinetic_math(model), dict(values, c1=7))
        assert rate == pytest.approx(expected, rel=1e-12, abs=0)  # noqa: S101
