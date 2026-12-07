"""Validate the complete comparison tree read from emitted event and stop triggers."""

# ruff: noqa: S101  # These assertions delimit the checked SBML fragment.
import json
import subprocess
from fractions import Fraction
from xml.etree import ElementTree as ET

import pytest
from sbml_rates import LEAN, MATH, SBML, number, rational

from mobspy import BaseSpecies, Simulation, u
from mobspy.dsl.session_context import reset_session


def pair(op, left, right):
    return {op: {"left": left, "right": right}}


def comparison(op, left, right):
    return {"compare": {"op": op, "left": left, "right": right}}


def weight(m, term):
    return {"scale": {"multiplicity": m, "term": term}}


def literal(basis, value):
    return {basis: {"x": rational(value)}}


def parsed(node):
    if node.tag == f"{MATH}ci":
        return {"species": {"name": node.text.strip()}}
    if node.tag == f"{MATH}cn":
        return literal("concentration", number(node))
    assert node.tag == f"{MATH}apply"
    op, left, right = node
    symbol = op.tag.removeprefix(MATH)
    if symbol == "times":
        multiplicity = number(left)
        assert multiplicity.denominator == 1
        return weight(multiplicity.numerator, parsed(right))
    left, right = parsed(left), parsed(right)
    if symbol in {"plus", "and", "or"}:
        return pair({"plus": "add", "and": "both", "or": "either"}[symbol], left, right)
    return comparison(
        {"lt": "lt", "gt": "gt", "leq": "le", "geq": "ge"}[symbol], left, right
    )


@pytest.fixture(scope="module")
def checker():
    subprocess.run(["lake", "build", "checkCondition"], cwd=LEAN, check=True)  # noqa: S607
    return LEAN / ".lake/build/bin/checkCondition"


@pytest.mark.parametrize("stopping", [False, True])
def test_exported_comparison_tree(checker, stopping):
    reset_session()
    a, b = BaseSpecies(["A", "B"])
    a.red(0), a.blue(0)
    b >> a.red @ 1
    sim = Simulation(a | b)
    sim.volume = 2 * u.liter
    threshold = 14
    guard = ((2 * a.red + a.blue >= threshold) & (a.red < a.blue)) | (
        a.red <= 1 / u.liter
    )
    if stopping:
        sim.duration = guard
    else:
        sim.when(guard, {b: 1})
    model = ET.fromstring(sim.generate_sbml()[0]).find(f"{SBML}model")  # noqa: S314
    (trigger,) = model.findall(
        f"{SBML}listOfEvents/{SBML}event/{SBML}trigger/{MATH}math/*"
    )
    volume = Fraction(
        model.find(f"{SBML}listOfCompartments/{SBML}compartment").get("size")
    )
    red = {"species": {"name": "A_dot_red"}}
    blue = {"species": {"name": "A_dot_blue"}}
    source = pair(
        "either",
        pair(
            "both",
            comparison(
                "ge",
                pair("add", weight(2, red), weight(1, blue)),
                literal("amount", 14),
            ),
            comparison("lt", weight(1, red), weight(1, blue)),
        ),
        comparison("le", weight(1, red), literal("concentration", 1)),
    )

    def verify():
        payload = {
            "volume": rational(volume),
            "source": source,
            "emitted": parsed(trigger),
        }
        return subprocess.run(  # noqa: S603
            [checker],
            input=json.dumps(payload),
            text=True,
            capture_output=True,
            check=False,
        )

    result = verify()
    assert result.returncode == 0, result.stderr
    # Change an inclusive comparison at equality, then change the boolean connective.
    op = next(trigger.iter(f"{MATH}geq"))
    op.tag = f"{MATH}gt"
    assert verify().returncode == 1
    op.tag = f"{MATH}geq"
    trigger[0].tag = f"{MATH}and"
    assert verify().returncode == 1
