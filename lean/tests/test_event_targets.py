"""Check exported event assignments against independent family selectors."""

# ruff: noqa: S101  # Assertions specify the supported XML fixture.
import json
import subprocess
from fractions import Fraction
from xml.etree import ElementTree as ET

import pytest
from sbml_rates import LEAN, MATH, SBML, number, rational

from mobspy import All, BaseSpecies, Delta, New, Simulation, u
from mobspy.dsl.session_context import reset_session


@pytest.fixture(scope="module")
def checker():
    subprocess.run(["lake", "build", "checkEventTargets"], cwd=LEAN, check=True)  # noqa: S607
    return LEAN / ".lake/build/bin/checkEventTargets"


def formula(node):
    if node.tag == f"{MATH}ci":
        return node.text.strip()
    if node.tag == f"{MATH}cn":
        value = number(node)
        assert value.denominator == 1
        return str(value.numerator)
    assert node.tag == f"{MATH}apply"
    op, left, right = node
    symbol = {f"{MATH}divide": "/", f"{MATH}plus": "+"}[op.tag]
    return f"({formula(left)}{symbol}{formula(right)})"


def export(reverse, volume):
    reset_session()
    color, size, inert = BaseSpecies(["Color", "Size", "Inert"])
    _ = color.red, color.blue, size.small, size.large
    family = color * size
    x = New(family, ["X"])
    inert >> x.red @ 1
    specific = (x.red, 2 / u.liter)
    wildcard = (All[x.red], Delta(3))
    sim = Simulation(x | inert)
    sim.volume = volume * u.liter
    sim.at(1, dict([specific, wildcard] if reverse else [wildcard, specific]))
    model = ET.fromstring(sim.generate_sbml()[0]).find(f"{SBML}model")  # noqa: S314
    (event,) = model.findall(f"{SBML}listOfEvents/{SBML}event")
    rows = []
    for assignment in event.findall(
        f"{SBML}listOfEventAssignments/{SBML}eventAssignment"
    ):
        (rhs,) = assignment.findall(f"{MATH}math/*")
        rows.append((assignment.attrib["variable"], formula(rhs)))
    (compartment,) = model.findall(f"{SBML}listOfCompartments/{SBML}compartment")
    axes = [
        {"name": "Color", "labels": ["red", "blue"]},
        {"name": "Size", "labels": ["small", "large"]},
    ]
    selectors = [
        {"owner": "X", "query": [["Color", "red"]], "wildcard": wild, "quantity": q}
        for wild, q in [(True, "increment"), (False, "density")]
    ]
    return {
        "stocks": [{"name": "X", "ancestors": ["X"], "axes": axes}],
        "declarations": selectors[::-1] if reverse else selectors,
        "quantities": [
            ("increment", {"token": "3", "perVolume": False, "additive": True}),
            ("density", {"token": "2", "perVolume": True, "additive": False}),
        ],
        "volume": rational(Fraction(compartment.attrib["size"])),
        "emitted": rows,
    }


def validate(checker, data):
    return subprocess.run(  # noqa: S603
        [checker], input=json.dumps(data), text=True, capture_output=True, check=False
    )


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("volume", [1, 2])
def test_exported_event_targets(checker, reverse, volume):
    data = export(reverse, volume)
    result = validate(checker, data)
    assert result.returncode == 0, result.stderr
    # Mutate the observations from SBML. A duplicate with the correct formula
    # must also fail, which would be hidden by decoding the rows into a dict.
    first, second = data["emitted"]
    for bad in (
        [first],
        [first, second, first],
        [first, second, ("Inert", "3")],
        [(first[0], second[1]), second],
    ):
        result = validate(checker, {**data, "emitted": bad})
        assert result.returncode == 1
        assert "targets or formulas differ" in result.stderr
