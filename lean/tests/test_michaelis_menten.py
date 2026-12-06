"""Validate the exported saturation law for both substrate and maximum-rate units."""

# ruff: noqa: S101  # Assertions specify the checked fragment and the expected verdict.

import json
import subprocess
from functools import reduce
from xml.etree import ElementTree as ET

import pytest
from sbml_rates import (
    LEAN,
    MATH,
    declared_symbols,
    exported_model,
    expression,
    kinetic_math,
    product,
    rational,
)

from mobspy import u


def multiply(left, right):
    if "product" in left and "product" in right:
        term = product(left["product"]["term"], right["product"]["term"])
        return {"product": {"term": term}}
    return {"mul": {"left": left, "right": right}}


def formula(node, compartment, species):
    if node.tag != f"{MATH}apply":
        return {"product": {"term": expression(node, compartment, species)}}
    op, *args = node
    children = [formula(arg, compartment, species) for arg in args]
    if op.tag == f"{MATH}times":
        return reduce(multiply, children)
    kind = {f"{MATH}plus": "add", f"{MATH}divide": "div"}[op.tag]
    left, right = children
    return {kind: {"left": left, "right": right}}


@pytest.fixture(scope="module")
def checker():
    subprocess.run(["lake", "build", "MobsPy", "MobsPy.RateJson"], cwd=LEAN, check=True)  # noqa: S607
    return ["lake", "env", "lean", "--run", "tests/CheckMichaelisMenten.lean"]


@pytest.mark.parametrize("per_volume", [False, True])
@pytest.mark.parametrize("use_concentration", [False, True])
def test_exported_saturation_rate(checker, use_concentration, per_volume):
    km = 2 / u.liter if use_concentration else 2
    vmax = 7 / u.second
    if per_volume:
        vmax = vmax / u.liter
    model = exported_model([("A", 1)], lambda a: vmax * a / (km + a))
    _, compartment, species = declared_symbols(model)
    math = kinetic_math(model)
    source = {
        "substrate": "A",
        "substrateUnit": "concentration" if use_concentration else "amount",
        "maximumUnit": "concentrationPerTime" if per_volume else "amountPerTime",
        "vmax": rational(7),
        "km": rational(2),
    }

    def check():
        payload = {"source": source, "law": formula(math, compartment, species)}
        return subprocess.run(  # noqa: S603
            checker,
            input=json.dumps(payload),
            cwd=LEAN,
            text=True,
            capture_output=True,
            check=False,
        )

    result = check()
    assert result.returncode == 0, result.stderr
    if use_concentration and per_volume:
        # Reintroduce the old double division in both substrate references.
        for ci in list(math.iter(f"{MATH}ci")):
            if ci.text.strip() == "A":
                ci.tag, ci.text = f"{MATH}apply", None
                ET.SubElement(ci, f"{MATH}divide")
                ET.SubElement(ci, f"{MATH}ci").text = "A"
                ET.SubElement(ci, f"{MATH}ci").text = compartment
        mismatch = check()
        assert mismatch.returncode == 1, mismatch.stderr
