"""Validate SBML for an inherited rule with a repeated reactant and a catalyst."""

# ruff: noqa: S101  # Assertions specify the supported SBML fragment.
import json
import subprocess
from copy import deepcopy
from fractions import Fraction
from xml.etree import ElementTree as ET

import basico
import pytest
from sbml_rates import (
    LEAN,
    MATH,
    SBML,
    VOLUME,
    declared_symbols,
    expression,
    rational,
    rows,
)

from mobspy import All, BaseSpecies, New, Simulation, u
from mobspy.dsl.session_context import reset_session
from mobspy.sbml.runner import copasi_model


@pytest.fixture(scope="module")
def checker():
    subprocess.run(["lake", "build", "checkFamilyNetwork"], cwd=LEAN, check=True)  # noqa: S607
    return LEAN / ".lake/build/bin/checkFamilyNetwork"


def source():
    axes = [
        {"name": "Color", "labels": ["red", "blue"]},
        {"name": "Size", "labels": ["small", "large"]},
    ]
    stocks = [
        {"name": name, "ancestors": ["Family", name], "axes": axes}
        for name in ["X", "Y"]
    ]
    stocks.append({"name": "B", "ancestors": ["B"], "axes": []})
    red, blue = [["Color", "red"]], [["Color", "blue"]]
    catalyst = {"family": "B", "query": [], "copies": 1}
    rule = {
        "reactants": [{"family": "Family", "query": red, "copies": 2}, catalyst],
        "products": [{"family": "Family", "query": blue, "copies": 1}, catalyst],
        "law": {"mass": {"countBased": True, "coefficient": [2, 1]}},
    }

    def particles(n):
        return {"particles": {"n": n}}

    seeds = [
        {"owner": "X", "query": red, "wildcard": False, "amount": particles(7)},
        {"owner": "X", "query": [], "wildcard": True, "amount": particles(1)},
        {
            "owner": "X",
            "query": [["Size", "large"]],
            "wildcard": True,
            "amount": {"concentration": {"value": [2, 1]}},
        },
        {"owner": "B", "query": [], "wildcard": False, "amount": particles(2)},
    ]
    return {
        "stocks": stocks,
        "rules": [rule],
        "seeds": seeds,
        "particlesPerUnit": [1, 1],
    }


def export(method):
    reset_session()
    color, size, b = BaseSpecies(["Color", "Size", "B"])
    _ = color.red, color.blue, size.small, size.large
    family = color * size
    x, y = New(family, ["X", "Y"])
    2 * family.red + b >> (family.blue + b) @ (2 / u.second)
    x.red(7)
    All[x](1)
    All[x.large](2 / u.liter)
    b(2)
    sim = Simulation(x | y | b)
    sim.volume = VOLUME * u.liter
    sim.simulation_method = method
    return sim.generate_sbml()[0]


def validate(checker, model):
    volume, compartment, species = declared_symbols(model)
    assert model.get("extentUnits") == model.get("substanceUnits") == "item"
    assert model.get("timeUnits") == "second"
    assert model.find(f"{SBML}listOfEvents") is None
    payload = source()
    payload["volume"] = rational(Fraction(volume.get("size")))
    payload["native"] = [
        (s.get("id"), rational(Fraction(s.attrib["initialAmount"])))
        for s in model.findall(f"{SBML}listOfSpecies/{SBML}species")
    ]
    payload["emitted"] = []
    for r in model.findall(f"{SBML}listOfReactions/{SBML}reaction"):
        assert r.get("reversible") == "false"
        (root,) = r.findall(f"{SBML}kineticLaw/{MATH}math/*")
        payload["emitted"].append(
            {
                "reactants": [
                    {"species": name, "multiplicity": m}
                    for m, name in rows(r, "Reactants")
                ],
                "products": rows(r, "Products"),
                "law": {"mass": {"formula": expression(root, compartment, species)}},
            }
        )
    return subprocess.run(  # noqa: S603
        [checker],
        input=json.dumps(payload),
        text=True,
        capture_output=True,
        check=False,
    )


@pytest.mark.parametrize("method", ["stochastic", "directmethod"])
def test_family_network(checker, method):
    xml = export(method)
    model = ET.fromstring(xml).find(f"{SBML}model")  # noqa: S314
    result = validate(checker, model)
    assert result.returncode == 0, result.stderr
    # Red X has 7 small + 6 large particles. Red Y is initially absent.
    # Each ordered pair of distinct red particles can react with either catalyst.
    red = 7 + 2 * VOLUME
    with copasi_model(xml) as backend:
        reactions = backend.getModel().getReactions()
        refs = [str(r.getPropensityReference().getCN()) for r in reactions]
        data = basico.run_time_course_with_output(
            ["Time", *refs],
            0.001,
            model=backend,
            method=method,
            automatic=False,
            step_number=1,
        )
        assert data.iloc[0, 0] == 0
        assert sum(data.iloc[0, 1:]) == pytest.approx(2 * red * (red - 1) * 2)


@pytest.mark.parametrize(
    "damage", ["replace-channel", "product", "initial-amount", "omit-zero-species"]
)
def test_rejects_damaged_family(checker, damage):
    model = ET.fromstring(export("stochastic")).find(f"{SBML}model")  # noqa: S314
    table = model.find(f"{SBML}listOfReactions")
    species = model.find(f"{SBML}listOfSpecies")
    if damage == "replace-channel":
        duplicate = deepcopy(table[1])
        duplicate.set("id", table[0].get("id"))
        table.remove(table[0])
        table.append(duplicate)
    elif damage == "product":
        row = next(
            r for r in table if (1, "X_dot_blue_dot_large") in rows(r, "Products")
        )
        product = next(
            e for e in row.find(f"{SBML}listOfProducts") if e.get("species") != "B"
        )
        product.set("species", "X_dot_blue_dot_small")
    elif damage == "initial-amount":
        next(s for s in species if s.get("id") == "X_dot_red_dot_small").set(
            "initialAmount", "1"
        )
    else:
        species.remove(
            next(s for s in species if s.get("id") == "Y_dot_blue_dot_small")
        )
    result = validate(checker, model)
    assert result.returncode == 1, result.stderr
