"""Cross-check a complete mixed network with two channels for the same jump."""

# ruff: noqa: S101  # Assertions specify the fragment and the independent source model.

import json
import subprocess
from collections import Counter
from copy import deepcopy
from functools import reduce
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
    number,
    rows,
)

from mobspy import BaseSpecies, Simulation, u
from mobspy.dsl.session_context import reset_session
from mobspy.sbml.runner import copasi_model


def binary(op, left, right):
    return {"binary": {"op": op, "left": left, "right": right}}


def source_model():
    def substrate(name):
        return {"atom": {"x": {"species": {"name": name, "mode": "concentration"}}}}

    def channel(names, products, law):
        return {
            "reactants": [{"species": name, "multiplicity": 1} for name in names],
            "products": [(1, name) for name in products],
            "law": law,
        }

    a, c = substrate("A"), substrate("C")
    one = {"atom": {"x": {"number": {"n": {"integer": {"i": 1}}}}}}
    custom = binary("div", binary("mul", a, c), binary("add", one, c))
    return [
        channel(["A"], ["B"], {"mass": {"countBased": True, "coefficient": [2, 1]}}),
        channel(
            ["A", "C"],
            ["B", "C"],
            {"custom": {"perVolume": False, "expression": custom}},
        ),
        channel(["A"], ["C"], {"mass": {"countBased": False, "coefficient": [5, 1]}}),
    ]


def export(method, catalyst):
    reset_session()
    a, b, c = BaseSpecies(["A", "B", "C"])
    a >> b @ (2 / u.second)
    (a + c) >> (b + c) @ (lambda first, cat: first * cat / (1 + cat))
    a >> c @ 5
    a(6), c(catalyst)
    sim = Simulation(a | b | c)
    sim.volume = VOLUME * u.liter
    sim.simulation_method = method
    return sim.generate_sbml()[0]


def arithmetic(node, symbols):
    if node.tag == f"{MATH}ci":
        token = node.text.strip()
        assert token in symbols
        return {"atom": {"x": token}}
    if node.tag == f"{MATH}cn":
        value = number(node)
        assert value.denominator == 1  # Only integer literals occur in this fixture.
        return {"atom": {"x": str(value.numerator)}}
    assert node.tag == f"{MATH}apply"
    op, *args = node
    operation = {"plus": "add", "times": "mul", "minus": "sub", "divide": "div"}[
        op.tag.removeprefix(MATH)
    ]
    assert len(args) >= 2  # noqa: PLR2004  # Binary or associative n-ary operation.
    return reduce(
        lambda a, b: binary(operation, a, b), (arithmetic(arg, symbols) for arg in args)
    )


@pytest.fixture(scope="module")
def checker():
    subprocess.run(["lake", "build", "checkTransitionRates"], cwd=LEAN, check=True)  # noqa: S607
    return LEAN / ".lake/build/bin/checkTransitionRates"


def check_export(checker, model):
    _, compartment, species = declared_symbols(model)
    assert model.get("extentUnits") == "item"
    assert model.get("timeUnits") == "second"
    assert model.find(f"{SBML}listOfEvents") is None
    table = []
    for r in model.findall(f"{SBML}listOfReactions/{SBML}reaction"):
        assert r.get("reversible") == "false"
        rs, ps = sorted(rows(r, "Reactants")), sorted(rows(r, "Products"))
        (root,) = r.findall(f"{SBML}kineticLaw/{MATH}math/*")
        # Suggest a source row. Lean checks both sides and the law.
        if (1, "C") in rs:
            index, law = (
                1,
                {"custom": {"formula": arithmetic(root, species | {compartment})}},
            )
        else:
            index = 0 if ps == [(1, "B")] else 2
            law = {"mass": {"formula": expression(root, compartment, species)}}
        emitted = {
            "reactants": [{"species": s, "multiplicity": m} for m, s in rs],
            "products": ps,
            "law": law,
        }
        table.append({"sourceIndex": index, "emitted": emitted})
    return subprocess.run(  # noqa: S603
        [checker],
        input=json.dumps(
            {"particlesPerUnit": [1, 1], "source": source_model(), "rows": table}
        ),
        text=True,
        capture_output=True,
        check=False,
    )


@pytest.mark.parametrize("method", ["directmethod", "stochastic"])
@pytest.mark.parametrize("catalyst", [0, 3])
def test_rate_to_same_successor(checker, method, catalyst):
    xml = export(method, catalyst)
    model = ET.fromstring(xml).find(f"{SBML}model")  # noqa: S314
    result = check_export(checker, model)
    assert result.returncode == 0, result.stderr
    jumps = {}
    for r in model.findall(f"{SBML}listOfReactions/{SBML}reaction"):
        delta = Counter()
        for m, s in rows(r, "Products"):
            delta[s] += m
        for m, s in rows(r, "Reactants"):
            delta[s] -= m
        jumps[r.get("id")] = delta
    with copasi_model(xml) as backend:
        reactions = list(backend.getModel().getReactions())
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
        observed = sum(
            data.iloc[0, i + 1]
            for i, r in enumerate(reactions)
            if jumps[r.getSBMLId()] == Counter(A=-1, B=1)
        )
    concentration = catalyst / VOLUME
    assert observed == pytest.approx(
        12 + (6 / VOLUME) * concentration / (1 + concentration)
    )


@pytest.mark.parametrize("damage", ["duplicate", "replace", "product", "law"])
def test_corrupt_network_is_rejected(checker, damage):
    model = ET.fromstring(export("stochastic", 3)).find(f"{SBML}model")  # noqa: S314
    reactions = model.find(f"{SBML}listOfReactions")
    custom = next(r for r in reactions if (1, "C") in rows(r, "Reactants"))
    if damage in {"duplicate", "replace"}:
        if damage == "replace":
            reactions.remove(next(r for r in reactions if r is not custom))
        extra = deepcopy(custom)
        extra.set("id", "extra")
        reactions.append(extra)
    elif damage == "product":
        custom.find(f"{SBML}listOfProducts/{SBML}speciesReference").set(
            "stoichiometry", "2"
        )
    else:
        literal = next(custom.iter(f"{MATH}cn"))
        literal.text = "2"
    assert check_export(checker, model).returncode == 1
