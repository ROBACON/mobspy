"""Compare the source rule, both SBML sides, the COPASI matrix, and one firing."""

# ruff: noqa: S101  # Assertions specify the checked SBML fragment and observations.

import json
import subprocess
from fractions import Fraction
from xml.etree import ElementTree as ET

import pytest
from sbml_rates import LEAN, SBML

from tests.firing import export_reaction, observe_firing


@pytest.fixture(scope="module")
def checker():
    subprocess.run(["lake", "build", "checkFiring"], cwd=LEAN, check=True)  # noqa: S607
    return LEAN / ".lake/build/bin/checkFiring"


def read_sides(xml):
    root = ET.fromstring(xml)  # noqa: S314  # Locally generated fixture.
    (reaction,) = root.findall(f".//{SBML}listOfReactions/{SBML}reaction")

    assert reaction.attrib["reversible"] == "false"
    for species in root.findall(f".//{SBML}listOfSpecies/{SBML}species"):
        assert species.attrib["boundaryCondition"] == "false"
        assert species.attrib["constant"] == "false"

    def rows(tag):
        result = []
        for ref in reaction.findall(f"{SBML}{tag}/{SBML}speciesReference"):
            assert ref.attrib["constant"] == "true"
            m = Fraction(ref.attrib["stoichiometry"])
            assert m.denominator == 1
            assert m >= 0
            result.append((m.numerator, ref.attrib["species"]))
        return result

    return {"reactants": rows("listOfReactants"), "products": rows("listOfProducts")}


def check(checker, source, emitted, particles):
    payload = {
        "source": source,
        "emitted": emitted,
        "particles": list(particles.items()),
    }
    return subprocess.run(  # noqa: S603
        [checker],
        input=json.dumps(payload),
        text=True,
        capture_output=True,
        check=False,
    )


@pytest.mark.parametrize(
    ("reactants", "products", "a"),
    [
        ([(1, "A"), (1, "B"), (1, "A")], [(1, "A"), (3, "C")], 1),
        ([(1, "A"), (1, "B"), (1, "A")], [(1, "A"), (3, "C")], 2),
        ([(1, "A"), (1, "B")], [(1, "A"), (1, "C")], 0),
        ([(1, "A"), (1, "B")], [(1, "A"), (1, "C")], 1),
        ([], [(3, "C")], 0),
        ([(2, "A")], [], 2),
    ],
)
def test_accepted_firing_matches_backend(checker, reactants, products, a):
    particles = {"A": a, "B": 1, "C": 0, "D": 7}
    xml = export_reaction(reactants, products, particles)
    source = {"reactants": reactants, "products": products}
    result = check(checker, source, read_sides(xml), particles)
    assert result.returncode == 0, result.stderr
    predicted = json.loads(result.stdout)
    change, before, after, _, _ = observe_firing(xml)
    assert before == particles
    assert change == dict(zip(particles, predicted["change"], strict=True))
    if predicted["after"] is None:
        assert after is None
    else:
        assert after == dict(zip(particles, predicted["after"], strict=True))


@pytest.mark.parametrize("mutation", ["cancel_shared_species", "drop_product_copy"])
def test_checker_rejects_bad_sides(checker, mutation):
    source = {"reactants": [(2, "A"), (1, "B")], "products": [(1, "A"), (3, "C")]}
    particles = {"A": 1, "B": 1, "C": 0}
    emitted = read_sides(
        export_reaction(source["reactants"], source["products"], particles)
    )
    if mutation == "cancel_shared_species":
        # Identical matrix column, different enabling condition.
        emitted = {"reactants": [(1, "A"), (1, "B")], "products": [(3, "C")]}
    else:
        emitted["products"] = [
            (m - 1 if s == "C" else m, s) for m, s in emitted["products"]
        ]
    result = check(checker, source, emitted, particles)
    assert result.returncode == 1, result.stderr
