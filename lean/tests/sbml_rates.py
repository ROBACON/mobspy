"""Read species declarations and exact MathML constants from exported SBML."""

# ruff: noqa: S101  # Validate the SBML fragment used by the checkers.

from fractions import Fraction
from functools import reduce
from operator import add
from pathlib import Path
from xml.etree import ElementTree as ET

from mobspy import BaseSpecies, ModelParameters, Simulation, Zero, u
from mobspy.dsl.session_context import reset_session

LEAN = Path(__file__).resolve().parents[1]
SBML = "{http://www.sbml.org/sbml/level3/version1/core}"
MATH = "{http://www.w3.org/1998/Math/MathML}"
VOLUME = 3


def exported_model(  # noqa: PLR0913  # Model and native unit choices.
    reactants,
    rate,
    *,
    initial_amount=0,
    volume_unit=u.liter,
    time_unit=u.second,
    parameterized=False,
):
    reset_session()
    a, b, c = BaseSpecies(["A", "B", "C"])
    species = {"A": a, "B": b}
    terms = [copies * species[name] for name, copies in reactants]
    lhs = reduce(add, terms) if terms else Zero
    if parameterized:
        k = ModelParameters(rate)
        rate = k
    lhs >> c @ rate  # MobsPy registers a reaction when this expression is evaluated.
    c(initial_amount)
    sim = Simulation(a | b | c)
    sim.simulation_method = "deterministic"
    sim.volume = VOLUME * volume_unit
    sim.duration = 1 * time_unit
    document = ET.fromstring(sim.generate_sbml()[0])  # noqa: S314  # Locally generated fixture.
    model = document.find(f"{SBML}model")
    (reaction,) = model.findall(f"{SBML}listOfReactions/{SBML}reaction")
    references = reaction.findall(f"{SBML}listOfReactants/{SBML}speciesReference")
    assert sorted(
        (ref.get("species"), Fraction(ref.get("stoichiometry"))) for ref in references
    ) == sorted(reactants)
    return model


def rational(value):
    return [value.numerator, value.denominator]


def number(node):
    """Preserve the exact decimal written in MathML, including scientific notation."""
    mantissa = Fraction(node.text.strip())
    if node.get("type") == "e-notation":
        (separator,) = node
        assert separator.tag == f"{MATH}sep"
        return mantissa * Fraction(10) ** int(separator.tail.strip())
    assert len(node) == 0
    assert node.get("type") in (None, "real", "integer")
    return mantissa


def product(left, right):
    return {"mul": {"left": left, "right": right}}


def expression(node, compartment, species):
    if node.tag == f"{MATH}cn":
        return {"literal": {"value": rational(number(node))}}
    if node.tag == f"{MATH}ci":
        name = node.text.strip()
        if name == compartment:
            return {"var": {"symbol": "compartment"}}
        assert name in species, f"Unknown species symbol {name!r}"
        return {"var": {"symbol": {"species": {"name": name}}}}
    assert node.tag == f"{MATH}apply"
    op, *args = node
    assert op.tag == f"{MATH}times"
    assert args
    return reduce(product, (expression(arg, compartment, species) for arg in args))


def kinetic_math(model):
    (law,) = model.findall(f"{SBML}listOfReactions/{SBML}reaction/{SBML}kineticLaw")
    (math,) = law
    assert math.tag == f"{MATH}math"
    (root,) = math
    return root


def declared_symbols(model):
    (compartment,) = model.findall(f"{SBML}listOfCompartments/{SBML}compartment")
    assert compartment.get("constant") == "true"
    assert Fraction(compartment.get("size")) == VOLUME
    compartment_id = compartment.get("id")
    species = set()
    for entry in model.findall(f"{SBML}listOfSpecies/{SBML}species"):
        assert entry.get("compartment") == compartment_id
        assert entry.get("hasOnlySubstanceUnits") == "false"
        species.add(entry.get("id"))
    return compartment, compartment_id, species


def rows(reaction, side):
    refs = reaction.findall(f"{SBML}listOf{side}/{SBML}speciesReference")
    result = []
    for ref in refs:
        copies = Fraction(ref.attrib["stoichiometry"])
        assert copies.denominator == 1
        assert copies >= 0
        assert ref.attrib["constant"] == "true"
        result.append((int(copies), ref.attrib["species"]))
    return result
