"""Check the concrete multiset on both sides of each exported channel."""

from collections import Counter
from fractions import Fraction
from itertools import product
from xml.etree import ElementTree as ET

import pytest

from mobspy import All, BaseSpecies, Simulation, Zero
from mobspy.compiler.expansion import _product_combinations
from mobspy.exceptions import ReactionError

SBML = "{http://www.sbml.org/sbml/level3/version1/core}"


def side(reaction, name):
    occurrences = []
    for ref in reaction.findall(f"{SBML}listOf{name}/{SBML}speciesReference"):
        copies = Fraction(ref.attrib["stoichiometry"])
        assert copies.denominator == 1 and copies > 0
        occurrences.extend([ref.attrib["species"]] * int(copies))
    return tuple(sorted(occurrences))


def channels(family):
    xml = ET.fromstring(Simulation(family).generate_sbml()[0])
    return Counter(
        (side(r, "Reactants"), side(r, "Products")) for r in xml.iter(f"{SBML}reaction")
    )


def test_two_parents_three_products():
    a = BaseSpecies(["A"])
    _ = a.red, a.blue
    2 * a >> 3 * a @ 1
    colors = ["A_dot_red", "A_dot_blue"]
    expected = Counter(
        (tuple(sorted((x, y))), tuple(sorted((x, y, x))))
        for x, y in product(colors, repeat=2)
    )
    assert channels(a) == expected


def test_interleaved_labels_and_characteristic_overrides():
    color, phase = BaseSpecies(["Color", "Phase"])
    _ = color.red, color.blue, color.green, phase.off, phase.on
    family = color * phase
    family.name("A")
    left = (
        family.red.label("pair")
        + family.blue.label("pair")
        + family.green.label("single")
    )
    right = (
        family.on.label("pair")
        + family.label("single")
        + family.off.label("pair")
        + family.label("pair")
        + family.blue.on.label("single")
    )
    left >> right @ 1

    expected = Counter()
    for x, y, z in product(("on", "off"), repeat=3):
        red, blue, green = (
            f"A_dot_red_dot_{x}",
            f"A_dot_blue_dot_{y}",
            f"A_dot_green_dot_{z}",
        )
        reactants = tuple(sorted((red, blue, green)))
        products = tuple(
            sorted(
                (
                    "A_dot_red_dot_on",
                    green,
                    "A_dot_blue_dot_off",
                    red,
                    "A_dot_blue_dot_on",
                )
            )
        )
        expected[reactants, products] += 1
    assert channels(family) == expected


@pytest.mark.parametrize("alongside_resolved_product", [False, True])
def test_missing_all_product_is_reported(alongside_resolved_product):
    a, b = BaseSpecies(["A", "B"])
    _ = b.red, b.blue
    products = a + All[b] if alongside_resolved_product else All[b]
    a >> products @ 3
    a >> Zero @ 7
    with pytest.raises(ReactionError, match=r"\bB\b"):
        Simulation(a).generate_sbml()


def test_explicit_choices_and_sink_are_all_exported():
    a, b, c = BaseSpecies(["A", "B", "C"])
    _ = b.red, b.blue, c.on, c.off
    a >> (All[b] + All[c]) @ 3
    a >> Zero @ 7
    expected = Counter({(("A",), ()): 1})
    for color, state in product(("red", "blue"), ("on", "off")):
        expected[(("A",), (f"B_dot_{color}", f"C_dot_{state}"))] += 1
    assert channels(a | b | c) == expected


@pytest.mark.parametrize(
    ("names", "pools", "message"),
    [
        (["B", "C"], [[(1, "B")]], "No concrete choices for product C"),
        ([], [[]], "More product pools than requested products"),
    ],
)
def test_product_resolver_must_supply_one_pool_per_position(names, pools, message):
    with pytest.raises(ReactionError, match=message):
        list(_product_combinations([{"species": name} for name in names], pools))
