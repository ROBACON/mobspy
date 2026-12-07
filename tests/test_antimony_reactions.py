"""Reaction sides retain their individual stoichiometries in exported Antimony."""

import libsbml
import pytest

from mobspy import BaseSpecies, Simulation, Zero

from .antimony_export import read_export


@pytest.mark.parametrize(
    ("reactants", "products"),
    [
        ([(2, "A")], [(1, "B")]),
        ([(1, "A")], [(1, "B"), (2, "C")]),
        ([(2, "A"), (3, "B")], [(1, "A"), (4, "C")]),
        ([], [(3, "A")]),
        ([(3, "A")], []),
    ],
)
def test_export_preserves_reaction_sides(reactants, products):
    a, b, c = BaseSpecies(["A", "B", "C"])
    species = {"A": a, "B": b, "C": c}

    def side(terms):
        if not terms:
            return Zero
        first, *rest = [n * species[name] for n, name in terms]
        return sum(rest, first)

    side(reactants) >> side(products) @ 1
    sim = Simulation(a | b | c)
    for xml in (sim.generate_sbml()[0], read_export(sim)):
        doc = libsbml.readSBMLFromString(xml)
        (reaction,) = doc.getModel().getListOfReactions()
        assert not reaction.getReversible()
        for references, expected in (
            (reaction.getListOfReactants(), reactants),
            (reaction.getListOfProducts(), products),
        ):
            assert [
                (r.getStoichiometry(), r.getSpecies()) for r in references
            ] == expected
