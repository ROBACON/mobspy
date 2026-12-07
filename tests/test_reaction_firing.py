"""The same species can be both consumed and produced in one stochastic step."""

import pytest

from mobspy.compiler.expansion import construct_single_reaction_for_sbml

from .firing import export_reaction, observe_firing


@pytest.mark.parametrize("a", [1, 2])
def test_one_firing_with_shared_species(a):
    before = {"A": a, "B": 1, "C": 0, "D": 7}
    xml = export_reaction([(2, "A"), (1, "B")], [(1, "A"), (3, "C")], before)
    change, observed, after, rate, next_rate = observe_firing(xml)
    assert observed == before
    assert change == {"A": -1, "B": -1, "C": 3, "D": 0}
    if a == 1:
        assert rate == 0
        assert after is None
    else:
        assert rate == pytest.approx(2)
        assert after == {"A": 1, "B": 0, "C": 3, "D": 7}
        assert next_rate == 0


def test_constructor_groups_each_side_in_first_occurrence_order():
    reaction = construct_single_reaction_for_sbml(
        ["B", "A", "A"], [(1, "A"), (0, "D"), (2, "C"), (1, "C")], "k * A"
    )
    assert reaction.reactants == [(1, "B"), (2, "A")]
    assert reaction.products == [(1, "A"), (0, "D"), (3, "C")]
    assert reaction.kinetics == "k * A"
