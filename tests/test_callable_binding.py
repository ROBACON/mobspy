"""An asymmetric custom rate makes a permutation of callback arguments observable."""

import pytest

from mobspy import BaseSpecies, New, Simulation, Zero
from tests.stochastic_rates import channel_rates


@pytest.mark.parametrize("method", ["directmethod", "stochastic"])
def test_ordered_occurrences_determine_each_channel_rate(method):
    a, b = BaseSpecies(["A", "B"])
    a.red(2)
    a.blue(8)
    b(3)

    def rate(left, right, third):
        return third * right * left / (2 + left)

    (2 * a + b) >> a @ rate
    sim = Simulation(a | b)
    sim.simulation_method = method
    channels = channel_rates(sim, method)

    red, blue = "A_dot_red", "A_dot_blue"
    # The product inherits the first A, distinguishing the two mixed channels.
    mixed = ((blue, 1), (red, 1), ("B", 1))
    expected = {
        (((red, 2), ("B", 1)), ((red, 1),)): 1.5,
        (mixed, ((red, 1),)): 12,
        (mixed, ((blue, 1),)): 4.8,
        (((blue, 2), ("B", 1)), ((blue, 1),)): 16.8,
    }
    assert len(channels) == len(expected)
    actual = {
        (tuple(sorted(reactants)), products): value
        for (reactants, products), value in channels
    }
    assert actual == pytest.approx(expected)


def test_inherited_reactants_bind_the_concrete_owner_and_ignore_trailing_occurrences():
    parent, b = BaseSpecies(["Parent", "B"])
    child, sibling = New(parent, ["Child", "Sibling"])
    seen = set()

    def rate(first):
        seen.add(
            (first.get_state(), first.get_name(), first.is_a(parent), first.is_a(child))
        )
        return 1

    (parent + b) >> Zero @ rate
    Simulation(child | sibling | b).compile()
    assert seen == {("Child", "Child", True, True), ("Sibling", "Sibling", True, False)}


def test_extra_parameters_get_the_null_species_and_zero_parameters_are_allowed():
    a, b = BaseSpecies(["A", "B"])
    seen = []

    def longer(first, *, missing):
        seen.append((first.get_name(), missing.get_state()))
        return 1

    def source():
        seen.append(())
        return 1

    a >> b @ longer
    Zero >> a @ source
    Simulation(a | b).compile()
    assert set(seen) == {("A", "$Null"), ()}
