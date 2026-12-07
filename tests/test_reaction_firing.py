"""The same species can be both consumed and produced in one stochastic step."""

import pytest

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
