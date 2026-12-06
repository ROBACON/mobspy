"""Check real MobsPy compiler output against the Lean semantics."""

import json
import subprocess
from dataclasses import asdict
from pathlib import Path

import pytest

from mobspy import BaseSpecies, Simulation
from mobspy.dsl.session_context import reset_session

LEAN = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def checker():
    subprocess.run(["lake", "build", "checkExpansion"], cwd=LEAN, check=True)  # noqa: S607
    return LEAN / ".lake" / "build" / "bin" / "checkExpansion"


def check_compilation(checker, sim, rule):
    compiled = {
        "species": list(sim._species_for_sbml),
        "reactions": [asdict(entry) for entry in sim._reactions_for_sbml.values()],
    }
    subprocess.run(  # noqa: S603
        [checker],
        input=json.dumps({"rule": rule, "compiled": compiled}),
        text=True,
        check=True,
    )


@pytest.mark.parametrize("position", [0, 1, 2])
def test_unary_expansion(checker, position):
    reset_session()
    color, shape, size = BaseSpecies(["Color", "Shape", "Size"])
    # These axes are already in the lexicographic coordinate order of the SBML names.
    axes = [["amber", "cyan", "red"], ["flat", "round"], ["large", "small"]]
    parents = [color, shape, size]
    for parent, labels in zip(parents, axes, strict=True):
        for label in labels:
            getattr(parent, label)

    thing = size * color * shape
    parent = parents[position]
    source, target = axes[position][:2]
    getattr(parent, source) >> getattr(parent, target) @ 2
    sim = Simulation(thing)
    sim.compile(verbose=False)

    rule = {
        "family": "thing",
        "before": axes[:position],
        "axis": axes[position],
        "after": axes[position + 1 :],
        "source": source,
        "target": target,
        "rate": 2,
    }
    check_compilation(checker, sim, rule)


def test_overlapping_identifiers(checker):
    reset_session()
    first, second = BaseSpecies(["First", "Second"])
    _ = first.a, first.a_dot, second.b, second.dot_b
    thing = first * second
    first.a >> first.a_dot @ 2
    sim = Simulation(thing)
    sim.compile(verbose=False)
    check_compilation(
        checker,
        sim,
        {
            "family": "thing",
            "before": [],
            "axis": ["a", "a_dot"],
            "after": [["b", "dot_b"]],
            "source": "a",
            "target": "a_dot",
            "rate": 2,
        },
    )
