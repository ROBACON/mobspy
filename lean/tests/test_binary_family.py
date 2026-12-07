"""Check the full exported family sink and its initial COPASI flux or propensity."""

# ruff: noqa: S101  # Assertions specify the checked model and its rates.

import json
import subprocess
from fractions import Fraction
from xml.etree import ElementTree as ET

import basico
import pytest
from sbml_rates import LEAN, MATH, SBML, VOLUME, declared_symbols, expression

from mobspy import BaseSpecies, Simulation, Zero, u
from mobspy.compiler import expansion
from mobspy.dsl.session_context import reset_session
from mobspy.sbml.runner import copasi_model


@pytest.fixture(scope="module")
def checker():
    subprocess.run(["lake", "build", "checkBinaryFamily"], cwd=LEAN, check=True)  # noqa: S607
    return LEAN / ".lake/build/bin/checkBinaryFamily"


def family_model(counts, unit, method):
    reset_session()
    a = BaseSpecies(["A"])
    for label, count in counts.items():
        getattr(a, label)(count)
    rate = 3 / u.second if unit == "count" else 3 * u.liter / u.second
    2 * a >> Zero @ rate
    sim = Simulation(a)
    sim.volume = VOLUME * u.liter
    sim.simulation_method = method
    return sim.generate_sbml()[0]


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


def check_export(checker, xml, counts, unit):
    model = ET.fromstring(xml).find(f"{SBML}model")  # noqa: S314  # Locally generated fixture.
    _, compartment, species = declared_symbols(model)
    variants = [f"A_dot_{label}" for label in counts]
    assert set(variants) == species
    assert model.attrib["extentUnits"] == "item"
    channels = []
    for reaction in model.findall(f"{SBML}listOfReactions/{SBML}reaction"):
        assert reaction.attrib["reversible"] == "false"
        reactants = rows(reaction, "Reactants")
        first, second = [
            s for multiplicity, s in reactants for _ in range(multiplicity)
        ]
        (root,) = reaction.findall(f"{SBML}kineticLaw/{MATH}math/*")
        channels.append(
            {
                "pair": [first, second],
                "emitted": {
                    "reactants": reactants,
                    "products": rows(reaction, "Products"),
                },
                "law": expression(root, compartment, species),
            }
        )
    payload = {
        "variants": variants,
        "unit": unit,
        "coefficient": [3, 1],
        "particlesPerUnit": [1, 1],
        "channels": channels,
    }
    return subprocess.run(  # noqa: S603
        [checker],
        input=json.dumps(payload),
        text=True,
        capture_output=True,
        check=False,
    )


@pytest.mark.parametrize("unit", ["concentration", "count"])
@pytest.mark.parametrize("method", ["deterministic", "stochastic", "directmethod"])
@pytest.mark.parametrize(
    "counts",
    [
        {"red": 0, "blue": 0},
        {"red": 0, "blue": 1},
        {"red": 1, "blue": 1},
        {"red": 2, "blue": 1, "green": 3},
    ],
)
def test_family_rate(checker, counts, unit, method):
    xml = family_model(counts, unit, method)
    result = check_export(checker, xml, counts, unit)
    assert result.returncode == 0, result.stderr
    with copasi_model(xml) as backend:
        reactions = backend.getModel().getReactions()
        refs = [
            r.getParticleFluxReference()
            if method == "deterministic"
            else r.getPropensityReference()
            for r in reactions
        ]
        data = basico.run_time_course_with_output(
            ["Time", *(str(r.getCN()) for r in refs)],
            0.001,
            model=backend,
            method=method,
            automatic=False,
            step_number=1,
        )
        initial = data.iloc[0].to_list()
    n = sum(counts.values())
    w = 3 if unit == "count" else 3 / VOLUME
    assert len(initial) == 1 + len(counts) ** 2
    assert initial[0] == 0
    assert sum(initial[1:]) == pytest.approx(
        w * n * (n if method == "deterministic" else n - 1)
    )


def test_dropping_one_mixed_channel_is_rejected(checker, monkeypatch):
    original = expansion.iterator_for_combinations

    def incomplete(pools):
        for combination in original(pools):
            match combination:
                case ([_, "red"], [_, "blue"]):
                    continue
                case _:
                    yield combination

    monkeypatch.setattr(expansion, "iterator_for_combinations", incomplete)
    counts = {"red": 1, "blue": 1}
    xml = family_model(counts, "concentration", "stochastic")
    assert check_export(checker, xml, counts, "concentration").returncode == 1
