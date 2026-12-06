"""Cross-check MobsPy output conversions against exact physical samples from Lean."""

import json
import subprocess
from fractions import Fraction
from itertools import product
from pathlib import Path

import pytest

from mobspy.results.process_data import convert_data_to_desired_unit
from mobspy.units.model_context import ModelUnitContext
from mobspy.units.registry import u

LEAN = Path(__file__).resolve().parents[1]


def test_output_concentrations_match_lean():
    subprocess.run(["lake", "build", "MobsPy.ConcentrationUnits"], cwd=LEAN, check=True)  # noqa: S607
    samples = subprocess.run(
        ["lake", "env", "lean", "--run", "tests/ConcentrationSamples.lean"],  # noqa: S607
        cwd=LEAN,
        text=True,
        capture_output=True,
        check=True,
    )
    rows = json.loads(samples.stdout)
    ur = u.unit_registry_object
    for src, dst in product(rows, repeat=2):
        context = ModelUnitContext(
            substance_unit=None if src["amount"] == "count" else ur.Unit(src["amount"]),
            volume_unit=ur.Unit(src["volume"]),
        )
        native = [float(Fraction(n, d)) for n, d in src["values"]]
        expected = [float(Fraction(n, d)) for n, d in dst["values"]]
        result = convert_data_to_desired_unit(
            {"Time": [0, 1, 2], "A": native},
            [],
            [],
            unit_y=f"{dst['amount']}/{dst['volume']}",
            output_concentration=True,
            model_context=context,
        )
        assert result["A"] == pytest.approx(expected, rel=1e-12, abs=0), (src, dst)  # noqa: S101
