"""Compare exact Lean predictions with propensities read from the compiled model."""

import json
import subprocess
from fractions import Fraction
from pathlib import Path

import pytest
from scipy.constants import N_A

from mobspy import u
from tests.stochastic_rates import initial_propensity

LEAN = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def samples():
    subprocess.run(
        ["lake", "build", "MobsPy.StochasticMassAction"],  # noqa: S607
        cwd=LEAN,
        check=True,
    )
    command = ["lake", "env", "lean", "--run", "tests/StochasticSamples.lean"]
    result = subprocess.run(  # noqa: S603
        command, cwd=LEAN, check=True, capture_output=True, text=True
    )
    return json.loads(result.stdout)


@pytest.mark.parametrize("method", ["stochastic", "directmethod"])
@pytest.mark.parametrize("amount_unit", ["item", "mole"])
def test_backend_propensity_matches_lean(samples, method, amount_unit):
    for row in samples:
        reactants = row["reactants"]
        m = sum(copies for _, copies in reactants)
        volume = row["volume"]
        counts = {"A": row["a"], "B": row["b"]}
        expected = float(Fraction(*row["propensity"]))
        # Concentrations may be given in particles/L or mol/L. Both describe
        # the same physical coefficient as the count form for this volume.
        concentration_unit = u.liter if amount_unit == "item" else u.liter / u.mole
        scale = 1 if amount_unit == "item" else N_A
        concentration_rate = 1.5 * (scale * concentration_unit) ** (m - 1) / u.second
        count_rate = 1.5 * volume ** (1 - m) / u.second
        for rate in (count_rate, concentration_rate):
            measured = initial_propensity(
                reactants, counts, rate, volume, method, amount_unit
            )
            assert measured == pytest.approx(expected, rel=1e-12, abs=0), row  # noqa: S101
