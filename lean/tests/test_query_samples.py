"""Cross-check public Python result lookups against the Lean reference sum."""

import json
import subprocess
from pathlib import Path

from mobspy import BaseSpecies, ModelParameters, Simulation

LEAN = Path(__file__).resolve().parents[1]


def counts(values):
    if any(value != int(value) for value in values):
        raise ValueError("The Lean fixture requires integer sample values")
    return [int(value) for value in values]


def test_indexed_sums_match_lean():
    color, size = BaseSpecies(["Color", "Size"])
    initial = ModelParameters([5, 17])
    _ = size.big, size.small
    color.red >> color.blue @ 1
    thing = color * size
    thing.red.big(initial)
    thing.red.small(2)
    thing.blue.small(1)
    sim = Simulation(thing)
    sim.volume = 1
    sim.run(duration=1, simulation_method="stochastic", jobs=1, plot_data=False)
    results = sim.results
    runs, observations = [], []
    for i, run in enumerate(results):
        columns = []
        for name, trajectory in run.items():
            family, *labels = name.split(".")
            if labels:
                columns.append(
                    {
                        "key": {"family": family, "labels": labels},
                        "values": counts(trajectory),
                    }
                )
        runs.append({"samples": len(run["Time"]), "columns": columns})
        for labels, obj in (
            ([], thing),
            (["red"], thing.red),
            (["big", "red"], thing.big.red),
        ):
            observations.extend(
                {
                    "runIndex": i,
                    "key": {"family": "thing", "labels": labels},
                    "trajectories": [counts(row) for row in results[form, i]],
                }
                for form in (obj, ".".join(["thing", *labels]))
            )

    subprocess.run(["lake", "build", "MobsPy"], cwd=LEAN, check=True)  # noqa: S607
    subprocess.run(
        ["lake", "env", "lean", "--run", "tests/CheckQuerySamples.lean"],  # noqa: S607
        cwd=LEAN,
        input=json.dumps({"runs": runs, "observations": observations}),
        text=True,
        check=True,
    )
