"""Check isolated COPASI workers against serial execution with the same seeds."""

from __future__ import annotations

import json
import os

import pytest
from joblib import parallel_config

from mobspy import BaseSpecies, Simulation, u


@pytest.mark.slow
@pytest.mark.parametrize("method", ["stochastic", "directmethod"])
def test_process_repetitions_match_serial_and_save_one_result(
    method, tmp_path, monkeypatch
):
    work = tmp_path / "work"
    scratch = tmp_path / "tmp"
    work.mkdir()
    scratch.mkdir()
    monkeypatch.chdir(work)
    for name in ("TMP", "TEMP", "TMPDIR"):
        monkeypatch.setenv(name, str(scratch))

    a, b = BaseSpecies(["A", "B"])
    a(50)
    a >> b @ (lambda x: 2 * x)
    sim = Simulation(a | b)
    sim.volume = 3 * u.liter
    if method == "directmethod":
        with sim.event_time(0.5):
            a(200)

    seeds = [11, 23, 37, 41, 53, 67, 71, 83]
    options = {
        "simulation_method": method,
        "seeds": seeds,
        "repetitions": len(seeds),
        "duration": 1,
        "step_size": 0.1,
        "output_concentration": False,
        "plot_data": False,
    }
    sim.run(jobs=1, save_data=False, **options)
    expected = sim.results.to_dict()["data"]
    assert len(expected) == len(seeds)
    assert len({tuple(run["A"]) for run in expected}) > 1

    if method == "directmethod":
        assert all(max(run["A"]) > 100 for run in expected)

    workers = tmp_path / "workers"
    workers.mkdir()

    def record_worker():
        os.chdir(work)
        (workers / str(os.getpid())).touch()

    with parallel_config(
        backend="loky",
        initializer=record_worker,
        temp_folder=str(tmp_path / "joblib"),
    ):
        sim.run(jobs=2, save_data=True, output_file="ensemble.json", **options)

    pids = {int(p.name) for p in workers.iterdir()}
    assert pids and os.getpid() not in pids
    assert sim.results.to_dict()["data"] == expected
    output = work / "outputs" / "ensemble.json"
    assert [p for p in work.rglob("*") if p.is_file()] == [output]
    assert json.loads(output.read_text(encoding="utf-8"))["data"] == expected
