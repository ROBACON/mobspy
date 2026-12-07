"""Reporting windows must observe a single COPASI trajectory."""

import pytest

from mobspy import BaseSpecies, Delta, Simulation
from mobspy.dsl.session_context import reset_session


def trace(window, method, *, arrival=0.5, delayed=False, random=False, output_start=0):
    reset_session()
    a, done, source = BaseSpecies(["A", "Done", "Source"])
    source >> a @ 1
    if random:
        source(50)
    sim = Simulation(a | done | source)
    sim.simulation_method = method
    sim.seeds = [113]
    sim.at(arrival, {a: Delta(1)})
    if delayed:
        sim.when(a >= 1, {done: 1}, delay=2.3125)
    else:
        sim.at(3, {done: 1})
    sim.duration = done >= 1
    sim.initial_conditional_duration = window
    sim.step_size = 0.125
    sim.output_event = True
    sim.start_time = output_start
    sim.run(jobs=1, plot_data=False, save_data=False, output_concentration=False)
    return sim.fres["Time"], sim.fres["A"]


@pytest.mark.parametrize("method", ["directmethod", "deterministic"])
@pytest.mark.parametrize("arrival", [0.0, 0.5, 1.0])
def test_reporting_windows_preserve_one_shot_events(method, arrival):
    for window in (4, 1, 0.25):
        times, counts = trace(window, method, arrival=arrival)
        assert times[-1] == pytest.approx(3)
        assert counts[-1] == pytest.approx(1)


def test_delayed_event_remains_pending_across_windows():
    times, counts = trace(1, "directmethod", delayed=True)
    assert times[-1] == pytest.approx(2.8125)
    assert counts[-1] == 1


def test_reporting_windows_preserve_seeded_particle_trajectory():
    uninterrupted = trace(4, "directmethod", random=True)
    chunked = trace(1, "directmethod", random=True)
    assert chunked == uninterrupted


def test_output_start_does_not_restart_the_event_clock():
    times, counts = trace(0.25, "directmethod", output_start=1.5)
    assert times[0] == pytest.approx(1.5)
    assert counts[0] == 1
    assert (times[-1], counts[-1]) == pytest.approx((3, 1))
