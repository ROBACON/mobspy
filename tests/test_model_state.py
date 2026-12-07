"""Regressions for model ownership, compilation, and execution boundaries."""

import math

import libsbml
import pytest

from mobspy import BaseSpecies, Simulation, Zero, u
from mobspy.species_names import display_species


def decay():
    A = BaseSpecies(["A"])
    A >> Zero @ (1 / u.minute)
    A(100)
    sim = Simulation(A)
    sim.duration = 1 * u.minute
    sim.volume = 0.2 * u.mL
    sim.plot_data = False
    sim.level = 0
    return A, sim


def test_recompilation_preserves_units_and_results():
    _, sim = decay()
    sim.compile(verbose=False)
    first = sim.generate_sbml()
    sim.run()
    expected = 500 / math.e
    assert sim.fres["A"][-1] == pytest.approx(expected, rel=1e-5)
    sim.compile(verbose=False)
    assert sim.generate_sbml() == first
    sim.run()
    assert sim.fres["A"][-1] == pytest.approx(expected, rel=1e-5)
    assert sim.parameters["duration"].units == u.minute.units
    assert sim.parameters["volume"].units == u.mL.units


@pytest.mark.parametrize("use_name", [False, True])
def test_update_concentration_updates_canonical_model_and_execution(use_name):
    A, sim = decay()
    sim.compile(verbose=False)
    sim.update_model(["A" if use_name else A, 500 / u.mL])
    assert sim.compiled_model.species["A"] == pytest.approx(100)
    sim.run(output_concentration=False)
    assert sim.fres["A"][0] == pytest.approx(100)
    assert sim.fres["A"][-1] == pytest.approx(100 / math.e, rel=1e-5)


def test_update_species_by_characteristic_name():
    A = BaseSpecies(["A"])
    A.alive >> A.dead @ 1
    sim = Simulation(A)
    sim.compile(verbose=False)
    sim.update_model(["A.alive", 50], ["A_dot_dead", 20])
    assert sim.compiled_model.species["A.alive"] == 50
    assert sim.compiled_model.species["A.dead"] == 20


def test_ambiguous_species_identifier() -> None:
    First, Second = BaseSpecies(["First", "Second"])
    First.a
    First.a_dot
    Second.b
    Second.dot_b
    Thing = First * Second
    First.a >> First.a_dot @ 2

    Thing.a.dot_b(11)
    Thing.a_dot.b(23)
    sim = Simulation(Thing)
    sim.compile(verbose=False)
    assert sim.all_species_not_mapped == {
        "Thing.a.b": 0,
        "Thing.a.dot_b": 11,
        "Thing.a_dot.b": 23,
        "Thing.a_dot.dot_b": 0,
    }
    doc = libsbml.readSBMLFromString(sim.generate_sbml()[0])
    model = doc.getModel()
    assert model.getNumSpecies() == 4
    edges = []
    for reaction in model.getListOfReactions():
        [reactant] = reaction.getListOfReactants()
        [product] = reaction.getListOfProducts()
        assert reactant.getStoichiometry() == product.getStoichiometry() == 1
        edges.append(
            (
                display_species(reactant.getSpecies()),
                display_species(product.getSpecies()),
            )
        )
    assert sorted(edges) == [
        ("Thing.a.b", "Thing.a_dot.b"),
        ("Thing.a.dot_b", "Thing.a_dot.dot_b"),
    ]

    sim.update_model(["Thing.a.dot_b", 13], ["Thing.a_dot.b", 29])
    sim.level = -1
    sim.plot_data = False
    sim.run(duration=1)
    assert sim.results["Thing.a.dot_b"][0][0] == pytest.approx(13)
    assert sim.results["Thing.a_dot.b"][0][-1] == pytest.approx(29)


def test_composition_repeated_exports_and_runs_do_not_modify_children():
    A = BaseSpecies(["A"])
    A >> Zero @ 1
    A(100)
    first, second = Simulation(A), Simulation(A)
    first.duration = second.duration = 1
    first.plot_data = second.plot_data = False
    composition = first + second
    assert len(composition.generate_sbml()) == 2
    assert len(composition.generate_sbml()) == 2
    for _ in range(2):
        composition.run()
        assert composition.fres["Time"][-1] == pytest.approx(2)
        assert composition.fres["A"][-1] == pytest.approx(100 / math.e**2, rel=1e-5)
    first.run()
    assert first.fres["Time"][-1] == pytest.approx(1)
    assert first.fres["A"][-1] == pytest.approx(100 / math.e, rel=1e-5)


def test_deleting_a_simulation_preserves_shared_declarations():
    A, sim = decay()
    sim.delete()
    another = Simulation(A)
    another.compile(verbose=False)
    assert len(another.compiled_model.reactions) == 1
    assert another.compiled_model.species["A"] == 100


def test_model_owns_only_its_declarations_and_survives_session_reset():
    from mobspy import Model
    from mobspy.dsl.session_context import reset_session

    A, B = BaseSpecies(["A", "B"])
    A >> Zero @ 1
    B >> Zero @ 2
    A(10)
    B(20)
    model = Model(A)
    reset_session()
    sim = Simulation(model)
    sim.compile(verbose=False)
    assert sim.compiled_model.species == {"A": 10}
    assert len(sim.compiled_model.reactions) == 1
    sim.delete()
    other = Simulation(model)
    other.compile(verbose=False)
    assert other.compiled_model.species == {"A": 10}


def test_session_does_not_retain_unreachable_models():
    import gc
    import weakref

    from mobspy.dsl.declarations import get_registry

    A, sim = decay()
    reference = weakref.ref(A)
    del A, sim
    gc.collect()
    assert reference() is None
    assert get_registry().reactions == []
    assert get_registry().counts == []


def test_composition_converts_stage_units_and_preserves_amounts():
    A = BaseSpecies(["A"])
    A >> Zero @ (1 / u.minute)
    A(100)
    first, second = Simulation(A), Simulation(A)
    first.duration, first.volume = 1 * u.minute, 1 * u.mL
    second.duration, second.volume = 60 * u.second, 0.002 * u.L
    combined = first + second
    combined.run(plot_data=False, unit_x=u.minute, unit_y=1 / u.mL)
    assert combined.fres["Time"][-1] == pytest.approx(2)
    assert combined.fres["A"][-1] == pytest.approx(50 / math.e**2, rel=1e-5)


def test_custom_backend_receives_compiled_models_and_resolved_settings():
    from mobspy.types import ExecutionPlan

    class Backend:
        def generate_model(self, model):
            return f"species={sorted(model.species)}"

        def run(self, plan, jobs=-1):
            assert isinstance(plan, ExecutionPlan)
            assert plan.settings[0].duration == 1
            assert plan.settings[0].volume == pytest.approx(0.2)
            assert plan.models[0][0].species["A"] == 100
            return [[{"Time": [0, 1], "A": [500, 250]}]]

    A, _ = decay()
    sim = Simulation(A, backend=Backend())
    sim.duration, sim.volume = 1 * u.minute, 0.2 * u.mL
    sim.run(plot_data=False)
    assert sim.fres["A"][-1] == 250
    assert sim.generate_sbml() == ["species=['A']"]


@pytest.mark.parametrize("context_manager", [False, True])
def test_event_times_keep_units_across_recompilation(context_manager):
    A, sim = decay()
    if context_manager:
        with sim.event_time(30 * u.second):
            A(0)
    else:
        sim.at(30 * u.second, {A: 0})
    for _ in range(2):
        sim.compile(verbose=False)
        sim.run()
        assert sim.fres["A"][-1] == pytest.approx(0, abs=1e-8)


def test_compiled_parameter_updates_do_not_change_a_shared_model():
    from mobspy import Model, ModelParameters

    A = BaseSpecies(["A"])
    k = ModelParameters(1)
    A >> Zero @ k
    model = Model(A)
    first = Simulation(model)
    first.compile(verbose=False)
    first.update_model([k, 2])
    second = Simulation(model)
    second.compile(verbose=False)
    assert first.compiled_model.parameters["k"][0] == 2
    assert second.compiled_model.parameters["k"][0] == 1


def test_exports_recompile_after_direct_configuration_changes():
    _, sim = decay()
    before = sim.generate_sbml()
    sim.parameters["volume"] = 2 * u.mL
    assert sim.generate_sbml() != before
    assert sim.compiled_model.unit_context.resolved_volume_magnitude == 2


def test_antimony_exports_every_stage_without_changing_sbml():
    _, first = decay()
    _, second = decay()
    composed = first + second
    before = composed.generate_sbml()
    assert len(composed.generate_antimony()) == 2
    assert composed.generate_sbml() == before


def test_numeric_duration_clears_previous_end_condition():
    A, sim = decay()
    sim.duration = A < 50
    sim.run()
    sim.duration = 2 * u.minute
    sim.run()
    assert sim.fres["Time"][-1] == pytest.approx(2)
    assert sim.fres["A"][-1] == pytest.approx(500 / math.e**2, rel=1e-5)


def test_deleted_simulation_releases_its_model():
    import gc
    import weakref

    A, sim = decay()
    reference = weakref.ref(A)
    sim.compile(verbose=False)
    sim.delete()
    del A
    gc.collect()
    assert reference() is None


def test_species_reset_removes_owned_reactions_after_session_reset():
    from mobspy.dsl.session_context import reset_session

    A, _ = decay()
    reset_session()
    A.reset_reactions()
    assert not A.get_reactions()
    sim = Simulation(A)
    sim.compile(verbose=False)
    assert not sim.compiled_model.reactions


@pytest.mark.parametrize("composition", [False, True])
def test_save_data_respects_filename_and_owns_results(tmp_path, composition):
    import json

    _, first = decay()
    sim = first + first if composition else first
    sim.output_dir = str(tmp_path / "new_directory")
    sim.output_file = "decay"
    result = sim.run(save_data=True)
    assert result is sim.results
    filename = tmp_path / "new_directory" / "decay.json"
    assert json.loads(filename.read_text()) == sim.results.to_dict()
    if composition:
        assert first.__dict__["results"] == {}
        assert first.plot_parameters.get("unit_x") is None


def test_composed_sbml_matches_sequential_run():
    import basico

    A, first = decay()
    first.duration = 1 * u.minute
    A.reset_reactions()
    A >> Zero @ (2 / u.minute)
    second = Simulation(A)
    second.duration = 2 * u.minute
    second.volume = 0.2 * u.mL
    chain = first + second
    chain.run(plot_data=False)
    expected = chain.fres["A"][-1]
    assert expected == pytest.approx(500 / math.e**5, rel=1e-5)
    sbml = chain.generate_sbml(compose=True)[0]
    model = basico.model_io.load_model_from_string(sbml)
    try:
        actual = basico.run_time_course(3, model=model, r_tol=1e-9, a_tol=1e-11)
        assert actual["A"].iloc[-1] == pytest.approx(expected, rel=1e-4)
    finally:
        basico.model_io.remove_datamodel(model)


def test_composed_export_rejects_mixed_units():
    from mobspy import SBMLError

    _, first = decay()
    _, second = decay()
    second.duration = 60 * u.second
    with pytest.raises(SBMLError, match="identical units and volumes"):
        (first + second).generate_sbml(compose=True)


def test_unit_parameter_updates_and_zero_values_use_model_time():
    from mobspy import ModelParameters

    A = BaseSpecies(["A"])
    k = ModelParameters(1 / u.minute)
    A >> Zero @ k
    A(100)
    sim = Simulation(A)
    sim.duration, sim.volume = 1 * u.minute, 0.2 * u.mL
    sim.compile(verbose=False)
    sim.update_model([k, [0 / u.minute, 2 / u.minute]])
    sim.run(plot_data=False)
    assert sim.results["A"][0][-1] == pytest.approx(500)
    assert sim.results["A"][1][-1] == pytest.approx(500 / math.e**2, rel=1e-5)
    assert sim.results.ts_model_parameters == [{"k": 0}, {"k": 2}]


def test_shared_sweeps_convert_independently_for_each_stage():
    from mobspy import ModelParameters

    A = BaseSpecies(["A"])
    k = ModelParameters([1 / u.minute, 2 / u.minute])
    A >> Zero @ k
    A(100)
    first, second = Simulation(A), Simulation(A)
    first.duration, second.duration = 1 * u.minute, 60 * u.second
    first.volume = second.volume = 0.2 * u.mL
    chain = first + second
    chain.run(plot_data=False)
    assert len(chain.results) == 2
    assert chain.results["A"][0][-1] == pytest.approx(500 / math.e**2, rel=1e-5)
    assert chain.results["A"][1][-1] == pytest.approx(500 / math.e**4, rel=1e-5)
    assert chain.results.ts_model_parameters == [{"k": 1}, {"k": 2}]


def test_concentration_parameter_sweeps_bind_initial_amounts():
    from mobspy import ModelParameters

    A = BaseSpecies(["A"])
    initial = ModelParameters([500 / u.mL, 1000 / u.mL])
    A >> Zero @ (1 / u.minute)
    A(initial)
    sim = Simulation(A)
    sim.duration, sim.volume = 1 * u.minute, 0.2 * u.mL
    sim.run(plot_data=False, output_concentration=False)
    assert sim.results["A"][0][0] == pytest.approx(100)
    assert sim.results["A"][1][0] == pytest.approx(200)
    assert sim.results["A"][1][-1] == pytest.approx(200 / math.e, rel=1e-5)


def test_second_order_unit_parameter_matches_analytic_decay():
    from mobspy import ModelParameters

    A = BaseSpecies(["A"])
    k = ModelParameters(1 * u.mL / u.minute)
    2 * A >> Zero @ k
    A(100)
    sim = Simulation(A)
    sim.duration, sim.volume = 0.01 * u.minute, 0.2 * u.mL
    sim.run(plot_data=False)
    assert sim.fres["A"][-1] == pytest.approx(500 / 11, rel=1e-5)


def test_replacing_an_end_condition_invalidates_compilation():
    A, sim = decay()
    sim.output_concentration = False
    sim.duration = A < 50
    sim.run()
    first_time = sim.fres["Time"][-1]
    sim.duration = A < 20
    sim.run()
    assert sim.fres["Time"][-1] > first_time
    assert sim.fres["A"][-1] <= 20


@pytest.mark.parametrize(
    ("source_method", "target_method", "initial", "expected"),
    [
        ("stochastic", "stochastic", 15, 15),
        ("directmethod", "directmethod", 15, 15),
        ("deterministic", "stochastic", 14.75, 14),
        ("deterministic", "tauleap", 14.75, 14),
        ("stochastic", "tauleap", 15, 15),
        ("tauleap", "directmethod", 15, 15),
    ],
)
def test_stage_transfer_recovers_discrete_counts(
    source_method, target_method, initial, expected
):
    A, B, C = BaseSpecies(["A", "B", "C"])
    # C stays zero, so neither stage can change A.
    A + C >> C @ 1
    B >> Zero @ 1
    A(initial)
    B(100)
    first, second = Simulation(A | B | C), Simulation(A | B | C)
    first.volume, second.volume = 11, 1
    first.simulation_method, second.simulation_method = source_method, target_method
    first.duration = second.duration = 1

    chain = first + second
    chain.run(jobs=1, plot_data=False, output_concentration=False)
    assert chain.fres["A"][0] == pytest.approx(initial)
    assert chain.fres["A"][-1] == expected


def _stage_with_constant_colors(red, blue, volume):
    A, B = BaseSpecies(["A", "B"])
    A.red(red)
    A.blue(blue)
    B(10)
    B >> Zero @ 1
    stage = Simulation(A | B)
    stage.duration = 1
    stage.volume = volume
    return stage, B


@pytest.mark.parametrize("conditional", [False, True])
def test_omitted_columns_use_actual_stage_initial_amounts(conditional):
    first, _ = _stage_with_constant_colors(17, 3, 1)
    second, clock = _stage_with_constant_colors(0, 0, 1 if conditional else 2)
    if conditional:
        # Force continuation chunks while the two color columns remain omitted.
        second.duration = clock < 1
        second.initial_conditional_duration = 0.1
    chain = first + second
    chain.run(jobs=1, plot_data=False, output_concentration=False)
    times = chain.fres["Time"]
    assert times[-1] > 1.1
    for name, count in (("A.red", 17), ("A.blue", 3), ("A", 20)):
        assert chain.fres[name] == pytest.approx([count] * len(times))


def test_family_total_combines_reported_and_omitted_columns():
    A = BaseSpecies(["A"])
    A.red(5)
    A.blue(0)
    A.grey(17)
    A.red >> A.blue @ 1
    stage = Simulation(A)
    stage.duration = 1
    stage.volume = 2
    stage.run(jobs=1, plot_data=False, output_concentration=False)

    times = stage.fres["Time"]
    assert stage.fres["A.red"][-1] == pytest.approx(5 / math.e, rel=1e-5)
    assert stage.fres["A.blue"][-1] == pytest.approx(5 - 5 / math.e, rel=1e-5)
    assert stage.fres["A.grey"] == pytest.approx([17] * len(times))
    assert stage.fres["A"] == pytest.approx([22] * len(times))


def _constant_plain_stage(initial, volume, method="deterministic"):
    a, catalyst = BaseSpecies(["A", "Catalyst"])
    a(initial)
    a + catalyst >> catalyst @ 1
    stage = Simulation(a | catalyst)
    stage.volume, stage.duration, stage.simulation_method = volume, 1, method
    return stage


@pytest.mark.parametrize(
    ("initial", "first_method", "gap_method", "final_method", "expected"),
    [
        (12, "deterministic", "deterministic", "deterministic", 12),
        (0, "deterministic", "deterministic", "deterministic", 0),
        (14.75, "deterministic", "stochastic", "tauleap", 14),
        (15, "stochastic", "deterministic", "directmethod", 15),
    ],
)
def test_reappearing_species_uses_last_active_amount(
    initial, first_method, gap_method, final_method, expected
):
    first = _constant_plain_stage(initial, 11 * u.L, first_method)
    clock = BaseSpecies(["Clock"])
    clock(10)
    clock >> Zero @ 1
    gap = Simulation(clock)
    gap.volume, gap.duration, gap.simulation_method = 3000 * u.mL, 1, gap_method
    final = _constant_plain_stage(91, 2 * u.L, final_method)
    chain = first + gap + final
    chain.run(jobs=1, plot_data=False, save_data=False, output_concentration=False)
    assert chain.fres["A"][-1] == pytest.approx(expected)


@pytest.mark.parametrize("concentration", [False, True])
def test_returning_species_keeps_particles_at_each_stage_volume(concentration):
    first = _constant_plain_stage(12, 2 * u.L, "directmethod")
    clock = BaseSpecies(["Clock"])
    clock(1)
    clock >> Zero @ 1
    gap = Simulation(clock)
    gap.volume, gap.duration, gap.simulation_method = 5 * u.L, 1, "directmethod"
    final = _constant_plain_stage(91, 3 * u.L, "directmethod")
    chain = first + gap + final
    chain.run(
        jobs=1, plot_data=False, save_data=False, output_concentration=concentration
    )

    times = chain.fres["Time"]
    assert times[-1] == pytest.approx(3)
    volumes = [2 if t <= 1 else 5 if t <= 2 else 3 for t in times]
    assert set(volumes) == {2, 5, 3}
    expected = [12 / volume if concentration else 12 for volume in volumes]
    assert chain.fres["A"] == pytest.approx(expected)


def test_reappearing_species_uses_terminal_amount_in_source_units():
    a = BaseSpecies(["A"])
    a(12 * u.nanomole)
    a >> Zero @ (1 / u.second)
    first = Simulation(a)
    first.volume, first.duration = 2 * u.mL, math.log(2) * u.second
    clock = BaseSpecies(["Clock"])
    clock(10)
    clock >> Zero @ 1
    gap = Simulation(clock)
    gap.duration = 1
    final = _constant_plain_stage(91 * u.micromole, 3 * u.L)
    chain = first + gap + final
    chain.run(jobs=1, plot_data=False, save_data=False, unit_y=u.nanomole)
    assert chain.fres["A"][-1] == pytest.approx(6, rel=1e-5)


def test_specific_initial_amount_survives_wildcard_parameter_sweep():
    from mobspy import All, ModelParameters

    A = BaseSpecies(["A"])
    background = ModelParameters([2 / u.liter, 3 / u.liter])
    A.red(7)
    A.blue
    All[A](background)
    A >> Zero @ (1 / u.second)
    sim = Simulation(A)
    sim.volume = 2 * u.liter
    sim.simulation_method = "stochastic"

    def amounts():
        pairs = []
        for xml in sim.generate_sbml():
            document = libsbml.readSBMLFromString(xml)
            model = document.getModel()
            pairs.append(
                tuple(
                    model.getSpecies(key).getInitialAmount()
                    for key in ["A_dot_red", "A_dot_blue"]
                )
            )
        return pairs

    assert amounts() == [(7, 4), (7, 6)]
    sim.update_model([background, 5 / u.liter])
    assert amounts() == [(7, 10)]
    sim.update_model(["A.blue", 11])
    assert amounts() == [(7, 11)]
    sim.update_model([background, 6 / u.liter])
    assert amounts() == [(7, 11)]


def test_sweep_labels_follow_compiled_snapshot_and_explicit_updates():
    from mobspy import ModelParameters

    a = BaseSpecies(["A"])
    k = ModelParameters([1, 2])
    a >> Zero @ k
    a(100)
    sim = Simulation(a)
    sim.duration = 0.1
    sim.plot_data = False
    sim.compile(verbose=False)
    k.value[0] = 5
    k.set_value([7, 9, 11])

    def check_rates(expected):
        exports = sim.generate_sbml()
        rates = []
        for xml in exports:
            doc = libsbml.readSBMLFromString(xml)
            rates.append(doc.getModel().getParameter("k").getValue())
        sim.run()
        assert rates == expected
        assert sim.results.ts_model_parameters == [{"k": rate} for rate in expected]

    check_rates([1, 2])
    sim.update_model([k, [3, 4]])
    check_rates([3, 4])


def test_sweep_product_keeps_duplicate_options_and_labels_across_stages():
    from mobspy import ModelParameters

    a = BaseSpecies(["A"])
    k = ModelParameters([1 / u.minute, 2 / u.minute])
    initial = ModelParameters([20, 10, 20])
    a >> Zero @ k
    a(initial)
    first, second = Simulation(a), Simulation(a)
    first.duration, second.duration = 1 * u.minute, 60 * u.second
    chain = first + second
    chain.run(plot_data=False, output_concentration=False)
    rows = [(n, rate) for n in [20, 10, 20] for rate in [1, 2]]
    assert chain.results.ts_model_parameters == [
        {"initial": n, "k": k} for n, k in rows
    ]
    for trajectory, (n, rate) in zip(chain.results["A"], rows, strict=True):
        assert trajectory[0] == pytest.approx(n)
        assert trajectory[-1] == pytest.approx(n * math.exp(-2 * rate), rel=1e-4)
