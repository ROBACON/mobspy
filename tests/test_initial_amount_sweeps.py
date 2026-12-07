"""Initial-amount sweeps and literal models must give identical stochastic channels."""

import basico
import libsbml
import pytest
from scipy.constants import N_A

from mobspy import All, BaseSpecies, ModelParameters, Simulation, u
from mobspy.dsl.session_context import reset_session
from mobspy.exceptions import ParameterError
from mobspy.sbml.runner import copasi_model


def pair_model(value, method, *, parameterized):
    reset_session()
    a, b = BaseSpecies(["A", "B"])
    if parameterized:
        initial = ModelParameters(value)
        a(initial)
    else:
        a(value)
    2 * a >> b @ (1 / u.second)
    sim = Simulation(a | b)
    sim.volume = 2 * u.liter
    sim.simulation_method = method
    return sim


def exported_amount(xml):
    document = libsbml.readSBMLFromString(xml)
    model = document.getModel()
    return model.getSubstanceUnits(), model.getSpecies("A").getInitialAmount()


def initial_observation(xml, method):
    with copasi_model(xml) as backend:
        model = backend.getModel()
        a = next(s for s in model.getMetabolites() if s.getSBMLId() == "A")
        refs = [a.getValueReference(), model.getReaction(0).getPropensityReference()]
        data = basico.run_time_course_with_output(
            ["Time", *(str(ref.getCN()) for ref in refs)],
            0.0001,
            model=backend,
            method=method,
            automatic=False,
            step_number=1,
        )
        assert data.iloc[0, 0] == 0
        return tuple(data.iloc[0, 1:])


@pytest.mark.parametrize("method", ["stochastic", "directmethod"])
@pytest.mark.parametrize("basis", ["item", "per_liter", "mole", "millimolar"])
def test_sweep_matches_literal_at_pair_threshold(method, basis):
    values = {
        "item": [1.5, 2.5],
        "per_liter": [0.75 / u.liter, 1.25 / u.liter],
        "mole": [(n / N_A) * u.mole for n in (1, 2)],
        "millimolar": [(n * 1000 / (2 * N_A)) * u.millimolar for n in (1, 2)],
    }[basis]
    variants = pair_model(values, method, parameterized=True).generate_sbml()
    for xml, value, n in zip(variants, values, (1, 2), strict=True):
        (literal,) = pair_model(value, method, parameterized=False).generate_sbml()
        assert exported_amount(xml) == exported_amount(literal)
        expected = (n, n * (n - 1))
        assert initial_observation(literal, method) == pytest.approx(
            expected, rel=1e-12, abs=0
        )
        assert initial_observation(xml, method) == pytest.approx(
            expected, rel=1e-12, abs=0
        )


@pytest.mark.parametrize(
    "method, expected", [("stochastic", [1, 2]), ("deterministic", [1.5, 2.5])]
)
def test_initial_updates_follow_compiled_mode(method, expected):
    sim = pair_model([4, 5], method, parameterized=True)
    sim.compile(verbose=False)
    sim.update_model(["initial", [1.5, 2.5]])
    assert [exported_amount(xml)[1] for xml in sim.generate_sbml()] == expected
    assert sim.compiled_model.species["A"] == expected[0]
    sim.update_model(["A", 2.5])
    assert [exported_amount(xml)[1] for xml in sim.generate_sbml()] == [expected[1]] * 2


def test_shared_initial_and_kinetic_parameter_in_cartesian_sweep():
    reset_session()
    a, b = BaseSpecies(["A", "B"])
    background, red = ModelParameters([1.5, 2.5], [3.75, 4.75])
    a.red(red)
    a.blue
    All[a](background)
    b(background)
    a >> b @ background
    sim = Simulation(a | b)
    sim.simulation_method = "stochastic"
    observations = []
    for xml in sim.generate_sbml():
        document = libsbml.readSBMLFromString(xml)
        model = document.getModel()
        amounts = [
            model.getSpecies(key).getInitialAmount()
            for key in ("A_dot_red", "A_dot_blue", "B")
        ]
        observations.append((*amounts, model.getParameter("background").getValue()))
    assert observations == [
        (int(r), int(bg), int(bg), bg) for bg in (1.5, 2.5) for r in (3.75, 4.75)
    ]


@pytest.mark.parametrize("values", [[1 * u.mole, 2], [2, 1 * u.mole]])
def test_initial_sweep_requires_consistent_declared_units(values):
    with pytest.raises(ParameterError, match="same unit"):
        pair_model(values, "stochastic", parameterized=True)
