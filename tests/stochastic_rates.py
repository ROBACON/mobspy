"""Read initial particle numbers and propensities through MobsPy's COPASI loader."""

from functools import reduce
from operator import add

import basico
import libsbml
import pytest
from scipy.constants import N_A

from mobspy import BaseSpecies, ModelParameters, Simulation, Zero, u
from mobspy.dsl.session_context import reset_session
from mobspy.sbml.runner import copasi_model


def initial_propensity(
    reactants, counts, rate, volume, method, amount_unit="item", *, parameterized=False
):
    reset_session()
    a, b, product = BaseSpecies(["A", "B", "Product"])
    species = {"A": a, "B": b}
    terms = [m * species[name] for name, m in reactants]
    lhs = reduce(add, terms) if terms else Zero
    if parameterized:
        k = ModelParameters(rate)
        rate = k
    lhs >> product @ rate
    for name, n in counts.items():
        initial = n
        if amount_unit == "mole":
            initial = (n / N_A) * u.mole
        elif amount_unit == "millimolar":
            initial = (n * 1000 / (N_A * volume)) * u.millimolar
        species[name](initial)
    sim = Simulation(a | b | product)
    sim.simulation_method = method
    sim.volume = volume * u.liter
    with copasi_model(sim.generate_sbml()[0]) as model:
        native = model.getModel()
        propensity = native.getReaction(0).getPropensityReference()
        particles = {
            s.getSBMLId(): s.getValueReference() for s in native.getMetabolites()
        }
        columns = [
            "Time",
            str(propensity.getCN()),
            *(str(particles[s].getCN()) for s in counts),
        ]
        data = basico.run_time_course_with_output(
            columns, 0.0001, model=model, method=method, automatic=False, step_number=1
        )
        initial = data.iloc[0].to_list()
        assert initial[0] == 0
        assert initial[2:] == pytest.approx(list(counts.values()), rel=1e-12, abs=0)
        return initial[1]


def channel_rates(sim, method):
    xml = sim.generate_sbml()[0]
    doc = libsbml.readSBMLFromString(xml)
    doc.checkConsistency()
    assert not [
        doc.getError(i).getMessage()
        for i in range(doc.getNumErrors())
        if doc.getError(i).getSeverity() >= libsbml.LIBSBML_SEV_ERROR
    ]
    rows = doc.getModel().getListOfReactions()
    reactions = {
        row.getId(): (
            tuple(
                (s.getSpecies(), s.getStoichiometry()) for s in row.getListOfReactants()
            ),
            tuple(
                (s.getSpecies(), s.getStoichiometry()) for s in row.getListOfProducts()
            ),
        )
        for row in rows
    }
    with copasi_model(xml) as backend:
        native = list(backend.getModel().getReactions())
        columns = ["Time", *(str(r.getPropensityReference().getCN()) for r in native)]
        table = basico.run_time_course_with_output(
            columns,
            0.00001,
            model=backend,
            method=method,
            automatic=False,
            step_number=1,
        )
        assert table.iloc[0, 0] == 0
        return [
            (reactions[r.getSBMLId()], table.iloc[0, i + 1])
            for i, r in enumerate(native)
        ]
