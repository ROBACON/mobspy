"""Export a concrete reaction and inspect one firing in COPASI."""

from functools import reduce
from operator import add, or_

import basico

from mobspy import BaseSpecies, Simulation, Zero, u
from mobspy.dsl.session_context import reset_session
from mobspy.sbml.runner import copasi_model


def export_reaction(reactants, products, particles):
    reset_session()
    species = dict(zip(particles, BaseSpecies(list(particles)), strict=True))

    def side(rows):
        terms = [m * species[name] for m, name in rows]
        return reduce(add, terms) if terms else Zero

    side(reactants) >> side(products) @ (1 / u.second)
    for name, count in particles.items():
        species[name](count)
    sim = Simulation(reduce(or_, species.values()))
    sim.simulation_method = "directmethod"
    return sim.generate_sbml()[0]


def observe_firing(xml):
    """Read the matrix and directly fire once when the initial propensity is positive."""
    with copasi_model(xml) as dm:
        model = dm.getModel()
        (reaction,) = model.getReactions()
        species = list(model.getMetabolites())
        names = {s.getObjectName(): s.getSBMLId() for s in species}
        matrix = basico.get_stoichiometry_matrix(model=dm)
        (column,) = matrix.columns
        # COPASI omits fixed species from its matrix. They have zero change.
        change = dict.fromkeys(names.values(), 0)
        change.update({names[name]: value for name, value in matrix[column].items()})

        container = model.getMathContainer()
        container.applyInitialValues()
        step = container.getMathReaction(reaction)
        propensity = step.getPropensityObject()

        def read_state():
            container.updateSimulatedValues(False)
            container.pushAllTransientValues()
            propensity.calculateValue()
            return {s.getSBMLId(): s.getValue() for s in species}, propensity.getValue()

        before, initial_rate = read_state()
        if initial_rate == 0:
            return change, before, None, initial_rate, None
        assert initial_rate > 0
        step.fire()
        after, next_rate = read_state()
        return change, before, after, initial_rate, next_rate
