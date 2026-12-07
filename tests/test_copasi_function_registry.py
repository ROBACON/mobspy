"""A parameter sweep must release the kinetic functions created by its SBML imports."""

import basico
import pytest

from mobspy import BaseSpecies, Simulation
from mobspy.sbml.runner import copasi_model


def custom_rate_sbml():
    a, b = BaseSpecies(["A", "B"])
    a(6)
    a >> b @ (lambda x: 7 * x / (2 + x))
    return Simulation(a | b).generate_sbml()[0]


def function_keys():
    return {
        f.getKey()
        for f in basico.COPASI.CRootContainer.getFunctionList().loadedFunctions()
    }


def test_repeated_import_releases_only_its_kinetic_functions():
    xml = custom_rate_sbml()
    db = basico.COPASI.CRootContainer.getFunctionList()
    # An unused function supplied by a caller must also survive model disposal.
    saved = db.createFunction(
        "unrelated caller function", basico.COPASI.CEvaluationTree.UserDefined
    )
    key = saved.getKey()
    try:
        before = function_keys()
        for _ in range(3):
            with copasi_model(xml) as backend:
                assert backend.getModel().getNumReactions() == 1
            assert function_keys() == before
        with pytest.raises(ValueError, match="interrupted"), copasi_model(xml):
            raise ValueError("interrupted")
        assert function_keys() == before
    finally:
        db.removeFunction(key)


def test_other_loaded_model_keeps_its_kinetic_law():
    xml = custom_rate_sbml()
    with copasi_model(xml) as outer:
        law = outer.getModel().getReaction(0).getFunction().getKey()
        with copasi_model(xml):
            pass
        assert outer.getModel().getReaction(0).getFunction().getKey() == law
        course = basico.run_time_course(0.1, model=outer)
        assert course["A"].iloc[-1] < course["A"].iloc[0]
