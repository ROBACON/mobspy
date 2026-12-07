"""Parse the public Antimony export into SBML for comparison."""

import antimony


def read_export(sim):
    (source,) = sim.generate_antimony(model_name="demo")
    antimony.clearPreviousLoads()
    try:
        assert antimony.loadAntimonyString(source) == 1, antimony.getLastError()
        return antimony.getSBMLString("demo")
    finally:
        antimony.clearPreviousLoads()
