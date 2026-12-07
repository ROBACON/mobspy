"""Evaluate the formulas actually attached to a reaction by the SBML writer."""

import basico
import libsbml
import pytest

from mobspy import BaseSpecies, ModelParameters, Simulation, u
from mobspy.expressions.rate_builder import param_ref, species_ref
from mobspy.expressions.rate_functions import _builder_kinetics
from mobspy.sbml.runner import copasi_model
from mobspy.types import CompilationContext


def export_reaction(a, b, rate):
    a >> b @ rate
    a(6)
    b(9)
    sim = Simulation(a | b)
    sim.volume = 3 * u.liter
    xml = sim.generate_sbml()[0]
    doc = libsbml.readSBMLFromString(xml)
    model = doc.getModel()
    math = model.getReaction(0).getKineticLaw().getMath()
    with copasi_model(xml) as backend:
        flux = backend.getModel().getReaction(0).getParticleFluxReference()
        values = basico.run_time_course_with_output(
            ["Time", str(flux.getCN())],
            0.001,
            model=backend,
            method="deterministic",
            automatic=False,
            step_number=1,
        )
        assert values.iloc[0, 0] == 0
    return (
        libsbml.formulaToL3String(math),
        values.iloc[0, 1],
        {p.getId(): p.getValue() for p in model.getListOfParameters()},
    )


@pytest.mark.parametrize("form", ["builder", "node_callback", "builder_callback"])
def test_explicit_count_exports_compartment_amount(form):
    a, b = BaseSpecies(["A", "B"])
    rate = species_ref(a, mode="count")
    forms = {
        "builder": rate,
        "node_callback": lambda: rate.node,
        "builder_callback": lambda: rate,
    }
    actual, flux, _ = export_reaction(a, b, forms[form])
    assert actual == "A * c1"
    assert flux == pytest.approx(6)


def test_nested_rate_exports_operand_order_units_and_parameter():
    a, aa = BaseSpecies(["A", "AA"])
    k = ModelParameters(11)
    rate = (param_ref(k.name) - species_ref(a, mode="count")) / (
        species_ref(aa, mode="concentration") + 2 * species_ref(a)
    )
    actual, flux, parameters = export_reaction(a, aa, rate)
    expected = libsbml.parseL3Formula("(k - A*c1)/(AA + 2*A)")
    assert actual == libsbml.formulaToL3String(expected)
    assert parameters["k"] == 11
    assert flux == pytest.approx((11 - 6) / (3 + 2 * 2))


def test_parameter_used_only_by_builder_is_declared():
    a, b = BaseSpecies(["A", "B"])
    k = ModelParameters(11)
    _, _, parameters = export_reaction(a, b, param_ref(k.name) - species_ref(a))
    assert parameters["k"] == 11


def test_builder_registers_only_referenced_objects_in_existing_set():
    k1, k10, previous, unused = ModelParameters(3, 5, 7, 11)
    ctx = CompilationContext(parameter_exist={p.name: p for p in (k1, k10, unused)})
    rate = (param_ref("k1") - species_ref("A")) / (param_ref("k10") + param_ref("k1"))
    registered = {previous}
    assert _builder_kinetics(rate.node, registered, ctx) == "((k1-A)/(k10+k1))"
    assert registered == {previous, k1, k10}
