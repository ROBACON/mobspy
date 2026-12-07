"""Compare unit meanings after both public exports, independently of unit IDs."""

import basico
import libsbml
import pytest

from mobspy import BaseSpecies, ModelParameters, Simulation, Zero, u
from mobspy.sbml.runner import copasi_model

from .antimony_export import read_export
from .test_event_delay_units import marker_model


def physical_unit(model, unit_id):
    """Read the SBML product in SI units, including exponents on multipliers."""
    definition = model.getUnitDefinition(unit_id)
    if definition is None:
        definition = libsbml.UnitDefinition(3, 1)
        unit = definition.createUnit()
        assert unit.setKind(libsbml.UnitKind_forName(unit_id)) == 0
        unit.setExponent(1)
        unit.setScale(0)
        unit.setMultiplier(1)
    si = libsbml.UnitDefinition.convertToSI(definition)
    scale = 1.0
    powers = {}
    for unit in si.getListOfUnits():
        exponent = unit.getExponent()
        scale *= (unit.getMultiplier() * 10 ** unit.getScale()) ** exponent
        kind = libsbml.UnitKind_toString(unit.getKind())
        if kind != "dimensionless":
            powers[kind] = powers.get(kind, 0) + exponent
    return scale, powers


@pytest.mark.parametrize("symbolic", [False, True])
@pytest.mark.parametrize("method", ["deterministic", "directMethod"])
def test_exports_fire_after_two_physical_minutes(symbolic, method):
    sim = marker_model(u.minute, 120 * u.second, symbolic=symbolic)
    for xml in (sim.generate_sbml()[0], read_export(sim)):
        doc = libsbml.readSBMLFromString(xml)
        model = doc.getModel()
        scale, powers = physical_unit(model, model.getTimeUnits())
        assert powers == {"second": 1}
        assert scale == pytest.approx(60)
        if symbolic:
            delay = model.getParameter(model.getEvent(0).getDelay().getMath().getName())
            assert physical_unit(model, delay.getUnits()) == (scale, powers)
        # COPASI 4.49.312 needs the zero-rate reaction for an event-only target.
        assert any(
            r.getReactant(0).getSpecies() == "Marker"
            and libsbml.formulaToL3String(r.getKineticLaw().getMath()) == "0"
            for r in model.getListOfReactions()
        )
        with copasi_model(xml) as backend:
            native = backend.getModel()
            marker = next(
                m for m in native.getMetabolites() if m.getSBMLId() == "Marker"
            )
            output = basico.run_time_course_with_output(
                ["Time", str(marker.getValueReference().getCN())],
                3,
                automatic=False,
                step_number=6,
                model=backend,
                method=method,
            )
            clock = u(native.getTimeUnitName())
            first = output.loc[output.iloc[:, 1] == 1].iloc[0, 0]
            assert (first * clock).to("second").magnitude == pytest.approx(120)


@pytest.mark.parametrize(
    "size,power", [(u.mm, 1), (u.cm**2, 2), (u.mL, 3), (u.cm**3, 3)]
)
def test_export_scales_agree_with_pint(size, power):
    species = BaseSpecies(["Marker"])
    rate = ModelParameters(1 / u.hour)
    species(3 * u.nmol)
    species >> Zero @ rate
    sim = Simulation(species)
    sim.volume, sim.duration = 2 * size, 1 * u.hour
    for xml in (sim.generate_sbml()[0], read_export(sim)):
        doc = libsbml.readSBMLFromString(xml)
        model = doc.getModel()
        c = model.getCompartment(0)
        scale, dims = physical_unit(model, c.getUnits())
        assert dims == {"metre": power}
        assert c.getSize() * scale == pytest.approx(
            (2 * size).to(u.meter**power).magnitude, abs=0
        )
        scale, dims = physical_unit(model, model.getParameter("rate").getUnits())
        assert dims == {"second": -1}
        assert scale == pytest.approx((1 / u.hour).to(1 / u.second).magnitude)
        scale, dims = physical_unit(model, model.getSubstanceUnits())
        assert dims == {"mole": 1}
        assert scale == pytest.approx((1 * u.nmol).to(u.mol).magnitude, abs=0)


def test_inverse_clock_label_does_not_shadow_a_species():
    species = BaseSpecies(["per_second"])
    rate = ModelParameters(1 / u.second)
    species(4)
    species >> Zero @ rate
    doc = libsbml.readSBMLFromString(read_export(Simulation(species)))
    model = doc.getModel()
    assert model.getSpecies("per_second").getId() == "per_second"
    assert physical_unit(model, model.getParameter("rate").getUnits()) == (
        1,
        {"second": -1},
    )
