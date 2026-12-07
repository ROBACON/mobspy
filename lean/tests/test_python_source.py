"""Source-only edits must invalidate a previously successful Lake build."""

import re
import shutil
import subprocess
import tomllib
from pathlib import Path

import pytest

LEAN = Path(__file__).resolve().parents[1]
SEEDS = Path("mobspy/params/seeds.py")
COUNTER = Path("mobspy/dsl/species_utils.py")
ORDER_OPERATORS = Path("mobspy/dsl/order_operators.py")
EXPANSION = Path("mobspy/compiler/expansion.py")
RATES = Path("mobspy/expressions/rate_functions.py")
CONVERSION = Path("mobspy/results/process_data.py")
LOGIC = Path("mobspy/dsl/logic_operators.py")
EVENTS = Path("mobspy/dsl/event_functions.py")
NODES = Path("mobspy/expressions/nodes.py")
SCALING = Path("mobspy/units/scaling.py")
TYPES = Path("mobspy/types.py")
TRAJECTORY = Path("mobspy/sbml/trajectory.py")
RUNNER = Path("mobspy/sbml/runner.py")


def source_inputs():
    config = tomllib.loads((LEAN / "lakefile.toml").read_text(encoding="utf-8"))
    paths = {f["name"]: (LEAN / f["path"]).resolve() for f in config["input_file"]}
    library = next(lib for lib in config["lean_lib"] if lib["name"] == "MobsPySource")
    return {paths[name] for name in library["needs"]}


def test_extracted_python_files_are_tracked_by_lake():
    tracked = source_inputs()
    for module in (LEAN / "MobsPySource").rglob("*.lean"):
        text = module.read_text(encoding="utf-8")
        for path in re.findall(r'python\w*%\s*"([^"]+\.py)"', text):
            assert (module.parent / path).resolve() in tracked, (module.name, path)  # noqa: S101


@pytest.fixture(scope="module")
def proof_project(tmp_path_factory):
    """Share the clean build across mutations and restore each input after use."""
    root = tmp_path_factory.mktemp("source_proofs")
    project = root / "lean"
    shutil.copytree(
        LEAN,
        project,
        ignore=shutil.ignore_patterns(".lake", "__pycache__", ".pytest_cache"),
    )
    for source in source_inputs():
        destination = root / source.relative_to(LEAN.parent)
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, destination)
    return project


@pytest.mark.parametrize(
    ("target", "original", "mutation", "proof"),
    [
        (
            SCALING,
            "amount if molar else amount / particle",
            "amount",
            "PopulationUnits",
        ),
        (
            Path("mobspy/units/export.py"),
            'UnitComponent("dimensionless", scale, direction)',
            'UnitComponent("dimensionless", scale, power * direction)',
            "ExportUnits",
        ),
        (
            RUNNER,
            "stages[source_stage][0].simulation_method.lower()",
            "stages[stage][0].simulation_method.lower()",
            "StageRestore",
        ),
        (
            Path("mobspy/runtime.py"),
            "options[name][index] for name, index",
            "options[name][0] for name, index",
            "ExecutionPlan",
        ),
        (
            Path("mobspy/model_generation.py"),
            "products = _antimony_side(reaction.products)",
            "products = _antimony_side(reaction.reactants)",
            "AntimonyReactions",
        ),
        (
            Path("mobspy/model_generation.py"),
            "at ({event.delay}) after",
            "at (0) after",
            "AntimonyEvents",
        ),
        (
            Path("mobspy/units/parameters.py"),
            "], context.get_sbml_time_units_id()",
            '], "per_" + context.get_sbml_time_units_id()',
            "EventDelays",
        ),
        (
            Path("mobspy/compiler/compiler.py"),
            'products=[], kinetics="0")',
            'products=[], kinetics=species + " * 1e-100")',
            "EventPlaceholders",
        ),
        (
            TRAJECTORY,
            "            advance_to(deadline)",
            "            advance_to(deadline)\n            advance_to(deadline)",
            "TrajectoryWindows",
        ),
        (
            TRAJECTORY,
            "return start + width * (index / steps)",
            "return width * (index / steps)",
            "TrajectoryWindows",
        ),
        (
            Path("mobspy/units/parameters.py"),
            "amount = amounts[index]",
            "amount = amounts[0]",
            "InitialSweeps",
        ),
        (
            EXPANSION,
            "if family in species.get_references()",
            "if family not in species.get_references()",
            "FamilySelection",
        ),
        (
            Path("mobspy/compiler/compiler.py"),
            "bindings[target] = parameter",
            'bindings["target"] = parameter',
            "InitialBindings",
        ),
        (
            EVENTS,
            "for wildcard in (True, False):",
            "for wildcard in (False, True):",
            "EventTargets",
        ),
        (LOGIC, "else value / volume", "else value * volume", "Conditions"),
        (
            EVENTS,
            'f"({value}/c1)"',
            'f"({value}*c1)"',
            "EventAssignments",
        ),
        (
            RATES,
            "reactant_string_list[index],",
            "reactant_string_list[len(reactant_string_list) - 1 - index],",
            "CallableBinding",
        ),
        (
            RUNNER,
            "values[:first, column] < 0",
            "values[:first, column] < 1",
            "NegativeSamples",
        ),
        (
            NODES,
            'f"({operation})*c1" if per_volume else operation',
            'f"({operation})/c1" if per_volume else operation',
            "StochasticRateUnits",
        ),
        (
            EXPANSION,
            "if not choices:",
            "if choices:",
            "ProductResolution",
        ),
        (
            ORDER_OPERATORS,
            "parent = candidates[index]",
            "parent = candidates[0]",
            "ProductSelection",
        ),
        (
            ORDER_OPERATORS,
            "product[index] = characteristic",
            "product[1] = characteristic",
            "ProductCoordinates",
        ),
        (
            EXPANSION,
            "yield from itertools_product(*list_of_lists)",
            "yield from itertools_product(list_of_lists)",
            "Combinations",
        ),
        (
            RUNNER,
            "history[key] = (",
            'history["A"] = (',
            "SpeciesHistory",
        ),
        (
            RUNNER,
            "[last * volume_ratio] * kept",
            "[last] * kept",
            "StageMerge",
        ),
        (
            RUNNER,
            "enumerate(data[flag_name], start=1)",
            "enumerate(data[flag_name], start=0)",
            "ConditionalStop",
        ),
        (
            TYPES,
            'method in {"stochastic", "directmethod", "tauleap"}',
            'method in {"stochastic", "directmethod"}',
            "StageSeed",
        ),
        (
            CONVERSION,
            "[c * v for c, v in zip(concentrations, volumes, strict=True)]",
            "[c * c for c, v in zip(concentrations, volumes, strict=True)]",
            "SampleVolumes",
        ),
        (
            RUNNER,
            "times = previous_time +",
            "times = ([] if offset == 0 else previous_time) +",
            "StageMerge",
        ),
        (
            RATES,
            "parameters.add(ctx.parameter_exist[name])",
            "pass",
            "ParameterRegistration",
        ),
        (
            NODES,
            'f"({name}*c1)" if as_amount else name',
            "name if as_amount else name",
            "ArithmeticRates",
        ),
        (
            SCALING,
            "particles_per_amount ** (order - 1)",
            "particles_per_amount ** (1 - order)",
            "CoefficientBinding",
        ),
        (
            COUNTER,
            "to_return[species] += stoichiometry",
            "to_return[species] = stoichiometry",
            "CountStoichiometry",
        ),
        (
            RATES,
            "len(reactants) if is_count else 1",
            "1 if is_count else 1",
            "MassAction",
        ),
        (
            RATES,
            "range(int(counts[name]))",
            "range(1)",
            "MassAction",
        ),
        (
            EXPANSION,
            "to_return.products.append((product_count_dict[key], key))",
            "to_return.reactants.append((product_count_dict[key], key))",
            "ConstructReaction",
        ),
        (
            RUNNER,
            "round(value) if recover_integer",
            "int(value) if recover_integer",
            "StageTransfer",
        ),
        (SEEDS, "stage * _STAGE_STRIDE", "0 * _STAGE_STRIDE", "RandomSeeds"),
        (SEEDS, '"seed": seeds[index]', '"seed": seeds[0]', "RandomSeeds"),
    ],
    ids=[
        "read-particles-as-native-amounts",
        "raise-whole-unit-scale-to-spatial-power",
        "round-using-target-instead-of-source-method",
        "always-report-first-sweep-option",
        "antimony-writes-reactants-as-products",
        "antimony-discards-delay",
        "inverse-time-for-delay",
        "event-placeholders-can-fire",
        "advance-twice-before-yield",
        "restart-reporting-clock",
        "always-bind-first-initial-amount",
        "select-unrelated-stocks",
        "lose-per-species-parameter-binding",
        "wildcards-overwrite-specific-event-targets",
        "multiply-guard-threshold-by-volume",
        "multiply-event-amount-by-volume",
        "reverse-callback-arguments",
        "reject-valid-zero-particle-samples",
        "divide-a-concentration-rate-by-volume",
        "accept-empty-product-pools",
        "always-copy-first-parent",
        "always-change-first-axis",
        "use-one-pool-instead-of-two",
        "store-all-species-under-one-key",
        "carry-concentration-without-volume",
        "drop-triggering-sample",
        "omit-tauleap-at-transfer",
        "ignore-sample-volume",
        "lose-previous-time-zero",
        "omit-parameter-registration",
        "drop-volume-from-count-reference",
        "reverse-particle-exponent",
        "overwrite-repeated-species",
        "one-volume-for-all-count-orders",
        "lose-repeated-reactant",
        "products-written-to-reactants",
        "truncate-discrete-stage-count",
        "replay-root-at-every-stage",
        "always-seed-first-repetition",
    ],
)
def test_source_change_breaks_proof(proof_project, target, original, mutation, proof):
    command = ["lake", "build", f"MobsPySource.{proof}"]
    subprocess.run(command, cwd=proof_project, check=True)  # noqa: S603

    source = proof_project.parent / target
    text = source.read_text(encoding="utf-8")
    assert text.count(original) == 1  # noqa: S101
    try:
        source.write_text(text.replace(original, mutation), encoding="utf-8")
        result = subprocess.run(  # noqa: S603
            command, cwd=proof_project, capture_output=True, text=True, check=False
        )
    finally:
        source.write_text(text, encoding="utf-8")
    diagnostics = result.stdout + result.stderr
    assert result.returncode != 0  # noqa: S101
    assert f"error: MobsPySource/{proof}.lean" in diagnostics  # noqa: S101
