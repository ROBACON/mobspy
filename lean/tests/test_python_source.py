"""Source-only edits must invalidate a previously successful Lake build."""

import shutil
import subprocess
from pathlib import Path

import pytest

LEAN = Path(__file__).resolve().parents[1]
COUNTER = Path("mobspy/dsl/species_utils.py")
ORDER_OPERATORS = Path("mobspy/dsl/order_operators.py")
EXPANSION = Path("mobspy/compiler/expansion.py")
RATES = Path("mobspy/expressions/rate_functions.py")
CONVERSION = Path("mobspy/results/process_data.py")
NODES = Path("mobspy/expressions/nodes.py")
SCALING = Path("mobspy/units/scaling.py")
TYPES = Path("mobspy/types.py")
RUNNER = Path("mobspy/sbml/runner.py")


@pytest.mark.parametrize(
    ("target", "original", "mutation", "proof"),
    [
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
    ],
    ids=[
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
    ],
)
def test_source_change_breaks_proof(tmp_path, target, original, mutation, proof):
    project = tmp_path / "lean"
    shutil.copytree(
        LEAN,
        project,
        ignore=shutil.ignore_patterns(".lake", "__pycache__", ".pytest_cache"),
    )
    for source in [
        COUNTER,
        RUNNER,
        EXPANSION,
        ORDER_OPERATORS,
        TYPES,
        RATES,
        SCALING,
        NODES,
        CONVERSION,
    ]:
        (tmp_path / source).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(LEAN.parent / source, tmp_path / source)
    command = ["lake", "build", "MobsPySource"]
    subprocess.run(command, cwd=project, check=True)  # noqa: S603

    source = tmp_path / target
    text = source.read_text(encoding="utf-8")
    assert text.count(original) == 1  # noqa: S101
    source.write_text(text.replace(original, mutation), encoding="utf-8")
    result = subprocess.run(  # noqa: S603
        command, cwd=project, capture_output=True, text=True, check=False
    )
    diagnostics = result.stdout + result.stderr
    assert result.returncode != 0  # noqa: S101
    assert f"error: MobsPySource/{proof}.lean" in diagnostics  # noqa: S101
