"""Compare CPython with the extracted program, or require explicit rejection."""

import ast
import json
import runpy
import subprocess
from pathlib import Path

import pytest

LEAN = Path(__file__).resolve().parents[1]
EXTRACT = runpy.run_path(str(LEAN / "PythonFragment" / "extract.py"))["extract"]
ARGS = [[3, 5], [7, 11, 13]]


def program(tmp_path, source):
    path = tmp_path / "example.py"
    path.write_text(source)
    return runpy.run_path(str(path))["measure"](ARGS), ast.parse(source)


@pytest.mark.parametrize(
    ("declaration", "expected"),
    [
        ("def len(x): return 17", 17),
        ("from builtins import max as len", [7, 11, 13]),
        ("if True:\n    len = lambda x: 17", 17),
        ("from operator import *", 2),
    ],
)
def test_module_shadow_is_rejected(tmp_path, declaration, expected):
    source = declaration + "\ndef measure(xs): return len(xs)\n"
    result, module = program(tmp_path, source)
    assert result == expected  # noqa: S101
    with pytest.raises(ValueError, match="modeled built-in"):
        EXTRACT(module, "measure")


def test_reassigned_product_is_rejected(tmp_path):
    source = """from itertools import product
product = lambda *axes: [()]
def measure(xs): return len([row for row in product(*xs)])
"""
    result, module = program(tmp_path, source)
    assert result == 1  # noqa: S101
    with pytest.raises(ValueError, match="ambiguous imported name"):
        EXTRACT(module, "measure")


def test_supported_programs_agree_with_cpython(tmp_path):
    subprocess.run(["lake", "build", "PythonFragment.Semantics"], cwd=LEAN, check=True)  # noqa: S607
    for source in (
        """def measure(xs):
    a: dict[int, int] = {}
    b: dict[int, int] = {}
    alias = a
    for i in range(len(xs)):
        if i not in b:
            b[i] = 11
        if i == 0:
            alias[i] = 7
            continue
        a[i] = 3
    return a[0] + a[1] + b[0] + b[1]
""",
        "def unrelated(len): return len\ndef measure(xs): return len(xs)",
        "from itertools import product as combine\n"
        "def measure(xs): return len([row for row in combine(*xs)])",
    ):
        result, module = program(tmp_path, source)
        payload = {"function": EXTRACT(module, "measure"), "axes": ARGS}
        execution = subprocess.run(
            ["lake", "env", "lean", "--run", "tests/CheckBuiltin.lean"],  # noqa: S607
            cwd=LEAN,
            input=json.dumps(payload),
            text=True,
            capture_output=True,
            check=True,
        )
        assert int(execution.stdout) == result  # noqa: S101
