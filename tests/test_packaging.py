# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Everything the package imports at runtime must be declared.

A clean `pip install episieve` once produced a tool whose structural tier,
chemical-liability screen and local-alignment screen all failed at first use,
because Biopython was imported lazily inside those functions and never
declared. The run degraded and recorded "No module named 'Bio'" in a column of
antigens.tsv, so the user saw a shortlist that was two tiers short of the one
the documentation describes and nothing told them. This test is the guard: an
import the code makes and the metadata omits fails here rather than in
somebody's install.
"""
import ast
import re
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
PACKAGE = ROOT / "episieve"

# Modules that ship with CPython for every version this package supports, and
# so need no declaration. Anything imported and not in here or in the
# dependency list is a packaging defect.
STDLIB = set(getattr(sys, "stdlib_module_names", ())) | {
    "episieve", "__future__",
}


def _declared() -> set:
    """Distribution names from pyproject, normalised the way pip does."""
    text = (ROOT / "pyproject.toml").read_text()
    names = set()
    for block in re.findall(r"dependencies\s*=\s*\[(.*?)\]", text, re.S):
        for item in re.findall(r'"([^"]+)"', block):
            names.add(re.split(r"[<>=!~\[; ]", item, maxsplit=1)[0].lower())
    for block in re.findall(r"^\w[\w.-]*\s*=\s*\[(.*?)\]", text, re.S | re.M):
        for item in re.findall(r'"([^"]+)"', block):
            names.add(re.split(r"[<>=!~\[; ]", item, maxsplit=1)[0].lower())
    return names


# The import name differs from the distribution name for some packages.
DISTRIBUTION_FOR_IMPORT = {"Bio": "biopython", "yaml": "pyyaml"}


def _imported() -> dict:
    """Top-level import names in the package, mapped to the files using them."""
    found: dict = {}
    for path in sorted(PACKAGE.rglob("*.py")):
        tree = ast.parse(path.read_text(), filename=str(path))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                roots = [a.name.split(".")[0] for a in node.names]
            elif isinstance(node, ast.ImportFrom):
                # level > 0 is a relative import: inside this package.
                if node.level or not node.module:
                    continue
                roots = [node.module.split(".")[0]]
            else:
                continue
            for root in roots:
                found.setdefault(root, set()).add(
                    str(path.relative_to(ROOT)))
    return found


def test_every_third_party_import_is_declared():
    declared = _declared()
    undeclared = {}
    for root, files in _imported().items():
        if root in STDLIB:
            continue
        dist = DISTRIBUTION_FOR_IMPORT.get(root, root).lower()
        if dist not in declared:
            undeclared[root] = sorted(files)
    assert not undeclared, (
        "imported but not declared in pyproject.toml: "
        + "; ".join(f"{k} (used in {', '.join(v)})"
                    for k, v in sorted(undeclared.items())))


def test_biopython_is_a_core_dependency_not_an_extra():
    """It carries the structural tier, which the benchmark shows to be the one
    component with demonstrated value, so an install without it is not a
    lighter version of this tool but a weaker one."""
    text = (ROOT / "pyproject.toml").read_text()
    core = re.search(r"^dependencies\s*=\s*\[(.*?)\]", text, re.S | re.M)
    assert core is not None
    assert "biopython" in core.group(1)


def test_the_console_script_points_at_a_callable():
    text = (ROOT / "pyproject.toml").read_text()
    entry = re.search(r'episieve\s*=\s*"([\w.]+):(\w+)"', text)
    assert entry is not None, "no episieve console script declared"
    module, func = entry.groups()
    import importlib
    assert callable(getattr(importlib.import_module(module), func))


@pytest.mark.parametrize("name", ["numpy", "requests", "Bio"])
def test_the_declared_dependencies_are_importable_here(name):
    pytest.importorskip(name)
