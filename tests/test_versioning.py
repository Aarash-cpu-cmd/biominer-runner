"""Release-version consistency guards.

The 2.4.0 line briefly pinned versions that did not exist on public PyPI.
These tests make the contradiction fail in CI before another release can
ship with package metadata, runtime provenance, and the frozen lock disagreeing.
"""

from __future__ import annotations

import tomllib
from pathlib import Path

from bm_runner import de
from bm_runner import runner as R

ROOT = Path(__file__).resolve().parents[1]


def test_pyproject_version_matches_runner_provenance():
    pyproject = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    assert pyproject["project"]["version"] == R.RUNNER_VERSION


def test_engine_pin_matches_pyproject_and_lock():
    pyproject = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    deps = pyproject["project"]["dependencies"]
    pinned = {}
    for dep in deps:
        if "==" in dep:
            name, version = dep.split("==", 1)
            pinned[name.strip().lower()] = version.strip()

    assert pinned["pydeseq2"] == de.ENGINE_VERSION

    lock = (ROOT / "requirements.lock.txt").read_text(encoding="utf-8")
    for name in ("pydeseq2", "anndata", "numpy", "scipy", "pandas", "psutil", "gseapy"):
        assert f"{name}=={pinned[name]}" in lock
