"""Shared paths for the EvoGuide test suite.

Most tests compare against the golden fixtures in
``crates/evoguide-core/tests/fixtures/``. ``generate.py`` there made them from
this Python package, and the Rust engine is tested against the same files, so a
change in Python output fails here before the two implementations drift apart.
"""

from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = ROOT / "crates" / "evoguide-core" / "tests" / "fixtures"
EXAMPLES = ROOT / "examples"


@pytest.fixture
def fixtures():
    return FIXTURES


@pytest.fixture
def examples():
    return EXAMPLES
