"""One EvoGuide version across the Python package, the Rust crates and the web app."""

import importlib.metadata
import json
import re

import evoguide

from .conftest import ROOT


def test_version_is_semantic():
    assert re.fullmatch(r"\d+\.\d+\.\d+([.-]?(a|b|rc|dev)\d*)?", evoguide.__version__)


def test_installed_metadata_matches():
    assert importlib.metadata.version("evoguide") == evoguide.__version__


def test_cargo_workspace_matches():
    text = (ROOT / "Cargo.toml").read_text()
    section = re.search(r"^\[workspace\.package\]\n(.*?)(?=^\[|\Z)", text, re.M | re.S)
    assert section, "Cargo.toml has no [workspace.package] section"
    version = re.search(r'^version\s*=\s*"([^"]+)"', section.group(1), re.M)
    assert version and version.group(1) == evoguide.__version__


def test_webapp_package_matches():
    package = json.loads((ROOT / "webapp" / "package.json").read_text())
    lock = json.loads((ROOT / "webapp" / "package-lock.json").read_text())
    assert package["version"] == evoguide.__version__
    assert lock["version"] == lock["packages"][""]["version"] == evoguide.__version__
