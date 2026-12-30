"""Reports and the web app load nothing from other sites."""

import re

import pytest

from evoguide.coevo.html_generators import generate_network_dashboard

from .conftest import EXAMPLES

ROOT = EXAMPLES.parent
TEMPLATES = sorted((ROOT / "src" / "evoguide").glob("*/templates/*.html"))
WEBAPP = [ROOT / "webapp" / name for name in ("index.html", "bench.html", "styles.css")]

# Tags and CSS that fetch a resource; plain <a href> links are fine.
REMOTE = re.compile(
    r"""<(?:script|link|img|iframe)\b[^>]*\b(?:src|href)\s*=\s*["']?(?:https?:)?//"""
    r"""|@import\s+(?:url\(\s*)?["']?(?:https?:)?//"""
    r"""|url\(\s*["']?(?:https?:)?//""",
    re.IGNORECASE,
)


@pytest.mark.parametrize("path", TEMPLATES + WEBAPP, ids=lambda p: p.name)
def test_no_remote_resources(path):
    assert not REMOTE.search(path.read_text(encoding="utf-8"))


def test_network_report_embeds_d3(tmp_path):
    template = ROOT / "src" / "evoguide" / "coevo" / "templates" / "network.html"
    out = generate_network_dashboard(
        template, "i,j,score\n1,9,2.5\n", None, {"contacts": "c.csv"}, tmp_path / "network.html"
    )
    html = out.read_text(encoding="utf-8")
    d3 = template.with_name("d3.min.js").read_text(encoding="utf-8")
    assert d3 in html
    assert "<script src=" not in html
