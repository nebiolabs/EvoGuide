"""Structure distances (--structure) against the golden fixtures in fixtures/structure/."""

import pytest

from evoguide.coevo.distances import parse_pdb_file, write_csv

from .conftest import FIXTURES

STRUCTURE = FIXTURES / "structure"


@pytest.mark.parametrize("ext", ["pdb", "cif"])
@pytest.mark.parametrize("chains, label", [(None, "all"), (["A"], "A")])
@pytest.mark.parametrize("min_sep", [0, 2])
def test_distances(tmp_path, ext, chains, label, min_sep):
    residues = parse_pdb_file(str(STRUCTURE / f"mini.{ext}"), chains=chains)
    out = tmp_path / "distances.csv"
    write_csv(residues, out, min_sep=min_sep)
    assert out.read_text() == (STRUCTURE / f"expected_{ext}_{label}_sep{min_sep}.csv").read_text()


def test_unknown_chain_gives_no_residues():
    assert not parse_pdb_file(str(STRUCTURE / "mini.pdb"), chains=["Q"])
