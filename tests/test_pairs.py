"""Pair tables (--generate-pairwise) against the golden fixtures in fixtures/pairs/."""

import pytest

from evoguide.coevo.csv_pair_processor import process_fasta_to_pair_tables
from evoguide.fasta import read_fasta

from .conftest import FIXTURES

PAIRS = FIXTURES / "pairs"
TABLES = ["pairs_all_nonref", "pairs_position_filtered", "pairs_fully_filtered"]
# The fourth record carries a lower-case residue and an X (see generate.py).
REF3 = read_fasta(PAIRS / "input.fasta")[0][3]


@pytest.mark.parametrize(
    "prefix, kwargs",
    [
        ("pairs", {}),
        ("pairs_nofilt", {"filter_on_ref": False}),
        ("pairs_ref3", {"ref_name": REF3}),
    ],
)
def test_pair_tables(tmp_path, prefix, kwargs):
    process_fasta_to_pair_tables(
        PAIRS / "input.fasta", tmp_path, prefix=prefix, gap_cutoff=0.5, **kwargs
    )
    for table in TABLES:
        name = f"{prefix}_{table}.csv"
        assert (tmp_path / name).read_text() == (PAIRS / name).read_text(), name
