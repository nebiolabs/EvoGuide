"""GroupSim 1D and 2D scores against the golden cases in fixtures/groupsim/cases.json."""

import json

import pytest

from evoguide.groupsim.groupsim_adapter import MSA, score_1d, score_2d
from evoguide.groupsim.parse_groups_file import parse_groups_file

from .conftest import FIXTURES

GROUPSIM = FIXTURES / "groupsim"
CASES = json.loads((GROUPSIM / "cases.json").read_text())


def table_csv(df, order=()):
    """CSV text as the pipeline writes it: given columns first, floats to 4 places."""
    df = df[
        [c for c in order if c in df.columns] + [c for c in df.columns if c not in order]
    ].copy()
    for col in df.columns:
        if df[col].dtype in ["float64", "float32"]:
            df[col] = df[col].round(4)
    return df.to_csv(index=False)


@pytest.mark.parametrize("name", sorted(CASES))
def test_1d_scores(name):
    p = CASES[name]
    msa = MSA.from_fasta(str(GROUPSIM / p.get("alignment", "cbm9.fasta")))
    groups = parse_groups_file(GROUPSIM / p["groups"])
    df, group_names = score_1d(
        msa,
        groups,
        method=p["method"],
        similarity_matrix=p["similarity_matrix"],
        group_gap_cutoff=p["group_gap_cutoff"],
        column_gap_cutoff=p["column_gap_cutoff"],
        include_gaps_in_scoring=p["include_gaps_in_scoring"],
        cons_win_len=p["cons_win_len"],
        lamb=p["lamb"],
        normalize=p["normalize"],
        ref_seq_name=p["ref_seq_name"],
        ref_positions_only=p["ref_positions_only"],
    )
    assert group_names == list(groups)
    expected = (GROUPSIM / f"case_{name}_1d.csv").read_text()
    assert table_csv(df, ["rank", "msa_index", "ref_index", "jsd", "score"]) == expected


@pytest.mark.parametrize("name", sorted(n for n, p in CASES.items() if p["two_d"]))
def test_2d_scores(name):
    p = CASES[name]
    msa80 = MSA.from_fasta(str(GROUPSIM / "cbm9_80.fasta"))
    groups = parse_groups_file(GROUPSIM / p["groups"])
    df = score_2d(
        msa80,
        groups,
        group_gap_cutoff=p["group_gap_cutoff"],
        column_gap_cutoff=p["column_gap_cutoff"],
        cons_win_len=p["cons_win_len"],
        lamb=p["lamb"],
        normalize=p["normalize"],
        ref_seq_name=p["ref_seq_name"],
        ref_positions_only=p["ref_positions_only"],
    )
    assert table_csv(df) == (GROUPSIM / f"case_{name}_2d.csv").read_text()
