"""Groups tables: one column per group, group names in the first row."""

import pytest

from evoguide.fasta import read_fasta
from evoguide.groupsim.parse_groups_file import parse_groups_file


@pytest.fixture
def cbm9_groups(fixtures):
    headers, _ = read_fasta(fixtures / "groupsim" / "cbm9.fasta")
    sub1 = [h for h in headers if " Sub1 " in h]
    sub2 = [h for h in headers if " Sub2 " in h]
    return sub1, sub2


def test_csv_with_crlf_line_endings(fixtures, cbm9_groups):
    sub1, sub2 = cbm9_groups
    assert b"\r\n" in (fixtures / "groupsim" / "groups2.csv").read_bytes()
    assert parse_groups_file(fixtures / "groupsim" / "groups2.csv") == {"Sub1": sub1, "Sub2": sub2}


def test_tsv_with_jagged_columns(fixtures, cbm9_groups):
    sub1, sub2 = cbm9_groups
    groups = parse_groups_file(fixtures / "groupsim" / "groups3.tsv")
    assert groups == {"Sub1": sub1, "Sub2a": sub2[:5], "Sub2b": sub2[5:]}
    assert list(groups) == ["Sub1", "Sub2a", "Sub2b"]


def test_example_groups_file(examples, cbm9_groups):
    sub1, sub2 = cbm9_groups
    groups = parse_groups_file(examples / "alignments" / "groupsim" / "cbm9_groups.csv")
    assert groups == {"Sub1": sub1, "Sub2": sub2}


def test_txt_is_tab_separated(tmp_path):
    path = tmp_path / "groups.txt"
    path.write_text("A\tB\nx\ty\n\tz\n")
    assert parse_groups_file(path) == {"A": ["x"], "B": ["y", "z"]}


def test_xlsx_first_sheet(tmp_path):
    openpyxl = pytest.importorskip("openpyxl")
    wb = openpyxl.Workbook()
    ws = wb.active
    for row in (["A", "B", None], ["x", "y", None], [None, "z", None], [None, None, None]):
        ws.append(row)
    wb.create_sheet("ignored").append(["C"])
    path = tmp_path / "groups.xlsx"
    wb.save(path)
    assert parse_groups_file(path) == {"A": ["x"], "B": ["y", "z"]}


def test_whitespace_and_unnamed_columns(tmp_path):
    path = tmp_path / "groups.csv"
    path.write_text(" A ,,B\n x ,ignored,y\n")
    assert parse_groups_file(path) == {"A": ["x"], "B": ["y"]}


@pytest.mark.parametrize(
    "content, message",
    [
        ("", "empty"),
        (",,\n , \n", "empty"),  # blank rows are dropped first
        ("A,B\nx,\n", "no members: B"),
    ],
)
def test_invalid_tables(tmp_path, content, message):
    path = tmp_path / "groups.csv"
    path.write_text(content)
    with pytest.raises(ValueError, match=message):
        parse_groups_file(path)


def test_unsupported_extension(tmp_path):
    path = tmp_path / "groups.json"
    path.write_text("{}")
    with pytest.raises(ValueError, match="Unsupported file format"):
        parse_groups_file(path)


def test_missing_file(tmp_path):
    with pytest.raises(FileNotFoundError):
        parse_groups_file(tmp_path / "missing.csv")
