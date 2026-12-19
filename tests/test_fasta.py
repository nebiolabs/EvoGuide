"""Alignment parsing: lower-case handling, validation and the alignment summary."""

import json

import pytest

from evoguide.fasta import parse_alignment, read_alignment, write_fasta


@pytest.mark.parametrize("name", ["inserts.a3m", "inserts.a2m", "lowercase.fasta"])
def test_matches_golden_fixture(fixtures, name):
    parsed = read_alignment(fixtures / "alignment" / name)
    stem = name.replace(".", "_")
    expected_fasta = (fixtures / "alignment" / f"expected_{stem}.fasta").read_text()
    expected_report = json.loads((fixtures / "alignment" / f"expected_{stem}.json").read_text())

    fasta = "".join(f">{h}\n{s}\n" for h, s in zip(parsed.headers, parsed.sequences))
    assert fasta == expected_fasta
    assert parsed.report.to_dict() == expected_report


def test_a3m_detected_from_ragged_rows_without_extension():
    parsed = parse_alignment(">q\nMKVLAT\n>h1\nMKqwVLAT\n>h2\nMK-LAT\n")
    assert parsed.report.format == "a3m"
    assert parsed.sequences == ["MKVLAT", "MKVLAT", "MK-LAT"]
    assert parsed.report.removed_chars == 2


def test_lowercase_residue_policy_uppercases_and_dots_become_gaps():
    parsed = parse_alignment(">a\nmk.v\n>b\nMKLV\n", lowercase="residue")
    assert parsed.sequences == ["MK-V", "MKLV"]
    assert parsed.report.policy == "residue"
    assert not parsed.report.guessed


def test_ambiguous_lowercase_is_kept_as_residues_with_a_warning():
    parsed = parse_alignment(">a\nmkLV\n>b\nMKLV\n")
    assert parsed.sequences == ["MKLV", "MKLV"]
    assert parsed.report.guessed
    assert parsed.report.warnings


def test_nonstandard_characters_are_counted():
    parsed = parse_alignment(">a\nMKXB\n>b\nMKLZ\n")
    assert parsed.report.nonstandard == {"X": 1, "B": 1, "Z": 1}


def test_blank_lines_and_whitespace_inside_sequences_are_ignored():
    parsed = parse_alignment(">a\nMK LV\n\n>b\nMK\nLV\n")
    assert parsed.sequences == ["MKLV", "MKLV"]


@pytest.mark.parametrize(
    "text, message",
    [
        (">a\nMKLV\n>a\nMKLV\n", "duplicate FASTA header"),
        (">a\nMKLV\n>b\nMKL\n", "same length"),
        ("MKLV\n>a\nMKLV\n", "before a FASTA header"),
        ("", "does not contain any sequences"),
    ],
)
def test_invalid_alignments_are_rejected(text, message):
    with pytest.raises(ValueError, match=message):
        parse_alignment(text)


def test_unknown_lowercase_policy_is_rejected():
    with pytest.raises(ValueError, match="lowercase must be one of"):
        parse_alignment(">a\nMK\n", lowercase="maybe")


def test_write_fasta_round_trips(tmp_path):
    path = tmp_path / "out.fasta"
    write_fasta(path, ["a b", "c"], ["MK-V", "MKLV"])
    parsed = read_alignment(path)
    assert parsed.headers == ["a b", "c"]
    assert parsed.sequences == ["MK-V", "MKLV"]
