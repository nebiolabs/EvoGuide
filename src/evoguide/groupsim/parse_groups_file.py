#!/usr/bin/env python3
"""
Parse a groups definition file (XLSX, CSV, or TSV) into a dictionary.

Expected tabular format:
  - Each column represents one group.
  - The first row contains group names.
  - Subsequent rows contain one member per cell.
  - Columns may be of different lengths (jagged).

Supported formats:
  .xlsx  – Excel workbook (first sheet is used)
  .csv   – Comma-separated values
  .tsv   – Tab-separated values
  .txt   – Tab-separated values (same as .tsv)
"""

from __future__ import annotations

import csv
import re
from pathlib import Path
from typing import Dict, List


def _sanitize_cell(value) -> str:
    """Strip whitespace and return an empty string for None / NaN values."""
    if value is None:
        return ""
    s = str(value).strip()
    # pandas reads empty cells as 'nan'
    if s.lower() == "nan":
        return ""
    return s


def _groups_from_rows(rows: List[List[str]]) -> Dict[str, List[str]]:
    """Convert a list of rows (header + data) into a groups dictionary.

    Parameters
    ----------
    rows : list[list[str]]
        First element is the header row (group names); remaining elements
        are data rows where each cell is a member name.

    Returns
    -------
    dict[str, list[str]]
        Mapping of group name → list of member names (empty cells skipped).
    """
    if not rows:
        raise ValueError("Groups file is empty")

    header = [_sanitize_cell(c) for c in rows[0]]
    if not any(header):
        raise ValueError("Groups file has no group names in the header row")

    groups: Dict[str, List[str]] = {}
    for col_idx, group_name in enumerate(header):
        if not group_name:
            continue  # skip unnamed columns
        members: List[str] = []
        for row in rows[1:]:
            if col_idx < len(row):
                member = _sanitize_cell(row[col_idx])
                if member:
                    members.append(member)
        groups[group_name] = members

    # Validate
    empty_groups = [name for name, members in groups.items() if not members]
    if empty_groups:
        raise ValueError(
            f"The following groups have no members: {', '.join(empty_groups)}"
        )

    return groups


def _read_xlsx(path: Path) -> List[List[str]]:
    """Read an xlsx file and return all rows from the first sheet."""
    try:
        import openpyxl
    except ImportError:
        raise ImportError(
            "openpyxl is required to read .xlsx files. "
            "Install it with: pip install openpyxl"
        )

    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws = wb.active
    rows = []
    for row in ws.iter_rows(values_only=True):
        rows.append([_sanitize_cell(c) for c in row])
    wb.close()
    return rows


def _read_delimited(path: Path, delimiter: str) -> List[List[str]]:
    """Read a CSV or TSV file and return all rows."""
    rows = []
    with open(path, "r", newline="", encoding="utf-8-sig") as f:
        reader = csv.reader(f, delimiter=delimiter)
        for row in reader:
            rows.append([_sanitize_cell(c) for c in row])
    return rows


def parse_groups_file(path: str | Path) -> Dict[str, List[str]]:
    """Parse a groups file and return a dict of group_name → member_list.

    Parameters
    ----------
    path : str or Path
        Path to an .xlsx, .csv, .tsv, or .txt file.

    Returns
    -------
    dict[str, list[str]]
        Mapping of group names to lists of member sequence names.

    Raises
    ------
    ValueError
        If the file is empty, has no group names, or has empty groups.
    FileNotFoundError
        If the file does not exist.
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Groups file not found: {path}")

    suffix = path.suffix.lower()

    if suffix == ".xlsx":
        rows = _read_xlsx(path)
    elif suffix == ".csv":
        rows = _read_delimited(path, delimiter=",")
    elif suffix in (".tsv", ".txt"):
        rows = _read_delimited(path, delimiter="\t")
    else:
        raise ValueError(
            f"Unsupported file format '{suffix}'. "
            f"Accepted formats: .xlsx, .csv, .tsv, .txt"
        )

    # Strip fully empty rows
    rows = [r for r in rows if any(_sanitize_cell(c) for c in r)]

    return _groups_from_rows(rows)


if __name__ == "__main__":
    import json
    import sys

    if len(sys.argv) != 2:
        print(f"Usage: {sys.argv[0]} <groups_file>", file=sys.stderr)
        sys.exit(1)

    groups = parse_groups_file(sys.argv[1])
    print(json.dumps(groups, indent=2))
