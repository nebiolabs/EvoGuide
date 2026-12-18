"""Aligned FASTA parsing shared by every EvoGuide analysis.

Parsing rules (the same as the browser engine, ``crates/evoguide-core/src/fasta.rs``):

* blank lines are ignored;
* headers are the text after ``>``, with surrounding whitespace removed;
* all whitespace inside sequence lines is removed;
* sequence data before the first header and duplicate headers are errors.

Lower-case letters mean different things depending on where an alignment came
from, so what happens to them is a choice (``lowercase=``):

``insert``
    Lower-case letters and ``.`` mark insertions relative to the query, as in
    A3M (rows of unequal length) and A2M (insert columns padded with ``.``).
    They are removed, which is what lets an A3M file line up at all.
``residue``
    Lower-case letters are ordinary residues written in lower case, as in plain
    aligned FASTA from MAFFT or Clustal. They are upper-cased; ``.`` becomes a
    gap.
``auto`` (default)
    Work it out from the file: see :func:`detect_lowercase_policy`. When there is
    nothing to go on, fall back to ``residue`` and warn.

Sequences are returned upper-cased, with ``.`` turned into ``-``; each analysis
encodes them itself. Characters outside ``ARNDCQEGHILKMFPSTWYV-`` are kept as
written here and counted in the report, because every analysis maps them to a
gap later (docs/cli-quirks.md P3).
"""

from dataclasses import dataclass, field
from pathlib import Path

#: Accepted values for the ``lowercase`` argument.
LOWERCASE_POLICIES = ("auto", "insert", "residue")

#: Residues the analyses can model; anything else becomes a gap.
STANDARD_RESIDUES = frozenset("ARNDCQEGHILKMFPSTWYV")

A3M_SUFFIXES = (".a3m",)
A2M_SUFFIXES = (".a2m",)


@dataclass
class AlignmentReport:
    """What the parser did to an alignment, for showing to the user."""

    n_sequences: int = 0
    n_columns: int = 0
    #: The policy that was applied: ``insert`` or ``residue``.
    policy: str = "residue"
    #: What the caller asked for: ``auto``, ``insert`` or ``residue``.
    requested: str = "auto"
    #: How the file was read: ``plain``, ``a3m`` or ``a2m``.
    format: str = "plain"
    #: Why, in a few words ("unequal row lengths", "file extension", …).
    reason: str = ""
    #: True when ``auto`` had to fall back to ``residue`` without evidence.
    guessed: bool = False
    lowercase_chars: int = 0
    dot_chars: int = 0
    #: Insert columns removed (A2M).
    removed_columns: int = 0
    #: Insert characters removed (A3M).
    removed_chars: int = 0
    #: Characters outside ``ARNDCQEGHILKMFPSTWYV-``, which analyses treat as gaps.
    nonstandard: dict = field(default_factory=dict)
    #: Lines the caller should show the user.
    warnings: list = field(default_factory=list)

    @property
    def nonstandard_total(self) -> int:
        return sum(self.nonstandard.values())

    def summary(self) -> str:
        """One or more lines describing what was read."""
        lines = []
        if self.format == "a3m":
            lines.append(
                f"Detected A3M ({self.reason}): removed {self.removed_chars:,} lower-case "
                f"insertion characters."
            )
        elif self.format == "a2m":
            lines.append(
                f"Detected A2M ({self.reason}): removed {self.removed_columns:,} insert "
                f"column(s) ({self.removed_chars:,} characters)."
            )
        elif self.lowercase_chars:
            lines.append(
                f"Treated {self.lowercase_chars:,} lower-case letters as residues "
                f"(upper-cased)."
            )
        lines.append(
            f"Alignment: {self.n_sequences:,} sequences x {self.n_columns:,} columns."
        )
        if self.nonstandard:
            shown = ", ".join(
                f"{c}: {n:,}" for c, n in sorted(self.nonstandard.items(), key=lambda kv: -kv[1])[:5]
            )
            lines.append(
                f"{self.nonstandard_total:,} non-standard character(s) will be treated "
                f"as gaps ({shown})."
            )
        return "\n".join(lines)

    def to_dict(self) -> dict:
        return {
            "n_sequences": self.n_sequences,
            "n_columns": self.n_columns,
            "policy": self.policy,
            "requested": self.requested,
            "format": self.format,
            "reason": self.reason,
            "guessed": self.guessed,
            "lowercase_chars": self.lowercase_chars,
            "dot_chars": self.dot_chars,
            "removed_columns": self.removed_columns,
            "removed_chars": self.removed_chars,
            "nonstandard": dict(sorted(self.nonstandard.items())),
            "warnings": list(self.warnings),
            "summary": self.summary(),
        }


@dataclass
class ParsedAlignment:
    headers: list
    sequences: list
    report: AlignmentReport


def parse_alignment(text, lowercase="auto", source_name=None):
    """Parse aligned FASTA text and return a :class:`ParsedAlignment`.

    ``lowercase`` is one of :data:`LOWERCASE_POLICIES`. ``source_name`` is the
    file name, used only to spot ``.a3m``/``.a2m`` extensions.
    """
    if lowercase not in LOWERCASE_POLICIES:
        raise ValueError(
            f"lowercase must be one of {', '.join(LOWERCASE_POLICIES)}, not {lowercase!r}"
        )

    headers, raw = _parse_records(text)
    report = AlignmentReport(requested=lowercase)
    report.lowercase_chars = sum(sum(1 for ch in s if ch.islower()) for s in raw)
    report.dot_chars = sum(s.count(".") for s in raw)

    policy, fmt, reason, guessed = _choose_policy(raw, lowercase, source_name, report)
    report.policy, report.format, report.reason, report.guessed = policy, fmt, reason, guessed

    if fmt == "a3m":
        seqs = [_strip_insert_chars(s) for s in raw]
        report.removed_chars = sum(len(a) - len(b) for a, b in zip(raw, seqs))
    elif fmt == "a2m":
        cols = _insert_columns(raw)
        keep = [c for c in range(len(raw[0])) if c not in cols]
        seqs = ["".join(s[c] for c in keep) for s in raw]
        report.removed_columns = len(cols)
        report.removed_chars = len(cols) * len(raw)
    else:
        seqs = list(raw)

    seqs = [s.upper().replace(".", "-") for s in seqs]
    if fmt in ("a3m", "a2m"):
        for h, s in zip(headers, seqs):
            if not s:
                raise ValueError(
                    f"sequence '{h}' is empty once insertion characters are removed; "
                    f"this does not look like {fmt.upper()}. Pass --lowercase residue to "
                    "keep lower-case letters as residues."
                )
    _validate(headers, seqs)

    report.n_sequences = len(headers)
    report.n_columns = len(seqs[0]) if seqs else 0
    for s in seqs:
        for ch in s:
            if ch != "-" and ch not in STANDARD_RESIDUES:
                report.nonstandard[ch] = report.nonstandard.get(ch, 0) + 1

    if guessed:
        report.warnings.append(
            f"{report.lowercase_chars:,} lower-case letters were found but nothing says "
            "whether they mark insertions; treating them as residues (upper-cased). "
            "Pass --lowercase insert if this alignment is A3M/A2M-style."
        )
    return ParsedAlignment(headers, seqs, report)


def read_alignment(path, lowercase="auto"):
    """Read an aligned FASTA file and return a :class:`ParsedAlignment`."""
    path = Path(path)
    return parse_alignment(
        path.read_text(encoding="utf-8"), lowercase=lowercase, source_name=path.name
    )


def parse_fasta_text(text, lowercase="auto", source_name=None):
    """``(headers, sequences)`` for callers that do not need the report."""
    p = parse_alignment(text, lowercase=lowercase, source_name=source_name)
    return p.headers, p.sequences


def read_fasta(path, lowercase="auto"):
    """``(headers, sequences)`` for callers that do not need the report."""
    p = read_alignment(path, lowercase=lowercase)
    return p.headers, p.sequences


def write_fasta(path, headers, sequences, width=0):
    """Write an aligned FASTA file (one line per sequence unless ``width`` is set)."""
    out = []
    for h, s in zip(headers, sequences):
        out.append(f">{h}")
        if width and width > 0:
            out.extend(s[k:k + width] for k in range(0, len(s), width))
        else:
            out.append(s)
    Path(path).write_text("\n".join(out) + "\n", encoding="utf-8")


def detect_lowercase_policy(sequences, source_name=None):
    """``(policy, format, reason, guessed)`` for ``lowercase="auto"``.

    * No lower-case letters and no ``.`` -> nothing to decide (``residue``/``plain``).
    * ``.a3m`` / ``.a2m`` file name -> ``insert``.
    * Rows of unequal length that line up once lower-case letters and ``.`` are
      removed -> A3M, so ``insert``.
    * Equal-length rows where every column holding a lower-case letter or ``.``
      holds *only* those -> A2M insert columns, so ``insert``.
    * Otherwise -> ``residue``, flagged as a guess.
    """
    lower = any(ch.islower() for s in sequences for ch in s)
    dots = any("." in s for s in sequences)
    if not lower and not dots:
        return "residue", "plain", "no lower-case letters", False

    suffix = Path(source_name).suffix.lower() if source_name else ""
    if suffix in A3M_SUFFIXES:
        return "insert", "a3m", "file extension", False
    if suffix in A2M_SUFFIXES:
        return "insert", "a2m", "file extension", False

    lengths = {len(s) for s in sequences}
    if len(lengths) > 1:
        stripped = {len(_strip_insert_chars(s)) for s in sequences}
        if len(stripped) == 1:
            return "insert", "a3m", "unequal row lengths", False
        raise ValueError(
            "sequences have different lengths and do not line up after removing "
            "lower-case insertion characters; the alignment may be truncated or "
            "not aligned at all"
        )

    if dots and _insert_columns(sequences):
        return "insert", "a2m", "insert columns", False

    # Only lower-case letters are ambiguous; "." with no insert columns is just a
    # gap character, which needs no guess.
    return "residue", "plain", "no insert markers", lower


def _choose_policy(sequences, requested, source_name, report):
    if requested == "auto":
        return detect_lowercase_policy(sequences, source_name)
    if requested == "residue":
        return "residue", "plain", "requested", False
    # requested == "insert": pick the style the file is written in.
    lengths = {len(s) for s in sequences}
    if len(lengths) > 1:
        return "insert", "a3m", "requested", False
    if _insert_columns(sequences):
        return "insert", "a2m", "requested", False
    # Equal-length rows with no clean insert columns: nothing to remove, but any
    # lower-case letters would be ambiguous, so say so.
    if report.lowercase_chars:
        report.warnings.append(
            "--lowercase insert was given, but no insert columns were found; the "
            "lower-case letters were upper-cased instead."
        )
    return "residue", "plain", "requested, nothing to remove", False


def _insert_columns(sequences):
    """Columns that hold only lower-case letters and ``.`` (A2M insert columns)."""
    if not sequences:
        return []
    width = len(sequences[0])
    if any(len(s) != width for s in sequences):
        return []
    cols = []
    for c in range(width):
        marked = False
        pure = True
        for s in sequences:
            ch = s[c]
            if ch.islower() or ch == ".":
                marked = True
            else:
                pure = False
                break
        if marked and pure:
            cols.append(c)
    return cols


def _strip_insert_chars(seq):
    return "".join(ch for ch in seq if not ch.islower() and ch != ".")


def _parse_records(text):
    headers = []
    sequences = []
    current = None

    for line_no, raw_line in enumerate(text.splitlines(), start=1):
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current is not None:
                sequences.append("".join(current))
            headers.append(line[1:].strip())
            current = []
        else:
            if current is None:
                raise ValueError(
                    f"sequence data appears before a FASTA header on line {line_no}"
                )
            current.append("".join(line.split()))

    if current is None:
        raise ValueError("the FASTA file does not contain any sequences")
    sequences.append("".join(current))
    return headers, sequences


def _validate(headers, sequences):
    seen = {}
    for idx, header in enumerate(headers, start=1):
        if header in seen:
            raise ValueError(
                f"duplicate FASTA header '{header}' (sequences {seen[header]} and {idx}); "
                "every sequence needs a unique name"
            )
        seen[header] = idx

    width = None
    for idx, seq in enumerate(sequences, start=1):
        if width is None:
            if not seq:
                raise ValueError(f"sequence {idx} is empty")
            width = len(seq)
        elif len(seq) != width:
            raise ValueError(
                "all aligned sequences must have the same length: "
                f"sequence {idx} has {len(seq)} columns, expected {width}"
            )


__all__ = [
    "LOWERCASE_POLICIES",
    "AlignmentReport",
    "ParsedAlignment",
    "detect_lowercase_policy",
    "parse_alignment",
    "parse_fasta_text",
    "read_alignment",
    "read_fasta",
    "write_fasta",
]
