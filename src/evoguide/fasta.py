"""Aligned FASTA parsing shared by every EvoGuide analysis.

Rules (the same as the browser engine, ``crates/evoguide-core/src/fasta.rs``):

* blank lines are ignored;
* headers are the text after ``>``, with surrounding whitespace removed;
* all whitespace inside sequence lines is removed;
* sequence data before the first header, duplicate headers, empty sequences and
  sequences of unequal length are errors.

Residues are returned exactly as written (no upper-casing or character mapping);
each analysis encodes them itself.
"""

from pathlib import Path


def parse_fasta_text(text):
    """Parse aligned FASTA text and return ``(headers, sequences)`` as lists."""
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

    _validate(headers, sequences)
    return headers, sequences


def read_fasta(path):
    """Read an aligned FASTA file and return ``(headers, sequences)`` as lists."""
    return parse_fasta_text(Path(path).read_text(encoding="utf-8"))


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


__all__ = ["parse_fasta_text", "read_fasta"]
