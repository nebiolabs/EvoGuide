#!/usr/bin/env python3
"""
GroupSim Adapter

Bridges the three scoring modules (groupsim_original, groupsim_mod, groupsim_2D)
into the DataFrame format the pipeline and HTML templates expect.

  - FASTA parsing
  - Sequence-name sanitisation
  - Mapping group names -> sequence indices
  - Converting raw score lists into ranked DataFrames
  - Reference-position mapping (MSA column -> residue number)
  - Per-group amino-acid count columns (JSON strings)
"""

import json
from collections import Counter

import pandas as pd

from ..fasta import read_fasta
from . import defaults
from .groupsim_2D import groupsim_2d_scores as _2d_scores
from .groupsim_mod import BLOSUM62, IDENT
from .groupsim_mod import groupsim_original_scores as _mod_scores
from .groupsim_original import AMINO_ACIDS
from .groupsim_original import groupsim_original_scores as _original_scores

# All standard amino acids (no gap character), sorted for consistent ordering
ALL_AMINO_ACIDS = sorted(set(AMINO_ACIDS) - {"-"})
DISPLAY_ALIGNMENT_SYMBOLS = ALL_AMINO_ACIDS + ["-"]
VALID_ALIGNMENT_SYMBOLS = set(DISPLAY_ALIGNMENT_SYMBOLS)


def _sanitize_alignment_sequence(sequence):
    return "".join(
        residue if residue in VALID_ALIGNMENT_SYMBOLS else "-"
        for residue in sequence.upper()
    )

# =============================================================================
# MSA class
# =============================================================================

class MSA:
    """Multiple Sequence Alignment."""

    def __init__(self, sequences, names):
        self.sequences = [_sanitize_alignment_sequence(sequence) for sequence in sequences]
        self.names = names
        self.length = len(self.sequences[0]) if self.sequences else 0
        if not all(len(s) == self.length for s in self.sequences):
            raise ValueError("All sequences must have the same length")

    def get_column(self, col_idx):
        """Return all residues at a given alignment column as a string."""
        return "".join(seq[col_idx] for seq in self.sequences)

    def get_sequence_indices(self, names_list):
        """Return integer indices into self.sequences for the given names."""
        missing = [n for n in names_list if n not in self.names]
        if missing:
            raise ValueError(f"Sequences not found in alignment: {', '.join(missing)}")
        return [self.names.index(n) for n in names_list]

    @classmethod
    def from_fasta(cls, fasta_path, lowercase="auto"):
        """Parse a FASTA file (see ``evoguide.fasta``) and return an MSA instance."""
        names, sequences = read_fasta(fasta_path, lowercase=lowercase)
        return cls(sequences, names)



# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _group_index_map(msa, groups):
    """Build {group_name: [seq_indices]} from a groups dict of {name: [seq_names]}."""
    return {gid: msa.get_sequence_indices(names) for gid, names in groups.items()}


def _ref_position_map(ref_seq):
    """
    Map each 1-indexed MSA column to its residue number in the reference sequence.
    Gap positions in the reference are excluded from the map.
    """
    mapping = {}
    residue_num = 0
    for col_idx, residue in enumerate(ref_seq):
        if residue != "-":
            residue_num += 1
            mapping[col_idx + 1] = residue_num
    return mapping


def _group_counts_json(group_col):
    """
    Given a string of residues for one group at one column,
    return a JSON object with counts for every standard amino acid and gap.
    """
    counts = Counter(group_col)
    return json.dumps({aa: counts.get(aa, 0) for aa in DISPLAY_ALIGNMENT_SYMBOLS})


def _get_ref_seq(msa, ref_seq_name):
    """Look up and return the reference sequence string, raising clearly if missing."""
    ref_name = ref_seq_name or msa.names[0]
    if ref_name not in msa.names:
        raise ValueError(f"Reference sequence '{ref_name}' not found in alignment.")
    return msa.sequences[msa.names.index(ref_name)]


# =============================================================================
# 1-D scoring
# =============================================================================

def score_1d(msa, groups, method=defaults.SCORING_METHOD,
             similarity_matrix=defaults.SIMILARITY_MATRIX,
             group_gap_cutoff=defaults.GROUP_GAP_CUTOFF,
             column_gap_cutoff=defaults.COLUMN_GAP_CUTOFF,
             include_gaps_in_scoring=defaults.INCLUDE_GAPS_IN_SCORING,
             cons_win_len=defaults.CONS_WIN_LEN, lamb=defaults.LAMB,
             normalize=defaults.NORMALIZE_SCORES,
             ref_seq_name=None, ref_positions_only=False):
    """
    Score every alignment column using GroupSim and return:
      - a DataFrame ranked by score (highest first)
      - a list of group names

    Parameters
    ----------
    method : "mod" (default) or "original"
        Which scoring variant to use.
    similarity_matrix : "default" (identity) or "blosum62"
        Amino acid similarity matrix. Only used with method="mod".
    group_gap_cutoff : float
        Skip a column if any group has more gaps than this fraction.
    column_gap_cutoff : float
        Skip a column if the whole column has more gaps than this fraction.
    cons_win_len : int
        Radius of the conservation smoothing window (0 = disabled).
    lamb : float
        Weight blending the raw score vs. the conservation window score.
    normalize : bool
        Rescale raw scores to [0, 1] before applying the window.
    ref_seq_name : str or None
        Name of the reference sequence for position mapping.
        Defaults to the first sequence.
    ref_positions_only : bool
        If True, drop result rows at columns where the reference has a gap.
        Applied after scoring, so the conservation window still uses them.
    """
    gids_to_seqs = _group_index_map(msa, groups)
    matrix = BLOSUM62 if similarity_matrix == "blosum62" else IDENT

    if method == "original":
        raw_scores = _original_scores(
            msa.sequences, gids_to_seqs,
            group_gap_cutoff=group_gap_cutoff,
            column_gap_cutoff=column_gap_cutoff,
            include_gaps_in_scoring=include_gaps_in_scoring,
            map_scores_to_01=normalize,
            cons_win_len=cons_win_len,
            lamb=lamb,
            similarity_matrix=matrix,
        )
    else:
        raw_scores = _mod_scores(
            msa.sequences, gids_to_seqs,
            group_gap_cutoff=group_gap_cutoff,
            column_gap_cutoff=column_gap_cutoff,
            include_gaps_in_scoring=include_gaps_in_scoring,
            map_scores_to_01=normalize,
            cons_win_len=cons_win_len,
            lamb=lamb,
            similarity_matrix=matrix,
        )

    # Build rows for every scored column
    rows = []
    for i, score in enumerate(raw_scores):
        if score is not None:
            rows.append({
                "msa_index": i + 1,
                "jsd":       round(score, 4),
                "score":     round(score, 4),
            })

    rows.sort(key=lambda r: r["score"], reverse=True)
    df = pd.DataFrame(rows)

    group_names = list(groups.keys())

    if df.empty:
        return df, group_names

    # Map MSA columns to reference residue numbers
    ref_seq = _get_ref_seq(msa, ref_seq_name)
    ref_map = _ref_position_map(ref_seq)
    # Nullable integer: written as "65", or blank where the reference has a gap.
    df["ref_index"] = df["msa_index"].map(ref_map).astype("Int64")

    if ref_positions_only:
        df = df[df["ref_index"].notna()].reset_index(drop=True)

    # Add rank (1-indexed position in the score-sorted results)
    df.insert(0, "rank", range(1, len(df) + 1))

    # Add per-group amino acid count columns
    for gid in group_names:
        indices = gids_to_seqs[gid]
        df[f"{gid}_counts"] = df["msa_index"].apply(
            lambda pos, idx=indices: _group_counts_json(
                "".join(msa.sequences[s][pos - 1] for s in idx)
            )
        )

    # Enforce a consistent column order
    fixed_cols = ["rank", "msa_index", "ref_index", "jsd", "score"]
    extra_cols = [c for c in df.columns if c not in fixed_cols]
    df = df[[c for c in fixed_cols if c in df.columns] + extra_cols]

    return df, group_names


# =============================================================================
# 2-D scoring
# =============================================================================

def score_2d(msa, groups,
             group_gap_cutoff=defaults.GROUP_GAP_CUTOFF,
             column_gap_cutoff=defaults.COLUMN_GAP_CUTOFF,
             cons_win_len=defaults.CONS_WIN_LEN, lamb=defaults.LAMB,
             normalize=defaults.NORMALIZE_SCORES,
             ref_seq_name=None, ref_positions_only=False, valid_positions=None):
    """
    Score every pair of alignment columns and return a DataFrame ranked by score.

    Parameters
    ----------
    valid_positions : list of int or None
        1-indexed MSA positions to restrict pair scoring to.
        Pairs involving any other position are skipped.
    All other parameters are the same as score_1d.
    """
    gids_to_seqs = _group_index_map(msa, groups)

    pair_scores = _2d_scores(
        msa.sequences, gids_to_seqs,
        group_gap_cutoff=group_gap_cutoff,
        column_gap_cutoff=column_gap_cutoff,
        map_scores_to_01=normalize,
        cons_win_len=cons_win_len,
        lamb=lamb,
    )

    # Optionally restrict to positions that passed 1D filtering
    if valid_positions is not None:
        allowed = set(p - 1 for p in valid_positions)  # convert to 0-indexed
        pair_scores = {
            (c1, c2): v for (c1, c2), v in pair_scores.items()
            if c1 in allowed and c2 in allowed
        }

    ref_seq = _get_ref_seq(msa, ref_seq_name)
    ref_map = _ref_position_map(ref_seq)
    group_names = list(groups.keys())

    rows = []
    for (c1, c2), score in pair_scores.items():
        if score is None:
            continue

        msa1, msa2 = c1 + 1, c2 + 1
        ref1 = ref_map.get(msa1)
        ref2 = ref_map.get(msa2)

        row = {
            "msa_index": f"({msa1}, {msa2})",
            "ref_index": f"({ref1}, {ref2})" if ref1 is not None and ref2 is not None else None,
            "score":     round(score, 4),
        }

        # Per-group AA-pair counts as JSON {"XY": count}
        for gid in group_names:
            indices = gids_to_seqs[gid]
            pair_counter = {}
            for s in indices:
                key = msa.sequences[s][c1] + msa.sequences[s][c2]
                pair_counter[key] = pair_counter.get(key, 0) + 1
            row[f"{gid}_counts"] = json.dumps(pair_counter)

        rows.append(row)

    rows.sort(key=lambda r: r["score"], reverse=True)
    df = pd.DataFrame(rows)

    if ref_positions_only and not df.empty:
        df = df[df["ref_index"].notna()].reset_index(drop=True)

    return df
