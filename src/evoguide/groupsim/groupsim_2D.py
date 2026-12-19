#!/usr/bin/env python3
"""
GroupSim 2D — pairwise column version of GroupSim (Capra & Singh 2008)

Generalizes GroupSim to score pairs of alignment columns rather than
individual columns.  Within- and between-group comparisons use identity
on amino-acid pairs: two pairs (a1, a2) and (b1, b2) match iff a1==b1
and a2==b2.  The conservation window operates on each column dimension
independently and the two windowed conservation values are averaged.
Typically will not provide anything not found in the single position
dashboard and will cloud interesting pairs with noise.

Only  seems useful with very large groups (1000+ sequences per group)

 -----------------------------------------------------------------------------

 This program is free software; you can redistribute it and/or modify
 it under the terms of the GNU General Public License as published by
 the Free Software Foundation; either version 2 of the License, or
 (at your option) any later version.

 This program is distributed in the hope that it will be useful,
 but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 GNU General Public License for more details.

 You should have received a copy of the GNU General Public License
 along with this program; if not, write to the Free Software
 Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA  02110-1301  USA
"""

import math
from collections.abc import Sequence

from . import defaults

AMINO_ACIDS: list[str] = [
    "A",
    "R",
    "N",
    "D",
    "C",
    "Q",
    "E",
    "G",
    "H",
    "I",
    "L",
    "K",
    "M",
    "F",
    "P",
    "S",
    "T",
    "W",
    "Y",
    "V",
    "-",
]

AMINO_ACIDS_NOGAP: list[str] = [aa for aa in AMINO_ACIDS if aa != "-"]


def _validate_alignment(alignment):
    if not alignment:
        raise ValueError("alignment must be a non-empty sequence of strings")
    L = len(alignment[0])
    if L == 0:
        raise ValueError("alignment sequences must be non-empty")
    for s in alignment:
        if len(s) != L:
            raise ValueError("all sequences in alignment must have equal length")


def _get_column(col_num, alignment):
    return [seq[col_num] for seq in alignment]


def _gap_percentage(col):
    if not col:
        return 0.0
    return sum(1 for aa in col if aa == "-") / float(len(col))


def _pair_gap_percentage(pairs):
    """Fraction of (aa1, aa2) tuples where either position is a gap."""
    if not pairs:
        return 0.0
    return sum(1 for a, b in pairs if a == "-" or b == "-") / float(len(pairs))


def _norm_01(score_list):
    vals = [s for s in score_list if s is not None]
    if not vals:
        return [None for _ in score_list]
    mini = min(vals)
    maxi = max(vals)
    rng = float(maxi - mini)
    out: list[float | None] = []
    for s in score_list:
        if s is None:
            out.append(None)
        elif rng == 0:
            out.append(1.0)
        else:
            out.append((s - mini) / rng)
    return out


def _freq_count(col, symbols, pc=0.000001):
    if pc != 0:
        freq_counts = [pc] * len(symbols)
    else:
        freq_counts = [0.0] * len(symbols)
    for sym_idx, sym in enumerate(symbols):
        for aa in col:
            if aa == sym:
                freq_counts[sym_idx] += 1.0
    total = float(sum(freq_counts))
    if total == 0:
        return [0.0] * len(symbols)
    return [x / total for x in freq_counts]


def _js_divergence(col1, col2=""):
    fc1 = _freq_count(col1, AMINO_ACIDS_NOGAP, 0.001)
    if col2:
        fc2 = _freq_count(col2, AMINO_ACIDS_NOGAP, 0.001)
    else:
        # BLOSUM62 background
        fc2 = [
            0.074,
            0.052,
            0.045,
            0.054,
            0.025,
            0.034,
            0.054,
            0.074,
            0.026,
            0.068,
            0.099,
            0.058,
            0.025,
            0.047,
            0.039,
            0.057,
            0.051,
            0.013,
            0.032,
            0.073,
        ]
    if len(fc1) != len(fc2):
        return -1.0

    r = [0.5 * a + 0.5 * b for a, b in zip(fc1, fc2)]
    d = 0.0
    for a, b, m in zip(fc1, fc2, r):
        if m != 0.0:
            if a == 0.0:
                d += b * math.log(b / m, 2)
            elif b == 0.0:
                d += a * math.log(a / m, 2)
            else:
                d += a * math.log(a / m, 2) + b * math.log(b / m, 2)
    d /= 2.0
    return (1.0 - _gap_percentage(list(col1))) * d


def _pair_sum_pairs(groups):
    """GroupSim 2D score — identity on amino-acid pairs.

    groups : list of lists of (aa1, aa2) tuples, one list per group.
    """
    # Within-group similarity
    sum_within = 0.0
    for group in groups:
        local_sum = 0.0
        num_terms = 0.0
        for i in range(len(group)):
            for j in range(i):
                local_sum += 1.0 if group[i] == group[j] else 0.0
                num_terms += 1.0
        if num_terms > 0:
            sum_within += local_sum / num_terms
    sum_within /= float(len(groups))

    # Between-group similarity
    sum_between = 0.0
    num_pairs = 0.0
    for g1_ind in range(len(groups)):
        for g2_ind in range(g1_ind):
            num_terms = 0.0
            pair_sum = 0.0
            num_pairs += 1.0
            for p1 in groups[g1_ind]:
                for p2 in groups[g2_ind]:
                    pair_sum += 1.0 if p1 == p2 else 0.0
                    num_terms += 1.0
            if num_terms > 0:
                sum_between += pair_sum / num_terms
    if num_pairs > 0:
        sum_between /= num_pairs

    all_pairs = [p for group in groups for p in group]
    return (1.0 - _pair_gap_percentage(all_pairs)) * (sum_within - sum_between)


def _cons_window_score_2d(pair_scores, alignment, window_len, lam):
    """Conservation window for 2D pair scores.

    Computes 1D JS-divergence conservation per column, applies the
    standard window average to each column independently, normalises
    to [0,1], then for each scored pair (c1, c2) averages the two
    windowed conservation values and combines with the pair score."""

    ncol = len(alignment[0])
    columns = [_get_column(i, alignment) for i in range(ncol)]

    # Per-column conservation (JSD vs background)
    cons_scores = [_js_divergence("".join(col)) for col in columns]

    # Windowed average conservation per column
    wincon = []
    for i in range(ncol):
        s = 0.0
        num_terms = 0
        lo = max(i - window_len, 0)
        hi = min(i + window_len + 1, ncol)
        for j in range(lo, hi):
            if i == j:
                continue
            if cons_scores[j] >= 0:
                num_terms += 1
                s += cons_scores[j]
        wincon.append(s / num_terms if num_terms != 0 else 0.0)
    wincon = _norm_01(wincon)

    # Combine with pair scores
    win_scores = {}
    for (c1, c2), score in pair_scores.items():
        if score is None:
            win_scores[(c1, c2)] = None
        else:
            avg_cons = 0.5 * (wincon[c1] + wincon[c2])
            win_scores[(c1, c2)] = (1.0 - lam) * avg_cons + lam * score
    return win_scores


def groupsim_2d_scores(
    alignment: Sequence[str],
    gids_to_seqs: dict[str, Sequence[int]],
    *,
    group_gap_cutoff: float = defaults.GROUP_GAP_CUTOFF,
    column_gap_cutoff: float = defaults.COLUMN_GAP_CUTOFF,
    map_scores_to_01: bool = defaults.NORMALIZE_SCORES,
    cons_win_len: int = defaults.CONS_WIN_LEN,
    lamb: float = defaults.LAMB,
) -> dict[tuple[int, int], float | None]:
    """
    Score all pairs of alignment columns using 2D GroupSim.

    Within- and between-group comparisons use identity on amino-acid
    pairs.  A column pair is filtered (None) when either column
    exceeds the gap cutoffs.

    Parameters
    ----------
    alignment : Sequence[str]
        List of equal-length aligned sequences.
    gids_to_seqs : Dict[str, Sequence[int]]
        Mapping of group ID -> list of sequence indices in that group.
    group_gap_cutoff : float
        Skip pair if any group has > this fraction gaps at either position.
    column_gap_cutoff : float
        Skip pair if either column has > this fraction gaps overall.
    map_scores_to_01 : bool
        Normalize raw scores to [0,1] before ConsWin.
    cons_win_len : int
        Half-width of the ConsWin window (columns on each side); 0 disables.
    lamb : float
        Linear combination weight for ConsWin.

    Returns
    -------
    Dict[Tuple[int, int], Optional[float]]
        Mapping (col_i, col_j) -> score for all pairs with i < j.
        None for filtered pairs.
    """
    _validate_alignment(alignment)

    gids_to_seqs_norm = {gid: list(map(int, seqs)) for gid, seqs in gids_to_seqs.items()}
    nseq = len(alignment)
    for gid, seqs in gids_to_seqs_norm.items():
        if not seqs:
            raise ValueError(f"Group '{gid}' has no sequences")
        for idx in seqs:
            if idx < 0 or idx >= nseq:
                raise ValueError(f"Group '{gid}' has out-of-range index {idx}")

    ncol = len(alignment[0])
    columns = [_get_column(i, alignment) for i in range(ncol)]

    # Pre-filter columns: a column is usable when it passes both the
    # per-group and overall gap cutoffs (same checks as the 1D original).
    col_ok = [True] * ncol
    for i in range(ncol):
        if _gap_percentage(columns[i]) > column_gap_cutoff:
            col_ok[i] = False
            continue
        for gid in gids_to_seqs_norm:
            group_col = [columns[i][s] for s in gids_to_seqs_norm[gid]]
            if _gap_percentage(group_col) > group_gap_cutoff:
                col_ok[i] = False
                break

    scores: dict[tuple[int, int], float | None] = {}

    for c1 in range(ncol):
        for c2 in range(c1 + 1, ncol):
            if not col_ok[c1] or not col_ok[c2]:
                scores[(c1, c2)] = None
                continue

            # Build groups as lists of (aa1, aa2) tuples
            groups = []
            for gid in gids_to_seqs_norm:
                groups.append([(columns[c1][s], columns[c2][s]) for s in gids_to_seqs_norm[gid]])

            scores[(c1, c2)] = _pair_sum_pairs(groups)

    if map_scores_to_01:
        vals = [v for v in scores.values() if v is not None]
        if vals:
            mini = min(vals)
            maxi = max(vals)
            rng = float(maxi - mini)
            for key in scores:
                if scores[key] is not None:
                    if rng == 0:
                        scores[key] = 1.0
                    else:
                        scores[key] = (scores[key] - mini) / rng

    if cons_win_len > 0:
        scores = _cons_window_score_2d(scores, alignment, cons_win_len, lamb)

    return scores
