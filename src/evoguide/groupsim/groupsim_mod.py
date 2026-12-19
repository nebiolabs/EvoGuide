#!/usr/bin/env python3
"""
GroupSim Modified (based on Capra & Singh 2008)

 Modifications:
 - Multi-group modified JSD weighting for >2 groups
 - Configurable similarity matrix (IDENT or BLOSUM62)

 Change log:
 09/11/09 - fixed alignment parser bug that required new line at end
            of alignment
 06/13/08 - changed format for group_id specificication to
            fix group_id prefix bug
 05/13/08 - created


 This program supports the paper:
 Capra JA and Singh M. (2008) Characterization and Prediction of
 Residues Determining Protein Functional Specificity. Bioinformatics,
 24(13): 1473-1480, 2008.

 Please cite the paper if you use this code.

 See usage() and the README for more information and examples.

 Please contact the authors with any questions or bug reports.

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


def _identity_matrix(n):
    return [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]


IDENT = _identity_matrix(len(AMINO_ACIDS))
# BLOSUM62
BLOSUM62 = [
    #   A   R   N   D   C   Q   E   G   H   I   L   K   M   F   P   S   T   W   Y   V   -
    [4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0, 0],  # A
    [-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3, 0],  # R
    [-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3, 0],  # N
    [-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3, 0],  # D
    [0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, 0],  # C
    [-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2, 0],  # Q
    [-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2, 0],  # E
    [0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3, 0],  # G
    [-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3, 0],  # H
    [-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3, 0],  # I
    [-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1, 0],  # L
    [-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2, 0],  # K
    [-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1, 0],  # M
    [-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1, 0],  # F
    [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2, 0],  # P
    [1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2, 0],  # S
    [0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0, 0],  # T
    [-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3, 0],  # W
    [-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1, 0],  # Y
    [0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4, 0],  # V
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],  # -
]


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


def _js_divergence(col1, col2="", include_gaps_in_scoring=False):
    symbols = AMINO_ACIDS if include_gaps_in_scoring else AMINO_ACIDS_NOGAP
    fc1 = _freq_count(col1, symbols, 0.001)
    if col2:
        fc2 = _freq_count(col2, symbols, 0.001)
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
        if include_gaps_in_scoring:
            fc2 = fc2 + [0.001]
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
    if include_gaps_in_scoring:
        return d
    return (1.0 - _gap_percentage(list(col1))) * d


def _modified_jsd(col, gids_to_seqs, include_gaps_in_scoring=False):
    """Pairwise JSD across groups for multi-group correction.

    Returns (mean_normalized_jsd, max_normalized_jsd)."""
    group_cols = ["".join(col[idx] for idx in gids_to_seqs[gid]) for gid in gids_to_seqs]
    symbols = AMINO_ACIDS if include_gaps_in_scoring else AMINO_ACIDS_NOGAP
    dists = [_freq_count(gc, symbols, 0) for gc in group_cols]

    pairwise_jsds = []
    for j in range(len(dists)):
        for k in range(j + 1, len(dists)):
            d1, d2 = dists[j], dists[k]
            m = [0.5 * (a + b) for a, b in zip(d1, d2)]
            div = 0.0
            for a, b, r in zip(d1, d2, m):
                if r > 0:
                    if a > 0:
                        div += a * math.log(a / r, 2)
                    if b > 0:
                        div += b * math.log(b / r, 2)
            pairwise_jsds.append(div / 2.0)

    mirror_maxed = [max(jsd, 1.0 - jsd) for jsd in pairwise_jsds]
    mean_mirror_maxed_jsd = sum(mirror_maxed) / len(mirror_maxed)
    max_jsd = max(pairwise_jsds)
    return mean_mirror_maxed_jsd, max_jsd


def _cons_window_score(
    sdp_scores, alignment, window_len, lam, gids_to_seqs, include_gaps_in_scoring=False
):
    """Calculate the conservation (using JS-divergence) of each column in
    alignment and linearly combine the average conservation score over
    a window of size window_len on either side with the sdp_score.
    Weight the combination by lam.

    For >2 groups, conservation is scaled by the mean modified JSD."""

    win_scores = list(sdp_scores)
    cons_scores = []
    columns = [_get_column(i, alignment) for i in range(len(alignment[0]))]

    for i, col in enumerate(columns):
        if sdp_scores[i] is None:
            cons_scores.append(None)
        else:
            col_string = "".join(col)
            jsd = _js_divergence(col_string, include_gaps_in_scoring=include_gaps_in_scoring)
            if len(gids_to_seqs) > 2:
                mmm_jsd, max_jsd = _modified_jsd(
                    col, gids_to_seqs, include_gaps_in_scoring=include_gaps_in_scoring
                )
                jsd *= mmm_jsd
            cons_scores.append(jsd)

    wincon_scores = []
    for i, sdp_score in enumerate(sdp_scores):
        if sdp_score is None:
            wincon_scores.append(None)
            continue
        s = 0.0
        num_terms = 0
        lo = max(i - window_len, 0)
        hi = min(i + window_len + 1, len(sdp_scores))
        for j in range(lo, hi):
            if i == j:
                continue
            if cons_scores[j] is not None and cons_scores[j] >= 0:
                num_terms += 1
                s += float(cons_scores[j])
        wincon_scores.append(s / num_terms if num_terms != 0 else 0.0)
    wincon_scores = _norm_01(wincon_scores)
    for i, sdp_score in enumerate(sdp_scores):
        if sdp_score is not None and wincon_scores[i] is not None:
            win_scores[i] = (1.0 - lam) * wincon_scores[i] + lam * sdp_score
    return win_scores


def _matrix_sum_pairs(groups, matrix=IDENT, include_gaps_in_scoring=False):
    """GroupSim score"""
    # Within-group similarity
    sum_within = 0.0
    for group in groups:
        local_sum = 0.0
        num_terms = 0.0
        for i in range(len(group)):
            for j in range(i):
                try:
                    i1 = AMINO_ACIDS.index(group[i])
                    i2 = AMINO_ACIDS.index(group[j])
                    local_sum += float(matrix[i1][i2])
                    num_terms += 1.0
                except ValueError:
                    pass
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
            for aa1 in groups[g1_ind]:
                for aa2 in groups[g2_ind]:
                    try:
                        i1 = AMINO_ACIDS.index(aa1)
                        i2 = AMINO_ACIDS.index(aa2)
                        pair_sum += float(matrix[i1][i2])
                        num_terms += 1.0
                    except ValueError:
                        pass
            if num_terms > 0:
                sum_between += pair_sum / num_terms
    if num_pairs > 0:
        sum_between /= num_pairs

    if include_gaps_in_scoring:
        return sum_within - sum_between

    gr_str = ["".join(x) for x in groups]
    return (1.0 - _gap_percentage(list("".join(gr_str)))) * (sum_within - sum_between)


def groupsim_original_scores(
    alignment: Sequence[str],
    gids_to_seqs: dict[str, Sequence[int]],
    *,
    group_gap_cutoff: float = defaults.GROUP_GAP_CUTOFF,
    column_gap_cutoff: float = defaults.COLUMN_GAP_CUTOFF,
    include_gaps_in_scoring: bool = False,
    map_scores_to_01: bool = defaults.NORMALIZE_SCORES,
    cons_win_len: int = defaults.CONS_WIN_LEN,
    lamb: float = defaults.LAMB,
    similarity_matrix: Sequence[Sequence[float]] = IDENT,
):
    """
    Score alignment columns using modified GroupSim.

    Multiplies each column's sum-of-pairs score by the max pairwise
    normalized JSD across groups (modified JSD weighting).

    Parameters
    ----------
    alignment : Sequence[str]
        List of equal-length aligned sequences.
    gids_to_seqs : Dict[str, Sequence[int]]
        Mapping of group ID -> list of sequence indices in that group.
    group_gap_cutoff : float
        Skip column if any group has > this fraction gaps.
    column_gap_cutoff : float
        Skip column if total column has > this fraction gaps.
    map_scores_to_01 : bool
        Normalize raw scores to [0,1] before ConsWin.
    cons_win_len : int
        Half-width of the ConsWin window (columns on each side); 0 disables.
    lamb : float
        Linear combination weight for ConsWin.
    similarity_matrix : Sequence[Sequence[float]]
        21x21 amino acid similarity matrix indexed by AMINO_ACIDS order.
        Defaults to IDENT (identity). Pass BLOSUM62 to use BLOSUM62 scores.

    Returns
    -------
        Per-column scores (None for filtered columns).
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

    scores = []
    ncol = len(alignment[0])

    for i in range(ncol):
        col = _get_column(i, alignment)
        groups: list[str] = []
        for gid in gids_to_seqs_norm:
            groups.append("".join(col[seq_num] for seq_num in gids_to_seqs_norm[gid]))

        if any(_gap_percentage(list(group)) > group_gap_cutoff for group in groups):
            scores.append(None)
            continue
        if _gap_percentage(col) > column_gap_cutoff:
            scores.append(None)
            continue

        _, max_jsd = _modified_jsd(
            col, gids_to_seqs, include_gaps_in_scoring=include_gaps_in_scoring
        )
        scores.append(
            _matrix_sum_pairs(
                groups, similarity_matrix, include_gaps_in_scoring=include_gaps_in_scoring
            )
            * max_jsd
        )

    if map_scores_to_01:
        scores = _norm_01(scores)

    if cons_win_len > 0:
        scores = _cons_window_score(
            scores,
            alignment,
            cons_win_len,
            lamb,
            gids_to_seqs,
            include_gaps_in_scoring=include_gaps_in_scoring,
        )

    return scores
