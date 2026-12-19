"""Default GroupSim parameters, defined once.

Every layer -- the argument parser, ``AnalysisConfig``, the adapter and the
scoring functions -- takes its defaults from here, so they cannot drift apart
again (docs/cli-quirks.md G1, G2).
"""

#: Skip a column when any group has more than this fraction of gaps.
GROUP_GAP_CUTOFF = 0.5
#: Skip a column when the whole column has more than this fraction of gaps.
COLUMN_GAP_CUTOFF = 0.3
#: Radius of the conservation smoothing window (0 disables it).
CONS_WIN_LEN = 3
#: Weight blending the raw score against the conservation window score.
LAMB = 0.7
#: Rescale raw scores to [0, 1] (min-max) before applying the window. On, as in
#: the CLI (which turns it off with --no-normalize) and the browser engine.
NORMALIZE_SCORES = True
#: Treat gaps as a residue type when scoring.
INCLUDE_GAPS_IN_SCORING = False
#: "mod" or "original".
SCORING_METHOD = "mod"
#: "default" (identity) or "blosum62".
SIMILARITY_MATRIX = "default"

__all__ = [
    "GROUP_GAP_CUTOFF",
    "COLUMN_GAP_CUTOFF",
    "CONS_WIN_LEN",
    "LAMB",
    "NORMALIZE_SCORES",
    "INCLUDE_GAPS_IN_SCORING",
    "SCORING_METHOD",
    "SIMILARITY_MATRIX",
]
