"""Single-site coupling z-scores, and the files and report payloads built from them.

The single-site dashboard reads one slice at a time, ``scores[x][a]`` (L × 20
values), so the report does not embed the whole (20·L)² tensor as JSON (about
150 MB at L = 263; docs/cli-quirks.md C7). It embeds a packed payload instead,
which ``setGremlinCouplings`` in ``templates/single_template.html`` decodes:

    {"format": "evoguide-couplings/1", "encoding": "full" | "topk",
     "k": K (topk only), "positions": [...], "alphabet": "ARND...",
     "min_sep": n, "data": base64(zlib(bytes))}

``full``
    int32 little-endian, z × 1000 (the 3-decimal values the JSON holds), for
    every position pair x < y in order, 400 values per pair at ``a*20 + b``. The
    tensor is symmetric, so the page reads ``scores[y][b][x][a]`` from the same
    block. A pair that was not scored (closer than ``min_sep``) is INT32_MIN
    throughout; self-pairs are not stored.
``topk``
    For each (x, a) in order, the K partners with the largest |z|, ties going to
    the lowest ``y*20 + b`` (the order the page's stable sort keeps). First all
    the uint32 partner indices ``y*20 + b`` (K per row), then all the int32
    z × 1000 values in the same order. Unused slots have index 0xFFFFFFFF.

The browser engine writes the same payload (``webapp/src/reports/couplings.ts``).

``data/gremlin_couplings.npz`` holds the full tensor at float32 precision; the
legacy ``data/gremlin_couplings.json`` (3 decimals, ``null`` for unscored pairs)
is written only on request.

Every column GREMLIN modeled is covered. With ``--filter-on-ref`` (the default)
those are exactly the columns where the reference has a residue; with
``--no-filter-on-ref`` they also include columns where the reference has a gap,
and there ``refPos`` is ``null`` (0 in the ``.npz``) and ``refAA`` is ``'-'``
(docs/cli-quirks.md C13).
"""

from __future__ import annotations

import base64
import json
import zlib
from dataclasses import dataclass

import numpy as np

ALPHABET = "ARNDCQEGHILKMFPSTWYV"
PAYLOAD_FORMAT = "evoguide-couplings/1"
EMBED_MODES = ("full", "topk", "none")
DEFAULT_TOPK = 100

UNSCORED = np.iinfo(np.int32).min
NO_PARTNER = np.iinfo(np.uint32).max


@dataclass
class Couplings:
    """z-scored GREMLIN couplings, over every modeled column."""

    msa_pos: np.ndarray  # (L,) 1-based MSA column of each modeled column
    ref_pos: np.ndarray  # (L,) 1-based reference residue number; 0 at a reference gap
    ref_aa: str  # L reference letters ('-' at a reference gap)
    min_sep: int
    mean: float  # of the scored W entries
    std: float
    z: np.ndarray  # (L, 20, L, 20) float32; NaN where the pair was not scored
    scored: np.ndarray  # (L, L) bool: not a self-pair and at least min_sep apart

    def __len__(self):
        return len(self.ref_aa)

    def positions(self):
        """``positions`` of the JSON and the payload: ``[{msaPos, refPos, refAA}, ...]``.

        ``refPos`` is ``None`` where the reference has a gap, as the pair tables
        leave ``ref_i``/``ref_j`` blank there (docs/cli-quirks.md T4, C13).
        """
        return [
            {"msaPos": int(m), "refPos": int(r) if r else None, "refAA": aa}
            for m, r, aa in zip(self.msa_pos, self.ref_pos, self.ref_aa)
        ]

    def milli(self, x):
        """``scores[x]`` as int32 z × 1000, shape (20, L, 20); UNSCORED where not scored.

        Rounded in float32 exactly as ``np.round(z, 3)``, so it equals the JSON
        values × 1000.
        """
        zx = self.z[x]
        out = np.rint(np.nan_to_num(zx) * np.float32(1000)).astype(np.int32)
        out[np.isnan(zx)] = UNSCORED
        return out

    # ---- report payload ------------------------------------------------------

    def _payload(self, encoding, data, **extra):
        return {
            "format": PAYLOAD_FORMAT,
            "encoding": encoding,
            **extra,
            "positions": self.positions(),
            "alphabet": ALPHABET,
            "min_sep": self.min_sep,
            "data": base64.b64encode(data).decode("ascii"),
        }

    def pack_full(self):
        """Every scored value, for the single-site page (see module docstring)."""
        packer = zlib.compressobj(6)
        parts = []
        for x in range(len(self)):
            # (20, L, 20) -> pairs (x, y > x), each as [a][b]
            block = self.milli(x)[:, x + 1 :, :].transpose(1, 0, 2)
            parts.append(packer.compress(np.ascontiguousarray(block).astype("<i4").tobytes()))
        parts.append(packer.flush())
        return self._payload("full", b"".join(parts))

    def pack_topk(self, k):
        """The ``k`` strongest partners per (position, residue) (see module docstring)."""
        if k < 1:
            raise ValueError("couplings_topk must be at least 1")
        n = len(self)
        k_eff = min(k, n * 20)
        index = np.full((n, 20, k), NO_PARTNER, dtype="<u4")
        values = np.full((n, 20, k), UNSCORED, dtype="<i4")
        for x in range(n):
            m = self.milli(x).reshape(20, n * 20)
            strength = np.where(m == UNSCORED, -1, np.abs(m.astype(np.int64)))
            # Stable sort on -|z|: equal strengths keep the lowest index first.
            order = np.argsort(-strength, axis=1, kind="stable")[:, :k_eff]
            kept = np.take_along_axis(strength, order, 1) >= 0
            index[x, :, :k_eff] = np.where(kept, order, NO_PARTNER)
            values[x, :, :k_eff] = np.where(kept, np.take_along_axis(m, order, 1), UNSCORED)
        data = zlib.compress(index.tobytes() + values.tobytes(), 6)
        return self._payload("topk", data, k=k)

    # ---- data files ----------------------------------------------------------

    def save_npz(self, path):
        """``data/gremlin_couplings.npz``: the full tensor at float32 precision.

        One entry per modeled column. ``ref_pos`` is 0 and ``ref_aa`` ``'-'``
        where the reference has a gap (only with ``--no-filter-on-ref``).
        """
        np.savez_compressed(
            path,
            scores=self.z,
            msa_pos=np.asarray(self.msa_pos, dtype=np.int32),
            ref_pos=np.asarray(self.ref_pos, dtype=np.int32),
            ref_aa=np.array(list(self.ref_aa), dtype="<U1"),
            alphabet=np.array(ALPHABET),
            min_sep=np.int64(self.min_sep),
            mean=np.float64(self.mean),
            std=np.float64(self.std),
        )

    def to_json_dict(self):
        """The legacy ``gremlin_couplings.json`` object (values rounded to 3 decimals)."""
        return {
            "positions": self.positions(),
            "alphabet": ALPHABET,
            "scores": [self._json_scores(x) for x in range(len(self))],
            "min_sep": self.min_sep,
        }

    def write_json(self, path):
        """Write the legacy ``gremlin_couplings.json`` one position at a time.

        Byte-identical to ``json.dumps(self.to_json_dict(), separators=(",", ":"))``
        without holding every value as a Python float at once.
        """
        dumps = lambda o: json.dumps(o, separators=(",", ":"))  # noqa: E731
        with open(path, "w", encoding="utf-8") as handle:
            handle.write('{"positions":' + dumps(self.positions()))
            handle.write(',"alphabet":' + dumps(ALPHABET) + ',"scores":[')
            for x in range(len(self)):
                if x:
                    handle.write(",")
                handle.write(dumps(self._json_scores(x)))
            handle.write('],"min_sep":' + dumps(self.min_sep) + "}")

    def _json_scores(self, x):
        rounded = np.round(self.z[x], 3)
        null_row = [None] * len(ALPHABET)
        return [
            [
                [round(v, 3) for v in rounded[a, y].tolist()] if self.scored[x, y] else null_row
                for y in range(len(self))
            ]
            for a in range(len(ALPHABET))
        ]


def compute_couplings(mrf, ref_seq, min_sep=1):
    """Coupling z-scores from a GREMLIN MRF, over every column it modeled.

    With ``--filter-on-ref`` (the default) the MRF holds only columns where the
    reference has a residue, so that is what comes out. With
    ``--no-filter-on-ref`` the reference-gap columns GREMLIN fitted are kept too,
    numbered 0 and lettered ``'-'`` (docs/cli-quirks.md C13).

    Parameters
    ----------
    mrf : dict
        MRF dictionary from ``GREMLIN()``: ``w`` (ncol, 20, ncol, 20) and
        ``v_idx`` (MSA column of each modelled column).
    ref_seq : str
        Full-length reference sequence (may contain gaps).
    min_sep : int
        Minimum sequence separation; pairs closer than this are not scored.
    """
    ncat = len(ALPHABET)
    w = mrf["w"]
    v_idx = mrf["v_idx"]
    ncol = w.shape[0]

    # 1-based reference residue number of each non-gap reference column; a
    # column where the reference has a gap is left out, and numbered 0 below.
    ref_number = {}
    pos = 0
    for col, ch in enumerate(ref_seq):
        if ch != "-":
            pos += 1
            ref_number[col] = pos

    columns = [int(v_idx[k]) for k in range(ncol)]
    msa_pos = np.array([col + 1 for col in columns], dtype=int)
    ref_pos = np.array([ref_number.get(col, 0) for col in columns], dtype=int)
    ref_aa = "".join(ref_seq[col] for col in columns)

    # The fitted W (L, 20, L, 20), z-scored in place below. A copy, in C order
    # like the ``.npz`` the browser engine writes: the caller keeps its MRF.
    z = np.array(w, order="C", copy=True)

    # Which position pairs are scored at all: not a self-pair, and at least
    # min_sep apart. Unscored pairs carry no coupling, so leaving their zeros in
    # the statistics would shift every z-score (docs/cli-quirks.md C6).
    scored = np.abs(msa_pos[:, None] - msa_pos[None, :]) >= min_sep
    np.fill_diagonal(scored, False)

    # Sums per (i, j) block, without materialising another L×20×L×20 array.
    block_sum = np.einsum("iajb->ij", z)
    block_sq = np.einsum("iajb,iajb->ij", z, z)
    count = int(scored.sum()) * ncat * ncat
    if count > 0:
        mean_w = float(block_sum[scored].sum()) / count
        std_w = float(np.sqrt(max(0.0, float(block_sq[scored].sum()) / count - mean_w**2)))
    else:
        mean_w, std_w = 0.0, 0.0

    if std_w > 0:
        z -= mean_w
        z /= std_w
    else:
        z[:] = 0.0
    for x in range(ncol):
        z[x][:, ~scored[x], :] = np.nan

    return Couplings(
        msa_pos=msa_pos,
        ref_pos=ref_pos,
        ref_aa=ref_aa,
        min_sep=min_sep,
        mean=mean_w,
        std=std_w,
        z=z,
        scored=scored,
    )
