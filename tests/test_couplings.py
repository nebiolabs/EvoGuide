"""Single-site coupling z-scores and their packed report payloads, on a synthetic MRF."""

import base64
import json
import zlib

import numpy as np
import pytest

from evoguide.coevo.couplings import ALPHABET, NO_PARTNER, UNSCORED, compute_couplings

A = len(ALPHABET)


@pytest.fixture
def couplings():
    """6 modelled columns (MSA columns 0, 1, 3, 4, 6, 7); the reference has a gap at column 3.

    A reference gap among the modelled columns is what ``--no-filter-on-ref``
    produces; with the filter on, every modelled column has a reference residue.
    """
    rng = np.random.default_rng(0)
    ncol = 6
    w = rng.normal(size=(ncol, A, ncol, A)).astype(np.float32)
    w = (w + w.transpose(2, 3, 0, 1)) / 2  # GREMLIN's W is symmetric
    for i in range(ncol):
        w[i, :, i, :] = 0
    mrf = {"w": w, "v_idx": np.array([0, 1, 3, 4, 6, 7])}
    return compute_couplings(mrf, ref_seq="MKL-VAGT", min_sep=2)


def test_reference_positions(couplings):
    assert couplings.ref_aa == "MK-VGT"
    assert couplings.msa_pos.tolist() == [1, 2, 4, 5, 7, 8]  # 1-based MSA columns
    assert couplings.ref_pos.tolist() == [1, 2, 0, 4, 6, 7]  # 0 at the reference gap


def test_every_modeled_column_is_kept(couplings):
    """Reference-gap columns stay in, numbered None/0 (docs/cli-quirks.md C13)."""
    assert len(couplings) == 6
    assert couplings.z.shape == (6, A, 6, A)
    assert couplings.positions() == [
        {"msaPos": 1, "refPos": 1, "refAA": "M"},
        {"msaPos": 2, "refPos": 2, "refAA": "K"},
        {"msaPos": 4, "refPos": None, "refAA": "-"},
        {"msaPos": 5, "refPos": 4, "refAA": "V"},
        {"msaPos": 7, "refPos": 6, "refAA": "G"},
        {"msaPos": 8, "refPos": 7, "refAA": "T"},
    ]
    # The gap column carries real couplings, not a column of NaN.
    gap = couplings.z[2]
    assert np.isfinite(gap[:, couplings.scored[2], :]).all()


def test_unscored_pairs_and_z_scoring(couplings):
    scored = couplings.scored
    assert not scored.diagonal().any()
    gaps = np.abs(couplings.msa_pos[:, None] - couplings.msa_pos[None, :])
    assert (scored == ((gaps >= 2) & (gaps > 0))).all()
    z = couplings.z.transpose(0, 2, 1, 3)  # (x, y, a, b)
    assert np.isnan(z[~scored]).all()
    values = z[scored]
    assert not np.isnan(values).any()
    assert values.mean() == pytest.approx(0, abs=1e-5)
    assert values.std() == pytest.approx(1, abs=1e-4)


def decode(payload):
    assert payload["format"] == "evoguide-couplings/1"
    return zlib.decompress(base64.b64decode(payload["data"]))


def test_pack_full_round_trips(couplings):
    payload = couplings.pack_full()
    assert payload["encoding"] == "full"
    data = np.frombuffer(decode(payload), dtype="<i4")
    n = len(couplings)
    expected = np.concatenate(
        [couplings.milli(x)[:, x + 1 :, :].transpose(1, 0, 2).ravel() for x in range(n)]
    )
    assert np.array_equal(data, expected)
    assert data.size == n * (n - 1) // 2 * A * A
    # An unscored pair (adjacent MSA columns 1 and 2) is UNSCORED throughout.
    assert (couplings.milli(0)[:, 1, :] == UNSCORED).all()


@pytest.mark.parametrize("k", [1, 7, 1000])
def test_pack_topk_keeps_strongest_partners(couplings, k):
    payload = couplings.pack_topk(k)
    assert payload["encoding"] == "topk" and payload["k"] == k
    n = len(couplings)
    raw = decode(payload)
    index = np.frombuffer(raw[: n * A * k * 4], dtype="<u4").reshape(n, A, k)
    values = np.frombuffer(raw[n * A * k * 4 :], dtype="<i4").reshape(n, A, k)
    for x in range(n):
        m = couplings.milli(x).reshape(A, n * A)
        for a in range(A):
            row = m[a]
            kept = index[x, a][index[x, a] != NO_PARTNER]
            n_scored = int((row != UNSCORED).sum())
            assert len(kept) == min(k, n_scored)
            assert np.array_equal(values[x, a, : len(kept)], row[kept])
            strengths = np.abs(row[kept].astype(np.int64))
            assert (np.diff(strengths) <= 0).all()  # strongest first
            if len(kept) < n_scored:
                rest = np.setdiff1d(np.flatnonzero(row != UNSCORED), kept)
                assert np.abs(row[rest].astype(np.int64)).max() <= strengths.min()


def test_pack_topk_rejects_k_below_one(couplings):
    with pytest.raises(ValueError):
        couplings.pack_topk(0)


def test_json_writer_matches_json_dumps(couplings, tmp_path):
    path = tmp_path / "couplings.json"
    couplings.write_json(path)
    assert path.read_text() == json.dumps(couplings.to_json_dict(), separators=(",", ":"))


def test_npz_holds_the_full_tensor(couplings, tmp_path):
    path = tmp_path / "couplings.npz"
    couplings.save_npz(path)
    with np.load(path) as npz:
        assert np.array_equal(npz["scores"], couplings.z, equal_nan=True)
        assert npz["msa_pos"].tolist() == couplings.msa_pos.tolist()
        assert "".join(npz["ref_aa"]) == couplings.ref_aa
        assert str(npz["alphabet"]) == ALPHABET
        assert int(npz["min_sep"]) == 2


def test_npz_keeps_reference_gap_columns(couplings, tmp_path):
    """The export covers every modelled column, not only the reference residues."""
    path = tmp_path / "couplings.npz"
    couplings.save_npz(path)
    with np.load(path) as npz:
        assert npz["scores"].shape == (6, A, 6, A)
        assert npz["msa_pos"].tolist() == [1, 2, 4, 5, 7, 8]
        assert npz["ref_pos"].tolist() == [1, 2, 0, 4, 6, 7]  # 0 = reference gap
        assert "".join(npz["ref_aa"]) == "MK-VGT"
