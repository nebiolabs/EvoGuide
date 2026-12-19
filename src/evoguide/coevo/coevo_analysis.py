"""
GREMLIN Analysis Module
Extracted from GREM_MME.ipynb for standalone pipeline usage.

Performs MRF (Markov Random Field) analysis on MSA to generate contact predictions.

``run_gremlin_analysis(fasta_path, ...)`` runs the complete GREMLIN analysis and
returns a ``pd.DataFrame`` of contact predictions with columns msa_i, msa_j,
zscore, ref_i, ref_j.
"""

#   ----------------------------------------------------------------------------
#   "THE BEER-WARE LICENSE" (Revision 42):
#   <so@fas.harvard.edu> wrote this file.  As long as you retain this notice you
#   can do whatever you want with this stuff. If we meet some day, and you think
#   this stuff is worth it, you can buy me a beer in return.  Sergey Ovchinnikov
#   ----------------------------------------------------------------------------

import os
import sys

import numpy as np
import pandas as pd
from scipy import stats
from scipy.spatial.distance import squareform

from ..fasta import read_fasta
from .couplings import compute_couplings

# Suppress TensorFlow INFO and WARNING logs for cleaner error output. This must
# be set before TensorFlow is imported; an existing setting is kept.
os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "2")
import tensorflow.compat.v1 as tf  # noqa: E402

tf.disable_eager_execution()
tf.get_logger().setLevel("ERROR")

# Amino acid alphabet (gap character "-" must be last)
ALPHABET = "ARNDCQEGHILKMFPSTWYV-"
STATES = len(ALPHABET)


_a2n = dict((a, n) for n, a in enumerate(ALPHABET))


def _aa2int(x):
    return _a2n.get(x, _a2n['-'])


def parse_fasta(filename):
    """Parse FASTA file into headers and sequences (see ``evoguide.fasta``)."""
    headers, sequences = read_fasta(filename)
    return np.array(headers), np.array(sequences)


def str2int(x):
    """Convert list of strings into list of integers."""
    if x.dtype.type is np.str_:
        if x.ndim == 0:
            return np.array([_aa2int(aa) for aa in x])
        else:
            return np.array([[_aa2int(aa) for aa in seq] for seq in x])
    else:
        return x


def filt_gaps(msa, gap_cutoff=0.5):
    """Filter alignment to remove gappy positions."""
    frac_gaps = np.mean((msa == STATES - 1).astype(np.float64), 0)
    non_gaps = np.where(frac_gaps < gap_cutoff)[0]
    return msa[:, non_gaps], non_gaps


def get_eff(msa, eff_cutoff=0.8):
    """Compute effective weight for each sequence."""
    x = np.asarray(msa)
    N, L = x.shape
    B = max(1, min(N, (1 << 27) // max(1, N * L)))
    w = np.empty(N, dtype=np.float64)

    for r0 in range(0, N, B):
        r1 = min(N, r0 + B)
        row = x[r0:r1]                                  # (B, L)
        eq = (row[:, None, :] == x[None, :, :])         # (B, N, L) broadcasted
        sim = np.count_nonzero(eq, axis=-1) / float(L)  # (B, N) Hamming similarity
        cnt = (sim >= eff_cutoff).sum(axis=1)           # similar sequences per row
        w[r0:r1] = 1.0 / cnt

    return w


def mk_msa(seqs, gap_cutoff=0.5, eff_cutoff=0.8):
    """Convert list of sequences to MSA dictionary."""
    msa_ori = str2int(seqs)
    msa, v_idx = filt_gaps(msa_ori, gap_cutoff)
    msa_weights = get_eff(msa, eff_cutoff)

    return {
        "msa_ori": msa_ori,
        "msa": msa,
        "weights": msa_weights,
        "neff": np.sum(msa_weights),
        "v_idx": v_idx,
        "nrow": msa.shape[0],
        "ncol": msa.shape[1],
        "ncol_ori": msa_ori.shape[1]
    }


# Neff/L below this: too few effective sequences for meaningful couplings
# (Kamisetty et al. 2013; Ovchinnikov et al. 2014). At or above NEFF_PER_L_RELIABLE
# the couplings are reliable. Same values as the browser engine (coevo.rs).
NEFF_PER_L_USABLE = 1.0
NEFF_PER_L_RELIABLE = 5.0


def alignment_depth(msa, ref_seq, ref_name, eff_cutoff, gap_cutoff, filter_on_ref):
    """Neff/L, the depth of the alignment, as written to ``data/alignment_depth.json``.

    L is the length of the reference sequence (its non-gap characters), not the
    number of modeled columns: it does not move with the gap filter, and it is the
    protein length the published thresholds are quoted against.
    """
    neff = float(msa["neff"])
    reference_length = sum(1 for c in ref_seq if c != "-")
    neff_per_l = neff / reference_length if reference_length else 0.0
    if neff_per_l < NEFF_PER_L_USABLE:
        level = "low"
    elif neff_per_l < NEFF_PER_L_RELIABLE:
        level = "moderate"
    else:
        level = "good"
    return {
        "neff": round(neff, 2),
        "reference_length": reference_length,
        "neff_per_l": round(neff_per_l, 6),
        "level": level,
        "usable_min": NEFF_PER_L_USABLE,
        "reliable_min": NEFF_PER_L_RELIABLE,
        "reference": str(ref_name),
        "n_sequences": int(msa["nrow"]),
        "modeled_columns": int(msa["ncol"]),
        "eff_cutoff": float(eff_cutoff),
        "gap_cutoff": float(gap_cutoff),
        "filter_on_ref": bool(filter_on_ref),
    }


def format_ratio(x):
    """Neff/L for display: two decimals, but never a bare '0.00' for a small ratio."""
    if x >= 1 or x == 0:
        return f"{x:,.2f}"
    return f"{x:#.2g}"


def depth_messages(depth):
    """(summary line, warning or None) describing ``alignment_depth()``."""
    ratio = format_ratio(depth["neff_per_l"])
    summary = (
        f"Alignment depth: Neff = {depth['neff']:,.1f}, L = {depth['reference_length']:,} "
        f"reference residues, Neff/L = {ratio} "
        f"({depth['modeled_columns']:,} columns modeled)"
    )
    if depth["level"] == "low":
        warning = (
            f"Neff/L = {ratio} is below {depth['usable_min']:g}: the alignment "
            "has too few effective sequences for reliable coevolution, and most predicted pairs "
            "are likely noise. Add more diverse sequences."
        )
    elif depth["level"] == "moderate":
        warning = (
            f"Neff/L = {ratio} is below {depth['reliable_min']:g}: top-ranked "
            "pairs are informative, but weaker pairs and individual couplings are less reliable."
        )
    else:
        warning = None
    return summary, warning


def opt_adam(loss, name, var_list=None, lr=1.0, b1=0.9, b2=0.999, b_fix=False):
    """Modified Adam optimizer for MRF parameter optimization."""
    if var_list is None:
        var_list = tf.trainable_variables()
    gradients = tf.gradients(loss, var_list)
    if b_fix:
        t = tf.Variable(0.0, "t")
    opt = []
    for n, (x, g) in enumerate(zip(var_list, gradients)):
        if g is not None:
            ini = dict(initializer=tf.zeros_initializer, trainable=False)
            mt = tf.get_variable(name + "_mt_" + str(n), shape=list(x.shape), **ini)
            vt = tf.get_variable(name + "_vt_" + str(n), shape=[], **ini)

            mt_tmp = b1 * mt + (1 - b1) * g
            vt_tmp = b2 * vt + (1 - b2) * tf.reduce_sum(tf.square(g))
            lr_tmp = lr / (tf.sqrt(vt_tmp) + 1e-8)

            if b_fix:
                lr_tmp = lr_tmp * tf.sqrt(1 - tf.pow(b2, t)) / (1 - tf.pow(b1, t))

            opt.append(x.assign_add(-lr_tmp * mt_tmp))
            opt.append(vt.assign(vt_tmp))
            opt.append(mt.assign(mt_tmp))

    if b_fix:
        opt.append(t.assign_add(1.0))
    return tf.group(opt)


def GREMLIN(msa,
            opt_iter=100,
            opt_rate=1.0,
            batch_size=None,
            lam_v=0.01,
            lam_w=0.01,
            scale_lam_w=True,
            v=None,
            w=None,
            ignore_gap=True):
    """Fit MRF (Markov Random Field) parameters given MSA."""

    # Reset TensorFlow graph
    tf.reset_default_graph()

    # Length of sequence
    ncol = msa["ncol"]

    # Input placeholders
    MSA = tf.placeholder(tf.int32, shape=(None, ncol), name="msa")
    MSA_weights = tf.placeholder(tf.float32, shape=(None,), name="msa_weights")

    # One-hot encode MSA
    OH_MSA = tf.one_hot(MSA, STATES)
    if ignore_gap:
        ncat = STATES - 1
        NO_GAP = 1.0 - OH_MSA[..., -1]
        OH_MSA = OH_MSA[..., :ncat]
    else:
        ncat = STATES

    # V: 1-body term of MRF
    V = tf.get_variable(name="V",
                        shape=[ncol, ncat],
                        initializer=tf.zeros_initializer)

    # W: 2-body term of MRF
    W_tmp = tf.get_variable(name="W",
                            shape=[ncol, ncat, ncol, ncat],
                            initializer=tf.zeros_initializer)

    # Symmetrize W
    W = W_tmp + tf.transpose(W_tmp, [2, 3, 0, 1])

    # Set diagonal to zero
    W = W * (1 - np.eye(ncol))[:, None, :, None]

    # Pseudo-Log-Likelihood
    VW = V + tf.tensordot(OH_MSA, W, 2)
    H = tf.reduce_sum(OH_MSA * VW, -1)
    Z = tf.reduce_logsumexp(VW, -1)

    PLL = H - Z
    if ignore_gap:
        PLL = PLL * NO_GAP

    PLL = tf.reduce_sum(PLL, -1)
    PLL = tf.reduce_sum(MSA_weights * PLL) / tf.reduce_sum(MSA_weights)

    # Regularization
    def L2(x):
        return tf.reduce_sum(tf.square(x))

    L2_V = lam_v * L2(V)
    L2_W = lam_w * L2(W) * 0.5

    if scale_lam_w:
        L2_W = L2_W * (ncol - 1) * (STATES - 1)

    # Loss function
    loss = -PLL + (L2_V + L2_W) / msa["neff"]

    # Optimizer
    opt = opt_adam(loss, "adam", lr=opt_rate)

    # Input generator
    all_idx = np.arange(msa["nrow"])

    def feed(feed_all=False):
        if batch_size is None or feed_all:
            return {MSA: msa["msa"], MSA_weights: msa["weights"]}
        else:
            batch_idx = np.random.choice(all_idx, size=batch_size)
            return {MSA: msa["msa"][batch_idx], MSA_weights: msa["weights"][batch_idx]}

    config = tf.ConfigProto()
    config.gpu_options.allow_growth = True
    config.gpu_options.per_process_gpu_memory_fraction = 0.7

    # Optimize
    with tf.Session(config=config) as sess:
        # Initialize variables
        sess.run(tf.global_variables_initializer())

        # Initialize V
        if v is None:
            oh_msa = np.eye(STATES)[msa["msa"]]
            if ignore_gap:
                oh_msa = oh_msa[..., :-1]

            pseudo_count = 0.01 * np.log(msa["neff"])
            f_v = np.einsum("nla,n->la", oh_msa, msa["weights"])
            V_ini = np.log(f_v + pseudo_count)
            if lam_v > 0:
                V_ini = V_ini - np.mean(V_ini, axis=-1, keepdims=True)
            sess.run(V.assign(V_ini))
        else:
            sess.run(V.assign(v))

        # Initialize W
        if w is not None:
            sess.run(W_tmp.assign(w * 0.5))

        # Compute loss across all data
        def get_loss():
            return np.round(sess.run(loss, feed(True)) * msa["neff"], 2)


        print(f"Starting loss: {get_loss()}")
        for i in range(opt_iter):
            sess.run(opt, feed())
            # Print every 20 iterations or at the end
            if (i + 1) % 20 == 0 or (i + 1) == opt_iter:
                print(f"Iteration {i+1}: loss = {get_loss()}")

        # Save V and W parameters
        V_ = sess.run(V)
        W_ = sess.run(W)

    # Return MRF
    no_gap_states = STATES - 1
    mrf = {
        "v": V_[:, :no_gap_states],
        "w": W_[:, :no_gap_states, :, :no_gap_states],
        "v_idx": msa["v_idx"],
        "len": msa["ncol_ori"]
    }

    return mrf


def normalize(x):
    """Normalize values using Box-Cox transformation and z-score."""
    x = stats.boxcox(x - np.amin(x) + 1.0)[0]
    x_mean = np.mean(x)
    x_std = np.std(x)
    return (x - x_mean) / x_std


def get_mtx(mrf):
    """Convert MRF to contact matrix."""
    # Raw (L2 norm of each 20x20 matrix)
    raw_sq = np.sqrt(np.sum(np.square(mrf["w"]), (1, 3)))
    raw = squareform(raw_sq, checks=False)

    # APC (average product correction)
    ap_sq = np.sum(raw_sq, 0, keepdims=True) * np.sum(raw_sq, 1, keepdims=True) / np.sum(raw_sq)
    apc = squareform(raw_sq - ap_sq, checks=False)

    i, j = np.triu_indices_from(raw_sq, k=1)
    mtx = {
        "msa_i": mrf["v_idx"][i],
        "msa_j": mrf["v_idx"][j],
        "raw": raw,
        "apc": apc,
        "zscore": normalize(apc),
        "len": mrf["len"]
    }
    return mtx

def extract_gremlin_couplings(mrf, ref_seq, min_sep=1):
    """The legacy ``gremlin_couplings.json`` object: per-AA-pair coupling z-scores.

    ``positions`` (list of {msaPos, refPos, refAA}), ``alphabet``, ``scores``
    ([L_ref][20][L_ref][20] z-scores rounded to 3 decimals; ``None`` for a pair
    that was not scored) and ``min_sep``. See ``couplings.compute_couplings`` for
    the arrays this is built from, and the compact forms the reports use.
    """
    return compute_couplings(mrf, ref_seq, min_sep=min_sep).to_json_dict()



def run_gremlin_analysis(
    fasta_path,
    gap_cutoff=0.5,
    eff_cutoff=0.9,
    lam_v=0.01,
    lam_w=0.01,
    opt_iter=100,
    opt_rate=1.0,
    ignore_gap=True,
    min_sep=0,
    ref_name=None,
    filter_on_ref=True
):
    """
    Run complete GREMLIN analysis pipeline.
    
    Parameters
    ----------
    fasta_path : str
        Path to input FASTA file
    gap_cutoff : float
        Fraction threshold for gap filtering (default 0.5)
    eff_cutoff : float
        Sequence identity threshold for weighting (default 0.98)
    lam_v : float
        L2 regularization for V (1-body terms)
    lam_w : float
        L2 regularization for W (2-body terms)
    opt_iter : int
        Number of optimization iterations
    opt_rate : float
        Learning rate for optimizer
    ignore_gap : bool
        Whether to ignore gap positions in analysis
    min_sep : int
        Minimum sequence separation for contact prediction
    ref_name : str, optional
        Header of reference sequence. If None, uses first sequence (index 0)
    filter_on_ref : bool, optional
        If True, filter MSA to only columns where reference sequence has no gap (default True)
    
    Returns
    -------
    pd.DataFrame
        Contact predictions with columns: msa_i, msa_j, zscore, ref_i, ref_j
    """

    # Parse FASTA
    headers, seqs = parse_fasta(fasta_path)

    # Determine reference sequence
    if ref_name is None:
        ref_idx = 0
        ref_name = headers[0]
        print(f"Using first sequence as reference: {ref_name}")
    else:
        try:
            ref_idx = list(headers).index(ref_name)
            print(f"Using specified reference: {ref_name}")
        except ValueError:
            raise ValueError(f"Reference sequence '{ref_name}' not found in alignment.") from None

    ref_seq = seqs[ref_idx]

    # Build MSA
    msa = mk_msa(seqs, gap_cutoff=gap_cutoff, eff_cutoff=eff_cutoff)

    # Filter on reference if requested
    if filter_on_ref:
        original_ncol = msa['ncol']
        # Keep columns the reference can model: not a gap, and not a non-standard
        # character (X/B/Z...), which encodes as a gap anyway. Reference numbering
        # below still counts those as residues, so residue numbers keep following
        # the reference protein (docs/cli-quirks.md C2).
        ref_no_gap_positions = [i for i in msa['v_idx'] if _aa2int(ref_seq[i]) != _a2n['-']]
        # Create mask for v_idx
        mask = np.isin(msa['v_idx'], ref_no_gap_positions)
        # Filter MSA
        msa['msa'] = msa['msa'][:, mask]
        msa['v_idx'] = msa['v_idx'][mask]
        msa['ncol'] = msa['msa'].shape[1]
        print(f"Filtered MSA from {original_ncol} to {msa['ncol']} columns based on reference gaps")

    depth = alignment_depth(msa, ref_seq, ref_name, eff_cutoff, gap_cutoff, filter_on_ref)
    summary, warning = depth_messages(depth)
    print(summary)
    if warning:
        print(f"Warning: {warning}", file=sys.stderr, flush=True)

    # Check if filtered MSA is too large for GREMLIN
    _MAX_COLUMNS = 1800
    ncol = msa['ncol']
    if ncol > _MAX_COLUMNS:

        print(f"""
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! ERROR: ALIGNMENT TOO LARGE TO PROCESS !!!
!!!
!!!  Columns after gap filtering : {ncol}
!!!  Maximum allowed             : {_MAX_COLUMNS}
!!!
!!!  This job has been aborted to prevent an OOM failure.
!!!
!!!  Strongly consider:
!!!    - Enabling 'Filter on Reference' (--filter-on-ref) to trim
!!!      alignment columns to reference residue positions only
!!!    - Reducing input MSA size
!!!    - Strengthening gap filtering parameters
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
""", flush=True)
        raise ValueError(
            f"Filtered MSA has {ncol} columns, which exceeds the maximum of {_MAX_COLUMNS}. "
            f"Use --filter-on-ref to reduce alignment size."
        )


    mrf = GREMLIN(
        msa,
        lam_w=lam_w,
        lam_v=lam_v,
        opt_iter=opt_iter,
        opt_rate=opt_rate,
        ignore_gap=ignore_gap
    )

    # Carried on the MRF so the pipeline can write data/alignment_depth.json and
    # put the banner on the dashboard; the scoring code ignores the extra key.
    mrf["depth"] = depth

    # Generate contact matrix
    mtx = get_mtx(mrf)

    # Build dataframe
    cols = ["msa_i", "msa_j", "zscore"]
    pd_mtx = pd.DataFrame(mtx, columns=cols)

    # Round zscore
    pd_mtx["zscore"] = pd_mtx["zscore"].round(6)

    # Filter by sequence separation and sort
    # One min_sep rule everywhere: keep pairs at least min_sep columns apart.
    # Stable sort: tied z-scores keep column-pair order (as in the browser engine).
    top = pd_mtx.loc[(pd_mtx['msa_j'] - pd_mtx['msa_i']) >= min_sep].sort_values(
        "zscore", ascending=False, kind="stable"
    )

    # Convert to 1-based indexing for MSA positions
    top["msa_i"] = top["msa_i"] + 1
    top["msa_j"] = top["msa_j"] + 1

    # Map MSA positions to reference sequence positions
    msa_to_ref = {}
    ref_pos = 0  # 1-based ungapped position in reference

    for msa_col in range(len(ref_seq)):
        if ref_seq[msa_col] != '-':
            ref_pos += 1
            msa_to_ref[msa_col + 1] = f"{ref_seq[msa_col]}{ref_pos}"  # 1-based MSA position
        else:
            msa_to_ref[msa_col + 1] = "-"  # Gap in reference

    # Add reference position columns
    top["ref_i"] = top["msa_i"].map(lambda x: msa_to_ref.get(x, "-"))
    top["ref_j"] = top["msa_j"].map(lambda x: msa_to_ref.get(x, "-"))


    return top, mrf
