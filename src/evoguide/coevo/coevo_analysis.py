"""
GREMLIN Analysis Module
Extracted from GREM_MME.ipynb for standalone pipeline usage.

Performs MRF (Markov Random Field) analysis on MSA to generate contact predictions.
"""

#   ----------------------------------------------------------------------------
#   "THE BEER-WARE LICENSE" (Revision 42):
#   <so@fas.harvard.edu> wrote this file.  As long as you retain this notice you
#   can do whatever you want with this stuff. If we meet some day, and you think
#   this stuff is worth it, you can buy me a beer in return.  Sergey Ovchinnikov
#   ----------------------------------------------------------------------------
 
"""
Run complete GREMLIN analysis pipeline.

Input
-------
fasta_path : str
    Path to input FASTA file

Returns
-------
pd.DataFrame
    Contact predictions with columns: msa_i, msa_j, zscore, ref_i, ref_j
"""

import os
# Suppress TensorFlow INFO and WARNING logs for cleaner error outputs
os.environ['TF_CPP_MIN_LOG_LEVEL'] = '2'

import numpy as np
import tensorflow.compat.v1 as tf
tf.disable_eager_execution()
tf.get_logger().setLevel('ERROR')
from scipy import stats
from scipy.spatial.distance import squareform
import pandas as pd

from ..fasta import read_fasta

# Amino acid alphabet (gap character "-" must be last)
ALPHABET = "ARNDCQEGHILKMFPSTWYV-"
STATES = len(ALPHABET)


_a2n = dict((a, n) for n, a in enumerate(ALPHABET))
_aa2int = lambda x: _a2n.get(x, _a2n['-'])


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
    L2 = lambda x: tf.reduce_sum(tf.square(x))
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
        get_loss = lambda: np.round(sess.run(loss, feed(True)) * msa["neff"], 2)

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
    """Extract the full per-AA-pair coupling z-scores from the MRF.


    Parameters
    ----------
    mrf : dict
        MRF dictionary from ``GREMLIN()``.
    ref_seq : str
        Full-length reference sequence (may contain gaps).
    min_sep : int
        Minimum sequence separation; pairs closer than this are not scored.

    Returns
    -------
    dict
        ``positions``  list of {msaPos, refPos, refAA} for each column kept.
        ``alphabet``   amino acid alphabet string ("ARNDCQEGHILKMFPSTWYV").
        ``scores``     list [L_ref][20][L_ref][20] of rounded z-scores; ``None``
                       for a pair that was not scored (a self-pair, or closer
                       than ``min_sep``).
        ``min_sep``    the min_sep value used (for client-side filtering).
    """
    AA_ALPHA = "ARNDCQEGHILKMFPSTWYV"
    ncat = len(AA_ALPHA)  # 20

    w = mrf["w"]          # (ncol, ncat, ncol, ncat)
    v_idx = mrf["v_idx"]
    ncol = w.shape[0]

    # identify reference columns in the filtered MSA
    ref_mapping = {}          
    ref_pos = 0
    for msa_col in range(len(ref_seq)):
        if ref_seq[msa_col] != "-":
            ref_pos += 1
            ref_mapping[msa_col] = {"aa": ref_seq[msa_col], "pos": ref_pos}

    # Indices that map to reference positions
    ref_indices = []
    positions_meta = []
    for k in range(ncol):
        mc = int(v_idx[k])
        info = ref_mapping.get(mc)
        if info is not None:
            ref_indices.append(k)
            positions_meta.append({
                "msaPos": mc + 1,
                "refPos": info["pos"],
                "refAA": info["aa"],
            })

    ref_indices = np.array(ref_indices)
    L = len(ref_indices)

    # extract ref-only W sub-tensor (L, 20, L, 20)
    w_ref = w[np.ix_(ref_indices, np.arange(ncat), ref_indices, np.arange(ncat))].copy()

    # Which position pairs are scored at all: not a self-pair, and at least
    # min_sep apart. Unscored pairs carry no coupling, so leaving their zeros in
    # the statistics would shift every z-score (docs/cli-quirks.md C6).
    msa_pos = np.array([int(v_idx[ri]) for ri in ref_indices])
    valid = np.abs(msa_pos[:, None] - msa_pos[None, :]) >= min_sep
    np.fill_diagonal(valid, False)

    # Sums per (i, j) block, without materialising another L×20×L×20 array.
    block_sum = np.einsum("iajb->ij", w_ref)
    block_sq = np.einsum("iajb,iajb->ij", w_ref, w_ref)
    count = int(valid.sum()) * ncat * ncat
    if count > 0:
        mean_w = float(block_sum[valid].sum()) / count
        std_w = float(np.sqrt(max(0.0, float(block_sq[valid].sum()) / count - mean_w ** 2)))
    else:
        mean_w, std_w = 0.0, 0.0

    if std_w > 0:
        w_ref -= mean_w
        w_ref /= std_w
    else:
        w_ref[:] = 0.0
    np.round(w_ref, 3, out=w_ref)

    # Unscored pairs are written as null rather than a number that looks real.
    null_row = [None] * ncat
    scores_list = [
        [
            [w_ref[x, a, y].tolist() if valid[x, y] else null_row for y in range(L)]
            for a in range(ncat)
        ]
        for x in range(L)
    ]

    return {
        "positions": positions_meta,
        "alphabet": AA_ALPHA,
        "scores": scores_list,
        "min_sep": min_sep,
    }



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
