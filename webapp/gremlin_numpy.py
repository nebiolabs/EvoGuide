"""Small-alignment GREMLIN pseudolikelihood fitting with NumPy."""

import math

import numpy as np


ALPHABET = "ARNDCQEGHILKMFPSTWYV-"
AA_ALPHABET = ALPHABET[:-1]
AA_TO_INT = {aa: index for index, aa in enumerate(ALPHABET)}
GAP = len(AA_ALPHABET)
MAX_SEQUENCES = 1000
MAX_INPUT_COLUMNS = 5000
MAX_MODEL_COLUMNS = 96
MAX_ESTIMATED_PRODUCTS = 750_000_000


def parse_fasta(text):
    headers = []
    sequences = []
    current = []

    for line_number, raw_line in enumerate(text.splitlines(), start=1):
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current:
                sequences.append("".join(current))
                current = []
            header = line[1:].strip()
            if not header:
                raise ValueError(f"FASTA header on line {line_number} is empty.")
            if header in headers:
                raise ValueError(f"FASTA header is duplicated: {header}")
            headers.append(header)
        else:
            if not headers:
                raise ValueError(f"Sequence data appears before a FASTA header on line {line_number}.")
            current.append("".join(line.split()).upper())

    if current:
        sequences.append("".join(current))
    if not headers or not sequences:
        raise ValueError("The FASTA file does not contain any sequences.")
    if len(headers) != len(sequences):
        raise ValueError("The FASTA file contains a header without a sequence.")
    if len(headers) > MAX_SEQUENCES:
        raise ValueError(
            f"This browser app supports at most {MAX_SEQUENCES} sequences; "
            f"the alignment contains {len(headers)}."
        )

    lengths = {len(sequence) for sequence in sequences}
    if len(lengths) != 1 or not lengths or not next(iter(lengths)):
        raise ValueError("All aligned FASTA sequences must have the same non-zero length.")
    n_columns = len(sequences[0])
    if n_columns > MAX_INPUT_COLUMNS:
        raise ValueError(
            f"The alignment has {n_columns} columns. This browser app supports "
            f"up to {MAX_INPUT_COLUMNS} input columns."
        )

    msa = np.fromiter(
        (AA_TO_INT.get(aa, GAP) for sequence in sequences for aa in sequence),
        dtype=np.int8,
        count=len(sequences) * n_columns,
    ).reshape(len(sequences), n_columns)
    return headers, sequences, msa


def _effective_sequence_weights(msa, cutoff, progress_callback):
    n_sequences, n_columns = msa.shape
    max_comparison_bytes = 16 * 1024 * 1024
    rows_per_batch = max(
        1,
        min(16, max_comparison_bytes // max(1, n_sequences * n_columns)),
    )
    weights = np.empty(n_sequences, dtype=np.float32)

    for start in range(0, n_sequences, rows_per_batch):
        stop = min(start + rows_per_batch, n_sequences)
        matches = msa[start:stop, None, :] == msa[None, :, :]
        similarities = np.count_nonzero(matches, axis=2) / float(n_columns)
        counts = np.sum(similarities >= cutoff, axis=1)
        weights[start:stop] = 1.0 / counts
        progress_callback(
            "Sequence weights",
            0.08 + 0.12 * stop / n_sequences,
        )

    return weights


def _validate_workload(n_sequences, n_columns, iterations):
    estimated_products = (
        n_sequences
        * n_columns
        * n_columns
        * len(AA_ALPHABET)
        * len(AA_ALPHABET)
        * iterations
    )
    if estimated_products > MAX_ESTIMATED_PRODUCTS:
        raise ValueError(
            "This alignment and iteration count exceed the browser compute "
            "budget. Reduce the iteration count, sequence count, or modeled "
            "alignment width and try again."
        )


def _loss_and_gradient(msa_one_hot, target_states, weights, v, w_tmp, lam_v, lam_w):
    n_sequences, n_columns, n_states = msa_one_hot.shape
    neff = float(np.sum(weights, dtype=np.float64))
    mask = (1.0 - np.eye(n_columns, dtype=np.float32))[:, None, :, None]
    w = (w_tmp + w_tmp.transpose(2, 3, 0, 1)) * mask
    grad_v = np.zeros_like(v)
    grad_w_full = np.zeros_like(w)
    loss = 0.0
    normalized_weights = weights / neff
    target_is_residue = target_states < n_states

    for target in range(n_columns):
        logits = v[target] + np.einsum(
            "nia,iab->nb",
            msa_one_hot,
            w[:, :, target, :],
            optimize=True,
        )
        logits -= np.max(logits, axis=1, keepdims=True)
        exp_logits = np.exp(logits)
        probabilities = exp_logits / np.sum(exp_logits, axis=1, keepdims=True)
        target_mask = target_is_residue[:, target]
        sample_weights = normalized_weights * target_mask
        residual = probabilities
        valid_rows = np.flatnonzero(target_mask)
        residual[valid_rows, target_states[valid_rows, target]] -= 1.0
        residual *= sample_weights[:, None]

        log_normalizer = np.log(np.sum(exp_logits, axis=1))
        target_logits = logits[
            valid_rows,
            target_states[valid_rows, target],
        ]
        loss += float(
            np.sum(
                normalized_weights[valid_rows]
                * (log_normalizer[valid_rows] - target_logits),
                dtype=np.float64,
            )
        )
        grad_v[target] = np.sum(residual, axis=0)
        grad_w_full[:, :, target, :] = np.einsum(
            "nia,nb->iab",
            msa_one_hot,
            residual,
            optimize=True,
        )

    v_scale = 2.0 * lam_v / neff
    grad_v += v_scale * v
    loss += lam_v * float(np.sum(v * v, dtype=np.float64)) / neff

    w_scale = (n_columns - 1) * n_states
    grad_w = (grad_w_full + grad_w_full.transpose(2, 3, 0, 1)) * mask
    grad_w += (2.0 * lam_w * w_scale / neff) * w
    loss += (
        0.5
        * lam_w
        * w_scale
        * float(np.sum(w * w, dtype=np.float64))
        / neff
    )
    return loss, grad_v, grad_w


def _fit_gremlin(msa_one_hot, target_states, weights, config, progress_callback):
    n_sequences, n_columns, n_states = msa_one_hot.shape
    neff = float(np.sum(weights, dtype=np.float64))
    pseudo_count = max(0.01 * math.log(neff), 1e-8)
    frequencies = np.einsum(
        "nla,n->la",
        msa_one_hot,
        weights,
        optimize=True,
    )
    v = np.log(frequencies + pseudo_count).astype(np.float32, copy=False)
    if config["lam_v"] > 0:
        v -= np.mean(v, axis=-1, keepdims=True)

    w_tmp = np.zeros(
        (n_columns, n_states, n_columns, n_states),
        dtype=np.float32,
    )
    m_v = np.zeros_like(v)
    m_w = np.zeros_like(w_tmp)
    v_second_moment = np.float32(0.0)
    w_second_moment = np.float32(0.0)
    iterations = config["iterations"]

    for iteration in range(iterations):
        _, grad_v, grad_w = _loss_and_gradient(
            msa_one_hot,
            target_states,
            weights,
            v,
            w_tmp,
            config["lam_v"],
            config["lam_w"],
        )
        m_v *= 0.9
        m_v += 0.1 * grad_v
        m_w *= 0.9
        m_w += 0.1 * grad_w
        v_second_moment = (
            0.999 * v_second_moment
            + 0.001 * np.sum(grad_v * grad_v, dtype=np.float32)
        )
        w_second_moment = (
            0.999 * w_second_moment
            + 0.001 * np.sum(grad_w * grad_w, dtype=np.float32)
        )
        v -= config["learning_rate"] * m_v / (np.sqrt(v_second_moment) + 1e-8)
        w_tmp -= (
            config["learning_rate"]
            * m_w
            / (np.sqrt(w_second_moment) + 1e-8)
        )

        if iteration == 0 or (iteration + 1) % 5 == 0 or iteration + 1 == iterations:
            progress_callback(
                f"GREMLIN iteration {iteration + 1}/{iterations}",
                0.2 + 0.68 * (iteration + 1) / iterations,
            )

    mask = (1.0 - np.eye(n_columns, dtype=np.float32))[:, None, :, None]
    return (w_tmp + w_tmp.transpose(2, 3, 0, 1)) * mask


def _boxcox_normalize(values):
    values = np.asarray(values, dtype=np.float64)
    if values.size == 0:
        return values
    shifted = values - np.min(values) + 1.0
    log_values = np.log(shifted)

    def log_likelihood(power):
        if abs(power) < 1e-8:
            transformed = log_values
        else:
            if power > 0 and power * float(np.max(log_values)) > 700:
                return -math.inf
            transformed = np.exp(power * log_values) / power
        variance = float(np.var(transformed))
        if not math.isfinite(variance) or variance <= 0:
            return -math.inf
        return (
            (power - 1.0) * float(np.sum(log_values))
            - 0.5 * values.size * math.log(variance)
        )

    center_value = log_likelihood(0.0)
    left_value = log_likelihood(-1.0)
    right_value = log_likelihood(1.0)
    if left_value <= center_value and right_value <= center_value:
        left, right = -1.0, 1.0
    else:
        direction = -1.0 if left_value > right_value else 1.0
        previous = 0.0
        current = direction
        current_value = log_likelihood(current)
        step = 1.0
        for _ in range(64):
            next_value = current + direction * step * 2.0
            next_likelihood = log_likelihood(next_value)
            if next_likelihood <= current_value:
                left = min(previous, next_value)
                right = max(previous, next_value)
                break
            previous, current = current, next_value
            current_value = next_likelihood
            step *= 2.0
        else:
            left = min(previous, current - direction * step)
            right = max(previous, current - direction * step)

    ratio = (math.sqrt(5.0) - 1.0) / 2.0
    x1 = right - ratio * (right - left)
    x2 = left + ratio * (right - left)
    f1 = log_likelihood(x1)
    f2 = log_likelihood(x2)
    for _ in range(100):
        if f1 > f2:
            right, x2, f2 = x2, x1, f1
            x1 = right - ratio * (right - left)
            f1 = log_likelihood(x1)
        else:
            left, x1, f1 = x1, x2, f2
            x2 = left + ratio * (right - left)
            f2 = log_likelihood(x2)

    power = 0.5 * (left + right)
    transformed = log_values if abs(power) < 1e-8 else np.expm1(power * log_values) / power
    standard_deviation = float(np.std(transformed))
    if standard_deviation == 0 or not math.isfinite(standard_deviation):
        return np.zeros_like(values)
    return (transformed - np.mean(transformed)) / standard_deviation


def analyze(fasta_text, config, progress_callback=lambda _message, _fraction: None):
    headers, sequences, original_msa = parse_fasta(fasta_text)
    reference_name = config["reference"]
    try:
        reference_index = headers.index(reference_name)
    except ValueError as error:
        raise ValueError(f"Reference sequence not found: {reference_name}") from error
    reference = sequences[reference_index]

    gaps = original_msa == GAP
    gap_fractions = np.mean(gaps, axis=0)
    keep_columns = gap_fractions < config["gap_cutoff"]
    if config["filter_on_reference"]:
        keep_columns &= original_msa[reference_index] != GAP
    msa_positions = np.flatnonzero(keep_columns)
    if len(msa_positions) < 3:
        raise ValueError("Fewer than three columns remain after gap/reference filtering.")
    if len(msa_positions) > MAX_MODEL_COLUMNS:
        raise ValueError(
            f"{len(msa_positions)} columns remain after filtering; this browser "
            f"app is limited to {MAX_MODEL_COLUMNS} modeled columns. Increase "
            "the gap cutoff or disable reference filtering only if appropriate."
        )
    _validate_workload(
        len(headers),
        len(msa_positions),
        config["iterations"],
    )

    msa = original_msa[:, msa_positions]
    weights = _effective_sequence_weights(
        msa,
        config["eff_cutoff"],
        progress_callback,
    )
    msa_one_hot = np.zeros(
        (msa.shape[0], msa.shape[1], len(AA_ALPHABET)),
        dtype=np.float32,
    )
    sequence_rows, column_indices = np.where(msa < GAP)
    msa_one_hot[sequence_rows, column_indices, msa[sequence_rows, column_indices]] = 1.0
    progress_callback("Fitting NumPy GREMLIN model", 0.2)
    couplings = _fit_gremlin(
        msa_one_hot,
        msa,
        weights,
        config,
        progress_callback,
    )

    coupling_norms = np.sqrt(np.sum(couplings * couplings, axis=(1, 3)))
    row_sums = np.sum(coupling_norms, axis=0)
    total = float(np.sum(coupling_norms))
    if total > 0:
        apc = coupling_norms - np.outer(row_sums, row_sums) / total
    else:
        apc = np.zeros_like(coupling_norms)
    upper_i, upper_j = np.triu_indices(len(msa_positions), k=1)
    scores = _boxcox_normalize(apc[upper_i, upper_j])

    reference_positions = {}
    reference_position = 0
    for msa_column, residue in enumerate(reference):
        if residue != "-":
            reference_position += 1
            reference_positions[msa_column + 1] = f"{residue}{reference_position}"

    eligible = (msa_positions[upper_j] - msa_positions[upper_i]) > config["min_sep"]
    rows = []
    for pair_index in np.flatnonzero(eligible):
        msa_i = int(msa_positions[upper_i[pair_index]]) + 1
        msa_j = int(msa_positions[upper_j[pair_index]]) + 1
        rows.append(
            {
                "msa_i": msa_i,
                "msa_j": msa_j,
                "ref_i": reference_positions.get(msa_i, "-"),
                "ref_j": reference_positions.get(msa_j, "-"),
                "zscore": round(float(scores[pair_index]), 6),
            }
        )
    rows.sort(key=lambda row: row["zscore"], reverse=True)

    progress_callback("Analysis complete", 1.0)
    return {
        "reference": reference_name,
        "n_sequences": len(headers),
        "n_columns": len(msa_positions),
        "n_eff": round(float(np.sum(weights, dtype=np.float64)), 3),
        "total_pairs": len(rows),
        "contacts": rows[:500],
        "max_model_columns": MAX_MODEL_COLUMNS,
    }
