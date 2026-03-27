"""Utility functions for generating common-pair CSV tables from an MSA FASTA.

This module is converted from the exploratory notebook ``CSV_Pair_Processer.ipynb``
so it can be reused programmatically inside automation scripts.
"""

from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd


# FASTA / MSA helpers


AMINO_ACID_TO_INDEX = {
    "A": 0, "C": 1, "D": 2, "E": 3, "F": 4,
    "G": 5, "H": 6, "I": 7, "K": 8, "L": 9,
    "M": 10, "N": 11, "P": 12, "Q": 13, "R": 14,
    "S": 15, "T": 16, "V": 17, "W": 18, "Y": 19,
    "-": 20,
}

INDEX_TO_AMINO_ACID = {idx: aa for aa, idx in AMINO_ACID_TO_INDEX.items()}
ALPHABET = list(AMINO_ACID_TO_INDEX.keys())


def parse_fasta(filename):
    """Parse a FASTA file into headers and sequences arrays."""
    headers = []
    sequences = []

    with open(filename, "r", encoding="utf-8") as handle:
        current_sequence = []
        for raw_line in handle:
            line = raw_line.rstrip()
            if not line:
                continue
            if line.startswith(">"):
                if current_sequence:
                    sequences.append("".join(current_sequence))
                current_sequence = []
                headers.append(line[1:])
            else:
                current_sequence.append(line)

        if current_sequence:
            sequences.append("".join(current_sequence))

    return np.array(headers), np.array(sequences)


def amino_acid_to_int(aa):
    return AMINO_ACID_TO_INDEX.get(aa.upper(), AMINO_ACID_TO_INDEX["-"])


def strings_to_int_matrix(strings):
    if strings.dtype.type is np.str_:
        if strings.ndim == 0:
            return np.array([amino_acid_to_int(aa) for aa in strings])
        return np.array([[amino_acid_to_int(aa) for aa in seq] for seq in strings])
    return strings


def filter_gappy_positions(msa, gap_cutoff=0.5):
    gap_index = AMINO_ACID_TO_INDEX["-"]
    gap_fraction = np.mean((msa == gap_index).astype(np.float64), axis=0)
    non_gaps = np.where(gap_fraction < gap_cutoff)[0]
    return msa[:, non_gaps], non_gaps


def build_msa(seqs, gap_cutoff=0.5, eff_cutoff=0.8):
    msa_original = strings_to_int_matrix(seqs)
    msa, kept_indices = filter_gappy_positions(msa_original, gap_cutoff=gap_cutoff)

    return {
        "msa_original": msa_original,
        "msa": msa,
        "kept_indices": kept_indices,
        "nrow": msa.shape[0],
        "ncol": msa.shape[1],
        "ncol_original": msa_original.shape[1],
    }


def msa_pos_to_ungapped_ref_pos(msa_pos, ref_seq):
    count = 0
    for aa in ref_seq[:msa_pos]:
        if aa != "-":
            count += 1
    return count


# Output data structures


class PairTablePaths:
    def __init__(self, base_name, nonref, position_filtered, fully_filtered):
        self.base_name = base_name
        self.nonref = nonref
        self.position_filtered = position_filtered
        self.fully_filtered = fully_filtered


def _ensure_output_directory(path):
    path.mkdir(parents=True, exist_ok=True)


def _write_pair_tables(df, output_dir, prefix):
    nonref_path = output_dir / f"{prefix}_pairs_all_nonref.csv"
    pf_path = output_dir / f"{prefix}_pairs_position_filtered.csv"
    ff_path = output_dir / f"{prefix}_pairs_fully_filtered.csv"

    nonref_cols = [
        "msa_i", "msa_j", "ref_i", "ref_j",
        "ref_pair_aa", "ref_pair_count", "ref_pair_freq",
        "ref_i_aa", "ref_i_count", "ref_i_freq",
        "ref_j_aa", "ref_j_count", "ref_j_freq",
        "nonref_pair_aa", "nonref_pair_count", "nonref_pair_freq",
        "nonref_i_aa", "nonref_i_count", "nonref_i_freq",
        "nonref_j_aa", "nonref_j_count", "nonref_j_freq",
    ]

    pf_cols = [
        "msa_i", "msa_j", "ref_i", "ref_j",
        "ref_pair_aa", "ref_pair_count", "ref_pair_freq",
        "ref_i_aa", "ref_i_count", "ref_i_freq",
        "ref_j_aa", "ref_j_count", "ref_j_freq",
        "nonref_pf_pair_aa", "nonref_pf_pair_count", "nonref_pf_pair_freq",
        "nonref_pf_i_aa", "nonref_pf_i_count", "nonref_pf_i_freq",
        "nonref_pf_j_aa", "nonref_pf_j_count", "nonref_pf_j_freq",
    ]

    ff_cols = [
        "msa_i", "msa_j", "ref_i", "ref_j",
        "ref_pair_aa", "ref_pair_count", "ref_pair_freq",
        "ref_i_aa", "ref_i_count", "ref_i_freq",
        "ref_j_aa", "ref_j_count", "ref_j_freq",
        "nonref_ff_pair_aa", "nonref_ff_pair_count", "nonref_ff_pair_freq",
        "nonref_ff_i_aa", "nonref_ff_i_count", "nonref_ff_i_freq",
        "nonref_ff_j_aa", "nonref_ff_j_count", "nonref_ff_j_freq",
    ]

    nonref_df = df[nonref_cols].copy()
    nonref_df.sort_values("nonref_pair_freq", ascending=False, inplace=True)
    nonref_df.to_csv(nonref_path, index=False)

    pf_df = df[pf_cols].copy()
    pf_df = pf_df[pf_df["nonref_pf_pair_aa"].notna()]
    pf_df.sort_values("nonref_pf_pair_freq", ascending=False, inplace=True)
    pf_df.to_csv(pf_path, index=False)

    ff_df = df[ff_cols].copy()
    ff_df = ff_df[ff_df["nonref_ff_pair_aa"].notna()]
    ff_df.sort_values("nonref_ff_pair_freq", ascending=False, inplace=True)
    ff_df.to_csv(ff_path, index=False)

    return PairTablePaths(
        base_name=prefix,
        nonref=nonref_path,
        position_filtered=pf_path,
        fully_filtered=ff_path,
    )


def process_fasta_to_pair_tables(
    fasta_path,
    output_dir,
    prefix=None,
    gap_cutoff=0.5,
    eff_cutoff=0.8,
):
    """Generate common-pair CSV tables from a FASTA alignment."""

    fasta_path = Path(fasta_path)
    output_dir = Path(output_dir)
    _ensure_output_directory(output_dir)

    headers, sequences = parse_fasta(fasta_path)
    if len(sequences) == 0:
        raise ValueError(f"No sequences found in FASTA: {fasta_path}")

    prefix = prefix or fasta_path.stem

    msa_dict = build_msa(sequences, gap_cutoff=gap_cutoff, eff_cutoff=eff_cutoff)
    filtered_msa = msa_dict["msa"]
    kept_indices = msa_dict["kept_indices"]

    filtered_sequences = [
        "".join(INDEX_TO_AMINO_ACID[aa] for aa in row) for row in filtered_msa
    ]
    seq_array = np.array([list(seq) for seq in filtered_sequences])

    seq_length = seq_array.shape[1]
    reference_sequence = sequences[0]

    total_positions = seq_length * (seq_length - 1) // 2

    pair_records = []

    for i in range(seq_length):
        for j in range(i + 1, seq_length):
            column_i = np.array([str(x).strip().upper() for x in seq_array[:, i]])
            column_j = np.array([str(x).strip().upper() for x in seq_array[:, j]])

            total_pairs = len(column_i)
            pair_counts = Counter(f"{a}/{b}" for a, b in zip(column_i, column_j))
            counts_i = Counter(column_i)
            counts_j = Counter(column_j)

            ref_i = column_i[0]
            ref_j = column_j[0]
            ref_pair = f"{ref_i}/{ref_j}"
            ref_count = pair_counts.get(ref_pair, 0)

            non_ref_pairs = {pair: count for pair, count in pair_counts.items() if pair != ref_pair}
            if not non_ref_pairs:
                continue

            top_non_ref = max(non_ref_pairs.items(), key=lambda kv: kv[1])

            nonref_pf = {
                pair: count
                for pair, count in pair_counts.items()
                if pair != ref_pair
                and pair.split("/")[0] != ref_i
                and pair.split("/")[1] != ref_j
            }
            top_nonref_pf = (
                max(nonref_pf.items(), key=lambda kv: kv[1]) if nonref_pf else None
            )

            nonref_ff = {
                pair: count
                for pair, count in pair_counts.items()
                if pair != ref_pair
                and ref_i not in pair
                and ref_j not in pair
            }
            top_nonref_ff = (
                max(nonref_ff.items(), key=lambda kv: kv[1]) if nonref_ff else None
            )

            original_msa_i = int(kept_indices[i]) + 1
            original_msa_j = int(kept_indices[j]) + 1
            ungapped_i = msa_pos_to_ungapped_ref_pos(original_msa_i, reference_sequence)
            ungapped_j = msa_pos_to_ungapped_ref_pos(original_msa_j, reference_sequence)

            record = {
                "msa_i": original_msa_i,
                "msa_j": original_msa_j,
                "ref_i": ungapped_i,
                "ref_j": ungapped_j,
                "ref_pair_aa": ref_pair,
                "ref_pair_count": ref_count,
                "ref_pair_freq": round((ref_count / total_pairs) * 100, 1),
                "ref_i_aa": ref_i,
                "ref_i_count": counts_i[ref_i],
                "ref_i_freq": round((counts_i[ref_i] / total_pairs) * 100, 1),
                "ref_j_aa": ref_j,
                "ref_j_count": counts_j[ref_j],
                "ref_j_freq": round((counts_j[ref_j] / total_pairs) * 100, 1),
                "nonref_pair_aa": top_non_ref[0],
                "nonref_pair_count": top_non_ref[1],
                "nonref_pair_freq": round((top_non_ref[1] / total_pairs) * 100, 1),
                "nonref_i_aa": top_non_ref[0].split("/")[0],
                "nonref_i_count": counts_i[top_non_ref[0].split("/")[0]],
                "nonref_i_freq": round((counts_i[top_non_ref[0].split("/")[0]] / total_pairs) * 100, 1),
                "nonref_j_aa": top_non_ref[0].split("/")[1],
                "nonref_j_count": counts_j[top_non_ref[0].split("/")[1]],
                "nonref_j_freq": round((counts_j[top_non_ref[0].split("/")[1]] / total_pairs) * 100, 1),
                "nonref_pf_pair_aa": top_nonref_pf[0] if top_nonref_pf else None,
                "nonref_pf_pair_count": top_nonref_pf[1] if top_nonref_pf else 0,
                "nonref_pf_pair_freq": round((top_nonref_pf[1] / total_pairs) * 100, 1)
                if top_nonref_pf else 0.0,
                "nonref_pf_i_aa": top_nonref_pf[0].split("/")[0] if top_nonref_pf else None,
                "nonref_pf_i_count": counts_i[top_nonref_pf[0].split("/")[0]] if top_nonref_pf else 0,
                "nonref_pf_i_freq": round((counts_i[top_nonref_pf[0].split("/")[0]] / total_pairs) * 100, 1)
                if top_nonref_pf else 0.0,
                "nonref_pf_j_aa": top_nonref_pf[0].split("/")[1] if top_nonref_pf else None,
                "nonref_pf_j_count": counts_j[top_nonref_pf[0].split("/")[1]] if top_nonref_pf else 0,
                "nonref_pf_j_freq": round((counts_j[top_nonref_pf[0].split("/")[1]] / total_pairs) * 100, 1)
                if top_nonref_pf else 0.0,
                "nonref_ff_pair_aa": top_nonref_ff[0] if top_nonref_ff else None,
                "nonref_ff_pair_count": top_nonref_ff[1] if top_nonref_ff else 0,
                "nonref_ff_pair_freq": round((top_nonref_ff[1] / total_pairs) * 100, 1)
                if top_nonref_ff else 0.0,
                "nonref_ff_i_aa": top_nonref_ff[0].split("/")[0] if top_nonref_ff else None,
                "nonref_ff_i_count": counts_i[top_nonref_ff[0].split("/")[0]] if top_nonref_ff else 0,
                "nonref_ff_i_freq": round((counts_i[top_nonref_ff[0].split("/")[0]] / total_pairs) * 100, 1)
                if top_nonref_ff else 0.0,
                "nonref_ff_j_aa": top_nonref_ff[0].split("/")[1] if top_nonref_ff else None,
                "nonref_ff_j_count": counts_j[top_nonref_ff[0].split("/")[1]] if top_nonref_ff else 0,
                "nonref_ff_j_freq": round((counts_j[top_nonref_ff[0].split("/")[1]] / total_pairs) * 100, 1)
                if top_nonref_ff else 0.0,
            }

            pair_records.append(record)

    df = pd.DataFrame(pair_records)
    paths = _write_pair_tables(df, output_dir=output_dir, prefix=prefix)

    return df, paths


__all__ = [
    "PairTablePaths",
    "process_fasta_to_pair_tables",
]
