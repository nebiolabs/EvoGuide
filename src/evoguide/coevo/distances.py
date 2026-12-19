import argparse
import csv
import math
from pathlib import Path

import biotite.structure as bts
import biotite.structure.io.pdb as pdb
import biotite.structure.io.pdbx as pdbx

# Three-letter to one-letter mapping for standard amino acids
THREE_TO_ONE = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLU": "E",
    "GLN": "Q",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}
ALLOWED_ONE = set(THREE_TO_ONE.values())

PDB_SUFFIXES = (".pdb", ".ent")
CIF_SUFFIXES = (".cif", ".mmcif")


def parse_pdb_file(pdb_path, chains=None):
    """Parse a structure file and return a list of residues with heavy-atom coords.

    The format is chosen by extension: ``.pdb``/``.ent`` (PDB) or
    ``.cif``/``.mmcif`` (mmCIF).

    If *chains* is provided (iterable of chain ids), only residues on those
    chains are returned. Residues are keyed by (chain, number, insertion code), so
    ``52`` and ``52A`` stay separate, and sorted in that order.
    """
    pdb_path = Path(pdb_path)
    suffix = pdb_path.suffix.lower()

    if suffix in CIF_SUFFIXES:
        cif_file = pdbx.CIFFile.read(str(pdb_path))
        structure = pdbx.get_structure(cif_file, model=1)
    elif suffix in PDB_SUFFIXES:
        pdb_file = pdb.PDBFile.read(str(pdb_path))
        structure = pdb_file.get_structure(model=1)
    else:
        raise ValueError(
            f"Unsupported structure format: {pdb_path.name}. Use a .pdb, .ent, .cif or .mmcif file."
        )

    # Remove solvent, hetero atoms, and hydrogens
    structure = structure[~bts.filter_solvent(structure)]
    structure = structure[~structure.hetero]
    structure = structure[structure.element != "H"]

    chain_set = set(chains) if chains is not None else None

    residues = {}
    for atom_idx in range(structure.array_length()):
        atom = structure[atom_idx]
        resname = atom.res_name
        if resname not in THREE_TO_ONE:
            continue
        chain = atom.chain_id if hasattr(atom, "chain_id") else "_"
        if chain_set is not None and chain not in chain_set:
            continue
        resseq = atom.res_id
        ins_code = atom.ins_code
        key = (chain, resseq, ins_code)
        coord = (atom.coord[0], atom.coord[1], atom.coord[2])

        if key not in residues:
            residues[key] = {
                "chain": chain,
                "resseq": resseq,
                "ins_code": ins_code,
                "resname": THREE_TO_ONE[resname],
                "coords": [],
            }
        residues[key]["coords"].append(coord)

    result = list(residues.values())
    result.sort(key=lambda r: (r["chain"], r["resseq"], r["ins_code"]))
    return result


def chain_positions(residues):
    """Position of each residue along its chain, for ``min_sep``.

    *residues* must be sorted as :func:`parse_pdb_file` returns them. Each step
    along a chain adds the gap in residue number, or 1 when the number repeats
    (an insertion code), so ``52, 52A, 52B, 53`` sit at 52, 53, 54, 55. Without
    insertion codes this is the residue number itself.
    """
    positions = []
    prev = None
    for r in residues:
        if prev is not None and prev["chain"] == r["chain"]:
            pos = positions[-1] + max(1, r["resseq"] - prev["resseq"])
        else:
            pos = r["resseq"]
        positions.append(pos)
        prev = r
    return positions


def residue_label(residue, with_chain):
    """``V59`` (``S52A`` with an insertion code), or ``A:V59`` when the output
    covers more than one chain."""
    label = f"{residue['resname']}{residue['resseq']}{residue['ins_code']}"
    return f"{residue['chain']}:{label}" if with_chain else label


def pairwise_distances(residues, min_sep=0):
    """Yield pairwise distances (i<j) between residues.

    Distance is the minimum distance between all heavy-atom pairs; same-chain
    pairs are kept when they are at least ``min_sep`` apart, counted by
    :func:`chain_positions` (residue numbers, plus one per insertion code). Labels carry
    the chain ID (``A:V59``) when the residues span more than one chain, so
    residues with the same number on different chains stay distinct.
    """
    with_chain = len({r["chain"] for r in residues}) > 1
    positions = chain_positions(residues)
    n = len(residues)
    for i in range(n):
        ri = residues[i]
        coords_i = ri["coords"]
        for j in range(i + 1, n):
            rj = residues[j]
            # One min_sep rule everywhere: keep pairs at least min_sep apart.
            if ri["chain"] == rj["chain"] and abs(positions[i] - positions[j]) < min_sep:
                continue

            coords_j = rj["coords"]

            min_dist = float("inf")
            for xi, yi, zi in coords_i:
                for xj, yj, zj in coords_j:
                    d = math.sqrt((xi - xj) ** 2 + (yi - yj) ** 2 + (zi - zj) ** 2)
                    if d < min_dist:
                        min_dist = d

            label_i = residue_label(ri, with_chain)
            label_j = residue_label(rj, with_chain)
            yield (f"{min_dist:.3f}", label_i, label_j)


def write_csv(residues, out_path, min_sep=0):
    """Write pairwise distances to CSV."""
    with open(out_path, "w", newline="") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(["distance", "residue_i", "residue_j"])
        for row in pairwise_distances(residues, min_sep):
            writer.writerow(row)


def main():
    parser = argparse.ArgumentParser(
        description="Compute pairwise residue distances from a structure file (.pdb, .ent, .cif or .mmcif)."
    )
    parser.add_argument("pdb", help="Input structure file (.pdb, .ent, .cif or .mmcif)")
    parser.add_argument("-o", "--output", help="Output CSV file")
    parser.add_argument(
        "--min_sep",
        type=int,
        default=0,
        help="Minimum sequence separation to include pairs, counted along the "
        "chain (each insertion-coded residue adds one; default: 0)",
    )
    parser.add_argument(
        "--chains", help="Comma-separated list of chain IDs to include (default: all chains)"
    )
    args = parser.parse_args()

    pdb_path = Path(args.pdb)
    if not pdb_path.is_file():
        raise SystemExit(f"Input structure file not found: {pdb_path}")

    chains_set = None
    if args.chains:
        chains_set = [c.strip() for c in args.chains.split(",") if c.strip()]

    residues = parse_pdb_file(pdb_path, chains=chains_set)
    residues = [r for r in residues if r["resname"] in ALLOWED_ONE]

    if not residues:
        raise SystemExit("No standard amino acid residues found.")

    out_path = (
        Path(args.output)
        if args.output
        else pdb_path.with_name(f"{pdb_path.stem}_pdb_distances.csv")
    )
    write_csv(residues, out_path, args.min_sep)


if __name__ == "__main__":
    main()
