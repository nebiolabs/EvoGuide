"""Generate golden fixtures for evoguide-core from the Python implementation.

Run from the repository root inside the `evoguide` conda environment:

    python crates/evoguide-core/tests/golden/generate.py

Writes small inputs and expected outputs to crates/evoguide-core/tests/fixtures/.
The Rust tests in tests/golden_*.rs compare against these files.
"""

import csv
import json
import random
import shutil
from pathlib import Path

from evoguide.coevo.csv_pair_processor import process_fasta_to_pair_tables
from evoguide.coevo.distances import parse_pdb_file
from evoguide.coevo.distances import write_csv as write_distances
from evoguide.fasta import read_alignment
from evoguide.groupsim.groupsim_adapter import MSA, score_1d, score_2d
from evoguide.groupsim.parse_groups_file import parse_groups_file

ROOT = Path(__file__).resolve().parents[4]
OUT = ROOT / "crates/evoguide-core/tests/fixtures"


def save_like_pipeline_1d(df, path):
    """GroupSimPipeline.generate_1d_dashboard CSV logic."""
    df = df.copy()
    order = ["rank", "msa_index", "ref_index", "jsd", "score"]
    df = df[[c for c in order if c in df.columns] + [c for c in df.columns if c not in order]]
    for col in df.columns:
        if df[col].dtype in ["float64", "float32"]:
            df[col] = df[col].round(4)
    df.to_csv(path, index=False)


def save_like_pipeline_2d(df, path):
    df = df.copy()
    for col in df.columns:
        if df[col].dtype in ["float64", "float32"]:
            df[col] = df[col].round(4)
    df.to_csv(path, index=False)


def groupsim_fixtures():
    out = OUT / "groupsim"
    out.mkdir(parents=True, exist_ok=True)
    aln = ROOT / "examples/alignments/groupsim/cbm9.ali"
    shutil.copy(aln, out / "cbm9.fasta")
    msa = MSA.from_fasta(str(aln))
    sub1 = [n for n in msa.names if " Sub1 " in n]
    sub2 = [n for n in msa.names if " Sub2 " in n]

    # Groups file in the CLI's tabular format (one column per group).
    with open(out / "groups2.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Sub1", "Sub2"])
        for k in range(max(len(sub1), len(sub2))):
            w.writerow([sub1[k] if k < len(sub1) else "", sub2[k] if k < len(sub2) else ""])
    groups2 = parse_groups_file(out / "groups2.csv")
    assert groups2 == {"Sub1": sub1, "Sub2": sub2}
    groups3 = {"Sub1": sub1, "Sub2a": sub2[:5], "Sub2b": sub2[5:]}
    with open(out / "groups3.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(list(groups3))
        for k in range(max(map(len, groups3.values()))):
            w.writerow([g[k] if k < len(g) else "" for g in groups3.values()])
    assert parse_groups_file(out / "groups3.tsv") == groups3

    msa80 = MSA([s[:80] for s in msa.sequences], list(msa.names))
    (out / "cbm9_80.fasta").write_text(
        "".join(f">{n}\n{s}\n" for n, s in zip(msa80.names, msa80.sequences))
    )
    # Ambiguity codes, which GroupSim counts as gaps. Kept out of sequences 0 and 9,
    # the references of the builder cases below.
    ambig = list(msa.sequences)
    for row, cols, code in (
        (3, range(40, 160, 7), "X"),
        (12, range(45, 190, 11), "B"),
        (15, range(50, 120, 5), "Z"),
    ):
        seq = list(ambig[row])
        for c in cols:
            if seq[c] != "-":
                seq[c] = code
        ambig[row] = "".join(seq)
    (out / "cbm9_ambig.fasta").write_text("".join(f">{n}\n{s}\n" for n, s in zip(msa.names, ambig)))
    cases = {
        "a": dict(
            groups="groups2.csv",
            method="mod",
            similarity_matrix="default",
            group_gap_cutoff=0.5,
            column_gap_cutoff=0.3,
            include_gaps_in_scoring=False,
            cons_win_len=3,
            lamb=0.7,
            normalize=True,
            ref_seq_name=None,
            ref_positions_only=False,
            two_d=True,
        ),
        "b": dict(
            groups="groups2.csv",
            method="original",
            similarity_matrix="blosum62",
            group_gap_cutoff=0.5,
            column_gap_cutoff=0.3,
            include_gaps_in_scoring=True,
            cons_win_len=0,
            lamb=0.7,
            normalize=False,
            ref_seq_name=None,
            ref_positions_only=False,
            two_d=False,
        ),
        "c": dict(
            groups="groups3.tsv",
            method="mod",
            similarity_matrix="blosum62",
            group_gap_cutoff=0.4,
            column_gap_cutoff=0.2,
            include_gaps_in_scoring=False,
            cons_win_len=2,
            lamb=0.5,
            normalize=True,
            ref_seq_name=msa.names[9],
            ref_positions_only=True,
            two_d=True,
        ),
        "d": dict(
            groups="groups3.tsv",
            method="original",
            similarity_matrix="default",
            group_gap_cutoff=0.5,
            column_gap_cutoff=0.3,
            include_gaps_in_scoring=False,
            cons_win_len=3,
            lamb=0.7,
            normalize=False,
            ref_seq_name=None,
            ref_positions_only=False,
            two_d=False,
        ),
    }
    # The settings the GroupSim builder page can express (either method, with or
    # without normalisation; identity matrix, gaps not scored, reference positions
    # only). webapp/e2e/engine.test.mjs runs the builder's own JavaScript scorer
    # against these.
    builder = dict(
        similarity_matrix="default",
        include_gaps_in_scoring=False,
        ref_positions_only=True,
        two_d=False,
        builder=True,
    )
    page_defaults = dict(
        groups="groups2.csv",
        group_gap_cutoff=0.5,
        column_gap_cutoff=0.3,
        cons_win_len=3,
        lamb=0.7,
        ref_seq_name=None,
    )
    cases.update(
        {
            "builder_a": dict(builder, **page_defaults, method="original", normalize=False),
            # Zero settings (once silently replaced by the defaults), three groups, another reference.
            "builder_b": dict(
                builder,
                method="original",
                normalize=False,
                groups="groups3.tsv",
                group_gap_cutoff=0.4,
                column_gap_cutoff=0.0,
                cons_win_len=2,
                lamb=0.0,
                ref_seq_name=msa.names[9],
            ),
            # Ambiguity codes count as gaps.
            "builder_c": dict(
                builder,
                **page_defaults,
                method="original",
                normalize=False,
                alignment="cbm9_ambig.fasta",
            ),
            # The page's defaults, which are the CLI's.
            "builder_d": dict(builder, **page_defaults, method="mod", normalize=True),
            # mod with three groups also scales the conservation window.
            "builder_e": dict(
                builder,
                method="mod",
                normalize=True,
                groups="groups3.tsv",
                group_gap_cutoff=0.4,
                column_gap_cutoff=0.2,
                cons_win_len=2,
                lamb=0.5,
                ref_seq_name=msa.names[9],
            ),
            "builder_f": dict(
                builder,
                method="mod",
                normalize=False,
                groups="groups3.tsv",
                group_gap_cutoff=0.5,
                column_gap_cutoff=0.3,
                cons_win_len=3,
                lamb=0.7,
                ref_seq_name=None,
                alignment="cbm9_ambig.fasta",
            ),
            "builder_g": dict(
                builder,
                method="original",
                normalize=True,
                groups="groups3.tsv",
                group_gap_cutoff=0.5,
                column_gap_cutoff=0.3,
                cons_win_len=3,
                lamb=0.7,
                ref_seq_name=None,
            ),
        }
    )
    for name, p in cases.items():
        groups = parse_groups_file(out / p["groups"])
        case_msa = MSA.from_fasta(str(out / p["alignment"])) if "alignment" in p else msa
        df, _ = score_1d(
            case_msa,
            groups,
            method=p["method"],
            similarity_matrix=p["similarity_matrix"],
            group_gap_cutoff=p["group_gap_cutoff"],
            column_gap_cutoff=p["column_gap_cutoff"],
            include_gaps_in_scoring=p["include_gaps_in_scoring"],
            cons_win_len=p["cons_win_len"],
            lamb=p["lamb"],
            normalize=p["normalize"],
            ref_seq_name=p["ref_seq_name"],
            ref_positions_only=p["ref_positions_only"],
        )
        save_like_pipeline_1d(df, out / f"case_{name}_1d.csv")
        if p["two_d"]:
            # 2D output grows with columns²; score the first 80 columns only.
            df2 = score_2d(
                msa80,
                groups,
                group_gap_cutoff=p["group_gap_cutoff"],
                column_gap_cutoff=p["column_gap_cutoff"],
                cons_win_len=p["cons_win_len"],
                lamb=p["lamb"],
                normalize=p["normalize"],
                ref_seq_name=p["ref_seq_name"],
                ref_positions_only=p["ref_positions_only"],
            )
            save_like_pipeline_2d(df2, out / f"case_{name}_2d.csv")
    (out / "cases.json").write_text(json.dumps(cases, indent=1))


def pairs_fixtures():
    out = OUT / "pairs"
    out.mkdir(parents=True, exist_ok=True)
    # First 60 columns of the CBM9 alignment, plus a lowercase residue and an
    # unknown character to exercise the pair-table alphabet handling.
    msa = MSA.from_fasta(str(ROOT / "examples/alignments/groupsim/cbm9.ali"))
    lines = []
    with open(ROOT / "examples/alignments/groupsim/cbm9.ali") as fh:
        records, cur = [], None
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                cur = [line, ""]
                records.append(cur)
            elif line:
                cur[1] += line
    for k, (h, s) in enumerate(records):
        s = s[:60]
        if k == 3:
            s = s[:5] + s[5].lower() + "X" + s[7:]
        lines += [h, s]
    (out / "input.fasta").write_text("\n".join(lines) + "\n")
    # Default: gap filter + reference filter, as the coevolution analysis filters.
    process_fasta_to_pair_tables(out / "input.fasta", out, prefix="pairs", gap_cutoff=0.5)
    # Gap filter only (--no-filter-on-ref), which keeps reference-gap columns and
    # so exercises the blank ref_i/ref_j.
    process_fasta_to_pair_tables(
        out / "input.fasta", out, prefix="pairs_nofilt", gap_cutoff=0.5, filter_on_ref=False
    )
    # Non-first reference (the record with the lowercase residue and the X).
    process_fasta_to_pair_tables(
        out / "input.fasta",
        out,
        prefix="pairs_ref3",
        gap_cutoff=0.5,
        ref_name=records[3][0][1:].strip(),
    )
    del msa


AA3 = ["MET", "GLY", "ALA", "LYS", "SER", "TRP", "GLU", "LEU"]


def structure_fixtures():
    """Synthetic structure written as both PDB and mmCIF with the same atoms."""
    out = OUT / "structure"
    out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(7)
    atoms = []  # (record, name, altloc, resname, chain, resseq, icode, x, y, z, element, model)

    def add(record, name, alt, res, chain, seq, icode, element, model=1, base=(0, 0, 0)):
        x, y, z = (base[k] + rng.uniform(-2.5, 2.5) for k in range(3))
        atoms.append(
            (
                record,
                name,
                alt,
                res,
                chain,
                seq,
                icode,
                round(x, 3),
                round(y, 3),
                round(z, 3),
                element,
                model,
            )
        )

    for model in (1, 2):
        for chain, offset in (("A", 0.0), ("B", 9.0)):
            for k in range(1, 7):
                res = AA3[(k + (chain == "B")) % len(AA3)]
                base = (offset + 3.8 * k, 1.5 * (k % 2), model * 0.3)
                for name, el in (
                    ("N", "N"),
                    ("CA", "C"),
                    ("C", "C"),
                    ("O", "O"),
                    ("CB", "C"),
                    ("H", "H"),
                ):
                    if res == "GLY" and name == "CB":
                        continue
                    if chain == "A" and k == 3 and name == "CB":
                        add("ATOM", name, "A", res, chain, k, "", el, model, base)
                        add("ATOM", name, "B", res, chain, k, "", el, model, base)
                        continue
                    add("ATOM", name, "", res, chain, k, "", el, model, base)
            if chain == "A":
                # Insertion-code residue 4A: a residue of its own, between 4 and 5.
                for name, el in (("N", "N"), ("CA", "C")):
                    add("ATOM", name, "", "SER", "A", 4, "A", el, model, (3.8 * 4.5, 0, 0))
                add("HETATM", "SE", "", "MSE", "A", 50, "", "SE", model, (0, 5, 5))
                add("HETATM", "O", "", "HOH", "A", 101, "", "O", model, (1, 1, 8))
                add("HETATM", "O", "", "HOH", "A", 102, "", "O", model, (4, 2, 8))

    with open(out / "mini.pdb", "w") as fh:
        serial = 0
        for model in (1, 2):
            fh.write(f"MODEL     {model:4d}\n")
            for a in atoms:
                if a[11] != model:
                    continue
                serial += 1
                rec, name, alt, res, chain, seq, icode, x, y, z, el, _ = a
                nm = name if len(name) == 4 or len(el) == 2 else f" {name}"
                fh.write(
                    f"{rec:<6}{serial:5d} {nm:<4}{alt or ' '}{res:>3} {chain}{seq:4d}{icode or ' '}   "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{20.0:6.2f}          {el:>2}\n"
                )
            fh.write("ENDMDL\n")
        fh.write("END\n")

    with open(out / "mini.cif", "w") as fh:
        fh.write("data_MINI\nloop_\n")
        cols = [
            "group_PDB",
            "id",
            "type_symbol",
            "label_atom_id",
            "label_alt_id",
            "label_comp_id",
            "label_asym_id",
            "label_entity_id",
            "label_seq_id",
            "pdbx_PDB_ins_code",
            "Cartn_x",
            "Cartn_y",
            "Cartn_z",
            "occupancy",
            "B_iso_or_equiv",
            "auth_seq_id",
            "auth_comp_id",
            "auth_asym_id",
            "auth_atom_id",
            "pdbx_PDB_model_num",
        ]
        fh.write("".join(f"_atom_site.{c}\n" for c in cols))
        for i, a in enumerate(atoms, start=1):
            rec, name, alt, res, chain, seq, icode, x, y, z, el, model = a
            label_asym = chain if rec == "ATOM" else ("C" if res == "HOH" else "D")
            fh.write(
                " ".join(
                    map(
                        str,
                        [
                            rec,
                            i,
                            el,
                            name,
                            alt or ".",
                            res,
                            label_asym,
                            1,
                            seq if rec == "ATOM" else ".",
                            icode or "?",
                            f"{x:.3f}",
                            f"{y:.3f}",
                            f"{z:.3f}",
                            "1.00",
                            "20.00",
                            seq,
                            res,
                            chain,
                            f'"{name}"' if name == "O" else name,
                            model,
                        ],
                    )
                )
                + "\n"
            )
        fh.write("#\n")

    for ext in ("pdb", "cif"):
        for chains, label in ((None, "all"), (["A"], "A")):
            residues = parse_pdb_file(str(out / f"mini.{ext}"), chains=chains)
            for min_sep in (0, 2):
                write_distances(
                    residues, out / f"expected_{ext}_{label}_sep{min_sep}.csv", min_sep=min_sep
                )


def alignment_fixtures():
    """Lower-case handling: plain FASTA, A3M (ragged) and A2M (insert columns)."""
    out = OUT / "alignment"
    out.mkdir(parents=True, exist_ok=True)
    names, seqs = [], []
    with open(ROOT / "examples/alignments/groupsim/cbm9.ali") as fh:
        cur = None
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                names.append(line[1:].strip())
                seqs.append("")
                cur = len(seqs) - 1
            elif line:
                seqs[cur] += line
    names, seqs = names[:6], [s[:40] for s in seqs[:6]]

    # A3M: lower-case insertions, not padded, so rows differ in length.
    a3m = []
    for k, (n, s) in enumerate(zip(names, seqs)):
        ins = "" if k == 0 else ("qw" if k % 2 else "p")
        a3m += [f">{n}", s[:10] + ins + s[10:]]
    (out / "inserts.a3m").write_text("\n".join(a3m) + "\n")

    # A2M: the same insertions, padded with "." so rows stay equal length.
    a2m = []
    for k, (n, s) in enumerate(zip(names, seqs)):
        ins = ".." if k == 0 else ("qw" if k % 2 else "p.")
        a2m += [f">{n}", s[:10] + ins + s[10:]]
    (out / "inserts.a2m").write_text("\n".join(a2m) + "\n")

    # Plain FASTA with lower-case letters and no insert markers: ambiguous, so
    # the parser upper-cases them and says so.
    plain = []
    for k, (n, s) in enumerate(zip(names, seqs)):
        plain += [f">{n}", s.lower() if k == 2 else s]
    (out / "lowercase.fasta").write_text("\n".join(plain) + "\n")

    for name in ("inserts.a3m", "inserts.a2m", "lowercase.fasta"):
        parsed = read_alignment(out / name)
        stem = name.replace(".", "_")
        (out / f"expected_{stem}.fasta").write_text(
            "".join(f">{h}\n{q}\n" for h, q in zip(parsed.headers, parsed.sequences))
        )
        (out / f"expected_{stem}.json").write_text(json.dumps(parsed.report.to_dict(), indent=1))


if __name__ == "__main__":
    alignment_fixtures()
    groupsim_fixtures()
    pairs_fixtures()
    structure_fixtures()
    print(f"fixtures written to {OUT}")
