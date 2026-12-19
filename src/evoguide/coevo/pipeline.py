"""
Pipeline to generate the full coevolution dashboard (the ``evoguide-coevo`` command).

Usage:
    evoguide-coevo <fasta> [options]

Example:
    evoguide-coevo alignment.fasta --outdir coevo_results
    evoguide-coevo alignment.fasta --opt-iter 200 --structure model.cif --outdir coevo_results
"""

import argparse
import csv
import json
import shutil
import sys
from pathlib import Path

from .._cli import HelpFormatter, add_version_argument, run_cli
from .._html import script_json
from .._provenance import config_options, file_name, generator, write_run_parameters
from ..fasta import LOWERCASE_POLICIES, read_alignment, write_fasta
from .coevo_analysis import parse_fasta, run_gremlin_analysis
from .couplings import DEFAULT_TOPK, EMBED_MODES, compute_couplings
from .csv_pair_processor import process_fasta_to_pair_tables
from .distances import parse_pdb_file
from .distances import write_csv as write_distances_csv
from .html_generators import (
    generate_covariance_dashboard,
    generate_groupsim_builder_dashboard,
    generate_navigation,
    generate_network_dashboard,
    generate_pairs_dashboard,
    generate_single_site_dashboard,
)

THIS_DIR = Path(__file__).resolve().parent

# Columns kept at higher gap cutoffs are too gappy to give reliable coevolution scores.
MAX_GAP_CUTOFF = 0.9

# Analysis options a --config file may set, with their types, in the order
# data/run_parameters.json lists them.
CONFIG_OPTIONS = {
    "lowercase": str,
    "ref_name": str,
    "gap_cutoff": float,
    "eff_cutoff": float,
    "lam_v": float,
    "lam_w": float,
    "opt_iter": int,
    "opt_rate": float,
    "min_sep": int,
    "filter_on_ref": bool,
    "generate_pairwise": bool,
    "structure_chain": str,
    "structure_min_sep": int,
    "couplings": str,
    "couplings_topk": int,
    "couplings_json": bool,
}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def read_csv_rows(path):
    """Read a CSV file and return a list of rows (each row is a list of strings)."""
    with open(path, encoding="utf-8", newline="") as handle:
        return [row for row in csv.reader(handle)]


class PipelineOutputs:
    """Container for all output paths produced by the pipeline."""

    def __init__(
        self,
        fasta_copy,
        contacts_csv,
        covariance_html,
        single_site_html,
        navigation_html,
        network_html,
        pairs_html=None,
        pair_tables=None,
        distances_csv=None,
        groupsim_builder_html=None,
    ):
        self.fasta_copy = fasta_copy
        self.contacts_csv = contacts_csv
        self.covariance_html = covariance_html
        self.single_site_html = single_site_html
        self.navigation_html = navigation_html
        self.network_html = network_html
        self.pairs_html = pairs_html
        self.pair_tables = pair_tables
        self.distances_csv = distances_csv
        self.groupsim_builder_html = groupsim_builder_html



# Pipeline



def validate_args(args):
    """Check option values; raises ValueError with a user-facing message."""
    if args.gap_cutoff > MAX_GAP_CUTOFF:
        raise ValueError(
            f"gap_cutoff={args.gap_cutoff} exceeds the maximum allowed value of {MAX_GAP_CUTOFF}. "
            "High gap cutoffs keep very gappy columns that produce unreliable coevolution scores. "
            f"Please set gap_cutoff to {MAX_GAP_CUTOFF} or lower."
        )
    if args.couplings not in EMBED_MODES:
        raise ValueError(f"couplings must be one of {', '.join(EMBED_MODES)}, not {args.couplings!r}.")
    if args.couplings_topk < 1:
        raise ValueError(f"couplings_topk must be at least 1, not {args.couplings_topk}.")


def structure_chains(chain):
    """``--structure-chain`` value -> list of chain IDs, or None for all chains."""
    if chain is None or chain.strip() == "" or chain.strip().lower() == "all":
        return None
    return [chain.strip()]


def run_parameters(args):
    """The analysis options of a run, as data/run_parameters.json records them."""
    params = {key: getattr(args, key) for key in CONFIG_OPTIONS}
    chains = structure_chains(params["structure_chain"])
    params["structure_chain"] = "all" if chains is None else chains[0]
    return params


def run_pipeline(args):
    """Run the full coevolution analysis pipeline and generate all dashboards."""

    validate_args(args)

    fasta_path = Path(args.fasta).resolve()
    if not fasta_path.exists():
        raise FileNotFoundError(f"FASTA file not found: {fasta_path}")

    output_dir = Path(args.outdir).resolve() if args.outdir else Path("report").resolve()
    data_dir = output_dir / "data"
    data_dir.mkdir(parents=True, exist_ok=True)

    # Parse once, here, and let every analysis and report below read the processed
    # alignment, so column numbering cannot differ between them.
    parsed = read_alignment(fasta_path, lowercase=getattr(args, "lowercase", "auto"))
    report = parsed.report
    print(report.summary())
    for message in report.warnings:
        print(f"Warning: {message}", file=sys.stderr)

    fasta_copy = data_dir / "alignment.fasta"
    write_fasta(fasta_copy, parsed.headers, parsed.sequences)
    if report.format != "plain":
        # Keep the file as supplied next to the processed one.
        shutil.copy2(fasta_path, data_dir / "alignment_original.fasta")
    (data_dir / "alignment_summary.json").write_text(
        json.dumps(report.to_dict(), indent=1), encoding="utf-8"
    )
    write_run_parameters(
        data_dir,
        "evoguide-coevo",
        inputs={"alignment": fasta_path.name, "structure": file_name(args.structure)},
        parameters=run_parameters(args),
    )
    fasta_text = fasta_copy.read_text(encoding="utf-8")

    # ---- Run GREMLIN coevolution analysis ----

    print("Running analysis")

    try:
        contacts_df, gremlin_mrf = run_gremlin_analysis(
            fasta_path=str(fasta_copy),
            gap_cutoff=args.gap_cutoff,
            eff_cutoff=args.eff_cutoff,
            lam_v=args.lam_v,
            lam_w=args.lam_w,
            opt_iter=args.opt_iter,
            opt_rate=args.opt_rate,
            ignore_gap=True,
            min_sep=args.min_sep,
            ref_name=args.ref_name,
            filter_on_ref=args.filter_on_ref,
        )
    except (MemoryError, ValueError) as e:
        print(f"\nERROR: {e}", flush=True)
        sys.exit(1)

    contacts_csv = data_dir / "coevolution_contacts.csv"
    contacts_df.to_csv(contacts_csv, index=False)

    # Neff/L, with L = reference length; shown on the coevolution dashboard.
    depth = gremlin_mrf["depth"]
    (data_dir / "alignment_depth.json").write_text(json.dumps(depth, indent=1), encoding="utf-8")

    # ---- Optional structure distance analysis ----

    distances_csv = None
    if args.structure:
        structure_path = Path(args.structure).resolve()
        if not structure_path.exists():
            print(f"\nWarning: Structure file not found: {structure_path}. Skipping distance analysis.")
        else:
            print(f"Computing pairwise residue distances from structure file ({structure_path.suffix})")
            try:
                chains = structure_chains(args.structure_chain)
                residues = parse_pdb_file(str(structure_path), chains=chains)
                if not residues:
                    if chains:
                        raise ValueError(
                            f"Chain '{args.structure_chain}' not found in structure file. "
                            f"Please check the chain ID."
                        )
                    else:
                        raise ValueError(
                            "No standard amino acid residues found in structure file."
                        )
                distances_csv = data_dir / "structure_distances.csv"
                write_distances_csv(residues, distances_csv, min_sep=args.structure_min_sep)
            except ValueError:
                # Re-raise validation errors to fail the pipeline
                raise
            except Exception as e:
                print(f"Error processing structure file: {e}")
                print("Skipping distance analysis.")

    # ---- Covariance dashboard ----

    covariance_html = output_dir / "coevo_dashboard.html"
    covariance_template = THIS_DIR / "templates" / "coevo_template.html"

    print("Generating covariance dashboard with embedded contacts")

    csv_text = contacts_csv.read_text(encoding="utf-8")
    generate_covariance_dashboard(
        template_path=covariance_template,
        csv_text=csv_text,
        fasta_content=fasta_text,
        filenames={"csv": contacts_csv.name, "fasta": fasta_copy.name},
        output_path=covariance_html,
        depth=depth,
    )

    # ---- Common pair table (optional) ----

    pairs_html = None
    pair_paths = None

    if args.generate_pairwise:
        print("Generating pair table")

        _, pair_paths = process_fasta_to_pair_tables(
            fasta_path=fasta_copy,
            output_dir=data_dir,
            prefix="pairs",
            gap_cutoff=args.gap_cutoff,
            ref_name=args.ref_name,
            filter_on_ref=args.filter_on_ref,
        )

        csv_tables = {
            "none": read_csv_rows(pair_paths.nonref),
            "excludeRef": read_csv_rows(pair_paths.position_filtered),
            "excludeBoth": read_csv_rows(pair_paths.fully_filtered),
        }

        fasta_payload = {"headers": parsed.headers, "sequences": parsed.sequences}

        pairs_template = THIS_DIR / "templates" / "pair_template.html"

        pairs_html = output_dir / "pairs_dashboard.html"
        generate_pairs_dashboard(
            template_path=pairs_template,
            csv_tables=csv_tables,
            fasta_payload=fasta_payload,
            filenames={
                "fasta": fasta_copy.name,
                "nonref": pair_paths.nonref.name,
                "pf": pair_paths.position_filtered.name,
                "ff": pair_paths.fully_filtered.name,
            },
            output_path=pairs_html,
        )
    else:
        print("Skipping pairwise analysis (--generate-pairwise not set)")

    # ---- Extract GREMLIN couplings for single-site dashboard ----

    # The single-site page embeds a compact payload (full or top-k); the whole
    # tensor goes to data/ as .npz, and as the large legacy JSON only on request
    # (docs/cli-quirks.md C7).
    couplings_payload = None
    couplings_npz_path = data_dir / "gremlin_couplings.npz"
    couplings_json_path = data_dir / "gremlin_couplings.json"

    try:
        headers, seqs = parse_fasta(str(fasta_copy))
        ref_seq = seqs[0]
        if args.ref_name:
            try:
                ref_idx = list(headers).index(args.ref_name)
                ref_seq = seqs[ref_idx]
            except ValueError:
                raise ValueError(
                    f"Reference sequence '{args.ref_name}' not found in alignment. "
                ) from None

        couplings = compute_couplings(
            mrf=gremlin_mrf,
            ref_seq=ref_seq,
            min_sep=args.min_sep,
        )
        couplings.save_npz(couplings_npz_path)
        if args.couplings_json:
            couplings.write_json(couplings_json_path)
        else:
            # A JSON left by an earlier run into this folder would not match.
            couplings_json_path.unlink(missing_ok=True)

        if args.couplings == "full":
            couplings_payload = script_json(couplings.pack_full(), separators=(",", ":"))
        elif args.couplings == "topk":
            couplings_payload = script_json(couplings.pack_topk(args.couplings_topk), separators=(",", ":"))
        if couplings_payload is not None:
            print(
                f"Single-site couplings: {args.couplings}"
                + (f" (k = {args.couplings_topk})" if args.couplings == "topk" else "")
                + f", {len(couplings_payload) / 1e3:,.0f} kB embedded"
            )
        else:
            print("Single-site couplings: not embedded (--couplings none)")
    except ValueError:
        # Re-raise validation errors (e.g., bad reference name) to fail the pipeline
        raise
    except Exception as e:
        print(f"Warning: GREMLIN coupling extraction failed ({e}). Single-site dashboard will run without coupling scores.")

    # ---- Single-site dashboard ----

    single_template = THIS_DIR / "templates" / "single_template.html"

    single_site_html = output_dir / "single_site_dashboard.html"
    generate_single_site_dashboard(
        template_path=single_template,
        fasta_content=fasta_text,
        fasta_name=fasta_copy.name,
        output_path=single_site_html,
        couplings_payload=couplings_payload,
    )

    # ---- Network dashboard ----

    network_template = THIS_DIR / "templates" / "network.html"
    network_html = output_dir / "network.html"

    contacts_csv_text = None
    distances_csv_text = None

    if contacts_csv.exists():
        contacts_csv_text = contacts_csv.read_text(encoding="utf-8")

    if distances_csv and distances_csv.exists():
        distances_csv_text = distances_csv.read_text(encoding="utf-8")

    generate_network_dashboard(
        template_path=network_template,
        contacts_csv_text=contacts_csv_text,
        distances_csv_text=distances_csv_text,
        filenames={
            "contacts": contacts_csv.name if contacts_csv_text else None,
            "distances": distances_csv.name if distances_csv_text else None,
        },
        output_path=network_html,
    )

    # ---- Navigation shell ----

    # ---- Interactive GroupSim builder dashboard ----

    groupsim_builder_template = THIS_DIR / "templates" / "groupsim_builder_template.html"
    groupsim_builder_html = output_dir / "groupsim_builder.html"

    generate_groupsim_builder_dashboard(
        template_path=groupsim_builder_template,
        fasta_content=fasta_text,
        output_path=groupsim_builder_html,
        ref_name=args.ref_name,
    )

    # ---- Navigation shell ----

    navigation_html = output_dir / "navigation.html"

    pages = {
        "covariance": covariance_html.name,
        "network": network_html.name,
        "single_site": single_site_html.name,
    }
    if pairs_html:
        pages["pairs"] = pairs_html.name
    pages["groupsim"] = groupsim_builder_html.name

    generate_navigation(output_path=navigation_html, pages=pages, generated_by=generator())

    return PipelineOutputs(
        fasta_copy=fasta_copy,
        contacts_csv=contacts_csv,
        covariance_html=covariance_html,
        navigation_html=navigation_html,
        network_html=network_html,
        single_site_html=single_site_html,
        pairs_html=pairs_html,
        pair_tables=pair_paths,
        distances_csv=distances_csv,
        groupsim_builder_html=groupsim_builder_html,
    )


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def build_parser():
    parser = argparse.ArgumentParser(
        description="Generate the combined coevolution dashboard bundle (runs coevolution analysis internally)",
        formatter_class=HelpFormatter,
    )
    add_version_argument(parser)

    parser.add_argument("fasta", help="Input FASTA alignment file")
    parser.add_argument("--outdir", help="Output directory (default: report, in the current directory)")
    parser.add_argument("--structure",
                        help="Optional structure file for distance calculations (.pdb, .ent, .cif or .mmcif)")
    parser.add_argument("--structure-chain", default="A",
                        help="Chain ID to use from the structure file; 'all' or an empty value uses every chain")
    parser.add_argument("--structure-min-sep", type=int, default=0,
                        help="Minimum sequence separation for structure distance pairs, "
                             "counted along the chain (each insertion-coded residue adds one)")
    parser.add_argument("--lowercase", choices=list(LOWERCASE_POLICIES), default="auto",
                        help="What lower-case letters and '.' mean: 'insert' removes them as "
                             "insertions relative to the query (A3M/A2M), 'residue' upper-cases "
                             "them, 'auto' works it out from the file")
    parser.add_argument("--config", type=Path,
                        help="JSON file of option values, keyed by option name with underscores "
                             "(e.g. \"gap_cutoff\": 0.6); they override the command line. A "
                             "data/run_parameters.json from an earlier run works too")
    parser.add_argument("--generate-pairwise", action="store_true",
                        help="Also write the Pairs dashboard and CSV tables of the residue "
                             "combinations that occur together at each pair of columns, ranked by "
                             "frequency")

    gremlin_group = parser.add_argument_group("Coevolution Analysis Parameters")
    gremlin_group.add_argument("--gap-cutoff", type=float, default=0.5,
                               help="Gap filtering threshold: removes columns with >= this fraction of "
                                    f"gaps (at most {MAX_GAP_CUTOFF})")
    gremlin_group.add_argument('--eff-cutoff', type=float, default=0.9,
                               help="Sequence identity threshold for weighting: each sequence is weighted "
                                    "1 / (number of sequences at least this identical to it), with "
                                    "identity measured over the columns kept by --gap-cutoff")
    gremlin_group.add_argument("--lam-v", type=float, default=0.01,
                               help="L2 regularization strength for V (1-body terms)")
    gremlin_group.add_argument("--lam-w", type=float, default=0.01,
                               help="L2 regularization strength for W (2-body terms)")
    gremlin_group.add_argument("--opt-iter", type=int, default=100,
                               help="Number of optimization iterations")
    gremlin_group.add_argument("--opt-rate", type=float, default=1.0,
                               help="Learning rate for Adam optimizer")
    gremlin_group.add_argument("--min-sep", type=int, default=0,
                               help="Leave pairs fewer than this many columns apart out of the ranked "
                                    "pair list and the coupling scores. Counted in input alignment "
                                    "columns, including columns where the reference has a gap")
    gremlin_group.add_argument("--ref-name", type=str, default=None,
                               help="Header of reference sequence for position mapping (default: first sequence)")
    gremlin_group.add_argument("--filter-on-ref", action=argparse.BooleanOptionalAction, default=True,
                               help="Model only columns that pass --gap-cutoff and where the reference "
                                    "(default: first sequence) has a standard residue: not a gap, and not "
                                    "X, B, Z or another non-standard character")

    couplings_group = parser.add_argument_group("Single-site coupling scores")
    couplings_group.add_argument("--couplings", choices=EMBED_MODES, default="full",
                                 help="What the single-site page embeds: every coupling z-score ('full', "
                                      "compressed: about 1.6 MB at L = 263, growing as L²), only the "
                                      "--couplings-topk strongest partners of each residue ('topk', for "
                                      "long alignments), or none. data/gremlin_couplings.npz always "
                                      "holds the full set")
    couplings_group.add_argument("--couplings-topk", type=int, default=DEFAULT_TOPK, metavar="K",
                                 help="Partners kept per position and residue with --couplings topk")
    couplings_group.add_argument("--couplings-json", action="store_true",
                                 help="Also write data/gremlin_couplings.json, the full tensor as JSON "
                                      "(large: about 150 MB at L = 263)")

    return parser


def apply_config(args, config_data):
    """Set the options a --config JSON object gives (CONFIG_OPTIONS) on ``args``."""
    for key, kind in CONFIG_OPTIONS.items():
        if key in config_data:
            value = config_data[key]
            setattr(args, key, value if value is None and kind is str else kind(value))


def _main():
    parser = build_parser()
    args = parser.parse_args()
    if args.config:
        with open(args.config, encoding="utf-8") as f:
            apply_config(args, config_options(json.load(f)))
    print(generator())
    run_pipeline(args)


def main():
    run_cli(_main)


if __name__ == "__main__":
    main()
