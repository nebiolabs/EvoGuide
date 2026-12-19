#!/usr/bin/env python3
"""
GroupSim Dashboard Pipeline

Generate interactive HTML dashboards for GroupSim analysis.
Accepts a groups file (XLSX, CSV, or TSV) with group definitions.
"""

from __future__ import annotations

import argparse
import json
import re
import shutil
import sys
from dataclasses import dataclass
from pathlib import Path

from .._cli import HelpFormatter, add_version_argument, run_cli
from .._provenance import config_options, file_name, generator, write_run_parameters
from ..fasta import LOWERCASE_POLICIES, read_alignment, write_fasta
from . import defaults
from .groupsim_adapter import MSA, score_1d, score_2d
from .html_generators import (
    generate_groupsim_1d_dashboard,
    generate_groupsim_2d_dashboard,
    generate_navigation,
)
from .parse_groups_file import parse_groups_file


@dataclass
class AnalysisConfig:
    """Configuration for GroupSim analysis parameters"""
    group_gap_cutoff: float = defaults.GROUP_GAP_CUTOFF
    column_gap_cutoff: float = defaults.COLUMN_GAP_CUTOFF
    cons_win_len: int = defaults.CONS_WIN_LEN
    lamb: float = defaults.LAMB
    normalize_scores: bool = defaults.NORMALIZE_SCORES
    ref_positions_only: bool = False
    include_gaps_in_scoring: bool = defaults.INCLUDE_GAPS_IN_SCORING
    scoring_method: str = defaults.SCORING_METHOD  # "mod" or "original"
    similarity_matrix: str = defaults.SIMILARITY_MATRIX  # "default" or "blosum62"


class GroupSimPipeline:
    """Pipeline for running GroupSim analysis with direct group inputs"""

    def __init__(
        self,
        fasta_file: Path,
        groups: dict,  # {group_name: [sequence_list]}
        output_dir: Path,
        config: AnalysisConfig,
        ref_seq: str | None = None,
        skip_2d: bool = False,
        lowercase: str = "auto",
        groups_file: Path | None = None,
    ):
        self.fasta_file = fasta_file
        self.groups_file = groups_file  # recorded in data/run_parameters.json
        self.lowercase = lowercase
        self.msa = None
        self.groups = groups
        self.output_dir = output_dir
        self.config = config
        self.ref_seq = ref_seq
        self.skip_2d = skip_2d

        self.data_dir = output_dir / "data"
        self.pages = {}

    def validate_inputs(self) -> None:
        """Validate that input files exist"""
        if not self.fasta_file.exists():
            raise FileNotFoundError(f"FASTA file not found: {self.fasta_file}")

        if len(self.groups) < 2:
            raise ValueError("At least 2 groups are required")

        for group_name, sequences in self.groups.items():
            if not sequences:
                raise ValueError(f"Group '{group_name}' sequence list is empty")

    def setup_output_directory(self) -> None:
        """Create the output directory and write the processed alignment.

        The alignment is parsed once here; both analyses and the dashboards use
        the result, so their column numbering cannot differ.
        """
        self.data_dir.mkdir(parents=True, exist_ok=True)

        parsed = read_alignment(self.fasta_file, lowercase=self.lowercase)
        report = parsed.report
        print(report.summary())
        for message in report.warnings:
            print(f"Warning: {message}", file=sys.stderr)

        fasta_copy = self.data_dir / "alignment.fasta"
        write_fasta(fasta_copy, parsed.headers, parsed.sequences)
        if report.format != "plain":
            shutil.copy2(self.fasta_file, self.data_dir / "alignment_original.fasta")
        (self.data_dir / "alignment_summary.json").write_text(
            json.dumps(report.to_dict(), indent=1), encoding="utf-8"
        )
        write_run_parameters(
            self.data_dir,
            "evoguide-groupsim",
            inputs={"alignment": file_name(self.fasta_file), "groups_file": file_name(self.groups_file)},
            parameters=self.run_parameters(),
        )
        self.msa = MSA(parsed.sequences, parsed.headers)

    def run_parameters(self) -> dict:
        """The options of this run, keyed as in a --config file (which it is valid as)."""
        c = self.config
        return {
            "lowercase": self.lowercase,
            "ref_name": self.ref_seq,
            "skip_2d": self.skip_2d,
            "group_gap_cutoff": c.group_gap_cutoff,
            "column_gap_cutoff": c.column_gap_cutoff,
            "cons_win_len": c.cons_win_len,
            "lamb": c.lamb,
            "no_normalize": not c.normalize_scores,
            "ref_positions_only": c.ref_positions_only,
            "include_gaps_in_scoring": c.include_gaps_in_scoring,
            "scoring_method": c.scoring_method,
            "similarity_matrix": c.similarity_matrix,
            "groups": {name: list(members) for name, members in self.groups.items()},
        }

    def run_1d_analysis(self) -> tuple:
        """Run 1D single-position GroupSim analysis"""

        msa = self.msa

        results_df, group_names = score_1d(
            msa,
            self.groups,
            method=self.config.scoring_method,
            similarity_matrix=self.config.similarity_matrix,
            group_gap_cutoff=self.config.group_gap_cutoff,
            column_gap_cutoff=self.config.column_gap_cutoff,
            include_gaps_in_scoring=self.config.include_gaps_in_scoring,
            cons_win_len=self.config.cons_win_len,
            lamb=self.config.lamb,
            normalize=self.config.normalize_scores,
            ref_seq_name=self.ref_seq,
            ref_positions_only=self.config.ref_positions_only,
        )


        return results_df, group_names

    def run_2d_analysis(self, valid_positions=None):
        """Run 2D position-pair GroupSim analysis
        
        Parameters
        ----------
        valid_positions : list, optional
            List of 1-indexed MSA positions that passed 1D filtering.
            If provided, only pairs from these positions will be tested.
        """

        msa = self.msa

        results_df = score_2d(
            msa,
            self.groups,
            group_gap_cutoff=self.config.group_gap_cutoff,
            column_gap_cutoff=self.config.column_gap_cutoff,
            cons_win_len=self.config.cons_win_len,
            lamb=self.config.lamb,
            normalize=self.config.normalize_scores,
            ref_seq_name=self.ref_seq,
            ref_positions_only=self.config.ref_positions_only,
            valid_positions=valid_positions,
        )

        return results_df

    def generate_1d_dashboard(self, results_df, group_names: list[str]) -> None:
        """Generate 1D analysis dashboard"""
        # Prepare CSV data with rounded numeric values
        df_to_save = results_df.copy()

        # Reorder columns to put rank, jsd, score in logical order
        desired_order = ['rank', 'msa_index', 'ref_index', 'jsd', 'score']
        other_cols = [c for c in df_to_save.columns if c not in desired_order]
        final_order = [c for c in desired_order if c in df_to_save.columns] + other_cols
        df_to_save = df_to_save[final_order]

        for col in df_to_save.columns:
            if df_to_save[col].dtype in ['float64', 'float32']:
                df_to_save[col] = df_to_save[col].round(4)

        # Save CSV
        csv_path = self.data_dir / "groupsim_1d_scores.csv"
        df_to_save.to_csv(csv_path, index=False)

        # Generate dashboard
        dashboard_path = self.output_dir / "groupsim_1d_dashboard.html"
        generate_groupsim_1d_dashboard(
            results_df=results_df,
            group_names=group_names,
            output_path=dashboard_path
        )

        self.pages["1d_analysis"] = dashboard_path.name

    def generate_2d_dashboard(self, results_df) -> None:
        """Generate 2D analysis dashboard
        
        Parameters
        ----------
        results_df : pd.DataFrame
            2D analysis results from score_2d (already has msa_index, ref_index,
            score, and {group}_counts columns).
        """
        df_to_save = results_df.copy()

        # Round numeric columns
        for col in df_to_save.columns:
            if df_to_save[col].dtype in ['float64', 'float32']:
                df_to_save[col] = df_to_save[col].round(4)

        # Filter out _counts columns for the downloadable CSV
        cols_to_save = [col for col in df_to_save.columns if not col.endswith('_counts')]
        df_csv = df_to_save[cols_to_save]

        # Save CSV without _counts columns (for download)
        csv_path = self.data_dir / "groupsim_2d_scores.csv"
        df_csv.to_csv(csv_path, index=False)

        # Save a separate CSV with _counts columns (for dashboard visualization)
        csv_with_counts_path = self.data_dir / "groupsim_2d_scores_with_counts.csv"
        df_to_save.to_csv(csv_with_counts_path, index=False)

        # Read FASTA content
        fasta_path = self.data_dir / "alignment.fasta"
        fasta_content = fasta_path.read_text(encoding="utf-8")

        # Generate dashboard using the CSV with counts
        dashboard_path = self.output_dir / "groupsim_2d_dashboard.html"
        generate_groupsim_2d_dashboard(
            csv_path=csv_with_counts_path,
            fasta_content=fasta_content,
            output_path=dashboard_path
        )

        self.pages["2d_analysis"] = dashboard_path.name

    def generate_navigation_page(self) -> None:
        """Generate navigation page linking all dashboards"""
        nav_path = self.output_dir / "navigation.html"
        generate_navigation(nav_path, self.pages, generated_by=generator())


    def run(self) -> None:
        """Execute the full pipeline"""
        self.validate_inputs()
        self.setup_output_directory()

        # Run 1D analysis
        results_1d, group_names = self.run_1d_analysis()
        self.generate_1d_dashboard(results_1d, group_names)

        # Run 2D analysis if not skipped
        if not self.skip_2d:
            results_2d = self.run_2d_analysis()
            self.generate_2d_dashboard(results_2d)

        # Generate navigation
        self.generate_navigation_page()


def parse_sequence_list(seq_string: str) -> list[str]:
    """Parse comma or newline-separated sequence list"""
    # Handle both comma and newline separators
    sequences = seq_string.replace('\n', ',').replace('\r', ',')
    return [s.strip() for s in sequences.split(',') if s.strip()]


_GROUP_FLAG = re.compile(r"--group(\d+)-(name|sequences)(?:=(.*))?", re.DOTALL)


def extract_group_args(argv: list[str]):
    """Take the ``--groupN-name NAME`` / ``--groupN-sequences LIST`` pairs out of ``argv``.

    Returns ``(rest, groups, problems)``: ``rest`` is ``argv`` without them, for
    argparse to parse strictly, so a mistyped option is reported rather than
    ignored; ``groups`` maps group name to members, in order of N; ``problems``
    lists what was wrong with the group flags (empty when they are fine).
    """
    rest: list[str] = []
    found: dict = {}  # N -> {"name": str, "sequences": str}
    problems: list[str] = []
    i = 0
    while i < len(argv):
        arg = argv[i]
        m = _GROUP_FLAG.fullmatch(arg)
        if not m:
            rest.append(arg)
            i += 1
            continue
        num, kind, value = int(m.group(1)), m.group(2), m.group(3)
        flag = f"--group{m.group(1)}-{kind}"
        if value is None:
            if i + 1 >= len(argv) or argv[i + 1].startswith("--"):
                problems.append(f"{flag} needs a value")
                i += 1
                continue
            value = argv[i + 1]
            i += 2
        else:
            i += 1
        entry = found.setdefault(num, {})
        if kind in entry:
            problems.append(f"{flag} given more than once")
        entry[kind] = value

    groups: dict = {}
    for num in sorted(found):
        entry = found[num]
        if "name" not in entry:
            problems.append(f"--group{num}-sequences has no matching --group{num}-name")
            continue
        if "sequences" not in entry:
            problems.append(f"--group{num}-name has no matching --group{num}-sequences")
            continue
        name = entry["name"].strip()
        if name in groups:
            problems.append(f"group name {name!r} is used more than once")
            continue
        groups[name] = parse_sequence_list(entry["sequences"])
    return rest, groups, problems


GROUPS_EPILOG = """\
groups:
  At least two groups are required. Members are full FASTA headers. Give them
  in one of three ways:

  --groups-file FILE   a table (.xlsx first sheet, .csv, .tsv or .txt) with
                       one column per group, group names in row 1 and members
                       below
  --config FILE        a JSON file with "groups_file": "FILE" or
                       "groups": {"name": ["header", ...], ...}; its other
                       keys are the option names with underscores
                       (e.g. "cons_win_len": 3, "no_normalize": true). With
                       --config, every option except --outdir is read from
                       the file; command-line values are ignored. A
                       data/run_parameters.json from an earlier run works too.
  --groupN-name NAME --groupN-sequences "h1,h2,..."
                       one pair per group (N = 1, 2, ...); members separated
                       by commas or newlines

example:
  evoguide-groupsim alignment.fasta --groups-file groups.csv --outdir results
"""


def _main():
    parser = argparse.ArgumentParser(
        description="GroupSim analysis: score alignment positions that "
                    "distinguish two or more groups of sequences, and write "
                    "interactive HTML dashboards.",
        epilog=GROUPS_EPILOG,
        formatter_class=HelpFormatter,
    )
    add_version_argument(parser)

    # Required arguments
    parser.add_argument("fasta", type=Path, help="Input FASTA alignment file")

    # Secure config file option (recommended)
    parser.add_argument(
        "--config",
        type=Path,
        help="JSON file with the groups and options (see 'groups' below)"
    )

    # Optional arguments (legacy support)
    parser.add_argument(
        "--groups-file",
        type=Path,
        help="Groups table (.xlsx, .csv, .tsv or .txt): one column per group, "
             "group names in row 1 (see 'groups' below)"
    )
    parser.add_argument(
        "--ref-name",
        help="Header of the reference sequence, used for the ref_index column "
             "and --ref-positions-only (default: first sequence)"
    )
    parser.add_argument(
        "--skip-2d",
        action="store_true",
        help="Skip the 2D position-pair analysis; its output grows with the "
             "square of the number of columns"
    )
    parser.add_argument(
        "--lowercase",
        choices=list(LOWERCASE_POLICIES),
        default="auto",
        help="What lower-case letters and '.' mean: 'insert' removes them as insertions "
             "relative to the query (A3M/A2M), 'residue' upper-cases them, 'auto' works "
             "it out from the file"
    )

    # GroupSim parameters
    gs_group = parser.add_argument_group("GroupSim Parameters")
    gs_group.add_argument(
        "--group-gap-cutoff",
        type=float,
        default=defaults.GROUP_GAP_CUTOFF,
        help="Skip a column when any one group has more than this fraction of gaps"
    )
    gs_group.add_argument(
        "--column-gap-cutoff",
        type=float,
        default=defaults.COLUMN_GAP_CUTOFF,
        help="Skip a column when more than this fraction of all sequences, "
             "including ones in no group, have a gap there"
    )
    gs_group.add_argument(
        "--cons-win-len",
        type=int,
        default=defaults.CONS_WIN_LEN,
        help="Half-width of the conservation window: each score is blended "
             "with the mean conservation of up to this many scored columns on "
             "each side (0 disables the window)"
    )
    gs_group.add_argument(
        "--lamb",
        type=float,
        default=defaults.LAMB,
        help="Weight of a column's own score in the window blend: "
             "final = lamb * score + (1 - lamb) * window conservation; "
             "1 ignores the window"
    )
    gs_group.add_argument(
        "--max-position",
        type=int,
        help=argparse.SUPPRESS,  # deprecated: never had any effect
    )
    gs_group.add_argument(
        "--no-normalize",
        action="store_true",
        help="Report raw 1D and 2D scores instead of rescaling them to 0-1 "
             "(min-max) before the conservation window"
    )
    gs_group.add_argument(
        "--ref-positions-only",
        action="store_true",
        help="Drop results at columns where the reference has a gap, in the 1D "
             "and 2D tables. Columns are removed after scoring, so the "
             "conservation window still uses them"
    )
    gs_group.add_argument(
        "--scoring-method",
        choices=["mod", "original"],
        default=defaults.SCORING_METHOD,
        help="1D scoring variant. original: Capra & Singh (2008) GroupSim, "
             "mean within-group minus mean between-group similarity (scaled by "
             "the column's non-gap fraction unless gaps are scored). mod: that "
             "score times the largest Jensen-Shannon divergence between any "
             "two groups"
    )
    gs_group.add_argument(
        "--similarity-matrix",
        choices=["default", "blosum62"],
        default=defaults.SIMILARITY_MATRIX,
        help="Amino acid similarity matrix for 1D scoring: 'default' is identity, "
             "'blosum62' is BLOSUM62. Used by both scoring methods; 2D scoring "
             "always uses identity"
    )
    gs_group.add_argument(
        "--include-gaps-in-scoring",
        action="store_true",
        help="Treat gaps as a residue type when scoring 1D columns"
    )

    # Output
    parser.add_argument(
        "--outdir",
        type=Path,
        default=Path("groupsim_output"),
        help="Output directory for results"
    )

    # The --groupN-* flags have numbered names argparse cannot declare: take
    # them out first, then parse the rest strictly so typos are reported.
    rest, flag_groups, problems = extract_group_args(sys.argv[1:])
    args = parser.parse_args(rest)
    if problems:
        parser.error("; ".join(problems))

    if args.config and flag_groups:
        parser.error("--groupN-name/--groupN-sequences cannot be combined with --config; "
                     "put \"groups\" or \"groups_file\" in the config file instead")
    if args.config and args.groups_file:
        parser.error("--groups-file cannot be combined with --config; "
                     "put \"groups_file\" in the config file instead")

    if args.config:

        with open(args.config) as f:
            config_data = config_options(json.load(f))

        # Extract all parameters from JSON
        groups_file = config_data.get('groups_file')
        if groups_file:
            groups_file = Path(groups_file)
            groups = parse_groups_file(groups_file)
        else:
            groups = config_data.get('groups', {})
        ref_name = config_data.get('ref_name')
        skip_2d = config_data.get('skip_2d', False)
        group_gap_cutoff = config_data.get('group_gap_cutoff', defaults.GROUP_GAP_CUTOFF)
        column_gap_cutoff = config_data.get('column_gap_cutoff', defaults.COLUMN_GAP_CUTOFF)
        cons_win_len = config_data.get('cons_win_len', defaults.CONS_WIN_LEN)
        lamb = config_data.get('lamb', defaults.LAMB)
        max_position = config_data.get('max_position')
        include_gaps_in_scoring = bool(config_data.get('include_gaps_in_scoring', False))
        normalize_scores = not config_data.get('no_normalize', False)
        ref_positions_only = config_data.get('ref_positions_only', False)
        lowercase = config_data.get('lowercase', 'auto')
        scoring_method = config_data.get('scoring_method', defaults.SCORING_METHOD)
        similarity_matrix = config_data.get('similarity_matrix', defaults.SIMILARITY_MATRIX)

    else:
        # Groups from --groups-file, or from --groupN-name/--groupN-sequences
        groups = flag_groups
        groups_file = args.groups_file
        if args.groups_file:
            if groups:
                parser.error("--groups-file cannot be combined with --groupN-name/--groupN-sequences")
            groups = parse_groups_file(args.groups_file)

        # Use command line arguments
        ref_name = args.ref_name
        skip_2d = args.skip_2d
        group_gap_cutoff = args.group_gap_cutoff
        column_gap_cutoff = args.column_gap_cutoff
        cons_win_len = args.cons_win_len
        lamb = args.lamb
        max_position = args.max_position
        lowercase = args.lowercase
        include_gaps_in_scoring = args.include_gaps_in_scoring
        normalize_scores = not args.no_normalize
        ref_positions_only = args.ref_positions_only
        scoring_method = args.scoring_method
        similarity_matrix = args.similarity_matrix

    if len(groups) < 2:
        parser.error("At least two groups are required")

    if max_position is not None:
        print("Warning: --max-position / max_position is deprecated and has no effect.", file=sys.stderr)
    if scoring_method not in ("mod", "original"):
        parser.error(f"scoring_method must be 'mod' or 'original', not {scoring_method!r}")
    if similarity_matrix not in ("default", "blosum62"):
        parser.error(f"similarity_matrix must be 'default' or 'blosum62', not {similarity_matrix!r}")
    if lowercase not in LOWERCASE_POLICIES:
        parser.error(f"lowercase must be one of {', '.join(LOWERCASE_POLICIES)}, not {lowercase!r}")

    # Create configuration
    config = AnalysisConfig(
        group_gap_cutoff=group_gap_cutoff,
        column_gap_cutoff=column_gap_cutoff,
        cons_win_len=cons_win_len,
        lamb=lamb,
        normalize_scores=normalize_scores,
        ref_positions_only=ref_positions_only,
        include_gaps_in_scoring=include_gaps_in_scoring,
        scoring_method=scoring_method,
        similarity_matrix=similarity_matrix,
    )

    # Create and run pipeline
    pipeline = GroupSimPipeline(
        fasta_file=args.fasta,
        groups=groups,
        output_dir=args.outdir,
        config=config,
        ref_seq=ref_name,
        skip_2d=skip_2d,
        lowercase=lowercase,
        groups_file=groups_file,
    )

    print(generator())
    pipeline.run()


def main():
    run_cli(_main)


if __name__ == "__main__":
    main()
