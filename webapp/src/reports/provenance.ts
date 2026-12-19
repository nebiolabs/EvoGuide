// data/run_parameters.json and the "EvoGuide X.Y.Z" label: what produced a
// report folder. Same record as the CLI (src/evoguide/_provenance.py): the keys
// of `parameters` are the CLI option names, so the object is a valid --config file.
import type { CoevoOptions, GroupSimOptions } from "../engine/protocol";

export const EVOGUIDE_VERSION = __EVOGUIDE_VERSION__;

/** Label for generated pages (CLI: "EvoGuide X.Y.Z (command line)"). */
export const GENERATED_BY = `EvoGuide ${EVOGUIDE_VERSION} (web app)`;

/** What a coevolution run was given, for its run record. */
export interface CoevoRun {
  alignmentName: string;
  structureName: string | null;
  /** `--structure-chain`: a chain ID, or null for all chains. */
  structureChain: string | null;
  structureMinSep: number;
  options: CoevoOptions;
}

/** What a GroupSim run was given, for its run record. */
export interface GroupSimRun {
  alignmentName: string;
  /** The groups table loaded, if any (the groups themselves are always recorded). */
  groupsFile: string | null;
  groups: [string, string[]][];
  options: GroupSimOptions;
}

const record = (tool: string, inputs: Record<string, string | null>, parameters: Record<string, unknown>) =>
  JSON.stringify({ tool, evoguide_version: EVOGUIDE_VERSION, inputs, parameters }, null, 1);

/** Coupling options are chosen when the report is downloaded (CLI `--couplings*`). */
export function coevoRunParameters(run: CoevoRun, couplings: { mode: string; topK: number; json: boolean }): string {
  const o = run.options;
  return record(
    "evoguide-coevo",
    { alignment: run.alignmentName, structure: run.structureName },
    {
      lowercase: o.lowercase,
      ref_name: o.reference,
      gap_cutoff: o.gapCutoff,
      eff_cutoff: o.effCutoff,
      lam_v: o.lamV,
      lam_w: o.lamW,
      opt_iter: o.iterations,
      opt_rate: o.learningRate,
      min_sep: o.minSep,
      filter_on_ref: o.filterOnRef,
      generate_pairwise: o.generatePairwise,
      structure_chain: run.structureChain ?? "all",
      structure_min_sep: run.structureMinSep,
      couplings: couplings.mode,
      couplings_topk: couplings.topK,
      couplings_json: couplings.json,
    },
  );
}

export function groupsimRunParameters(run: GroupSimRun): string {
  const o = run.options;
  return record(
    "evoguide-groupsim",
    { alignment: run.alignmentName, groups_file: run.groupsFile },
    {
      lowercase: o.lowercase,
      ref_name: o.reference,
      skip_2d: o.skip2d,
      group_gap_cutoff: o.groupGapCutoff,
      column_gap_cutoff: o.columnGapCutoff,
      cons_win_len: o.consWinLen,
      lamb: o.lamb,
      no_normalize: !o.normalize,
      ref_positions_only: o.refPositionsOnly,
      include_gaps_in_scoring: o.includeGaps,
      scoring_method: o.method,
      similarity_matrix: o.matrix,
      groups: Object.fromEntries(run.groups),
    },
  );
}
