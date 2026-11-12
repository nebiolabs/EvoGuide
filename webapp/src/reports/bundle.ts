// Assemble report pages (in-app tabs) and CLI-style output folders (zip).
import { Zip, ZipDeflate, strToU8 } from "fflate";
import type { CoevoResult, GroupSimResult } from "../engine/protocol";
import { CouplingStore } from "./couplings";
import {
  coevoNavigation,
  covarianceDashboard,
  groupsim1dDashboard,
  groupsim2dDashboard,
  groupsimBuilderDashboard,
  groupsimNavigation,
  networkDashboard,
  pairsDashboard,
  parseFastaForReport,
  singleSiteDashboard,
} from "./generators";

export interface ReportPage {
  /** Tab label. */
  label: string;
  /** File name inside the CLI output folder. */
  file: string;
  /** HTML for the in-app view (built on first use). */
  html: () => string;
}

export interface Report {
  pages: ReportPage[];
  /** Files written to `data/` by the CLI (name -> text). */
  data: Map<string, string>;
  /** Build the downloadable folder; `includeCouplings` embeds the large coupling JSON. */
  zip: (includeCouplings: boolean, onProgress?: (fraction: number) => void) => Promise<Blob>;
}

const PROVIDER = "(window.parent && window.parent.__evoguideCouplings ? window.parent.__evoguideCouplings() : null)";

declare global {
  interface Window {
    __evoguideCouplings?: () => unknown;
  }
}

async function zipFiles(entries: [string, () => Iterable<string> | string][], onProgress?: (f: number) => void): Promise<Blob> {
  const parts: Uint8Array[] = [];
  const done = new Promise<void>((resolve, reject) => {
    const zip = new Zip((err, chunk, final) => {
      if (err) reject(err);
      else {
        parts.push(chunk);
        if (final) resolve();
      }
    });
    (async () => {
      for (let k = 0; k < entries.length; k++) {
        const [name, content] = entries[k];
        const file = new ZipDeflate(name, { level: 6 });
        zip.add(file);
        const value = content();
        if (typeof value === "string") file.push(strToU8(value), true);
        else {
          let previous: string | null = null;
          for (const chunk of value) {
            if (previous !== null) file.push(strToU8(previous));
            previous = chunk;
            await new Promise((r) => setTimeout(r)); // keep the page responsive
          }
          file.push(strToU8(previous ?? ""), true);
        }
        onProgress?.((k + 1) / entries.length);
      }
      zip.end();
    })().catch(reject);
  });
  await done;
  return new Blob(parts as BlobPart[], { type: "application/zip" });
}

export function coevoReport(result: CoevoResult, fastaText: string, structureName: string | null, referenceName: string | null): Report {
  const couplings = new CouplingStore(result.couplings);
  window.__evoguideCouplings = () => couplings.gremlinData();
  const data = new Map<string, string>();
  data.set("alignment.fasta", fastaText);
  data.set("coevolution_contacts.csv", result.contactsCsv);
  if (result.distances) data.set("structure_distances.csv", result.distances);
  if (result.pairs) {
    data.set("pairs_pairs_all_nonref.csv", result.pairs.none);
    data.set("pairs_pairs_position_filtered.csv", result.pairs.excludeRef);
    data.set("pairs_pairs_fully_filtered.csv", result.pairs.excludeBoth);
  }
  const fastaName = "alignment.fasta";
  const covariance = () => covarianceDashboard(result.contactsCsv, fastaText, { csv: "coevolution_contacts.csv", fasta: fastaName });
  const network = () =>
    networkDashboard(result.contactsCsv, result.distances ?? null, {
      contacts: "coevolution_contacts.csv",
      distances: result.distances ? "structure_distances.csv" : null,
    });
  const pairs = result.pairs
    ? () => {
        const f = parseFastaForReport(fastaText);
        return pairsDashboard(result.pairs!, f, {
          fasta: fastaName,
          nonref: "pairs_pairs_all_nonref.csv",
          pf: "pairs_pairs_position_filtered.csv",
          ff: "pairs_pairs_fully_filtered.csv",
        });
      }
    : null;
  const builder = () => groupsimBuilderDashboard(fastaText, referenceName);

  const pages: ReportPage[] = [
    { label: "Coevolution", file: "coevo_dashboard.html", html: covariance },
    { label: "Network", file: "network.html", html: network },
    { label: "Single Site", file: "single_site_dashboard.html", html: () => singleSiteDashboard(fastaText, fastaName, { expression: PROVIDER }) },
  ];
  if (pairs) pages.push({ label: "Pairs", file: "pairs_dashboard.html", html: pairs });
  pages.push({ label: "GroupSim", file: "groupsim_builder.html", html: builder });
  void structureName;

  const zip = (includeCouplings: boolean, onProgress?: (f: number) => void) => {
    const entries: [string, () => Iterable<string> | string][] = [];
    for (const [name, text] of data) entries.push([`data/${name}`, () => text]);
    if (includeCouplings) entries.push(["data/gremlin_couplings.json", () => couplings.jsonChunks()]);
    entries.push(["coevo_dashboard.html", covariance]);
    if (pairs) entries.push(["pairs_dashboard.html", pairs]);
    entries.push([
      "single_site_dashboard.html",
      () => singleSiteDashboard(fastaText, fastaName, includeCouplings ? { json: couplings.jsonText() } : undefined),
    ]);
    entries.push(["network.html", network]);
    entries.push(["groupsim_builder.html", builder]);
    entries.push([
      "navigation.html",
      () =>
        coevoNavigation({
          covariance: "coevo_dashboard.html",
          network: "network.html",
          single_site: "single_site_dashboard.html",
          pairs: pairs ? "pairs_dashboard.html" : undefined,
          groupsim: "groupsim_builder.html",
        }),
    ]);
    return zipFiles(entries, onProgress);
  };
  return { pages, data, zip, couplings } as Report & { couplings: CouplingStore };
}

export function groupsimReport(result: GroupSimResult, fastaText: string): Report {
  const data = new Map<string, string>();
  data.set("alignment.fasta", fastaText);
  data.set("groupsim_1d_scores.csv", result.csv1d);
  if (result.csv2d) data.set("groupsim_2d_scores.csv", result.csv2d);
  if (result.csv2dCounts) data.set("groupsim_2d_scores_with_counts.csv", result.csv2dCounts);
  const csvUrl = URL.createObjectURL(new Blob([result.csv1d], { type: "text/csv" }));
  const pages: ReportPage[] = [
    { label: "1D Analysis", file: "groupsim_1d_dashboard.html", html: () => groupsim1dDashboard(result.records1d, result.groupNames, csvUrl) },
  ];
  if (result.csv2dCounts) {
    pages.push({ label: "2D Analysis", file: "groupsim_2d_dashboard.html", html: () => groupsim2dDashboard(result.csv2dCounts!, fastaText) });
  }
  const zip = (_includeCouplings: boolean, onProgress?: (f: number) => void) => {
    const entries: [string, () => string][] = [];
    for (const [name, text] of data) entries.push([`data/${name}`, () => text]);
    entries.push(["groupsim_1d_dashboard.html", () => groupsim1dDashboard(result.records1d, result.groupNames)]);
    const nav: [string, string][] = [["1d_analysis", "groupsim_1d_dashboard.html"]];
    if (result.csv2dCounts) {
      entries.push(["groupsim_2d_dashboard.html", () => groupsim2dDashboard(result.csv2dCounts!, fastaText)]);
      nav.push(["2d_analysis", "groupsim_2d_dashboard.html"]);
    }
    entries.push(["navigation.html", () => groupsimNavigation(nav)]);
    return zipFiles(entries, onProgress);
  };
  return { pages, data, zip };
}
