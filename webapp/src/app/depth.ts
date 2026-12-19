// Neff/L badge with an explanatory tooltip, for the preview and results lines.
// The coevolution report shows the same record in coevo_template.html.
import type { AlignmentDepth } from "../engine/protocol";

const esc = (v: unknown) =>
  String(v).replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" })[c]!);
const fmt = (x: number, digits: number) =>
  x.toLocaleString(undefined, { minimumFractionDigits: digits, maximumFractionDigits: digits });
const pct = (x: number) => `${Math.round(x * 100)}%`;
/** Neff/L: two decimals, but never a bare "0.00" for a small ratio. */
const ratio = (x: number) => (x >= 1 || x === 0 ? fmt(x, 2) : x.toPrecision(2));

const LABEL = { low: "low", moderate: "moderate", good: "good" } as const;

let tipCount = 0;

/** Keep a tooltip inside the window: it is anchored to the "?", which can sit near an edge. */
function clampTip(help: HTMLElement) {
  const tip = help.querySelector<HTMLElement>(".depth-tip");
  if (!tip) return;
  tip.style.left = "";
  const margin = 8;
  const r = tip.getBoundingClientRect(); // laid out even while hidden
  let shift = 0;
  if (r.right > window.innerWidth - margin) shift = window.innerWidth - margin - r.right;
  if (r.left + shift < margin) shift = margin - r.left;
  if (shift) tip.style.left = `${parseFloat(getComputedStyle(tip).left) + shift}px`;
  // Keep the arrow under the "?" after a shift.
  const help_r = help.getBoundingClientRect();
  const arrow = help_r.left + help_r.width / 2 - (r.left + shift) - 5;
  tip.style.setProperty("--arrow", `${Math.min(Math.max(arrow, 10), r.width - 20)}px`);
}

/** Call once: positions depth tooltips as they are about to be shown. */
export function initDepthTooltips() {
  const handle = (e: Event) => {
    const help = (e.target as HTMLElement | null)?.closest?.<HTMLElement>(".depth-help");
    if (help) clampTip(help);
  };
  document.addEventListener("pointerover", handle);
  document.addEventListener("focusin", handle);
}

/** One-sentence warning for a shallow alignment, or null when Neff/L ≥ reliable_min. */
export function depthWarning(d: AlignmentDepth): string | null {
  if (d.level === "low")
    return `Neff/L is ${ratio(d.neff_per_l)}, below ${d.usable_min}: too few effective sequences for reliable coevolution; most predicted pairs are likely noise. Add more diverse sequences.`;
  if (d.level === "moderate")
    return `Neff/L is ${ratio(d.neff_per_l)}, below ${d.reliable_min}: top-ranked pairs are informative, but weaker pairs and individual couplings are less reliable.`;
  return null;
}

/** Inline HTML: a coloured Neff/L chip and a "?" that explains the number on hover or focus. */
export function depthBadge(d: AlignmentDepth): string {
  const id = `depth-tip-${++tipCount}`;
  const row = (key: AlignmentDepth["level"], range: string, text: string) =>
    `<span class="depth-scale-row depth-${key}${d.level === key ? " current" : ""}"><span>${range}</span><span>${text}</span></span>`;
  const extra =
    d.modeled_columns > d.reference_length
      ? ` That is more than the reference has residues (reference filtering is off), so N<sub>eff</sub> per modeled column is lower: ${fmt(d.neff / d.modeled_columns, 2)}.`
      : "";
  return (
    `<span class="depth depth-${d.level}">` +
    `<span class="depth-chip">N<sub>eff</sub>/L <b>${ratio(d.neff_per_l)}</b> · ${LABEL[d.level]}</span>` +
    `<span class="depth-help" tabindex="0" role="button" aria-label="What is Neff/L?" aria-describedby="${id}">?` +
    `<span class="depth-tip" id="${id}" role="tooltip">` +
    `<strong class="depth-tip-title">Alignment depth: N<sub>eff</sub>/L</strong>` +
    `<span class="depth-formula">N<sub>eff</sub>/L = ${fmt(d.neff, 1)} / ${d.reference_length.toLocaleString()} = ${ratio(d.neff_per_l)}</span>` +
    `<span class="depth-term">N<sub>eff</sub>, effective number of sequences</span>` +
    `<span class="depth-def">Each of the ${d.n_sequences.toLocaleString()} sequences gets weight 1/m, where m is the number of sequences (itself included) at ≥ ${pct(d.eff_cutoff)} identity to it over the columns with &lt; ${pct(d.gap_cutoff)} gaps. N<sub>eff</sub> is the sum of the weights, so a cluster of near-identical sequences counts about once.</span>` +
    `<span class="depth-term">L, reference length</span>` +
    `<span class="depth-def">Residues in the reference sequence <em>${esc(d.reference)}</em>, gaps not counted: ${d.reference_length.toLocaleString()}. GREMLIN modeled ${d.modeled_columns.toLocaleString()} alignment columns.${extra}</span>` +
    `<span class="depth-def">GREMLIN fits a 20×20 coupling matrix for every pair of positions, so the number of parameters grows with L². N<sub>eff</sub>/L measures how much independent sequence data backs each position.</span>` +
    `<span class="depth-scale">` +
    row("low", `&lt; ${d.usable_min}`, "Too shallow: few pairs stand out from noise.") +
    row("moderate", `${d.usable_min}–${d.reliable_min}`, "Usable: top-ranked contacts are informative.") +
    row("good", `≥ ${d.reliable_min}`, "Reliable couplings.") +
    `</span>` +
    `<span class="depth-refs">Thresholds: Kamisetty et al., PNAS 2013; Ovchinnikov et al., eLife 2014. They are usually quoted for sequence weighting at 80% identity; a higher identity cutoff gives a somewhat larger N<sub>eff</sub>.</span>` +
    `</span></span></span>`
  );
}
