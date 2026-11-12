// Minimal .xlsx reader for groups files: returns the rows of the active sheet as
// strings (what openpyxl's `iter_rows(values_only=True)` + `str()` gives the CLI).
import { strFromU8, unzipSync } from "fflate";

const NS_REL = "http://schemas.openxmlformats.org/officeDocument/2006/relationships";

function colIndex(ref: string): number {
  let n = 0;
  for (const ch of ref.replace(/\d+$/, "")) n = n * 26 + (ch.charCodeAt(0) - 64);
  return n - 1;
}

function textOf(el: Element | null | undefined): string {
  if (!el) return "";
  // Shared/inline strings may be split into rich-text runs (<r><t>…</t></r>).
  const ts = el.getElementsByTagName("t");
  if (ts.length === 0) return el.textContent ?? "";
  return Array.from(ts).map((t) => t.textContent ?? "").join("");
}

/** Python `str()` of the number openpyxl returns (int when integral). */
function numberText(v: string): string {
  const x = Number(v);
  if (!Number.isFinite(x)) return v;
  if (Number.isInteger(x) && !/[.eE]/.test(v)) return String(x);
  return Number.isInteger(x) ? `${x}.0` : String(x);
}

export function readXlsxRows(bytes: Uint8Array): string[][] {
  const files = unzipSync(bytes);
  const xml = (path: string) => {
    const f = files[path];
    return f ? new DOMParser().parseFromString(strFromU8(f), "application/xml") : null;
  };
  const workbook = xml("xl/workbook.xml");
  if (!workbook) throw new Error("Not a valid .xlsx file (xl/workbook.xml missing).");
  const sheets = Array.from(workbook.getElementsByTagName("sheet"));
  if (!sheets.length) throw new Error("The workbook has no sheets.");
  const view = workbook.getElementsByTagName("workbookView")[0];
  const active = Number(view?.getAttribute("activeTab") ?? 0) || 0;
  const sheet = sheets[Math.min(active, sheets.length - 1)];
  const rid = sheet.getAttributeNS(NS_REL, "id") ?? sheet.getAttribute("r:id");
  const rels = xml("xl/_rels/workbook.xml.rels");
  let target = "worksheets/sheet1.xml";
  for (const rel of Array.from(rels?.getElementsByTagName("Relationship") ?? [])) {
    if (rel.getAttribute("Id") === rid) target = rel.getAttribute("Target") ?? target;
  }
  const sheetPath = target.startsWith("/") ? target.slice(1) : `xl/${target}`;
  const sheetXml = xml(sheetPath);
  if (!sheetXml) throw new Error(`Worksheet ${sheetPath} not found in the workbook.`);

  const shared = Array.from(xml("xl/sharedStrings.xml")?.getElementsByTagName("si") ?? []).map((si) => textOf(si));
  const rows: string[][] = [];
  for (const rowEl of Array.from(sheetXml.getElementsByTagName("row"))) {
    const r = Number(rowEl.getAttribute("r") ?? rows.length + 1) - 1;
    const row: string[] = [];
    for (const c of Array.from(rowEl.getElementsByTagName("c"))) {
      const ref = c.getAttribute("r");
      const idx = ref ? colIndex(ref) : row.length;
      const t = c.getAttribute("t");
      const v = c.getElementsByTagName("v")[0]?.textContent ?? "";
      let value = "";
      if (t === "s") value = shared[Number(v)] ?? "";
      else if (t === "inlineStr") value = textOf(c.getElementsByTagName("is")[0]);
      else if (t === "str" || t === "e") value = v;
      else if (t === "b") value = v === "1" ? "True" : "False";
      else if (v !== "") value = numberText(v);
      while (row.length < idx) row.push("");
      row[idx] = value;
    }
    while (rows.length < r) rows.push([]);
    rows[r] = row;
  }
  return rows;
}

/** Rows -> TSV with csv-module quoting, for the engine's groups parser. */
export function rowsToTsv(rows: string[][]): string {
  const q = (s: string) => (/[\t"\r\n]/.test(s) ? `"${s.replaceAll('"', '""')}"` : s);
  return rows.map((r) => r.map(q).join("\t")).join("\n");
}
