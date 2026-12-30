"""HTML generation helpers for the combined GREMLIN dashboards."""

import csv
import io
from html import escape
from pathlib import Path

from .._html import script_json
from ..fasta import parse_fasta_text


def _load_template(path):
    with open(path, encoding="utf-8") as handle:
        return handle.read()


def _write_output(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(content)
    return path


def _inject_before_closing_script(html, injection):
    marker = "</script>"
    idx = html.rfind(marker)
    if idx == -1:
        raise ValueError("Template does not contain a </script> tag for injection")
    return f"{html[:idx]}{injection}\n{marker}{html[idx + len(marker) :]}"


def _inline_d3(html, d3_path):
    """Replace the template's ``<script src="d3.min.js">`` with d3 itself, so reports work offline."""
    tag = '<script src="d3.min.js"></script>'
    if tag not in html:
        raise ValueError(f"Template does not contain {tag}")
    return html.replace(tag, f"<script>\n{_load_template(d3_path)}</script>", 1)


def _parse_fasta(text):
    headers, sequences = parse_fasta_text(text)
    return {
        "headers": headers,
        "sequences": sequences,
    }


def _count_csv_rows(csv_text):
    reader = csv.reader(io.StringIO(csv_text))
    row_count = sum(1 for _ in reader)
    return max(row_count - 1, 0)


def generate_covariance_dashboard(
    template_path,
    csv_text,
    fasta_content,
    filenames,
    output_path,
    depth=None,
):
    """Embed GREMLIN covariance data into the dashboard template.

    ``depth`` is the ``alignment_depth()`` record (Neff/L); the page shows it in a
    banner above the table.
    """

    template = _load_template(template_path)

    fasta_info = _parse_fasta(fasta_content)
    fasta_sequences = fasta_info["sequences"]
    fasta_headers = fasta_info["headers"]
    fasta_name = filenames.get("fasta") or "alignment.fasta"
    fasta_size = len(fasta_content.encode("utf-8"))

    row_count = _count_csv_rows(csv_text)
    csv_name = filenames.get("csv") or "contacts.csv"

    payload = {
        "csvText": csv_text,
        "rowCount": row_count,
        "fasta": {
            "name": fasta_name,
            "headers": fasta_headers,
            "sequences": fasta_sequences,
            "numSequences": len(fasta_sequences),
            "size": fasta_size,
        },
        "csvName": Path(csv_name).name,
        "filenames": filenames,
        "depth": depth,
    }

    injection = f"""

// ===== PRELOADED COVARIANCE DATA =====
const PRELOADED_COVARIANCE = {script_json(payload)};

document.addEventListener('DOMContentLoaded', function preloadCovarianceDashboard() {{
  try {{
    const payload = PRELOADED_COVARIANCE;
    window.__COVARIANCE_PAYLOAD__ = payload;

    const uploadSection = document.querySelector('.file-upload-section');
    if (uploadSection) uploadSection.remove();

    const status = document.getElementById('fastaStatus');
    if (status) {{
      const seqCount = payload.fasta.numSequences;
      const label = seqCount === 1 ? 'sequence' : 'sequences';
      status.textContent = `${{seqCount}} ${{label}} preloaded from ${{payload.fasta.name}}`;
    }}

    if (payload.depth) renderAlignmentDepth(payload.depth);

    const analysisSection = document.getElementById('analysisTypeSection');
    if (analysisSection) analysisSection.style.display = '';

    const analysisSelect = document.getElementById('analysisType');
    if (analysisSelect) analysisSelect.value = 'coevolution';

    const csvText = payload.csvText;
    if (csvText) {{
      displayCSV(csvText);
      csvLoaded = true;
    }}

    window._currentFasta = {{
      name: payload.fasta.name,
      headers: payload.fasta.headers,
      sequences: payload.fasta.sequences,
      size: payload.fasta.size,
      type: 'text/plain'
    }};
    fastaLoaded = true;

    const table = document.querySelector('#tableContainer table');
    const firstRow = table && table.tBodies ? table.tBodies[0].querySelector('tr') : null;
    if (firstRow) {{
      firstRow.classList.add('row-selected');
      firstRow.setAttribute('aria-selected', 'true');
      firstRow.click();
    }} else {{
      const matrixContainer = document.getElementById('matrixContainer');
      if (matrixContainer) matrixContainer.style.display = 'none';
      const frequencyContainer = document.getElementById('frequencyContainer');
      if (frequencyContainer) frequencyContainer.style.display = 'none';
    }}

    const matrixInfo = document.getElementById('matrixInfo');
    if (matrixInfo && payload.rowCount) {{
      const pairsLabel = payload.rowCount === 1 ? 'pair' : 'pairs';
      matrixInfo.insertAdjacentHTML(
        'afterbegin',
        `<p style="margin-bottom:6px;color:#2c3e50"><strong>${{payload.rowCount}}</strong> coevolving ${{pairsLabel}} preloaded from ${{payload.fasta.name}} (${{payload.csvName}}).</p>`
      );
    }}
  }} catch (error) {{
    console.error('Failed to initialise preloaded covariance dashboard:', error);
  }}
}});
"""
    output_html = _inject_before_closing_script(template, injection)
    return _write_output(output_path, output_html)


def generate_pairs_dashboard(
    template_path,
    csv_tables,
    fasta_payload,
    filenames,
    output_path,
):
    """Embed CSV and FASTA data into the common pairs dashboard template."""

    template = _load_template(template_path)

    payload = {
        "csv": csv_tables,
        "fasta": fasta_payload,
        "filenames": filenames,
    }

    injection = f"""

// ===== PRELOADED DASHBOARD DATA =====
const PRELOADED_COMMON_PAIRS = {script_json(payload)};

document.addEventListener('DOMContentLoaded', function preloadCommonPairs() {{
  try {{
    window.__COMMON_PAIRS_PAYLOAD__ = PRELOADED_COMMON_PAIRS;
    const fastaData = PRELOADED_COMMON_PAIRS.fasta;
    const csvData = PRELOADED_COMMON_PAIRS.csv;

    appState.csvData.none = csvData.none;
    appState.csvData.excludeRef = csvData.excludeRef;
    appState.csvData.excludeBoth = csvData.excludeBoth;
    appState.csvLoaded = true;

    appState.fastaData = fastaData;
    appState.fastaLoaded = true;

    const uploadSection = document.querySelector('.file-upload-section');
    if (uploadSection) uploadSection.remove();

    document.querySelectorAll('#fastaStatus, #csvStatus').forEach(el => el.remove());

    const emptyState = document.querySelector('#resultsDisplay .no-data');
    if (emptyState) {{
      emptyState.innerHTML = 'Data preloaded from the GREMLIN pipeline. Select a row to explore pair details.';
    }}

    const controls = document.getElementById('controlsSection');
    if (controls) controls.style.display = 'flex';

    displayFilteredResults('none');
  }} catch (error) {{
    console.error('Failed to initialise preloaded pairs dashboard:', error);
  }}
}});
"""
    output_html = _inject_before_closing_script(template, injection)
    return _write_output(output_path, output_html)


def generate_single_site_dashboard(
    template_path,
    fasta_content,
    fasta_name,
    output_path,
    couplings_payload=None,
):
    """Embed FASTA data into the single site analysis template.

    ``couplings_payload`` is the packed coupling payload as script-safe JSON
    text (``couplings.Couplings.pack_full`` / ``pack_topk``); the page decodes
    it with ``setGremlinCouplings``.
    """

    template = _load_template(template_path)

    payload = {
        "content": fasta_content,
        "filename": fasta_name,
    }

    # Build the optional GREMLIN couplings injection block
    couplings_block = ""
    if couplings_payload:
        couplings_block = f"""

// ===== PRELOADED GREMLIN COUPLING DATA =====
const PRELOADED_GREMLIN_COUPLINGS = {couplings_payload};

document.addEventListener('DOMContentLoaded', function preloadGremlinCouplings() {{
  setGremlinCouplings(PRELOADED_GREMLIN_COUPLINGS);
}});
"""

    injection = f"""

// ===== PRELOADED SINGLE-SITE DATA =====
const PRELOADED_SINGLE_SITE = {script_json(payload)};

// Provide fallbacks for helpers removed during sanitization
if (typeof setupTooltipPositioning !== 'function') {{
  window.setupTooltipPositioning = function() {{
    const positionTooltip = (icon, tooltipWidth) => {{
      const tooltip = icon.querySelector('.help-tooltip') || icon.querySelector('.title-help-tooltip');
      if (!tooltip) return;

      const rect = icon.getBoundingClientRect();
      let left = rect.left + (rect.width / 2) - (tooltipWidth / 2);
      let top = rect.bottom + 10;

      if (left < 10) left = 10;
      if (left + tooltipWidth > window.innerWidth) {{
        left = window.innerWidth - tooltipWidth - 10;
      }}
      if (top + 200 > window.innerHeight) {{
        top = rect.top - 210;
      }}

      tooltip.style.left = `${{left}}px`;
      tooltip.style.top = `${{top}}px`;
      tooltip.style.position = 'fixed';
    }};

    document.querySelectorAll('.help-icon').forEach(icon => {{
      icon.addEventListener('mouseenter', () => positionTooltip(icon, 280));
    }});

    const titleIcon = document.querySelector('.title-help-icon');
    if (titleIcon) {{
      titleIcon.addEventListener('mouseenter', () => positionTooltip(titleIcon, 320));
    }}
  }};
}}

if (typeof setupControls !== 'function') {{
  window.setupControls = function() {{
    const sortDropdown = document.getElementById('sortOrder');
    if (sortDropdown) {{
      sortDropdown.addEventListener('change', function() {{
        displayResults(this.value);
      }});
    }}

    const includeGappedCheckbox = document.getElementById('includeGapped');
    if (includeGappedCheckbox) {{
      includeGappedCheckbox.addEventListener('change', () => {{
        const sortValue = document.getElementById('sortOrder')?.value || 'position';
        displayResults(sortValue);
      }});
    }}

    const showNonGapCheckbox = document.getElementById('showNonGapNonRef');
    if (showNonGapCheckbox) {{
      showNonGapCheckbox.addEventListener('change', () => {{
        const sortValue = document.getElementById('sortOrder')?.value || 'position';
        displayResults(sortValue);
      }});
    }}
  }};
}}

document.addEventListener('DOMContentLoaded', function preloadSingleSite() {{
  try {{
    const fastaText = PRELOADED_SINGLE_SITE.content;
    const parsed = parseFASTA(fastaText);
    fastaData = parsed;

    const uploadSection = document.querySelector('.file-upload-section');
    if (uploadSection) uploadSection.remove();

    const statusBadge = document.getElementById('fastaStatus');
    if (statusBadge) statusBadge.remove();

    const controls = document.getElementById('controlsSection');
    if (controls) controls.style.display = 'flex';

    setupTooltipPositioning?.();
    setupControls?.();

    analyzeSites();
    displayResults('position');
  }} catch (error) {{
    console.error('Failed to initialise preloaded single-site dashboard:', error);
  }}
}});
{couplings_block}"""
    output_html = _inject_before_closing_script(template, injection)
    return _write_output(output_path, output_html)


def generate_navigation(
    output_path,
    pages,
    template_path=None,
    generated_by="",
):
    """Create a navigation shell for the generated dashboards using a template.

    ``generated_by`` labels the tab bar, e.g. "EvoGuide 1.0.0 (command line)".
    """

    if template_path is None:
        template_path = Path(__file__).parent / "templates" / "navigation_template.html"

    if not template_path.exists():
        raise FileNotFoundError(f"Navigation template not found: {template_path}")

    template = _load_template(template_path)

    tab_order = []
    if "covariance" in pages:
        tab_order.append(("Coevolution", pages["covariance"]))
    if "network" in pages:
        tab_order.append(("Network", pages["network"]))
    if "single_site" in pages:
        tab_order.append(("Single Site", pages["single_site"]))
    if "pairs" in pages:
        tab_order.append(("Pairs", pages["pairs"]))
    if "groupsim" in pages:
        tab_order.append(("GroupSim", pages["groupsim"]))

    tab_buttons = "".join(
        f'<button class="tab-button{" active" if idx == 0 else ""}" data-tab="tab{idx}">{label}</button>'
        for idx, (label, _) in enumerate(tab_order)
    )

    tab_contents_parts = []
    for idx, (_, src) in enumerate(tab_order):
        is_first = idx == 0
        active_class = " active" if is_first else ""
        src_attr = f' src="{src}"' if is_first else ""
        tab_contents_parts.append(
            f'<div id="tab{idx}" class="tab-content{active_class}" data-src="{src}"><iframe{src_attr}></iframe></div>'
        )
    tab_contents = "".join(tab_contents_parts)

    html = template.replace("{{TAB_BUTTONS}}", tab_buttons)
    html = html.replace("{{TAB_CONTENTS}}", tab_contents)
    html = html.replace("{{GENERATED_BY}}", escape(generated_by))

    return _write_output(output_path, html)


def generate_network_dashboard(
    template_path,
    contacts_csv_text,
    distances_csv_text,
    filenames,
    output_path,
):
    """Embed d3, coevolution contacts and structure distances into the network dashboard template."""

    template = _inline_d3(_load_template(template_path), Path(template_path).with_name("d3.min.js"))

    payload = {
        "contacts": contacts_csv_text,
        "distances": distances_csv_text,
        "filenames": filenames,
    }

    injection = f"""

// ===== PRELOADED NETWORK DATA =====
const PRELOADED_NETWORK_DATA = {script_json(payload)};

document.addEventListener('DOMContentLoaded', function preloadNetworkData() {{
  try {{
    const payload = PRELOADED_NETWORK_DATA;
    window.__NETWORK_PAYLOAD__ = payload;

    let loadedCount = 0;
    let expectedCount = 0;

    // Load contacts CSV if available
    if (payload.contacts) {{
      expectedCount++;
      try {{
        addDatasetFromCSV(payload.contacts, payload.filenames.contacts || 'contacts.csv');
        loadedCount++;
      }} catch (err) {{
        console.warn('Error loading preloaded contacts CSV:', err);
      }}
    }}

    // Load distances CSV if available
    if (payload.distances) {{
      expectedCount++;
      try {{
        addDatasetFromCSV(payload.distances, payload.filenames.distances || 'distances.csv');
        loadedCount++;
      }} catch (err) {{
        console.warn('Error loading preloaded distances CSV:', err);
      }}
    }}

    // Update status
    if (loadedCount === 0) {{
      updateStatus('Ready. Add CSV files.');
    }} else {{
      const filesList = loadedCount === 1 ? '1 file' : `${{loadedCount}} files`;
      updateStatus(`Auto-loaded ${{filesList}}. Click 'Update All' to visualize or load additional CSV files.`);
    }}
  }} catch (error) {{
    console.error('Failed to initialise preloaded network dashboard:', error);
    updateStatus('Ready. Add CSV files.');
  }}
}});
"""

    output_html = _inject_before_closing_script(template, injection)
    return _write_output(output_path, output_html)


def generate_groupsim_builder_dashboard(
    template_path,
    fasta_content,
    output_path,
    ref_name=None,
):
    """Embed MSA data into the interactive GroupSim builder template.

    The template lets users define sequence groups by residue identity
    at specific reference positions and run GroupSim 1D scoring entirely
    client-side.

    Parameters
    ----------
    template_path : Path-like
        Path to the groupsim_builder_template.html file.
    fasta_content : str
        Raw FASTA alignment text.
    output_path : Path-like
        Where to write the generated HTML dashboard.
    ref_name : str or None
        Header of the reference sequence to auto-select.  If None the
        first sequence in the alignment is used.

    Returns
    -------
    Path
        Path to the written file.
    """
    template = _load_template(template_path)

    fasta_info = _parse_fasta(fasta_content)

    # Validate ref_name if provided
    if ref_name is not None and ref_name not in fasta_info["headers"]:
        raise ValueError(f"Reference sequence '{ref_name}' not found in alignment. ")

    headers_json = script_json(fasta_info["headers"])
    sequences_json = script_json(fasta_info["sequences"])
    ref_name_json = script_json(ref_name)  # null if None

    html = template.replace("{MSA_HEADERS_JSON}", headers_json)
    html = html.replace("{MSA_SEQUENCES_JSON}", sequences_json)
    html = html.replace("{REF_NAME_JSON}", ref_name_json)

    return _write_output(output_path, html)


__all__ = [
    "generate_covariance_dashboard",
    "generate_pairs_dashboard",
    "generate_single_site_dashboard",
    "generate_network_dashboard",
    "generate_groupsim_builder_dashboard",
    "generate_navigation",
]
