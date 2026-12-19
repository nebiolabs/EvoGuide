"""What produced an output folder: the EvoGuide version and the options used.

Every run writes ``data/run_parameters.json``::

    {"tool": "evoguide-coevo", "evoguide_version": "...",
     "inputs": {"alignment": "aln.fasta", ...},
     "parameters": {...}}

``inputs`` holds file names without their folders, and nothing in the file
depends on when or where the tool ran, so the same inputs and options give the
same file. ``parameters`` uses the option names with underscores and is a valid
``--config`` file for the same tool. The web app writes the same record
(``webapp/src/reports/provenance.ts``).
"""

import json
from pathlib import Path

from . import __version__

RUN_PARAMETERS = "run_parameters.json"


def generator(source="command line"):
    """Label for generated pages, e.g. ``EvoGuide 1.0.0 (command line)``."""
    return f"EvoGuide {__version__} ({source})"


def file_name(path):
    """File name without its folder, or None."""
    return Path(path).name if path else None


def write_run_parameters(data_dir, tool, inputs, parameters):
    """Write ``data_dir/run_parameters.json``; returns its path."""
    record = {
        "tool": tool,
        "evoguide_version": __version__,
        "inputs": inputs,
        "parameters": parameters,
    }
    path = Path(data_dir) / RUN_PARAMETERS
    path.write_text(json.dumps(record, indent=1, ensure_ascii=False), encoding="utf-8")
    return path


def config_options(data):
    """The options in a ``--config`` JSON object.

    A ``run_parameters.json`` record is accepted too: its ``parameters`` are used.
    """
    if (
        isinstance(data, dict)
        and "evoguide_version" in data
        and isinstance(data.get("parameters"), dict)
    ):
        return data["parameters"]
    return data
