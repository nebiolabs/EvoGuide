"""Helpers shared by the HTML report generators."""

import json


def script_json(value, **kwargs):
    """JSON for embedding inside a ``<script>`` element.

    ``<`` is written as ``\\u003c`` so text such as ``</script>`` or ``<!--`` in a
    FASTA header, group name or CSV field cannot end the script early. U+2028 and
    U+2029 are escaped as well, since older JavaScript engines treat them as line
    breaks inside string literals. The browser engine does the same
    (``webapp/src/reports/generators.ts``, ``scriptJson``).
    """
    kwargs.setdefault("ensure_ascii", False)
    return escape_script_text(json.dumps(value, **kwargs))


def escape_script_text(json_text):
    """Apply the ``script_json`` escapes to JSON text that is already serialised."""
    return (
        json_text.replace("<", "\\u003c")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )


__all__ = ["script_json", "escape_script_text"]
