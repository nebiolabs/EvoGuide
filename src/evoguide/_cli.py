"""Shared argparse pieces for the EvoGuide command-line tools."""

import argparse
import sys

from . import __version__


class HelpFormatter(argparse.ArgumentDefaultsHelpFormatter, argparse.RawDescriptionHelpFormatter):
    """Show each option's default and keep the description's and epilog's line breaks.

    Flags (default False) and options without a default (None) show none: their
    help text says what happens when they are left out.
    """

    def _get_help_string(self, action):
        if action.default is None or action.default is False:
            return action.help
        return super()._get_help_string(action)


def add_version_argument(parser):
    """Add ``--version``, which prints ``<prog> <version>`` and exits."""
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")


def run_cli(main):
    """Call ``main()``; report input errors (bad values, unreadable files) without a traceback.

    Other exceptions are bugs, and keep their traceback.
    """
    try:
        main()
    except (ValueError, OSError) as e:
        print(f"ERROR: {e}", file=sys.stderr)
        raise SystemExit(1) from None
