"""Shared argparse pieces for the EvoGuide command-line tools."""

import argparse


class HelpFormatter(argparse.ArgumentDefaultsHelpFormatter, argparse.RawDescriptionHelpFormatter):
    """Show each option's default and keep the description's and epilog's line breaks.

    Flags (default False) and options without a default (None) show none: their
    help text says what happens when they are left out.
    """

    def _get_help_string(self, action):
        if action.default is None or action.default is False:
            return action.help
        return super()._get_help_string(action)
