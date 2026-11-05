"""
Top-level CLI entry point for cellarium-cas.

Usage:
    cellarium-cas annotate [OPTIONS]
    cellarium-cas postprocess [OPTIONS]
"""

import click

from cellarium.cas.cli.annotate import annotate_command
from cellarium.cas.cli.postprocess import postprocess_command


@click.group()
def cli() -> None:
    """Cellarium Cell Annotation Service (CAS) command-line interface."""


cli.add_command(annotate_command)
cli.add_command(postprocess_command)
