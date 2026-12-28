#!/usr/bin/env python3
"""
TeloTale - Command-Line Entry Point
==================================

Command-line adapter for the shared TeloTale execution service.

Usage:
    # POD5 workflow (complete pipeline)
    python -m telotale.cli pod5 Trial_75 /path/to/pod5 --organism mouse

    # FASTQ workflow (from MinKNOW output)
    python -m telotale.cli fastq Trial_75 /path/to/fastq --organism mouse --trim-status untrimmed

    # Single process execution
    python -m telotale.cli nanotel Trial_75 /path/to/fastq
    python -m telotale.cli align Trial_75 /path/to/fastq --organism mouse
    python -m telotale.cli post-analysis Trial_75 --no-mapping --no-methylation

    # Show version
    python -m telotale.cli --version
"""

import sys
import argparse

from telotale.infrastructure.configuration.config import APP_NAME
from telotale.infrastructure.system.cancellation import WorkflowCancelled
from telotale.application.context import setup_context  # Retained Python integration entry point.
from telotale.application.execution import run_outcome as execute_run
from telotale.application.cli_requests import from_arguments
from telotale.application.models import RunMode, RunOperation


def _run_command(args, operation=RunOperation.AUTOMATIC, mode=RunMode.NEW):
    request = from_arguments(args, operation, mode)
    outcome = execute_run(request, log_cb=print)
    if outcome.error_details:
        print(outcome.error_details, file=sys.stderr)
    if not outcome.success or mode != RunMode.NEW:
        print(outcome.message)
    return outcome.exit_code


TRIM_STATES = ('trimmed', 'untrimmed')


def cmd_pod5_workflow(args) -> int:
    """Execute the selected operation through the shared application service."""
    return _run_command(args, RunOperation.POD5)


def cmd_fastq_workflow(args) -> int:
    """Execute the selected operation through the shared application service."""
    return _run_command(args, RunOperation.READS)


def cmd_nanotel_only(args) -> int:
    """Execute the selected operation through the shared application service."""
    return _run_command(args, RunOperation.DETECTION)


def cmd_alignment_only(args) -> int:
    """Execute the selected operation through the shared application service."""
    return _run_command(args, RunOperation.ALIGNMENT)


def cmd_post_analysis_only(args) -> int:
    """Execute the selected operation through the shared application service."""
    return _run_command(args, RunOperation.POST_ANALYSIS)


def cmd_reports(args) -> int:
    """Rebuild presentation outputs from saved measurements only."""
    return _run_command(args, mode=RunMode.REPORTS)


def cmd_refilter(args) -> int:
    """Refilter a saved project through the shared execution service."""
    return _run_command(args, mode=RunMode.REFILTER)


def main():
    """Main entry point with argument parsing.

    Inputs:
        None.

    Returns:
        None.
    """
    parser = argparse.ArgumentParser(
        prog='python -m telotale.cli',
        description="TeloTale - Nanopore telomere analysis",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Complete POD5 workflow
  python -m telotale.cli pod5 Trial_75 /data/pod5_files --organism mouse

  # FASTQ workflow (from MinKNOW)
  python -m telotale.cli fastq Trial_75 /data/fastq_pass --organism human --trim-status untrimmed

  # Single processes
  python -m telotale.cli nanotel Trial_75 /data/fastqs
  python -m telotale.cli align Trial_75 /data/fastqs --organism mouse

  # Refilter a saved project
  python -m telotale.cli refilter /data/previous_project --summary-only

  # post-analysis - all three by default
  python -m telotale.cli post-analysis Trial_75

  # post-analysis - selective (use --no-* flags to skip)
  python -m telotale.cli post-analysis Trial_75 --no-mapping --no-methylation  # filtration only
  python -m telotale.cli post-analysis Trial_75 --no-filtration                 # mapping & methylation only
        """
    )

    parser.add_argument('--version', action='version', version=f'{APP_NAME} v2.0')
    parser.add_argument('--config', type=str, help='Path to custom config file')
    parser.add_argument('--output-dir', type=str, help='Base output directory')

    subparsers = parser.add_subparsers(dest='command', help='Workflow command')
    subparsers.required = True

    # POD5 workflow
    parser_pod5 = subparsers.add_parser(
        'pod5',
        help='Run POD5 workflow (basecall -> demux -> NanoTel -> optional mapping -> reports)'
    )
    parser_pod5.add_argument('trial_name', help='Trial name (e.g., Trial_75)')
    parser_pod5.add_argument('input', help='Path to POD5 input (file or directory)')
    parser_pod5.add_argument('--organism', default=None,
                             help='Reference key from config (e.g. human or reference_custom); default: saved organism')
    parser_pod5.add_argument('--mapping', action=argparse.BooleanOptionalAction, default=False,
                             help='Map subtelomeric queries (default: off)')
    parser_pod5.add_argument('--methylation', action='store_true',
                             help='Analyze modified bases; requires configured modified-base calling and mapping tools')
    parser_pod5.add_argument('--align-during-basecalling', action='store_true',
                             help='Align during basecalling; also enables downstream mapping')
    parser_pod5.set_defaults(func=cmd_pod5_workflow)

    # FASTQ workflow
    parser_fastq = subparsers.add_parser(
        'fastq',
        help='Run FASTQ/BAM workflow (NanoTel -> optional mapping -> filtering and reports)'
    )
    parser_fastq.add_argument('trial_name', help='Trial name (e.g., Trial_75)')
    parser_fastq.add_argument('input', help='Path to FASTQ or BAM input')
    parser_fastq.add_argument('--organism', default=None,
                              help='Reference key from config (e.g. human or reference_custom); default: saved organism')
    parser_fastq.add_argument('--mapping', action=argparse.BooleanOptionalAction, default=True,
                              help='Map unmapped input (default: on); compatible mapped BAMs are reused even with --no-mapping')
    parser_fastq.add_argument('--has-methylation', action='store_true',
                              help='BAM input contains modified-base tags; unmapped BAMs are aligned before methylation')
    parser_fastq.add_argument('--bam-is-aligned', action='store_true',
                              help='Legacy alignment hint; actual BAM mapping/reference state is always verified')
    parser_fastq.add_argument('--trim-status', choices=TRIM_STATES, default=None,
                              help='Were adapters/barcodes trimmed from the reads? Sets the telomere-start '
                                   'filter (untrimmed: 134 bp by default). Default: detected from the reads, '
                                   'else the saved config value')
    parser_fastq.set_defaults(func=cmd_fastq_workflow)

    # NanoTel only
    parser_nanotel = subparsers.add_parser(
        'nanotel',
        help='Run NanoTel directly on barcode BAM/FASTQ inputs; Summary mode also filters and publishes reports'
    )
    parser_nanotel.add_argument('trial_name', help='Trial name')
    parser_nanotel.add_argument('input', help='BAM/FASTQ barcode folder, input root or named file')
    parser_nanotel.add_argument('--trim-status', choices=TRIM_STATES, default=None,
                                help='Were adapters/barcodes trimmed from the reads? Default: detected '
                                     'from the reads, else the saved config value')
    parser_nanotel.set_defaults(func=cmd_nanotel_only)

    # Alignment only
    parser_align = subparsers.add_parser(
        'align',
        help='Run alignment only'
    )
    parser_align.add_argument('trial_name', help='Trial name')
    parser_align.add_argument('input', help='Path to FASTQ directory')
    parser_align.add_argument('--organism', default=None,
                              help='Reference key from config (e.g. human or reference_custom); default: saved organism')
    parser_align.set_defaults(func=cmd_alignment_only)

    # post-analysis only
    parser_post = subparsers.add_parser(
        'post-analysis', aliases=['r-analysis'],
        help='Run post-analysis only (requires prior NanoTel and/or alignment outputs)'
    )
    parser_post.add_argument('trial_name', help='Trial name')
    parser_post.add_argument('--no-filtration', dest='filtration', action='store_false', default=True,
                          help='Skip NanoTel filtration (default: run filtration)')
    parser_post.add_argument('--no-mapping', dest='mapping', action='store_false', default=True,
                          help='Skip mapping analysis (default: run mapping)')
    parser_post.add_argument('--no-methylation', dest='methylation', action='store_false', default=True,
                          help='Skip methylation analysis (default: run methylation)')
    parser_post.set_defaults(func=cmd_post_analysis_only)

    parser_reports = subparsers.add_parser(
        'reports', help='Rebuild dashboard, Excel and PDF from saved raw or archived results; no analysis')
    parser_reports.add_argument('project', help='Project, results or NanoTel directory; reports are replaced in place')
    parser_reports.set_defaults(func=cmd_reports)

    parser_refilter = subparsers.add_parser(
        'refilter', aliases=['reanalyze'], help='Refilter saved NanoTel results and rebuild reports without new detection or alignment')
    parser_refilter.add_argument('project', help='Original project or results folder')
    parser_refilter.add_argument('--config', default=argparse.SUPPRESS,
                                 help='Workflow config JSON for runtime tools; original detection settings stay locked')
    parser_refilter.add_argument('--output-dir', default=argparse.SUPPRESS,
                                 help='Parent of a new run folder; default: PROJECT/Recalculated results')
    refiltering_mode = parser_refilter.add_mutually_exclusive_group()
    refiltering_mode.add_argument('--summary-only', dest='summary_only', action='store_true')
    refiltering_mode.add_argument('--full', dest='summary_only', action='store_false')
    parser_refilter.set_defaults(summary_only=None, func=cmd_refilter)
    parser_refilter.add_argument('--min-read-length', type=int, help='Minimum total read length in bp; 0 disables this filter')
    parser_refilter.add_argument('--max-telomere-start', type=int, help='Latest telomere start and edge distance in bp')
    parser_refilter.add_argument('--min-density', type=float, help='Minimum repeat density as a fraction, e.g. 0.75')
    parser_refilter.add_argument('--short-telomere-threshold-bp', type=int, help='Short-telomere reporting cutoff in bp')
    parser_refilter.add_argument('--trim-status', choices=['trimmed', 'untrimmed'],
                                 help='Original read trimming state; required only when not recorded')

    # Accept common options before or after the subcommand without replacing
    # values already parsed by the parent parser.
    for command in (parser_pod5, parser_fastq, parser_nanotel, parser_align, parser_post):
        command.add_argument('--config', default=argparse.SUPPRESS, help='Path to workflow config JSON')
        command.add_argument('--output-dir', default=argparse.SUPPRESS, help='Base output directory')
        if command in (parser_nanotel, parser_post):
            command.add_argument('--organism', default=None,
                                 help='Reference key from config; default: saved organism')
        if command is not parser_align:
            mode = command.add_mutually_exclusive_group()
            mode.add_argument('--summary-only', dest='summary_only', action='store_true',
                              help='Write compact dashboard and workbook after filtering')
            mode.add_argument('--full', dest='summary_only', action='store_false',
                              help='Use Full mode (nanotel alone still performs detection only)')
            command.set_defaults(summary_only=None)
            command.add_argument('--include-km', action=argparse.BooleanOptionalAction, default=None,
                                 help='Include KM results; default: saved config setting')

    # Parse arguments
    args = parser.parse_args()

    # Execute command
    try:
        exit_code = args.func(args)
        sys.exit(exit_code)
    except (KeyboardInterrupt, WorkflowCancelled):
        print("\n\nWorkflow interrupted by user")
        sys.exit(130)
    except Exception as e:
        print(f"\n\nERROR: Workflow failed with exception: {e}", file=sys.stderr)
        import traceback
        traceback.print_exc()
        sys.exit(1)


if __name__ == "__main__":
    main()
