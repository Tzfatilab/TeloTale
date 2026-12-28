"""Readable run identity for standalone report headers and filenames."""
from pathlib import Path
import re

RECALCULATED_FOLDER = "Recalculated results"


def result_run_label(results):
    root = Path(results)
    return root.parent.name if root.name.lower() == 'results' else root.name


def dashboard_filename(label, *, summary=False):
    name = re.sub(r'[<>:"/\\|?*\x00-\x1f]', '_', str(label)).strip(' .')[:120].rstrip(' .') or 'Run'
    return ('Dashboard_Summary_' if summary else 'Dashboard_') + name + '.html'


def report_directory(results):
    """Keep final HTML, Excel and PDF together directly in the results folder."""
    return Path(results)


def report_workbook_candidates(results):
    """Find current report workbooks first, retaining older and staged layouts.

    Only known filenames are considered, including older NanoTel and run-level
    report locations. No scan of parent folders or sibling runs is performed.
    """
    root = Path(results)
    output = report_directory(root)
    legacy_run = root.parent if root.name.lower() == 'results' else root
    return list(dict.fromkeys((output / 'nanotel_results.xlsx',
                              output / 'nanotel_summary.xlsx',
                              root / 'nanotel/nanotel_results.xlsx',
                              legacy_run / 'nanotel_results.xlsx',
                              legacy_run / 'nanotel_summary.xlsx',
                              root / 'reports/post_analysis_sources/nanotel_summary.xlsx')))


def summary_dashboard_path(results):
    return report_directory(results) / dashboard_filename(result_run_label(results), summary=True)
