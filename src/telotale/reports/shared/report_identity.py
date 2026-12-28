"""Compatible report-path API; persisted output locations are owned by storage."""
from telotale.storage.output_paths import (
    result_run_label,
    dashboard_filename,
    report_directory,
    report_workbook_candidates,
    summary_dashboard_path,
)

__all__ = ['result_run_label', 'dashboard_filename', 'report_directory', 'report_workbook_candidates', 'summary_dashboard_path']
