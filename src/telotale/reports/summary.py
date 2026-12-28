"""Cancellable, staged Summary publication from completed scientific sources."""
from pathlib import Path
import re
from telotale.contracts.events import PipelineEvent, EventKind, publish_event
from telotale.reports.exports.workbook import NanoTelWorkbookWriter


_STAGES = {
    'dashboard-comparisons': 'Aggregating barcode results',
    'dashboard-length-data': 'Generating plots',
    'dashboard-length-charts': 'Generating plots',
    'dashboard-barcodes': 'Building the dashboard',
    'excel-tables': 'Exporting summary tables',
}


def _summary_progress(callback, check):
    """Adapt existing renderer messages/counts to the shared PipelineEvent contract."""
    callback = callback or (lambda message: None)
    def event(value):
        check()
        publish_event(callback, value)
        check()  # A consumer may request cancellation in response to this event.
    def progress(message):
        check()
        callback(message)
        counts = re.fullmatch(r'Stage progress: ([\w-]+) (\d+)/(\d+) \((.*)\)', message)
        if counts and counts[1] in _STAGES:
            event(PipelineEvent(EventKind.PROGRESS, stage=_STAGES[counts[1]],
                completed=int(counts[2]), total=int(counts[3]), message=counts[4], unit='barcodes'))
        elif message.startswith('Dashboard: operation:'):
            stage = ('Rendering HTML' if 'Assembling' in message or 'Saving' in message else
                     'Building the dashboard' if 'barcode pages' in message else 'Generating plots')
            event(PipelineEvent(EventKind.STAGE, stage=stage, message=message.split(': ', 2)[-1]))
        elif message.startswith(('Excel:', 'PDF:')):
            event(PipelineEvent(EventKind.STAGE, stage='Exporting summary tables', message=message))
        elif message.startswith('Summary: publishing '):
            event(PipelineEvent(EventKind.STAGE, stage='Publishing reports', message=message[9:]))
        check()
    progress.event = event
    return progress


def publish_summary_artifacts(results, nanotel, destination, *, progress=None,
                              check_cancelled=None, run=None, cleanup_sources=True):
    """Build a complete report set before publication, rolling back on cancellation.

    The same service also handles Summary report rebuilds. Recovery retains the
    existing workbook/PDF exports and skips dashboard/source finalization.
    """
    check = check_cancelled or (lambda: None)
    check()
    notify = _summary_progress(progress, check)
    def stage(name, message):
        notify('Summary: ' + message)
        notify.event(PipelineEvent(EventKind.STAGE, stage=name, message=message))
    results, nanotel, destination = Path(results), Path(nanotel), Path(destination)
    owns_run = run is None
    try:
        if owns_run:
            stage('Loading summary sources', 'Discovering and loading saved results...')
            from telotale.reports.interactive.importers import import_results
            run = import_results(results, progress=notify, check_cancelled=check)
        check()
        stage('Aggregating barcode results', 'Aggregating barcode results...')
        from telotale.reports.overview.comparisons import comparison_data
        comparisons = comparison_data(run, progress=notify, check_cancelled=check)
        check()
        from telotale.reports.exports.summary_files import SummaryReportFiles
        from telotale.storage.output_paths import summary_dashboard_path
        dashboard = summary_dashboard_path(destination)
        names = ['nanotel_summary.xlsx', 'barcode_summary.pdf']
        with SummaryReportFiles(destination, check) as files:
            stage('Exporting summary tables', 'Saving workbook and PDF...')
            writer = NanoTelWorkbookWriter(nanotel, files.directory)
            writer.write(run=run, comparisons=comparisons, check_cancelled=check, progress=notify)
            if cleanup_sources:
                # A progress consumer may cancel before chart generation starts.
                stage('Dashboard charts', 'Building compact dashboard...')
                from telotale.reports.overview.dashboard import write_summary_dashboard
                write_summary_dashboard(run, files.directory / dashboard.name,
                    comparisons=comparisons, progress=notify, check_cancelled=check,
                    results_root=results)
                names.append(dashboard.name)
            stage('Publishing reports', 'Preparing completed reports for publication...')
            from telotale.storage.saved_sources import preserve_workbook_sources
            preserve_workbook_sources(destination / names[0], results, check)
            check()
            files.install(names, notify)
            if cleanup_sources:
                stage('Archiving report sources', 'Verifying and archiving saved sources...')
                _finalize_sources(results, nanotel, check)
            check()  # Commit point: all artifacts and requested finalization succeeded.
        if cleanup_sources:
            from telotale.storage.cleanup import cleanup_legacy_summary_dashboard
            cleanup_legacy_summary_dashboard(dashboard)
        return destination / names[0]
    finally:
        store = getattr(run, '_track_store', None)
        if owns_run and store is not None:
            store.close()


def publish_summary_report(context, cleanup_sources=True) -> Path:
    """Publish Summary outputs using the execution's own checker and event sink."""
    context.command_executor.check_cancelled()
    paths = context.path_manager
    workbook = publish_summary_artifacts(paths.get_results_dir_path(),
        paths.get_nanotel_output_dir_path(), paths.get_post_analysis_dir_path(),
        progress=context.logger.info, check_cancelled=context.command_executor.check_cancelled,
        cleanup_sources=cleanup_sources)
    if cleanup_sources:
        from telotale.storage.output_paths import summary_dashboard_path
        context.logger.info(f'Summary dashboard saved to: {summary_dashboard_path(workbook.parent)}')
    return workbook


def recovery_workbook(context):
    """Retain completed filtering results without claiming unknown counts are zero."""
    context.command_executor.check_cancelled()
    nanotel = context.path_manager.get_nanotel_output_dir_path()
    if not (nanotel / 'nanotel_summary_statistics.csv').exists():
        return None
    try:
        return publish_summary_report(context, cleanup_sources=False)
    except (OSError, ValueError):
        return None


def _finalize_sources(results, nanotel, check):
    from telotale.storage.source_archive import pack_sources
    from telotale.storage.cleanup import cleanup_summary_sequences, cleanup_empty_report_folders
    check()
    pack_sources(results, check)
    check()
    cleanup_summary_sequences(nanotel, check)
    check()
    cleanup_empty_report_folders(nanotel)
    check()


def finalize_summary_sources(context):
    """Archive numeric sources only after every requested compact export was saved."""
    _finalize_sources(context.path_manager.get_results_dir_path(),
                      context.path_manager.get_nanotel_output_dir_path(),
                      context.command_executor.check_cancelled)
