"""Publish run reports and finalize retained files in workflow order.

Renderers build presentation content; this service owns the sequence of source
organization, HTML/Excel publication, verified cleanup and native-data archiving.
"""
from pathlib import Path
from contextlib import ExitStack
from dorado_workflow.reports.interactive.importers import import_results
from dorado_workflow.reports.overview.comparisons import comparison_data
from dorado_workflow.reports.overview.dashboard import render_screen


def publish_run_report(results, nanotel_directory, progress=None, check_cancelled=None):
    """Save the dashboard, Excel and PDF directly in the results folder.

    Source provenance and links to barcode reports are embedded in the HTML.
    Native barcode exports are grouped under supporting_data; recalculations
    keep references to their original read details without copying them.

    Args:
        results: Results directory or collected processing results.
        nanotel_directory: Nanotel directory.

    Returns:
        Path to the completed run dashboard.
    """
    from dorado_workflow.reports.storage.layout import prepare_run_report, organize_barcode_reports
    from dorado_workflow.reports.storage.archive import pack_details
    from time import perf_counter
    check_cancelled = check_cancelled or (lambda: None)
    report_progress = progress or (lambda message: None)
    def progress(message):
        check_cancelled()
        report_progress(message)
    from dorado_workflow.reports.exports.barcode_summary_pdf import validate_pdf_dependencies
    check_cancelled()
    validate_pdf_dependencies()
    started = perf_counter()
    progress("Dashboard: discovering saved report sources")
    organize_barcode_reports(nanotel_directory)
    is_recalculated_run = (Path(results) / 'reports' / 'post_analysis_source.json').is_file()
    if not is_recalculated_run:
        from dorado_workflow.reports.storage.layout import organize_supporting_data
        organize_supporting_data(nanotel_directory)
    # Import and embed saved plots while the archive contents are available.
    from dorado_workflow.reports.storage.html_stream import TrackSpool
    from dorado_workflow.reports.storage.scratch import report_scratch_directory
    scratch = report_scratch_directory(results)
    with ExitStack() as resources, TrackSpool(check_cancelled, directory=scratch) as tracks:
        run = import_results(results, progress=progress)
        if getattr(run, '_track_store', None) is not None:
            resources.callback(run._track_store.close)
        source_warnings = run.metrics.get('missing_read_detail_sources') if hasattr(run, 'metrics') else None
        if source_warnings and source_warnings.status == 'missing':
            progress('Dashboard warning: ' + source_warnings.reason)
        progress(f"Dashboard: saved data loaded in {perf_counter()-started:.1f}s; building charts and HTML")
        started = perf_counter()
        if not run.barcodes:
            raise FileNotFoundError('No saved NanoTel barcode results were found')
        summary = run.stages['summary_only'].value is True if run.stages['summary_only'].status == 'available' else False
        comparisons = comparison_data(run)
        page = render_screen(run, results_root=results, comparisons=comparisons, track_sink=tracks.add, progress=progress, summary_only=summary)
        if summary:
            from dorado_workflow.reports.shared.report_identity import summary_dashboard_path
            destination = summary_dashboard_path(results)
        else:
            from dorado_workflow.reports.shared.report_identity import report_directory
            destination, page = prepare_run_report(nanotel_directory, run, page,
                                                   output_directory=report_directory(results))
        tracks.publish(destination, page)
        from .report_cleanup import cleanup_legacy_reports
        if not summary:
            cleanup_legacy_reports(nanotel_directory, page)
        progress(f"Dashboard: HTML saved in {perf_counter()-started:.1f}s; writing unified Excel")
        del page
        # Native tracks have now been published. The shared lightweight table
        # rows and compact aggregates suffice for Excel; do not carry millions
        # of window/hit dictionaries into workbook serialization.
        from dorado_workflow.reports.interactive.models import unavailable, Availability
        for barcode in run.barcodes:
            for read in barcode.reads:
                for kind in ('motifs', 'density'):
                    read.tracks[kind] = unavailable('Detailed tracks retained in native exports', Availability.NOT_EXPORTED)
        if getattr(run, '_track_store', None) is not None:
            run._track_store.close()
            run._track_store = None
        started = perf_counter()
        from dorado_workflow.reports.exports.dashboard_workbook import write_dashboard_workbook
        from dorado_workflow.reports.shared.report_identity import report_directory
        workbook = report_directory(results) / ("nanotel_summary.xlsx" if summary else "nanotel_results.xlsx")
        write_dashboard_workbook(run, workbook, results, comparisons=comparisons, progress=progress, check_cancelled=check_cancelled)
        progress(f"Dashboard: Excel saved in {perf_counter()-started:.1f}s; verifying retained sources")
    from dorado_workflow.reports.storage.source_archive import pack_sources
    pack_sources(results, check_cancelled)
    progress("Dashboard: source verification complete")
    # Recalculation references original details. Only native detection exports
    # belong in a new archive; never repack source details for a recalculation.
    if not is_recalculated_run and not summary:
        # Archive only after a complete dashboard has been saved successfully.
        from dorado_workflow.utils.source_discovery import barcode_directories
        for barcode_directory in barcode_directories(nanotel_directory):
            if barcode_directory.is_dir():
                pack_details(barcode_directory)
    from .report_cleanup import cleanup_empty_report_folders
    cleanup_empty_report_folders(nanotel_directory)
    return destination


def saved_results_directory(project):
    """Accept a project, its results directory, or its NanoTel directory."""
    root = Path(project).expanduser().resolve()
    if (root / 'results').is_dir():
        root = root / 'results'
    elif root.name == 'nanotel':
        root = root.parent
    if not root.is_dir() or not ((root / 'nanotel').is_dir() or (root / 'supporting_data/source_data.zip').is_file()):
        raise ValueError(f'Not a saved NanoTel project or results directory: {project}')
    return root


def rebuild_reports(project, progress=None, check_cancelled=None):
    """Rebuild HTML, Excel and PDF in place using saved measurements only.

    Source CSVs and ZIP members are read by the same importer as a fresh run.
    No detection, filtering, alignment or methylation analysis is invoked.
    Existing report files are replaced only by their completed new versions.
    """
    results = saved_results_directory(project)
    return publish_run_report(results, results / 'nanotel', progress=progress,
                              check_cancelled=check_cancelled)
