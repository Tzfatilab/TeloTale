"""Application execution policy shared by presentation adapters.

The stage engine owns scientific dependencies; this service prepares a run and
handles saved-project and report-only requests without Qt dependencies.
"""

import time
from pathlib import Path

from telotale.application.context import setup_context, _setup_pipeline_context
from telotale.application.options import apply_run_options
from telotale.application.planning import _dispatch_workflow
from telotale.application.run_options import OutputPolicy, ReportMode, RunOperation
from telotale.application.request_preparation import create_run_context, configure_request, execution_flags, validate_request
from telotale.application.models import RunRequest, RunResult, RunMode, RunStatus
from telotale.application.lifecycle import execution_scope
from telotale.application.input_resolution import pod5_trim_status
from telotale.infrastructure.system.cancellation import WorkflowCancelled
from telotale.application.orchestrator import WorkflowOperator


def _make_log_callback(log_cb):
    """Return a logger that is safe when no GUI callback is attached.

    Args:
        log_cb: Callback receiving workflow log messages.

    Returns:
        Callable that forwards progress text to the configured log destination.
    """
    def log(msg: str):
        """Log.

        Args:
            msg: str; progress message text.

        Returns:
            None.
        """
        if log_cb:
            log_cb(msg)
    log.event = getattr(log_cb, 'event', None)
    return log


def _make_cancel_checker(stop_cb):
    """Return the cancellation hook used before expensive workflow steps.

    Args:
        stop_cb: Callback reporting whether cancellation was requested.

    Returns:
        Callable that raises WorkflowCancelled when cancellation is requested.
    """
    def check_cancelled():
        """Check cancelled.

        Inputs:
            None.

        Returns:
            None.
        """
        if stop_cb and stop_cb():
            raise WorkflowCancelled()
    return check_cancelled


def _log_banner(log, title: str, subtitle=None) -> None:
    """Write a consistent, easy-to-scan stage banner to the GUI log.

    Args:
        log: Callback receiving user-visible progress messages.
        title: str; displayed title.
        subtitle: Secondary displayed text. Default: None.

    Returns:
        None.
    """
    log(title.capitalize())
    if subtitle:
        log(subtitle)


def _log_bam_state(log, bam_path: str, bam_is_aligned, bam_has_modifications) -> None:
    """Log automatic BAM alignment/modification inspection.

    Args:
        log: Callback receiving user-visible progress messages.
        bam_path: str; bam path.
        bam_is_aligned: Whether the selected BAM already contains alignments.
        bam_has_modifications: Whether the BAM contains modified-base tags.

    Returns:
        None.
    """
    if not bam_path:
        return

    modification_state = (
        "with modifications" if bam_has_modifications is True
        else "without modifications" if bam_has_modifications is False
        else "unknown modifications"
    )
    log(f"BAM input {modification_state}; alignment status will be checked from the actual records; existing mappings are retained.")


def _finish_pipeline_run(result, run_started_at: float, context, log) -> RunResult:
    """Describe workflow success/failure with diagnostic output locations.

    Args:
        result: Result produced by the preceding operation.
        run_started_at: float; monotonic timestamp captured when the run started.
        context: Shared workflow configuration, paths, logger and command executor.
        log: Callback receiving user-visible progress messages.

    Returns:
        Typed outcome retaining the results directory even after failure.
    """
    if result:
        elapsed_seconds = time.monotonic() - run_started_at
        failed = context.barcode_manager.get_failed_barcodes('nanotel')
        message = (f"Workflow completed with warnings: NanoTel failed for {', '.join(failed)}"
                   if failed else "Workflow completed successfully")
        log(message)
        log(f"Total run time: {elapsed_seconds:.1f}s")
        log(f"Results: {context.path_manager.get_results_dir_path()}")
        return RunResult(0, message, {'results_dir': context.path_manager.get_results_dir_path()}, analysis_succeeded=True)

    log("PIPELINE FAILED")
    return RunResult(1, "Pipeline execution failed",
                     {'results_dir': context.path_manager.get_results_dir_path()}, analysis_succeeded=False)


@execution_scope()
def run(request: RunRequest, *, log_cb=None, stop_cb=None, report_cb=None, event_cb=None) -> RunResult:
    """Execute one request; Python callers retain original exception propagation.

    Interface adapters use run_outcome to receive identical terminal contracts.
    Progress and cancellation still use the shared event and lifecycle services.
    """
    from dataclasses import replace
    from telotale.contracts.events import EventKind, PipelineEvent
    emit = event_cb or (lambda event: None)
    original_log = log_cb
    def forward_log(message):
        if original_log:
            original_log(message)
    forward_log.event = emit
    emit(PipelineEvent(EventKind.STARTED, message='Run started'))
    outputs = {}
    def report_ready(path):
        outputs['dashboard'] = Path(path)
        emit(PipelineEvent(EventKind.REPORT_READY, stage='reports', path=str(path)))
        if report_cb:
            report_cb(str(path))
    try:
        _make_cancel_checker(stop_cb)()
        validate_request(request)
        if request.mode == RunMode.REPORTS:
            from telotale.reports.publication import rebuild_reports
            dashboard = rebuild_reports(request.inputs.path, progress=forward_log,
                                        check_cancelled=_make_cancel_checker(stop_cb))
            report_ready(dashboard)
            outcome = RunResult(0, 'Reports rebuilt from saved results')
        elif request.mode == RunMode.REFILTER:
            outcome = _execute_saved_request(request, forward_log, stop_cb, report_ready)
        elif request.output.policy == OutputPolicy.NAMED:
            outcome = _execute_configured_request(request, forward_log, stop_cb, report_ready)
        else:
            outcome = _execute_new_request(request, forward_log, stop_cb, report_ready)
    except WorkflowCancelled:
        emit(PipelineEvent(EventKind.CANCELLED, message='Cancelled by user'))
        raise
    except Exception as error:
        emit(PipelineEvent(EventKind.FAILED, message=str(error)))
        raise
    outcome = replace(outcome, output_paths={**outcome.output_paths, **outputs},
                      reports_succeeded=True if 'dashboard' in outputs else outcome.reports_succeeded)
    emit(PipelineEvent(EventKind.COMPLETED if outcome.success else EventKind.FAILED, message=outcome.message))
    return outcome


def run_outcome(request: RunRequest, **callbacks) -> RunResult:
    """Translate execution errors once for GUI/CLI, retaining diagnostic context.

    A stop arriving after successful publication cannot overwrite the already
    committed terminal result. Cooperative cancellation is decided by run().
    """
    import traceback
    try:
        return run(request, **callbacks)
    except WorkflowCancelled:
        return RunResult(130, 'Cancelled by user', status=RunStatus.CANCELLED)
    except Exception as error:
        return RunResult(1, str(error) or type(error).__name__, status=RunStatus.FAILED,
                         error_type=type(error).__name__, error_details=traceback.format_exc())


def _execute_saved_request(request, log_cb, stop_cb, report_cb):
    """Refilter saved measurements with explicit output and threshold policies."""
    from telotale.application.refilter import run_refilter
    from telotale.workflow.stages.project_sources import ProjectSources
    log = _make_log_callback(log_cb)
    check_cancelled = _make_cancel_checker(stop_cb)
    check_cancelled()
    source = ProjectSources.inspect(request.inputs.path, check_cancelled=check_cancelled)
    trim = request.state.trim_status
    if not request.filtering.adjust_start_for_trimming:
        trim = trim if trim in {'trimmed', 'untrimmed'} else source.params.get('input_trim_status')
        if trim not in {'trimmed', 'untrimmed'}:
            raise ValueError('Original trimming state is unknown. Specify --trim-status trimmed or untrimmed.')
    def create_context(**options):
        return create_run_context(request, log=log, **{key: value for key, value in options.items() if key != 'log'})
    def text(value):
        return '' if value is None else str(value)
    filters = request.filtering
    summary = (bool(source.params.get('summary_only', False)) if request.reports == ReportMode.INHERIT
               else request.reports == ReportMode.SUMMARY)
    return run_refilter(project_path=request.inputs.path, source=source, output_dir=request.output.directory,
        organism=source.organism, summary_only=summary,
        read_length=text(filters.min_read_length), max_telomere_start=text(filters.max_telomere_start),
        density=text(filters.density_threshold), short_cutoff=text(filters.short_telomere_threshold_bp),
        config_data=request.config_data, log=log, check_cancelled=check_cancelled,
        stop_cb=stop_cb, report_cb=report_cb, trim_status=trim, context_factory=create_context,
        adjust_start_for_trimming=filters.adjust_start_for_trimming)


def _execute_pipeline_request(request, log_cb, stop_cb, report_cb):
    """One preparation, stage dispatcher and finalizer for every new-run adapter."""
    started = time.monotonic()
    log = _make_log_callback(log_cb)
    check_cancelled = _make_cancel_checker(stop_cb)
    check_cancelled()
    if request.output.policy != OutputPolicy.NAMED:
        _log_banner(log, 'SETTING UP WORKFLOW', 'Preparing paths, settings, and tools')
    flags = execution_flags(request)
    context = create_run_context(request, log=log, flags=flags,
                                 timestamp_factory=_setup_pipeline_context, named_factory=setup_context)
    context.command_executor.stop_callback = stop_cb
    check_cancelled()
    configure_request(context, request, apply_options=apply_run_options)
    operator = WorkflowOperator(context=context)
    bam = request.inputs.path if request.inputs.kind == 'bam' else ''
    _log_bam_state(log, bam, request.state.bam_is_aligned, request.state.bam_has_modifications)
    succeeded = _dispatch_workflow(operator=operator, context=context,
        pod5_path=request.inputs.path if request.inputs.kind == 'pod5' else '',
        fastq_path=request.inputs.path if request.inputs.kind == 'reads' else '', bam_path=bam,
        organism=context.config_manager.get_current_organism(), do_basecalling=False, do_nanotel=False,
        log=log, check_cancelled=check_cancelled, has_methylation=flags['has_methylation'],
        align_during_basecalling=flags['align_during_basecalling'], nanotel_mapping=flags['nanotel_mapping'],
        bam_is_aligned=request.state.bam_is_aligned, operation=request.operation,
        run_filtration=request.stages.filtration)
    if succeeded is None:
        return RunResult(1, 'No workflow selected', analysis_succeeded=False)
    check_cancelled()
    return _complete_pipeline(operator, succeeded, started, context, log, report_cb)


def _complete_pipeline(operator, succeeded, started, context, log, report_cb):
    """Retrieve outputs once and distinguish report failure from analysis failure."""
    analysis = operator.get_result('post_analyzer')
    dashboard = analysis.get_output('dashboard') if succeeded and analysis else None
    if dashboard and report_cb:
        report_cb(str(dashboard))
    report = operator.get_result('report')
    if succeeded and report is not None and not report.success:
        message = 'Scientific analysis completed; report export failed. Use Saved results > Rebuild reports only to retry.'
        log(message)
        return RunResult(0, message, {'results_dir': context.path_manager.get_results_dir_path()},
                         False, analysis_succeeded=True)
    return _finish_pipeline_run(succeeded, started, context, log)


# Retained integration hooks point to the same implementation, never two engines.
_execute_new_request = _execute_pipeline_request
_execute_configured_request = _execute_pipeline_request
