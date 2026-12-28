"""Shared configuration and output preparation for all execution adapters."""
from datetime import datetime
from pathlib import Path
from uuid import uuid4
from telotale.application.context import setup_context, _setup_pipeline_context
from telotale.application.models import RunMode, RunOperation
from telotale.application.planning import _derive_analysis_flags
from telotale.application.run_options import OutputPolicy, ReportMode
from telotale.application.input_resolution import apply_trim_status, pod5_trim_status
from telotale.application.refilter import _resolve_telomere_start
from telotale.contracts.analysis_settings import validate_nanotel_settings
from telotale.infrastructure.configuration.config import APP_NAME


def validate_request(request):
    """Validate supplied overrides without I/O or creating an output directory."""
    if request.mode != RunMode.NEW and (request.inputs.kind != 'project' or not request.inputs.path):
        raise ValueError('Choose a saved project or results directory.')
    if request.mode == RunMode.REPORTS:
        return  # Rebuild uses saved report settings, never dormant analysis controls.
    validate_nanotel_settings(request.filtering.overrides())
    if request.operation == RunOperation.POST_ANALYSIS and not any((
            request.stages.filtration, request.stages.mapping, request.stages.methylation)):
        raise ValueError('Select at least one post-analysis stage.')


def execution_flags(request):
    """Resolve BAM-dependent mapping requirements without changing reuse policy."""
    return _derive_analysis_flags(
        bam_path=request.inputs.path if request.inputs.kind == 'bam' else '',
        bam_is_aligned=request.state.bam_is_aligned,
        bam_has_modifications=request.state.bam_has_modifications,
        methylation_type='enabled' if request.stages.methylation else 'None',
        chromosome_mapping=request.stages.align_during_basecalling,
        nanotel_mapping=request.stages.mapping,
        run_bam_methylation=request.stages.methylation)


def create_run_context(request, *, log, flags=None, timestamp_factory=None, named_factory=None, **overrides):
    """Output policy, not interface origin, determines naming and output reuse."""
    flags = flags or execution_flags(request)
    options = dict(output_dir=request.output.directory, organism=request.organism,
        do_basecalling=request.do_basecalling, do_nanotel=request.do_nanotel,
        bam_path=request.inputs.path if request.inputs.kind == 'bam' else '',
        nanotel_mapping=flags['nanotel_mapping'], align_during_basecalling=flags['align_during_basecalling'],
        config_data=request.config_data)
    options.update(overrides)
    if request.output.policy == OutputPolicy.TIMESTAMPED:
        return (timestamp_factory or _setup_pipeline_context)(log=log, **options)
    name = request.output.trial_name
    if request.output.policy == OutputPolicy.NAMED and not name:
        raise ValueError('Named output requires a trial name.')
    if request.output.policy == OutputPolicy.UNIQUE:
        name = APP_NAME + '_' + datetime.now().strftime('%Y%m%d_%H%M%S') + '_' + uuid4().hex[:8]
        (Path(options['output_dir']) / name).mkdir(parents=True, exist_ok=False)
    context = (named_factory or setup_context)(name, options['output_dir'], organism=options['organism'],
        config_data=options['config_data'], log_callback=log)
    if request.output.policy == OutputPolicy.UNIQUE:
        log('Results will be saved under: ' + str(context.path_manager.get_results_dir_path()))
    return context


def configure_request(context, request, *, apply_options):
    """Apply only supplied overrides, preserving configured defaults and aliases."""
    trim = pod5_trim_status(context.config_manager) if request.inputs.kind == 'pod5' else request.state.trim_status
    filters, detection = request.filtering, request.detection
    def text(value):
        return '' if value is None else str(value)
    if detection is not None:
        summary = (bool(context.config_manager.get_nanotel_params().get('summary_only', False))
                   if request.reports == ReportMode.INHERIT else request.reports == ReportMode.SUMMARY)
        apply_options(context, organism=request.organism, methylation_type=detection.methylation_type,
            non_pod5_trim_status=trim, summary_only=summary, tvr_mode=detection.tvr_mode,
            tvr_manual=detection.tvr_manual, allow_mismatch=detection.allow_mismatch,
            read_length=text(filters.min_read_length), max_distance_edge=text(filters.max_telomere_start),
            max_telomere_start=text(filters.max_telomere_start), min_density_threshold=text(filters.density_threshold),
            short_telomere_threshold=text(filters.short_telomere_threshold_bp))
    else:
        if trim in {'trimmed', 'untrimmed'}:
            apply_trim_status(context, trim)
        overrides = filters.overrides()
        if filters.max_telomere_start is not None:
            start = filters.max_telomere_start
            if filters.adjust_start_for_trimming:
                start = int(_resolve_telomere_start(context.config_manager.get_nanotel_params(), start, trim))
            overrides.update(max_telomere_start=start, max_edge_distance=start)
        if filters.density_threshold is not None:
            overrides['min_density'] = filters.density_threshold
        if request.reports != ReportMode.INHERIT:
            overrides['summary_only'] = request.reports == ReportMode.SUMMARY
        if overrides:
            context.config_manager.update_nanotel_params(overrides)
