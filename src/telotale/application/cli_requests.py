"""Translate parsed CLI arguments into the same requests used by the desktop."""
from pathlib import Path
from telotale.application.models import RunMode, RunOperation, RunRequest
from telotale.application.run_options import (RunInputs, RunOutput, OutputPolicy, InputState,
    StageSelection, FilteringOptions, ReportMode)
from telotale.application.input_resolution import resolve_trim_status
from telotale.infrastructure.configuration.config import ConfigManager
from telotale.storage.inputs import input_files


def from_arguments(arguments, operation=RunOperation.AUTOMATIC, mode=RunMode.NEW):
    """Validate explicit command options before creating any run directories."""
    if mode == RunMode.REPORTS:
        return RunRequest(mode=mode, inputs=RunInputs(arguments.project, 'project'))
    config = ConfigManager(Path(arguments.config) if getattr(arguments, 'config', None) else None)
    overrides = {name: getattr(arguments, name) for name in ('include_km',)
                 if getattr(arguments, name, None) is not None}
    if overrides:
        config.update_nanotel_params(overrides)
    selected_input = getattr(arguments, 'input', '')
    organism = getattr(arguments, 'organism', None) or config.get_current_organism()
    mapping = bool(getattr(arguments, 'mapping', False))
    methylation = bool(getattr(arguments, 'has_methylation', False) or getattr(arguments, 'methylation', False))
    aligned = bool(getattr(arguments, 'bam_is_aligned', False))
    trim = getattr(arguments, 'trim_status', None) or 'auto'
    if operation == RunOperation.POD5 and methylation and not config.get_basecalling_params().get('modified_bases'):
        raise ValueError('--methylation requires basecalling.modified_bases in the config.')
    if operation == RunOperation.READS:
        if methylation:
            source = Path(selected_input)
            has_bam = source.suffix.lower() == '.bam' if source.is_file() else any(input_files(source, ('*.bam',)))
            if not has_bam:
                raise ValueError('--has-methylation requires BAM input with modified-base tags; FASTQ has no methylation tags.')
        trim, _ = resolve_trim_status(arguments, config=config)
    elif operation == RunOperation.DETECTION:
        summary = getattr(arguments, 'summary_only', None)
        required = bool(config.get_nanotel_params().get('summary_only', False)) if summary is None else summary
        trim, _ = resolve_trim_status(arguments, required=required, config=config)
    if operation == RunOperation.POST_ANALYSIS and not any((arguments.filtration, mapping, methylation)):
        raise ValueError('Select at least one post-analysis stage.')
    def supplied(name):
        return getattr(arguments, name, None)
    source = Path(selected_input) if selected_input else None
    bam_present = bool(source and source.exists() and (source.suffix.lower() == '.bam' if source.is_file()
                                  else next(input_files(source, ('*.bam',)), None) is not None))
    kind = 'project' if mode != RunMode.NEW else 'pod5' if operation == RunOperation.POD5 else 'bam' if bam_present else 'reads'
    summary = getattr(arguments, 'summary_only', None)
    return RunRequest(mode=mode, operation=operation,
        inputs=RunInputs(getattr(arguments, 'project', '') if mode != RunMode.NEW else selected_input, kind),
        output=RunOutput(getattr(arguments, 'output_dir', None), getattr(arguments, 'trial_name', None),
                         OutputPolicy.UNIQUE if mode == RunMode.REFILTER else OutputPolicy.NAMED),
        organism=organism, configuration=config.config,
        state=InputState(trim or '', aligned, True if methylation and operation == RunOperation.READS else None),
        stages=StageSelection(mapping, methylation, bool(getattr(arguments, 'align_during_basecalling', False)),
                              getattr(arguments, 'filtration', True)),
        reports=ReportMode.INHERIT if summary is None else ReportMode.SUMMARY if summary else ReportMode.FULL,
        filtering=FilteringOptions(supplied('min_read_length'), supplied('max_telomere_start'),
            supplied('min_density'), supplied('short_telomere_threshold_bp'), adjust_start_for_trimming=False))
