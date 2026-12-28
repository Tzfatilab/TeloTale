"""Compatibility translation for legacy flat RunRequest arguments.

Interface adapters construct grouped execution contracts. Legacy arguments are
translated at the request boundary without storing adapter-origin flags in the
canonical model.
"""
from telotale.application.run_options import (
    RunMode, RunOperation, RunInputs, InputState, RunOutput, OutputPolicy,
    FilteringOptions, DetectionOptions, StageSelection, ReportMode)


def legacy_options(options, *, mode, operation):
    options = dict(options)
    def take(name, default=None):
        return options.pop(name, default)
    def number(name, convert):
        value = take(name, '')
        return None if mode == RunMode.REPORTS or value is None or str(value).strip() == '' else convert(value)
    explicit = take('apply_options', True)
    configured_operation = mode == RunMode.NEW and operation != RunOperation.AUTOMATIC
    basecall, nanotel = take('do_basecalling', False), take('do_nanotel', False)
    if operation == RunOperation.AUTOMATIC:
        operation = (RunOperation.POD5 if basecall and nanotel else
                     RunOperation.BASECALL if basecall else
                     RunOperation.READS if nanotel else RunOperation.AUTOMATIC)
    pod5, fastq, bam, project = (take(key, '') for key in ('pod5_path', 'fastq_path', 'bam_path', 'project_path'))
    inputs = (RunInputs(project, 'project') if mode != RunMode.NEW else
              RunInputs(pod5, 'pod5') if pod5 else RunInputs(bam, 'bam') if bam else RunInputs(fastq))
    output = RunOutput(take('output_dir', ''), take('trial_name'),
        OutputPolicy.NAMED if configured_operation else OutputPolicy.TIMESTAMPED if explicit else
        OutputPolicy.UNIQUE if mode == RunMode.REFILTER else OutputPolicy.NAMED)
    state = InputState(take('non_pod5_trim_status', 'auto'), take('bam_is_aligned'), take('bam_has_modifications'))
    methylation_type = take('methylation_type', 'None')
    methylation = take('run_methylation', False)
    bam_methylation = take('run_bam_methylation', False)
    mapping, nanotel_mapping = take('run_mapping', False), take('nanotel_mapping', False)
    if explicit and not configured_operation:
        mapping = nanotel_mapping
        methylation = bam_methylation if bam else str(methylation_type or '').lower() != 'none'
    stages = StageSelection(mapping, methylation, take('chromosome_mapping', False), take('run_filtration', True))
    filtering = FilteringOptions(number('read_length', int), number('max_telomere_start', int),
        number('min_density_threshold', float), number('short_telomere_threshold', int),
        take('adjust_start_for_trimming', True))
    take('max_distance_edge')  # It always mirrored max_telomere_start, which remains authoritative.
    summary = take('summary_only', False)
    reports = ReportMode.INHERIT if summary is None else ReportMode.SUMMARY if summary else ReportMode.FULL
    detection = DetectionOptions(methylation_type, take('tvr_mode', 'None'), take('tvr_manual', ''), take('allow_mismatch', False))
    if not explicit or configured_operation:
        detection = None
    configuration = take('config_data')
    organism = take('organism', '')
    if options:
        raise TypeError('Unexpected RunRequest options: ' + ', '.join(sorted(options)))
    return dict(operation=operation, inputs=inputs, output=output, state=state, stages=stages,
        filtering=filtering, reports=reports, detection=detection, configuration=configuration, organism=organism)
