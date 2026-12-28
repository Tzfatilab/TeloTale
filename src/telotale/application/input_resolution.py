"""Resolve trimming consistently before a run creates output directories."""
from pathlib import Path
from telotale.infrastructure.configuration.config import ConfigManager
TRIM_STATES = ('trimmed', 'untrimmed')

def resolve_trim_status(args, required=True, *, config=None):
    """Resolve the original read trimming state before any output is created.

    BAM/FASTQ reads may or may not still carry adapters and barcodes, which
    sets the telomere-start filter (50 bp trimmed, 134 bp untrimmed by default).
    Order: --trim-status, then detection from the reads when it is clear, then a
    saved config value. When filtering depends on it and none is known, stop
    rather than guess. ``config`` may be the already loaded configuration snapshot,
    avoiding a second profile read during preparation.

    Returns:
        (trim_status or None, note describing where it came from).
    """
    trim = getattr(args, 'trim_status', None)
    if trim in TRIM_STATES:
        return trim, 'Input trimming set by --trim-status.'
    note = ''
    source = getattr(args, 'input', None)
    if source and Path(source).exists():
        from telotale.analysis.inputs.trimming import detect_trim_status
        try:
            detection = detect_trim_status(source)
        except (OSError, ValueError) as error:
            note = f'Trimming could not be detected: {error}'
        else:
            note = detection.message
            if detection.status in TRIM_STATES:
                return detection.status, note
    config_path = getattr(args, 'config', None)
    config = config if config is not None else ConfigManager(Path(config_path) if config_path else None)
    trim = config.get_nanotel_params().get('input_trim_status')
    if trim in TRIM_STATES:
        return trim, (note + ' ' if note else '') + 'Using the trimming state saved in the config.'
    if required:
        raise ValueError((note + ' ' if note else '') + 'Original trimming state is unknown. Specify '
                         '--trim-status trimmed or untrimmed (untrimmed when reads still carry '
                         'adapters/barcodes, e.g. Dorado --no-trim).')
    return None, note


def pod5_trim_status(config_manager):
    """POD5 reads stay untrimmed only when both Dorado stages skip trimming (as in the GUI)."""
    basecalling = config_manager.get_basecalling_params()
    demuxing = config_manager.get_demuxing_params()
    return 'untrimmed' if basecalling.get('no_trim', True) and demuxing.get('no_trim', True) else 'trimmed'


def apply_trim_status(context, trim, note=''):
    """Set the telomere-start and edge-distance filters for the trimming state, as the GUI does."""
    from telotale.application.refilter import _resolve_telomere_start
    if note:
        context.logger.info(note)
    params = context.config_manager.get_nanotel_params()
    start = int(_resolve_telomere_start(params, params.get('max_telomere_start', ''), trim))
    context.config_manager.update_nanotel_params(
        {'max_telomere_start': start, 'max_edge_distance': start, 'input_trim_status': trim})
    context.logger.info(f'Input trimming: {trim}; latest telomere start and edge distance: {start} bp')
