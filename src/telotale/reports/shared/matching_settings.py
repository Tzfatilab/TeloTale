"""Interpret saved matching settings without importing tracks, statistics or HTML."""
import math


def mismatch_enabled(settings):
    """Use the recorded option, not the existence of a duplicated export series.

    Args:
        settings: Recorded analysis settings and their availability.

    Returns:
        True or False for a recorded matching mode; None when the mode is unknown.
    """
    if not settings or settings.status != 'available' or not isinstance(settings.value, dict):
        return None
    options = settings.value.get('nanotel_analysis', settings.value)
    value = options.get('max_mismatch') if isinstance(options, dict) else None
    if type(value) not in (int, float, str):
        return None
    if value in (0, '0'):
        return False
    if value in (1, '1'):
        return True
    return None

def tvr_enabled(settings):
    """Distinguish an explicit empty TVR selection from unknown legacy settings.

    Args:
        settings: Recorded analysis settings and their availability.

    Returns:
        True or False for a recorded TVR selection; None when selection is unknown.
    """
    return ordinary_tvr_enabled(settings)


def repeat_options(settings):
    value = settings.value if settings and settings.status == 'available' else {}
    options = value.get('nanotel_analysis', value) if isinstance(value, dict) else {}
    return options if isinstance(options, dict) else {}

def tsq_pattern(settings):
    return str(repeat_options(settings).get('tsq1_pattern') or 'AACCGC').upper()

def tsq_enabled(settings):
    patterns = repeat_options(settings).get('tvr_patterns')
    return tsq_pattern(settings) in patterns if isinstance(patterns, list) else None

def ordinary_tvr_enabled(settings):
    patterns = repeat_options(settings).get('tvr_patterns')
    return bool(set(patterns) - {tsq_pattern(settings)}) if isinstance(patterns, list) else None

def variants_enabled(settings):
    tsq, tvr = tsq_enabled(settings), ordinary_tvr_enabled(settings)
    return True if tsq is True or tvr is True else False if tsq is False and tvr is False else None

def variant_panel_title(settings):
    if tsq_enabled(settings) is True:
        return 'TSQ patterns' if ordinary_tvr_enabled(settings) is False else 'TVR and TSQ patterns'
    return 'TVR patterns'

def displayed_methods(settings):
    # The combined legacy call remains internal for composition/track coordinates.
    methods = [('exact', 'Canonical')]
    if mismatch_enabled(settings) is True:
        methods.append(('mismatch', '+ Mismatch'))
    if ordinary_tvr_enabled(settings) is not False:
        methods.append(('tvr_inclusive', '+ TVRs'))
    if tsq_enabled(settings) is True:
        methods.append(('tsq_inclusive', '+ TSQ'))
    return methods

def measurement_method(settings, method):
    return 'tvr_only' if method == 'tvr_inclusive' and tsq_enabled(settings) is True else method


def short_cutoff_bp(settings, barcode=None):
    """Positive cutoff in base pairs, or None when not recorded or invalid.

    Args:
        settings: Recorded analysis settings and their availability.
        barcode: Imported Barcode record containing reads, metrics and evidence. Default: None.

    Returns:
        Positive cutoff in base pairs, or None when not recorded or invalid.
    """
    options = settings.value if settings and settings.status == 'available' else {}
    if isinstance(options, dict):
        options = options.get('nanotel_analysis', options)
    value = options.get('short_telomere_threshold_bp') if isinstance(options, dict) else None
    if value is None and barcode is not None:
        fact = barcode.metrics.get('nanotel_final_short_telomere_threshold_bp')
        value = fact.value if fact and fact.status == 'available' else None
    try:
        if isinstance(value, bool) or not math.isfinite(float(value)) or float(value) <= 0:
            return None
        return float(value)
    except (ValueError, TypeError):
        return None
