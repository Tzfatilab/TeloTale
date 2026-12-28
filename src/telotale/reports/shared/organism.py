"""Explicit opt-in rules for KM execution and report visibility."""
from telotale.reports.shared.completeness import _hide_completeness
from telotale.contracts.kaplan_meier import km_requested, is_km_field, km_table


def show_km(run):
    """Show KM only when the saved analysis settings explicitly enable it."""
    if run.settings.status != 'available':
        return False
    settings = run.settings.value
    if not isinstance(settings, dict):
        return False
    params = settings.get('nanotel_analysis', settings.get('nanotel', settings))
    return isinstance(params, dict) and km_requested(params)


def without_km(value):
    """Omit optional KM/completeness facts from a published copy."""
    if isinstance(value, dict):
        value = {key: without_km(item) for key, item in value.items() if not is_km_field(key)}
        if isinstance(value.get('data'), list) and isinstance(value.get('layout'), dict):
            _hide_completeness(value)
        return value
    if isinstance(value, list):
        return [without_km(item) for item in value]
    return value
