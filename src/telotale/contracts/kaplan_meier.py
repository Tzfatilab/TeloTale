"""Shared KM source schema and explicit opt-in rules; no fitting or rendering."""
import re


KM_FIELDS = (
    "barcode", "km_status", "km_median_bp", "km_ci_lower_bp", "km_ci_upper_bp",
    "km_whole_relative_ci_width_pct", "km_input_read_count",
    "km_complete_read_count", "km_censored_read_count", "km_censoring_rate_pct",
    "km_reporting_reason",
)

RUN_FIELDS = (
    "barcodes_with_reportable_km", "barcodes_with_withheld_km",
    "barcodes_with_available_km_censoring", "mean_barcode_km_censoring_rate_pct",
)

KM_STATUSES = {"reportable", "too_wide", "non_estimable", "invalid", "failed"}


def km_requested(settings):
    """KM is opt-in for every organism, including Human."""
    return isinstance(settings, dict) and settings.get('include_km') is True

def is_km_field(name):
    name = str(name).casefold().removeprefix('nanotel_final_')
    return name.startswith('km_') or name in {
        'event', 'completeness', 'read_completeness', 'complete_telomeric_reads',
        'incomplete_telomeric_reads', 'censoring_rate_pct',
    }

def km_table(name):
    name = name.removeprefix('_source_')
    return name in {'Kaplan-Meier', 'KM by barcode', 'KM run statistics'} or bool(re.fullmatch(r'km_barcode\d+', name))
