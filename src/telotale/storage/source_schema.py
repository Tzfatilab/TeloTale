"""Recognize native source table filenames without importing readers or renderers."""
import re

def table_name(filename):
    km = re.fullmatch(r'(barcode\d+)_km_statistics.csv', filename, re.I)
    if km:
        return 'km_' + km[1].lower()
    audit = re.fullmatch(r'(barcode\d+)_filtration_reasons.csv', filename, re.I)
    if audit:
        return 'audit_' + audit[1].lower()
    if filename in {'km_barcode_statistics.csv', 'km_run_statistics.csv'}:
        return 'KM by barcode' if filename == 'km_barcode_statistics.csv' else 'KM run statistics'
    match = re.fullmatch(r'(barcode\d+)_summary.csv', filename, re.I)
    if match:
        return match[1].lower()
    match = re.fullmatch(r'filtered_summary(barcode\d+).csv', filename, re.I)
    if match:
        return 'filtered_' + match[1].lower()
    if filename == 'nanotel_summary_statistics.csv':
        return 'NanoTel Statistics'
    # NanoTel's own final-filter population remains separate from R filtration.
    match = re.fullmatch(r'(barcode\d+)_filtered_sorted_summary.csv', filename, re.I)
    return 'final_' + match[1].lower() if match else None
