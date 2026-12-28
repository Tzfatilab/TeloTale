"""Unchanged compact methylation table/JSON adapters shared by exports and figures."""
import math
from telotale.analysis.post_analysis import rtable

INTERACTIVE_COLUMNS = ['chromosome', 'start_pos', 'fraction_modified', 'score', 'strand',
                       'Ncanonical', 'Nmod', 'barcode', 'cell_line', 'fraction_modified_pct']

def prepare_interactive_data(rows):
    """Keep the compact R viewer fields and its rounded display percentage."""
    output = []
    for row in rows:
        value = {k: row[k] for k in INTERACTIVE_COLUMNS[:-1]}
        fraction = row['fraction_modified']
        value['fraction_modified_pct'] = rtable.r_round(fraction * 100, 1) if fraction is not None else None
        output.append(value)
    return output

def _json_safe(value):
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, dict):
        return {k: _json_safe(v) for k, v in value.items()}
    if isinstance(value, list):
        return [_json_safe(v) for v in value]
    return value
