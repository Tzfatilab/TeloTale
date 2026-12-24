"""Methylation BED processing: Python port of batch_methylation_prep.R.

Keep the R analysis rules: remove h records, add one to both BED coordinates,
filter reference ends by strand, and reflect only start_pos on the minus strand.
Modkit BED column 11 is a percentage (0-100); normalize it once to a fraction
(0-1), so the existing 0.5/0.75 thresholds and display percentages are correct.
Interactive data use JSON and the optional viewer uses standalone HTML, replacing
RDS/Shiny without requiring an R runtime.
"""
from __future__ import annotations

import csv
import datetime as dt
import json
import math
from collections import defaultdict
from pathlib import Path

from . import rtable
from .util import extract_barcode_from_path, find_files_by_pattern, log_message, report_stage_progress

BED_COLUMNS = ['chromosome', 'start_pos', 'end_pos', 'modification', 'score',
               'strand', 'start_pos2', 'end_pos2', 'color', 'Nvalid',
               'fraction_modified', 'Nmod', 'Ncanonical', 'Nother_mod',
               'Ndelete', 'Nfail', 'Ndiff', 'Nnocall']
DATA_COLUMNS = [c for c in BED_COLUMNS if c not in ('start_pos2', 'end_pos2', 'color')] + ['barcode', 'cell_line']
INTERACTIVE_COLUMNS = ['chromosome', 'start_pos', 'fraction_modified', 'score', 'strand',
                       'Ncanonical', 'Nmod', 'barcode', 'cell_line', 'fraction_modified_pct']
SUMMARY_COLUMNS = ['cell_line', 'barcode', 'chromosome', 'strand', 'total_sites',
                   'mean_fraction_modified', 'median_fraction_modified', 'mean_coverage',
                   'median_coverage', 'sites_above_50pct', 'sites_above_75pct']


class BedSchemaError(ValueError):
    """An unsupported BED layout must not silently produce a partial analysis."""


def option(config, key, default):
    """Match R's NULL-only default operator; retain explicit False and zero."""
    return default if config.get(key) is None else config[key]


def process_pileup_bed_file(path, barcode, cell_line):
    """Read the existing 18-column pileup schema; reject malformed tables."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f'Pileup BED file does not exist: {path}')
    with path.open(encoding='utf-8', newline='') as handle:
        records = [r for r in csv.reader(handle, delimiter='\t') if r and any(v.strip() for v in r)]
    if not records:
        return []
    if any(len(r) != len(BED_COLUMNS) for r in records):
        raise BedSchemaError(f'Expected {len(BED_COLUMNS)} pileup BED columns: {path}')
    columns = [rtable._type_convert([None if v == 'NA' else v for v in values]) for values in zip(*records)]
    return [dict(zip(BED_COLUMNS, values), barcode=barcode, cell_line=cell_line) for values in zip(*columns)]


def find_pileup_bed_files(directory, barcode_mapping=None):
    """Find BEDs and apply the optional barcode/cell-line left join used by R."""
    paths = find_files_by_pattern(directory, r'pileup.*\.bed$')
    info = []
    if isinstance(barcode_mapping, dict):
        # jsonlite accepts a column-oriented data frame as well as row records.
        if isinstance(barcode_mapping.get('barcode'), list):
            barcode_mapping = [dict(zip(barcode_mapping, values)) for values in zip(*barcode_mapping.values())]
        else:
            barcode_mapping = [barcode_mapping]
    for path in paths:
        barcode = extract_barcode_from_path(path)
        matches = [r for r in (barcode_mapping or []) if r.get('barcode') == barcode]
        for row in matches or [{}]:
            info.append(dict(bed_path=path, barcode=barcode,
                             cell_line=row.get('cell_line') if row.get('cell_line') is not None else barcode))
    if barcode_mapping is not None:
        info.sort(key=lambda r: (r['barcode'] is None, r['barcode'] or ''))
    return info


def select_pileup_bed_files(info):
    """Read each barcode's merged BED once, or all its distinct individual BEDs.

    A pipeline directory retains both merged and per-BAM exports. Reading both
    duplicates data; replacing one with the next loses earlier BAMs. Conflicting
    merged exports are ambiguous and must be resolved rather than guessed.
    Repeated metadata rows for one path retain the existing last annotation.
    """
    last = {item['bed_path']: index for index, item in enumerate(info)}
    unique = [item for index, item in enumerate(info) if last[item['bed_path']] == index]
    merged = {}
    for item in unique:
        barcode = item['barcode']
        if barcode is not None and Path(item['bed_path']).name.lower() == f'pileup-{barcode}.bed'.lower():
            if barcode in merged:
                raise ValueError(f'Multiple merged BED files for {barcode}; select one source directory')
            merged[barcode] = item['bed_path']
    return [item for item in unique if item['barcode'] not in merged
            or item['bed_path'] == merged[item['barcode']]]


def process_all_bed_files(info):
    """Load selected BEDs without losing BAMs or counting merged data twice.

    Without a merged export, append each individual file's rows for the barcode,
    matching the existing merged-file concatenation. Do not collapse or reweight
    genomic sites here; their statistical treatment remains unchanged.
    """
    info = select_pileup_bed_files(info)
    samples = {}
    for index, item in enumerate(info, 1):
        try:
            if item['barcode'] is None:
                raise ValueError('Cannot assign a BED file without a recognized barcode')
            rows = process_pileup_bed_file(item['bed_path'], item['barcode'], item['cell_line'])
            samples.setdefault(item['barcode'], []).extend(rows)
        except BedSchemaError:
            raise
        except (OSError, ValueError) as error:
            log_message(f"Error processing {Path(item['bed_path']).name}: {error}", 'WARNING')
        report_stage_progress('Methylation', index, len(info), 'BED files loaded')
    return list(samples.values())


def standardize_methylation_data(samples):
    """Combine samples, remove hydroxymethylation and convert coordinates as R does."""
    output = []
    for rows in samples:
        for row in rows:
            if row['modification'] in (None, 'h'):
                continue
            value = {k: row.get(k) for k in DATA_COLUMNS}
            # BED percentages become fractions before summaries or display conversion.
            if value['fraction_modified'] is not None:
                value['fraction_modified'] /= 100.0
            for key in ('start_pos', 'end_pos'):
                value[key] = value[key] + 1 if value[key] is not None else None
            output.append(value)
    return output


def filter_telomeric_regions(rows, head_max_pos=5000, tail_min_pos=145000, reference_length=150000):
    """Select strand-specific reference ends, reflecting minus-strand starts only."""
    output = []
    for row in rows:
        position, strand = row['start_pos'], row['strand']
        if position is None or not ((strand == '+' and position <= head_max_pos) or
                                    (strand == '-' and position >= tail_min_pos)):
            continue
        value = dict(row)
        if strand == '-':
            value['start_pos'] = abs(position - reference_length)
        output.append(value)
    return output


def _present(values):
    """R na.rm=TRUE removes missing/NaN values, rather than treating them as zero."""
    return [v for v in values if v is not None and not (isinstance(v, float) and math.isnan(v))]


def create_methylation_summary(rows):
    """Summarize sites with unweighted means and medians, matching the R grouping."""
    groups = defaultdict(list)
    keys = SUMMARY_COLUMNS[:4]
    for row in rows:
        groups[tuple(row[k] for k in keys)].append(row)
    output = []
    for key in sorted(groups, key=lambda group: tuple((v is None, v or '') for v in group)):
        group = groups[key]
        fractions = _present(r['fraction_modified'] for r in group)
        coverage = _present(r['score'] for r in group)
        values = dict(zip(keys, key), total_sites=len(group))
        for name, data, digits in [('fraction_modified', fractions, 3), ('coverage', coverage, 1)]:
            values['mean_' + name] = rtable.r_round(rtable.r_mean(data), digits)
            values['median_' + name] = rtable.r_round(rtable.r_median(data), digits)
        values['sites_above_50pct'] = sum(v > .5 for v in fractions)
        values['sites_above_75pct'] = sum(v > .75 for v in fractions)
        output.append(values)
    return output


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


def generate_methylation_report(rows, summary, path, params):
    """Write the same scientific text as the R report; timestamps reflect this run."""
    unique = lambda key: list(dict.fromkeys(r[key] for r in rows))
    text = rtable.as_character
    now = dt.datetime.now()
    lines = ['=' * 80, 'METHYLATION ANALYSIS REPORT', '=' * 80,
             f'Analysis date: {now:%Y-%m-%d}', f'Analysis time: {now:%H:%M:%S}', '',
             'ANALYSIS PARAMETERS:', f"  Head region max position: {text(params['head_max_pos'])}",
             f"  Tail region min position: {text(params['tail_min_pos'])}",
             f"  Reference length: {text(params['reference_length'])}", '', 'DATA OVERVIEW:',
             f'  Total methylation sites: {len(rows)}', f"  Unique chromosomes: {len(unique('chromosome'))}",
             f"  Cell lines analyzed: {len(unique('cell_line'))}", f"  Barcodes processed: {len(unique('barcode'))}",
             '', 'CELL LINES:', '   ' + ', '.join(text(x) for x in unique('cell_line')),
             '', 'CHROMOSOMES:', '   ' + ', '.join(text(x) for x in unique('chromosome')), '', 'METHYLATION STATISTICS:']
    for row in summary:
        # Each summary row is one chromosome end and strand; name it, not only the sample.
        region = row.get('chromosome') or 'Unknown'
        if row.get('strand'):
            region += f" ({row['strand']})"
        lines += [f"   {row['cell_line'] or 'Unknown'} - {row['barcode'] or 'Unknown'} - {region} :",
                  f"    Sites: {text(row['total_sites'])}",
                  f"    Mean fraction modified: {text(row['mean_fraction_modified'])}",
                  f"    Mean coverage: {text(row['mean_coverage'])}", '']
    Path(path).write_text('\n'.join(lines + ['', '=' * 80]) + '\n', encoding='utf-8')


def run(config):
    """Process saved pileup BEDs and write CSV, JSON, figures and optional viewer."""
    for key in ('pileup_bed_dir', 'output_dir'):
        if key not in config:
            raise ValueError('Missing required configuration parameters: ' + key)
    output = Path(config['output_dir'])
    data_dir, plots_dir = output / 'processed_data', output / 'plots'
    data_dir.mkdir(parents=True, exist_ok=True)
    plots_dir.mkdir(parents=True, exist_ok=True)
    info = find_pileup_bed_files(config['pileup_bed_dir'], config.get('barcode_mapping'))
    if not info:
        raise ValueError('No pileup BED files found in: ' + str(config['pileup_bed_dir']))
    samples = process_all_bed_files(info)
    if not samples or not any(samples):
        raise ValueError('No BED files could be processed successfully')
    params = {k: option(config, k, v) for k, v in [('head_max_pos', 5000), ('tail_min_pos', 145000), ('reference_length', 150000)]}
    rows = filter_telomeric_regions(standardize_methylation_data(samples), **params)
    if not rows:
        log_message('No telomeric methylation data found after filtering', 'WARNING')
        return None
    rtable.write_csv(data_dir / 'processed_methylation_data.csv', DATA_COLUMNS, rows)
    summary = create_methylation_summary(rows)
    rtable.write_csv(output / 'methylation_summary_statistics.csv', SUMMARY_COLUMNS, summary)
    interactive = prepare_interactive_data(rows)
    (data_dir / 'interactive_methylation_data.json').write_text(json.dumps(_json_safe(interactive), indent=2, ensure_ascii=False, allow_nan=False) + '\n', encoding='utf-8')
    generate_methylation_report(rows, summary, output / 'methylation_analysis_report.txt', params)
    from .methylation_plots import create_static_plots, write_interactive_plot
    plot_files = create_static_plots(rows, plots_dir, option(config, 'plot_width', 12), option(config, 'plot_height', 8)) if option(config, 'create_plots', True) else None
    if option(config, 'create_original_interactive', False):
        write_interactive_plot(rows, output / 'interactive_methylation_original.html')
    if option(config, 'create_shiny_app', False):
        # Honor the legacy request with an offline viewer instead of an R server.
        viewer = output / 'shiny_app'
        viewer.mkdir(exist_ok=True)
        write_interactive_plot(rows, viewer / 'index.html')
        (viewer / 'README.txt').write_text('Open index.html in a browser. This standalone viewer replaces the R/Shiny application.\n', encoding='utf-8')
    log_message(f'Methylation complete: {len(samples)} BED files; {len(rows)} sites')
    return dict(methylation_data=rows, summary_stats=summary, plot_files=plot_files,
                processed_files=len(samples), total_sites=len(rows))


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config_file')
    args = parser.parse_args()
    run(json.loads(Path(args.config_file).read_text(encoding='utf-8')))
