"""NanoTel filtering step: port of batch_nanotel_analysis.R + nanotel_functions.R.

Filters each barcode's NanoTel summary (density, telomere start, optional
minimum read length, running-median edge filter), writes the filtered tables,
per-read filtration reasons, run statistics and the text report.
"""
from __future__ import annotations

import datetime as _dt
import os
import re
from pathlib import Path

from telotale.analysis.post_analysis import rtable
from telotale.analysis.post_analysis.rtable import as_character, r_mean, r_median, r_round
from telotale.analysis.post_analysis.util import extract_barcode_from_path, log_message, report_stage_progress, rep_str, clean_read_id

REQUIRED = ["telo_density_mismatch", "Telomere_start_mismatch",
            "Telomere_length_mismatch", "sequence_length"]


def _g(x) -> str:
    """sprintf('%g', x)."""
    return "%g" % x


def validate_nanotel_data(columns, rows, path):
    missing = [c for c in REQUIRED if c not in columns]
    if missing:
        raise ValueError(f"Missing required columns in {Path(path).name}: {', '.join(missing)}")
    if not any(c in columns for c in ("sequence_ID", "read_id")):
        raise ValueError(f"Missing read identifier column (sequence_ID or read_id) in {Path(path).name}")
    if not rows:
        log_message(f"Empty NanoTel dataset: {Path(path).name}", "WARNING")
        return
    for column in REQUIRED:
        values = [r[column] for r in rows]
        if any(v is not None and not isinstance(v, float) for v in values):
            raise ValueError(f"Non-numeric values in {column} in {Path(path).name}")
    incomplete = sum(1 for r in rows if any(r[c] is None for c in REQUIRED))
    if incomplete:
        log_message(f"Missing analysis values in {incomplete} row(s) of {Path(path).name}", "WARNING")


def filter_audit(original, ordered_edges, density_threshold, max_telomere_start,
                 max_edge_distance, min_read_length):
    """nanotel_filter_audit: one reason per source read, in source order."""
    out = []
    for i, row in enumerate(original):
        failed = []
        density, start = row["telo_density_mismatch"], row["Telomere_start_mismatch"]
        if density is None:
            failed.append("Telomere density unavailable")
        elif density < density_threshold:
            failed.append(f"Telomere density {_g(density)} below minimum {_g(density_threshold)}")
        if start is None:
            failed.append("Telomere start unavailable")
        elif start > max_telomere_start:
            failed.append(f"Telomere start {_g(start)} bp exceeds maximum {_g(max_telomere_start)} bp")
        if min_read_length is not None:
            size = row["sequence_length"]
            if size is None:
                failed.append("Read length unavailable")
            elif size < min_read_length:
                failed.append(f"Read length {_g(size)} bp below minimum {_g(min_read_length)} bp")
        edge = ordered_edges.get(i)
        if not failed and (edge is None or edge <= max_edge_distance):
            failed.append("Edge-filter measurement unavailable" if edge is None else
                          f"Edge filter: read length minus running median ({_g(edge)} bp) "
                          f"is not greater than {_g(max_edge_distance)} bp")
        out.append({"read_id": row["read_id"], "Serial": row.get("Serial"),
                    "reason": "; ".join(failed) if failed else "Passed filters"})
    return out


def process_nanotel_barcode(path, density_threshold, max_telomere_start, max_edge_distance,
                            min_read_length):
    log_message(f"Processing NanoTel file: {Path(path).name}")
    columns, rows = rtable.read_csv(path)
    print(f"Successfully read: {len(rows)} rows from {Path(path).name}")
    validate_nanotel_data(columns, rows, path)
    if "sequence_ID" in columns:
        columns = ["read_id" if c == "sequence_ID" else c for c in columns]
        rows = [{("read_id" if k == "sequence_ID" else k): v for k, v in r.items()} for r in rows]
    barcode = extract_barcode_from_path(path) or Path(path).stem

    kept = [i for i, r in enumerate(rows)
            if r["telo_density_mismatch"] is not None and r["telo_density_mismatch"] >= density_threshold
            and r["Telomere_start_mismatch"] is not None and r["Telomere_start_mismatch"] <= max_telomere_start]
    log_message(f"Applied density and start position filters: {len(rows)} -> {len(kept)} reads")
    if min_read_length is not None:
        before = len(kept)
        kept = [i for i in kept if rows[i]["sequence_length"] is not None
                and rows[i]["sequence_length"] >= min_read_length]
        log_message(f"Applied minimum read length filter: {before} -> {len(kept)} reads")

    out_columns = columns + ["running_median", "seqLen_runningMED", "barcode"]
    if not kept:
        if rows:
            log_message(f"No reads passed filters for barcode: {barcode}", "WARNING")
        audit = filter_audit(rows, {}, density_threshold, max_telomere_start,
                             max_edge_distance, min_read_length)
        log_message(f"Final filtering complete: {len(rows)} -> 0 reads for {barcode}")
        return barcode, out_columns, [], audit

    # Each running median uses the current read and all longer reads.
    kept.sort(key=lambda i: -rows[i]["sequence_length"])        # stable, like dplyr::arrange
    lengths, filtered = [], []
    for i in kept:
        lengths.append(rows[i]["Telomere_length_mismatch"])
        running = r_median(lengths)
        record = dict(rows[i])
        record["running_median"] = running
        record["seqLen_runningMED"] = (None if running is None else record["sequence_length"] - running)
        filtered.append((i, record))
    edges = {i: rec["seqLen_runningMED"] for i, rec in filtered}
    audit = filter_audit(rows, edges, density_threshold, max_telomere_start,
                         max_edge_distance, min_read_length)
    final = []
    for _, record in filtered:
        record["read_id"] = clean_read_id(record["read_id"])
        if record["seqLen_runningMED"] is not None and record["seqLen_runningMED"] > max_edge_distance:
            record["barcode"] = barcode
            final.append(record)
    log_message(f"Final filtering complete: {len(filtered)} -> {len(final)} reads for {barcode}")
    return barcode, out_columns, final, audit


def find_nanotel_summary_files(input_dir):
    log_message(f"Looking for NanoTel summary files in: {input_dir}")
    from telotale.storage.discovery import source_files
    patterns = (r"summary.*\.csv$", r".*summary.*\.csv$", r"nanotel.*\.csv$")
    found = sorted((p for p in source_files(input_dir, '*.csv')
                    if any(re.search(pattern, p.name) for pattern in patterns)
                    and 'filtered_' not in p.name and 'statistics' not in p.name), key=str)
    labels = [extract_barcode_from_path(p) or Path(p).stem for p in found]
    if len(labels) != len(set(labels)):
        raise ValueError('Duplicate NanoTel barcode summaries; refusing to overwrite a population')
    if found:
        log_message(f"Found {len(found)} NanoTel summary files")
    return found


def calculate_summary_stats(processed, threshold):
    groups = {}
    for barcode, (_, rows) in processed.items():
        for row in rows:
            groups.setdefault(row["barcode"], []).append(row)
    stats = []
    for barcode in sorted(groups, key=lambda b: b.encode()):
        rows = groups[barcode]
        lengths = [r["Telomere_length_mismatch"] for r in rows]
        present = [v for v in lengths if v is not None]

        def mean_of(column):
            values = [r[column] for r in rows if r[column] is not None]
            return r_mean(values) if values else float("nan")

        stats.append({
            "barcode": barcode,
            "amount_of_telomeres": len(rows),
            "median_telomere_length": r_round(r_median(lengths), 1) if present else None,
            "below_threshold_pct": r_round(100 * r_mean([1.0 if v < threshold else 0.0 for v in present]), 1)
            if present else float("nan"),
            "med_read_len": r_round(r_median([r["sequence_length"] for r in rows]), 1),
            "mean_density": r_round(mean_of("telo_density_mismatch"), 3),
            "mean_telo_start": r_round(mean_of("Telomere_start_mismatch"), 1),
        })
    for barcode, (_, rows) in processed.items():
        if not rows:
            stats.append({"barcode": barcode, "amount_of_telomeres": 0, "median_telomere_length": None,
                          "below_threshold_pct": None, "med_read_len": None, "mean_density": None,
                          "mean_telo_start": None})
    pct = f"below_{as_character(float(threshold))}bp_pct"
    for row in stats:
        row[pct] = row.pop("below_threshold_pct")
    columns = ["barcode", "amount_of_telomeres", "median_telomere_length", pct,
               "med_read_len", "mean_density", "mean_telo_start"]
    return columns, [{c: r[c] for c in columns} for r in stats]


def _num(x):
    """Show a value as R's paste() would."""
    return as_character(x)


def write_report(processed, stats_columns, stats, path, config, threshold):
    log_message("Generating NanoTel analysis report")
    total = sum(len(rows) for _, rows in processed.values())
    now = _dt.datetime.now()
    lines = [rep_str("=", 80), "NANOTEL BATCH ANALYSIS REPORT", rep_str("=", 80),
             f"Analysis date: {now:%Y-%m-%d}", f"Analysis time: {now:%H:%M:%S}", "",
             "ANALYSIS PARAMETERS:",
             f"  Input directory: {config['input_dir']}",
             f"  Output directory: {config['output_dir']}",
             f"  Density threshold: {_num(config.get('density_threshold', 0.75))}",
             f"  Max telomere start: {_num(config.get('max_telomere_start', 150))}",
             f"  Maximum edge distance: {_num(config.get('max_edge_distance', config.get('min_edge_distance', 134)))}",
             "", "PROCESSING RESULTS:",
             f"  Total barcodes processed: {len(processed)}",
             f"  Total reads after filtering: {total}",
             f"  Average reads per barcode: {_num(r_round(total / len(processed), 1))}",
             "", "BARCODE DETAILS:"]

    def report_mean(values, digits):
        present = [v for v in values if v is not None]
        if not present:
            return "Unavailable"
        return _num(r_round(r_mean(present), digits))

    for barcode, (_, rows) in processed.items():
        lines += [f"   {barcode.upper()} :", f"    Reads: {len(rows)}",
                  f"    Mean telomere length: {report_mean([r['Telomere_length_mismatch'] for r in rows], 1)} bp",
                  f"    Mean read length: {report_mean([r['sequence_length'] for r in rows], 1)} bp",
                  f"    Mean density: {report_mean([r['telo_density_mismatch'] for r in rows], 3)}", ""]
    lines += ["SUMMARY STATISTICS:", ""]
    pct = stats_columns[3]
    for row in stats:
        lines += [f"   {row['barcode'].upper()} :", f"    Telomeres: {row['amount_of_telomeres']}",
                  f"    Median length: {_num(row['median_telomere_length'])} bp",
                  f"    Below {_num(float(threshold))} bp: {_num(row[pct])} %",
                  f"    Median read length: {_num(row['med_read_len'])} bp",
                  f"    Mean density: {_num(row['mean_density'])}", ""]
    lines += ["OUTPUT FILES:", "  - Filtered summary files: filtered_summary*.csv",
              "  - Summary statistics: nanotel_summary_statistics.csv",
              "  - Analysis report: nanotel_analysis_report.txt", "",
              "NEXT STEPS:", "  1. Review filtered summary files for quality",
              "  2. Proceed with mapping analysis using filtered data",
              "  3. Check summary statistics for outliers", "", rep_str("=", 80)]
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")
    log_message(f"Analysis report saved to: {Path(path).name}")


def _number_or_none(value):
    if value is None:
        return None
    return float(value)


def run(config) -> dict:
    """Filter saved summaries; return barcode -> (columns, rows).

    ``min_read_length`` is authoritative. ``read_length`` is a compatibility
    fallback for older configurations without a non-null canonical value.
    Application defaults/explicit overrides are resolved before this stage;
    neither value being present retains the optional length filter behavior.
    """
    for key in ("input_dir", "output_dir"):
        if key not in config:
            raise ValueError(f"Missing required configuration parameters: {key}")
    density_threshold = float(config.get("density_threshold") if config.get("density_threshold") is not None else 0.75)
    max_telomere_start = float(config.get("max_telomere_start") if config.get("max_telomere_start") is not None else 150)
    edge = config.get("max_edge_distance")
    if edge is None:
        edge = config.get("min_edge_distance")
    max_edge_distance = float(edge if edge is not None else 134)
    min_read_length = config.get("min_read_length")
    if min_read_length is None:
        min_read_length = config.get("read_length")
    min_read_length = _number_or_none(min_read_length)
    summary_only = bool(config.get("summary_only") or False)
    threshold = config.get("short_telomere_threshold_bp")
    threshold = 2000 if threshold is None else threshold
    if threshold <= 0:
        raise ValueError("Short telomere threshold must be greater than zero")

    log_message("Configuration loaded successfully")
    log_message(f"Input directory: {config['input_dir']}")
    log_message(f"Output directory: {config['output_dir']}")
    files = find_nanotel_summary_files(config["input_dir"])
    if not files:
        raise ValueError("No NanoTel summary files found in input directory")
    log_message(f"Found {len(files)} NanoTel files to process")

    output_dir = Path(config["output_dir"])
    output_dir.mkdir(parents=True, exist_ok=True)
    processed, failures = {}, []
    flat = summary_only or bool(config.get("flat_output"))
    from telotale.storage.discovery import barcode_directories
    existing_folders = {}
    for folder in barcode_directories(output_dir):
        if folder.name in existing_folders:
            raise ValueError(f'Duplicate output barcode folders: {folder.name}')
        existing_folders[folder.name] = folder
    for i, path in enumerate(files):
        report_stage_progress("telomere-filtering", i, len(files), os.path.basename(path))
        try:
            barcode, columns, rows, audit = process_nanotel_barcode(
                path, density_threshold, max_telomere_start, max_edge_distance, min_read_length)
            folder = output_dir if flat else existing_folders.get(barcode, output_dir / barcode)
            name = "filtered_summary" + re.sub("bc", "BC", barcode).upper() + ".csv"
            rtable.write_csv(folder / name, columns, rows)
            rtable.write_csv(output_dir / f"{barcode}_filtration_reasons.csv",
                             ["read_id", "Serial", "reason"], audit)
            processed[barcode] = (columns, rows)
        except Exception as error:  # every input is attempted, then the batch fails
            log_message(f"Error processing {os.path.basename(path)} : {error}", "ERROR")
            failures.append(f"{os.path.basename(path)}: {error}")
    report_stage_progress("telomere-filtering", len(files), len(files))
    if failures:
        raise RuntimeError(f"NanoTel filtering failed for {len(failures)} file(s): " + "; ".join(failures))
    log_message(f"Batch processing complete. Processed {len(processed)} barcodes successfully")
    if not processed:
        return processed

    stats_columns, stats = calculate_summary_stats(processed, threshold)
    rtable.write_csv(output_dir / "nanotel_summary_statistics.csv", stats_columns, stats)
    log_message("Summary statistics saved to: nanotel_summary_statistics.csv")
    write_report(processed, stats_columns, stats, output_dir / "nanotel_analysis_report.txt",
                 config, threshold)
    log_message("NanoTel batch analysis completed successfully!")
    return processed
