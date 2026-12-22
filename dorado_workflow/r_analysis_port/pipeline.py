"""Post-analysis pipeline: port of r_analysis/main_analysis_pipeline.R.

Usage: python -m dorado_workflow.r_analysis_port CONFIG_JSON TRIAL_NAME
(the same arguments main_analysis_pipeline.R takes).
"""
from __future__ import annotations

import csv
import datetime as _dt
import json
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

from . import filtering, mapping
from .rtable import as_character, r_round
from .util import extract_barcode_names, find_files_by_pattern, log_message, rep_str

R_ANALYSIS_DIR = Path(__file__).resolve().parents[1] / "r_analysis"


def _flag(config, name):
    value = config.get(name)
    return True if value is None else bool(value)


def run_methylation_in_r(section):
    """Methylation is not ported yet: run batch_methylation_prep.R as R does."""
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as handle:
        json.dump(section, handle, indent=2)
        path = handle.name
    try:
        done = subprocess.run(["Rscript", "batch_methylation_prep.R", path], cwd=R_ANALYSIS_DIR)
    finally:
        os.remove(path)
    if done.returncode != 0:
        raise RuntimeError(f"Methylation analysis failed with exit code: {done.returncode}")


def main(config_file, trial_name=None):
    print("Starting Complete R Analysis Pipeline\n=====================================\n")
    config = json.loads(Path(config_file).read_text(encoding="utf-8"))
    if trial_name is not None:
        config["trial_name"] = trial_name
    missing = [s for s in ("nanotel_analysis", "mapping_analysis", "methylation_analysis") if s not in config]
    if missing:
        raise ValueError("Missing required configuration sections: " + ", ".join(missing))
    started = time.time()
    results = {}
    log_message("Starting complete R analysis pipeline")
    log_message(f"Base output directory: {config.get('base_output_dir')}")
    stop_on_error = _flag(config, "stop_on_error")

    if _flag(config, "run_nanotel_analysis"):
        log_message("=" * 50); log_message("STEP 1: NANOTEL ANALYSIS"); log_message("=" * 50)
        try:
            section = dict(config["nanotel_analysis"])
            if config.get("trial_name") is not None:
                section["trial_name"] = config["trial_name"]
            filtering.run(section)
            log_message("✓ NanoTel analysis completed successfully")
            raw = find_files_by_pattern(config["nanotel_analysis"]["output_dir"], r"(?i)barcode[0-9]+_summary\.csv$")
            barcodes = extract_barcode_names(raw)
            results["nanotel"] = {"barcodes_processed": len(barcodes), "files_processed": len(barcodes),
                                  "barcodes": barcodes}
        except Exception as error:
            log_message(f"✗ NanoTel analysis failed: {error}", "ERROR")
            if stop_on_error:
                raise RuntimeError("Pipeline stopped due to NanoTel analysis failure")
    else:
        log_message("Skipping NanoTel analysis (disabled in config)")

    if _flag(config, "run_mapping_analysis"):
        log_message("=" * 50); log_message("STEP 2: MAPPING ANALYSIS"); log_message("=" * 50)
        try:
            section = dict(config["mapping_analysis"])
            section["nanotel_input_dir"] = config["nanotel_analysis"].get("input_dir")
            if "nanotel" in results:
                section["filtered_nanotel_dir"] = config["nanotel_analysis"].get("output_dir")
            if config.get("trial_name") is not None:
                section["trial_name"] = config["trial_name"]
            section["run_modkit_pileup"] = bool(config.get("run_methylation_analysis") or False)
            mapping.run(section)
            log_message("✓ Mapping analysis completed successfully")
            out = config["mapping_analysis"]["output_dir"]
            mapped = extract_barcode_names(find_files_by_pattern(out, r"mapped.*_combined\.csv$"))
            beds = extract_barcode_names(find_files_by_pattern(out, r"pileup-barcode[0-9]+\.bed$"))
            successful = list(dict.fromkeys(mapped))
            failed, skipped = [], []
            if "nanotel" in results:
                status = Path(out) / "mapping_status.json"
                if status.exists():
                    skipped = [str(b).lower() for b in json.loads(status.read_text()).get("skipped_barcodes", [])]
                done = set(successful) | set(skipped)
                failed = [b for b in dict.fromkeys(results["nanotel"]["barcodes"]) if b not in done]
            results["mapping"] = {"successful": successful, "methylation_barcodes": beds,
                                  "failed": failed, "skipped": skipped,
                                  "total": len(successful) + len(failed) + len(skipped)}
        except Exception as error:
            log_message(f"✗ Mapping analysis failed: {error}", "ERROR")
            if stop_on_error:
                raise RuntimeError("Pipeline stopped due to mapping analysis failure")
    else:
        log_message("Skipping mapping analysis (disabled in config)")

    mapping_result = results.get("mapping") or {}
    if _flag(config, "run_methylation_analysis") and mapping_result.get("methylation_barcodes"):
        log_message("=" * 50); log_message("STEP 3: METHYLATION ANALYSIS"); log_message("=" * 50)
        try:
            section = dict(config["methylation_analysis"])
            section["pileup_bed_dir"] = config["mapping_analysis"]["output_dir"]
            if config.get("trial_name") is not None:
                section["trial_name"] = config["trial_name"]
            run_methylation_in_r(section)
            log_message("✓ Methylation analysis completed successfully")
            processed = Path(config["methylation_analysis"]["output_dir"]) / "processed_data" / "processed_methylation_data.csv"
            files, sites = "Unknown", "Unknown"
            if processed.exists():
                with open(processed, newline="") as handle:
                    rows = list(csv.DictReader(handle))
                files, sites = len({r.get("barcode") for r in rows}), len(rows)
            results["methylation"] = {"processed_files": files, "total_sites": sites}
        except Exception as error:
            log_message(f"✗ Methylation analysis failed: {error}", "ERROR")
            if stop_on_error:
                raise RuntimeError("Pipeline stopped due to methylation analysis failure")
    elif _flag(config, "run_methylation_analysis") and mapping_result.get("successful"):
        log_message("Skipping methylation analysis because no pileup BED files were produced")
    elif _flag(config, "run_methylation_analysis"):
        log_message("Skipping methylation analysis because mapping produced no successful barcodes")
    else:
        log_message("Skipping methylation analysis (disabled in config)")

    minutes = (time.time() - started) / 60
    if not bool(config["nanotel_analysis"].get("summary_only")):
        write_pipeline_report(results, config, minutes)
    log_message("=" * 50); log_message("PIPELINE COMPLETED SUCCESSFULLY"); log_message("=" * 50)
    log_message(f"Total duration: {as_character(r_round(minutes, 1))} minutes")
    return results


def write_pipeline_report(results, config, minutes):
    log_message("Generating comprehensive pipeline report")
    reports = Path(config.get("reports_dir") or config["base_output_dir"])
    reports.mkdir(parents=True, exist_ok=True)
    now = _dt.datetime.now()
    start = now - _dt.timedelta(minutes=minutes)
    on = lambda name: "ENABLED" if _flag(config, name) else "DISABLED"
    lines = [rep_str("=", 80), "COMPLETE R ANALYSIS PIPELINE REPORT", rep_str("=", 80),
             f"Pipeline date: {now:%Y-%m-%d}", f"Pipeline start time: {start:%H:%M:%S}",
             f"Pipeline end time: {now:%H:%M:%S}",
             f"Total duration: {as_character(r_round(minutes, 1))} minutes", "",
             "PIPELINE CONFIGURATION:", f"  Base output directory: {config.get('base_output_dir')}",
             f"  NanoTel analysis: {on('run_nanotel_analysis')}",
             f"  Mapping analysis: {on('run_mapping_analysis')}",
             f"  Methylation analysis: {on('run_methylation_analysis')}",
             f"  Stop on error: {'YES' if _flag(config, 'stop_on_error') else 'NO'}", "",
             "ANALYSIS RESULTS:"]
    if _flag(config, "run_nanotel_analysis"):
        nanotel = results.get("nanotel")
        if nanotel:
            lines += ["", "1. NANOTEL ANALYSIS:", "   Status: SUCCESS",
                      f"   Barcodes processed: {nanotel['barcodes_processed']}",
                      f"   Files processed: {nanotel['files_processed']}",
                      f"   Output directory: {config['nanotel_analysis']['output_dir']}"]
        else:
            lines += ["", "1. NANOTEL ANALYSIS:", "   Status: NOT COMPLETED"]
    if _flag(config, "run_mapping_analysis"):
        m = results.get("mapping")
        if m:
            lines += ["", "2. MAPPING ANALYSIS:", "   Status: SUCCESS",
                      f"   Total processed: {m['total']}",
                      f"   Successful barcodes: {len(m['successful'])}",
                      f"   Skipped barcodes (no reads): {len(m['skipped'])}",
                      f"   Failed barcodes: {len(m['failed'])}",
                      f"   Output directory: {config['mapping_analysis']['output_dir']}"]
            if m["failed"]:
                lines.append("   Failed barcode list: " + ", ".join(m["failed"]))
        else:
            lines += ["", "2. MAPPING ANALYSIS:", "   Status: NOT COMPLETED"]
    if _flag(config, "run_methylation_analysis"):
        me = results.get("methylation")
        if me:
            lines += ["", "3. METHYLATION ANALYSIS:", "   Status: SUCCESS",
                      f"   BED files processed: {me['processed_files']}",
                      f"   Total methylation sites: {me['total_sites']}",
                      f"   Output directory: {config['methylation_analysis']['output_dir']}"]
        else:
            lines += ["", "3. METHYLATION ANALYSIS:", "   Status: NOT COMPLETED (see execution log)"]
    lines += ["", rep_str("=", 80)]
    (reports / "complete_pipeline_report.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    log_message("Complete pipeline report saved to: complete_pipeline_report.txt")


def cli(argv=None):
    args = sys.argv[1:] if argv is None else argv
    if len(args) != 2:
        print("Usage: python -m dorado_workflow.r_analysis_port <config_file> <trial_name>")
        return 1
    if not os.path.exists(args[0]):
        print(f"Error: Configuration file not found: {args[0]}")
        return 1
    try:
        results = main(args[0], args[1])
    except Exception as error:
        print(f"❌ Pipeline failed: {error}")
        return 1
    print("\nComplete R analysis pipeline finished successfully!")
    if "nanotel" in results:
        print(f"NanoTel: Processed {results['nanotel']['barcodes_processed']} barcodes")
    if "mapping" in results:
        print(f"Mapping: Processed {len(results['mapping']['successful'])} barcodes")
    if "methylation" in results:
        print(f"Methylation: {results['methylation']['total_sites']} sites analyzed")
    return 0
