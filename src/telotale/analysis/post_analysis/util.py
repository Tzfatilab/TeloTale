"""Shared helpers: port of r_analysis/functions/utils.R."""
from __future__ import annotations

import datetime as _dt
import os
import re
import sys


def log_message(message, level="INFO"):
    stamp = _dt.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{stamp}] [{level}] {message}", flush=True)


def report_stage_progress(stage, completed, total, detail="complete"):
    """Emit typed subprocess progress while retaining readable CLI diagnostics."""
    if total <= 0:
        return
    print(f"Stage progress: {stage} {completed}/{total} ({detail})", flush=True)
    from telotale.contracts.events import PipelineEvent, EventKind, emit_subprocess_event
    emit_subprocess_event(PipelineEvent(EventKind.PROGRESS, stage=stage, message=detail,
                                    completed=completed, total=total, unit='barcodes'))


def rep_str(text, times):
    return text * times


def clean_read_id(value):
    """sub('[[:space:]].*$', '', x): the read token before any FASTQ annotation."""
    if value is None:
        return None
    return re.sub(r"[ \t\n\r\f\v].*$", "", str(value), flags=re.S)


def find_files_by_pattern(directory, pattern, recursive=True):
    """list.files(directory, pattern, full.names = TRUE, recursive = TRUE)."""
    if not os.path.isdir(directory):
        print(f"Warning: Directory does not exist: {directory}", file=sys.stderr)
        return []
    rx = re.compile(pattern)
    found = []
    for root, dirs, files in os.walk(directory):
        dirs[:] = [d for d in dirs if not d.startswith(".")]
        for name in files:
            if not name.startswith(".") and rx.search(name):
                found.append(os.path.join(root, name))
        if not recursive:
            break
    found.sort(key=lambda p: p.encode())
    print(f"Found {len(found)} files matching pattern ' {pattern} ' in {directory}")
    return found


def extract_barcode_from_path(path):
    """extract_barcode_from_path: barcodeNN (or bcNN) in the file or parent name."""
    labels = [os.path.basename(path), os.path.basename(os.path.dirname(path))]
    # Summary mode writes this compact filename directly under nanotel/.
    # The usual token boundary intentionally rejects embedded barcode strings,
    # so recognize this known export format before applying the generic rule.
    for label in labels:
        match = re.fullmatch(r"filtered_summary[_-]?(?:barcode|bc)([0-9]+)\.csv", label, re.I)
        if match:
            return f"barcode{int(match.group(1)):02d}"
    for prefix in ("barcode", "bc"):
        rx = re.compile(rf"(?<![A-Za-z0-9]){prefix}[0-9]+(?![A-Za-z0-9])", re.I)
        for label in labels:
            match = rx.search(label)
            if match:
                number = int(re.search(r"[0-9]+", match.group(0)).group(0))
                return f"barcode{number:02d}"
    print(f"Warning: Could not extract barcode from: {path}", file=sys.stderr)
    return None


def normalize_barcode_name(value):
    if value is None:
        return None
    value = str(value)
    if re.match(r"^(bc|barcode)", value, re.I):
        number = re.search(r"\d+", value)
        if number:
            return f"barcode{int(number.group(0)):02d}"
    return value.lower()


def extract_barcode_names(paths):
    """main_analysis_pipeline.R extract_barcode_names: unique, in path order."""
    numbers = []
    for path in paths:
        for match in re.findall(r"barcode([0-9]+)", path, re.I):
            number = int(match)
            if number not in numbers:
                numbers.append(number)
    return [f"barcode{n:02d}" for n in numbers]
