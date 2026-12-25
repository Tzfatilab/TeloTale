"""Python port of dorado_workflow/data/NanoTel.R (command-line compatible).

Run with the same arguments the workflow passes to the R script, e.g.

    python -m dorado_workflow.nanotel_port -i FASTQ_DIR --save_path OUT \\
        --patterns CCCTAA --min_density 0.75 --max_mismatch 1 --analysis ...

Ported so far: canonical pattern search (exact and 1-mismatch), exact TVR/TSQ
search with independent calls and tandem composition, left-end telomeres,
Full and Summary modes, --analysis filtering and reports, the
subtelomeric FASTA for mapping. Not yet ported (the script stops with a clear
message): --rc, --use_filter, --check_right_edge. Kaplan-Meier is supported.
"""
from __future__ import annotations

import argparse
import gzip
import json
import math
import os
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from statistics import median

from ..managers.config_manager import APP_NAME
from . import search
from .repeats import repeat_summary, repeat_coverage, tsq_tandems
from ..utils.cpu_cores import usable_cores
from .search import width

VERSION = f"{APP_NAME}  version v1.1.9-beta 2026-02-19"
GROUPS = 8  # NanoTel.R splits each chunk into 8 interleaved groups
WINDOWS_MAX_WORKERS = 61  # ProcessPoolExecutor refuses more workers than this on Windows


# --------------------------------------------------------------------------- formatting

def r_number(value) -> str:
    """readr::write_csv number: shortest round-trip text, readr exponent style.

    readr occasionally falls back to 17 significant digits (when its grisu3
    conversion gives up); those cells hold the same double but are not
    byte-identical. compare_outputs.py compares them numerically.
    """
    if value is None:
        return "NA"
    if isinstance(value, float):
        if value != value:
            return "NA"
        if value.is_integer() and abs(value) < 1e15:
            return str(int(value))
        text = repr(value)
        if "e" in text:
            mantissa, exponent = text.split("e")
            text = f"{mantissa}e{int(exponent)}"
        return text
    return str(value)


TBL = [1e-1] + [float(10 ** i) for i in range(0, 28)]   # R format.c: tbl[i] = 10^(i-1)
KP_MAX = 27


def _r_scientific(x: float, digits: int = 15):
    """R's scientific() (src/main/format.c) with double precision, as on arm64 macOS."""
    if x == 0.0:
        return 0, 0, 1, False
    neg, r = (1, -x) if x < 0 else (0, x)
    kp = math.floor(math.log10(r)) - digits + 1
    r_prec = r
    if abs(kp) < 10:
        if kp > 0:
            r_prec /= TBL[kp + 1]
        elif kp < 0:
            r_prec *= TBL[-kp + 1]
    elif kp <= -308:
        r_prec = (r * 1e303) / (10.0 ** (kp + 303))
    elif kp < 0:
        r_prec *= 10.0 ** (-kp)   # matches R's output on arm64 (checked on 40,000 values)
    else:
        r_prec /= 10.0 ** kp
    if r_prec < TBL[digits]:
        r_prec *= 10.0
        kp -= 1
    alpha = float(round(r_prec))          # nearbyint: ties to even
    nsig = digits
    for _ in range(digits):
        alpha /= 10.0
        if alpha == math.floor(alpha):
            nsig -= 1
        else:
            break
    if nsig == 0 and digits > 0:
        nsig = 1
        kp += 1
    kpower = kp + digits - 1
    rgt = min(max(digits - kpower, 0), KP_MAX)
    fuzz = 0.5 / TBL[1 + rgt]
    widens = 0 < kpower <= KP_MAX and r < TBL[kpower + 1] - fuzz
    return neg, kpower, nsig, widens


def r_char(value) -> str:
    """One number as R's write.table / as.character print it (formatReal, 15 digits)."""
    if not isinstance(value, float):
        return str(value)
    if value != value:
        return "NA"
    neg, kpower, nsig, widens = _r_scientific(value)
    left = kpower + 1 - (1 if widens else 0)
    sleft = neg + (1 if left <= 0 else left)
    rgt = max(nsig - left, 0)
    mxsl = 1 + neg if left < 0 else sleft
    width_f = mxsl + rgt + (1 if rgt else 0)
    d = nsig - 1
    width_e = neg + (1 if d > 0 else 0) + d + 4 + (2 if (kpower >= 100 or kpower <= -99) else 1)
    if width_f <= width_e:
        return f"{value:.{rgt}f}"
    return f"{value:.{d}e}"


def csv_field(value) -> str:
    """readr::write_csv cell."""
    if value is None:
        return "NA"
    if isinstance(value, (int, float)):
        return r_number(value)
    text = str(value)
    if any(c in text for c in ',"\n\r') or text == "NA":
        return '"' + text.replace('"', '""') + '"'
    return text


def write_csv(path: Path, header: list[str], rows: list[dict]) -> None:
    """Write the NanoTel CSV schema with R-compatible scalar and missing-value formatting."""
    with open(path, "w", encoding="utf-8", newline="") as out:
        out.write(",".join(header) + "\n")
        for row in rows:
            out.write(",".join(csv_field(row.get(c)) for c in header) + "\n")


def table_field(value) -> str:
    """write.table(sep=',', na='', qmethod='double') cell: strings quoted."""
    if value is None:
        return ""
    if isinstance(value, str):
        return '"' + value.replace('"', '""') + '"'
    if isinstance(value, float):
        return r_char(value)
    return str(value)


def to_json(value) -> str:
    """jsonlite::toJSON(auto_unbox=TRUE, digits=NA), compact."""
    return json.dumps(value, separators=(",", ":"), ensure_ascii=False)


def fmt_bp(x) -> str:
    """format(round(x), big.mark=',', scientific=FALSE)."""
    if x is None:
        return "NA"
    return f"{round(x):,}"


# --------------------------------------------------------------------------- input

def list_sequence_files(input_path: str, fmt: str) -> list[str]:
    """Find sequence inputs recursively, preserving the existing file ordering."""
    suffix = {"fastq": r"\.(fastq|fq)(\.gz)?$", "fasta": r"\.(fasta|fa|fna)(\.gz)?$", "bam": r"\.bam$"}[fmt]
    rx = re.compile(suffix, re.IGNORECASE)
    path = Path(input_path)
    if path.is_dir():
        from dorado_workflow.utils.input_files import input_files
        files = [str(p) for p in input_files(path) if rx.search(p.name)]
    elif path.is_file() and rx.search(str(path)):
        files = [str(path)]
    else:
        files = []
    if not files:
        raise SystemExit(f"No {fmt} files found in: {input_path}")
    return sorted(files, key=lambda f: f.encode())   # R list.files: C-locale order


def iter_records(files: list[str], fmt: str):
    """Stream named sequences from FASTA/FASTQ or original-orientation BAM."""
    for path in files:
        if fmt == 'bam':
            from .bam_input import iter_bam_records
            yield from iter_bam_records(path)
            continue
        opener = gzip.open if path.endswith(".gz") else open
        with opener(path, "rt", encoding="ascii") as handle:
            if fmt == "fastq":
                while True:
                    header = handle.readline()
                    if not header:
                        break
                    sequence = handle.readline().rstrip("\r\n")
                    handle.readline()
                    handle.readline()
                    yield header[1:].rstrip("\r\n"), sequence.upper()
            else:
                name, parts = None, []
                for line in handle:
                    line = line.rstrip("\r\n")
                    if line.startswith(">"):
                        if name is not None:
                            yield name, "".join(parts).upper()
                        name, parts = line[1:], []
                    elif line:
                        parts.append(line)
                if name is not None:
                    yield name, "".join(parts).upper()


def chunks(records, size: int):
    """Yield bounded batches without loading the entire input into memory."""
    batch = []
    for record in records:
        batch.append(record)
        if len(batch) == size:
            yield batch
            batch = []
    if batch:
        yield batch


def get_barcode_file_prefix(input_path: str) -> str:
    """Derive the barcode prefix used in output filenames."""
    name = Path(os.path.abspath(input_path)).name
    match = re.search(r"(barcode|bc)[_-]*[0-9]+", name, re.IGNORECASE)
    if match:
        number = re.search(r"[0-9]+", match.group(0)).group(0)
        return f"barcode{int(number):02d}"
    return re.sub(r"^_+|_+$", "", re.sub(r"[^A-Za-z0-9_-]+", "_", name))


# --------------------------------------------------------------------------- per-read analysis

@dataclass
class Settings:
    """Per-read search settings passed to worker processes."""
    pattern: str | tuple[str, ...]
    min_density: float
    max_mismatch: int
    summary_only: bool
    tvr_patterns: tuple[str, ...] = ()
    tsq_pattern: str = 'AACCGC'


def mismatch_summary(boundary, hits: search.Hits, seq: str, pattern: str) -> str | None:
    """Serialize canonical/mismatch composition inside the selected call.

    Canonical coverage takes precedence over overlapping imperfect hits.
    Boundary-clipped canonical matches remain canonical, as in the R summary.
    """
    lo, hi = boundary
    selected = [h for h in hits.matches if h.role == 'canonical' and h.end >= lo and h.start <= hi]
    starts, ends = [h.start for h in selected], [h.end for h in selected]
    observed = [h.matched_sequence for h in selected]
    if any(not o for o in observed):
        return None
    full = [len(o) == len(h.motif) for o, h in zip(observed, selected)]
    labels = ["Mismatch" if f and o != h.motif else "Canonical"
              for o, f, h in zip(observed, full, selected)]

    bases: dict[str, int] = {}
    if starts:
        clipped = [(max(lo, s), min(hi, e)) for s, e in zip(starts, ends)]
        cuts = sorted({s for s, _ in clipped} | {e + 1 for _, e in clipped})
        for a, b in zip(cuts, cuts[1:]):
            covering = [i for i, (s, e) in enumerate(clipped) if s <= a and b - 1 <= e]
            if not covering:
                continue
            active = list(dict.fromkeys(labels[i] for i in covering))
            label = "Canonical" if "Canonical" in active else active[0]
            bases[label] = bases.get(label, 0) + (b - a)
    bases["Unassigned bases"] = width(boundary) - sum(v for k, v in bases.items() if k != "Unassigned bases")

    def count_labels(values):
        counts: dict[str, int] = {}
        for v in values:
            counts[v] = counts.get(v, 0) + 1
        return {k: counts[k] for k in sorted(counts)}

    mismatched = [o for o, f, h in zip(observed, full, selected) if f and o != h.motif]
    result = {"schema_version": 1, "method": "mismatch", "start": lo, "end": hi,
              "base_counts": bases, "match_counts": count_labels(labels),
              "mismatch_motifs": count_labels(list(dict.fromkeys(mismatched)))}
    return to_json(result)


def mode_details(mode: search.ModeResult, seq: str, pattern: str):
    """Density windows and motif hits exported for one method (Full mode)."""
    windows = [(w.start, w.end, w.density) for w in mode.windows]
    hits = [(h.motif, h.matched_sequence, h.start, h.end, h.role, h.max_mismatch)
            for h in mode.hits.matches]
    return windows, hits


def analyze_read(task):
    """analyze_read(): None for a non-telomeric read, else the row and details."""
    name, seq, settings = task
    arr = search.as_array(seq)
    exact = search.analyze_mode(arr, settings.pattern, settings.min_density, False)
    if settings.max_mismatch > 0:
        mism = search.analyze_mode(arr, settings.pattern, settings.min_density, True)
    else:
        mism = exact
    tp, tp2 = exact.position, mism.position
    modes = {'exact': exact, 'mismatch': mism}
    if settings.tvr_patterns:
        combined = search.analyze_mode(arr, settings.pattern, settings.min_density,
                                       settings.max_mismatch > 0, settings.tvr_patterns)
        modes['tvr_inclusive'] = combined
        if settings.tsq_pattern in settings.tvr_patterns:
            groups = {'tsq_inclusive': (settings.tsq_pattern,),
                      'tvr_only': tuple(p for p in settings.tvr_patterns if p != settings.tsq_pattern)}
            for method, group in groups.items():
                if not group:
                    continue
                if set(group) == set(settings.tvr_patterns):
                    modes[method] = combined
                else:
                    selected = [h for h in combined.hits.matches if h.role == 'canonical' or h.motif in group]
                    hits = search.hits_from_matches(len(seq), selected, int(settings.max_mismatch > 0))
                    modes[method] = search.analyze_mode(arr, settings.pattern, settings.min_density,
                                                       settings.max_mismatch > 0, group, hits)
    if max(width(mode.position) for mode in modes.values()) < 30:
        return None

    def values(mode, position):
        density = mode.hits.density(position)
        if position[0] == -1:
            return None, None, None, None
        return density, position[0], position[1], width(position)

    d1, s1, e1, l1 = values(exact, tp)
    d2, s2, e2, l2 = values(mism, tp2)
    row = {"sequence_ID": name, "sequence_length": len(seq),
           "telo_density": d1, "Telomere_start": s1, "Telomere_end": e1, "Telomere_length": l1,
           "telo_density_mismatch": d2, "Telomere_start_mismatch": s2,
           "Telomere_end_mismatch": e2, "Telomere_length_mismatch": l2,
           "repeat_summary": None, "mismatch_summary": None}
    if settings.summary_only:
        row["repeat_coverage"] = None
    if settings.max_mismatch > 0 and s2 is not None and s2 > 0:
        row["mismatch_summary"] = mismatch_summary(tp2, mism.hits, seq, settings.pattern)
    coverage = None
    if settings.tvr_patterns:
        combined = modes['tvr_inclusive']
        for method, suffix in [('tvr_inclusive', '_mismatch_tvr'), ('tsq_inclusive', '_tsq'), ('tvr_only', '_tvr_only')]:
            if method not in modes:
                continue
            mode = modes[method]
            density, start, end, length = values(mode, mode.position)
            row.update({'telo_density'+suffix: density, 'Telomere_start'+suffix: start,
                        'Telomere_end'+suffix: end, 'Telomere_length'+suffix: length})
        if combined.position[0] > 0:
            row['repeat_summary'] = to_json(repeat_summary(combined.position, combined.hits.matches, settings.tsq_pattern))
        coverage = repeat_coverage(name, combined.position, combined.hits.matches, settings.tsq_pattern)
        if settings.summary_only and combined.position[0] > 0:
            row['repeat_coverage'] = to_json(coverage)
        if 'tsq_inclusive' in modes:
            mode = modes['tsq_inclusive']
            counts = tsq_tandems(mode.position, mode.hits.matches, settings.tsq_pattern)
            row['tsq_tandem_counts'] = to_json(counts) if counts is not None else None
    details = None
    if not settings.summary_only:
        details = {method: mode_details(mode, seq, settings.pattern) for method, mode in modes.items()}
        if coverage is not None:
            details['_coverage'] = coverage
    return row, details


# --------------------------------------------------------------------------- report details

def compact_rows(rows: list[tuple[str, tuple]]) -> list[tuple[str, tuple]]:
    """compact_report_rows: merge identical rows of different methods."""
    seen: dict[tuple, int] = {}
    groups: dict[tuple, list] = {}
    for method, fields in rows:
        occurrence = seen.get((method, fields), 0) + 1
        seen[(method, fields)] = occurrence
        key = (fields, occurrence)
        if key not in groups:
            groups[key] = [fields, []]
        if method not in groups[key][1]:
            groups[key][1].append(method)
    return [("|".join(methods), fields) for fields, methods in groups.values()]


class ReportDetails:
    """Writes report_details/<barcode>_reads_{index,density,motifs}.csv.gz."""

    def __init__(self, folder: Path, barcode: str):
        folder.mkdir(parents=True, exist_ok=True)
        self.folder, self.barcode = folder, barcode
        self.files = {kind: gzip.open(folder / f"{barcode}_reads_{kind}.csv.gz", "wt",
                                      compresslevel=6, encoding="utf-8", newline="")
                      for kind in ("index", "density", "motifs")}
        self.files["index"].write('"read_key","read_id","schema_version"\n')
        self.files["density"].write('"read_id","method","start","end","density","convention",'
                                    '"space","schema_version"\n')
        self.files["motifs"].write('"read_id","method","record_type","convention","space","motif",'
                                   '"matched_sequence","start","end","role","max_mismatch",'
                                   '"schema_version"\n')

    def add(self, serial: int, name: str, details) -> None:
        key = str(serial)
        self.files["index"].write(f'{table_field(key)},{table_field(name)},2\n')
        method_names = [method for method in details if method != '_coverage']
        if details.get('_coverage') is not None:
            path = self.folder / f'{self.barcode}_read{serial}_coverage.json'
            path.write_text(json.dumps(details['_coverage'], indent=2, ensure_ascii=False)+'\n', encoding='utf-8')
        windows = [(method, w) for method in method_names for w in details[method][0]]
        for methods, (s, e, d) in compact_rows(windows):
            self.files["density"].write(
                f'{table_field(key)},{table_field(methods)},{s},{e},{table_field(d)},'
                f'"one_based_inclusive","nanotel_analyzed_read",2\n')
        motifs = []
        for method in method_names:
            if method in {"tsq_inclusive", "tvr_only"}:
                continue
            motifs.append((method, ("search_complete", "", "", None, None, "", None)))
            motifs.extend((method, ("match", motif, matched, s, e, role, mm))
                          for motif, matched, s, e, role, mm in details[method][1])
        for methods, (record, motif, matched, s, e, role, mm) in compact_rows(motifs):
            self.files["motifs"].write(",".join([
                table_field(key), table_field(methods), table_field(record),
                '"one_based_inclusive"', '"nanotel_analyzed_read"', table_field(motif),
                table_field(matched), table_field(s), table_field(e), table_field(role),
                table_field(mm), "2"]) + "\n")

    def close(self) -> None:
        for handle in self.files.values():
            handle.close()


def write_read_fasta(path: Path, name: str, seq: str) -> None:
    """Save one analyzed read as gzipped FASTA, wrapping sequence lines at 80 bases."""
    with gzip.open(path, "wt", encoding="ascii") as out:
        out.write(f">{name}\n")
        for i in range(0, len(seq), 80):
            out.write(seq[i:i + 80] + "\n")


# --------------------------------------------------------------------------- main run

SUMMARY_COLUMNS = ["Serial", "sequence_ID", "sequence_length", "telo_density", "Telomere_start",
                   "Telomere_end", "Telomere_length", "telo_density_mismatch",
                   "Telomere_start_mismatch", "Telomere_end_mismatch", "Telomere_length_mismatch",
                   "repeat_summary", "mismatch_summary"]


def worker_count(requested: int | None = None) -> int:
    """Worker processes for read analysis: the requested number, else one per
    usable core; at most 61 on Windows, where Python allows no more."""
    workers = requested or usable_cores()
    if sys.platform == "win32":
        workers = min(workers, WINDOWS_MAX_WORKERS)
    return workers


def run(opt) -> None:
    """Validate supported options, analyze input batches and write NanoTel-compatible outputs."""
    unsupported = [flag for flag, on in (("--rc", opt.rc), ("--use_filter", opt.use_filter),
                                         ("--check_right_edge", opt.check_right_edge)) if on]
    if unsupported:
        raise SystemExit(f"Not yet ported to Python: {', '.join(unsupported)}. Use NanoTel.R.")
    patterns = opt.patterns.split()
    if not patterns:
        raise SystemExit("At least one --patterns value is required.")
    if opt.short_telomere_threshold_bp is None or opt.short_telomere_threshold_bp <= 0:
        raise SystemExit("Short telomere threshold must be greater than zero")

    canonical = (patterns[0].upper() if len(patterns) == 1 else
                 tuple(dict.fromkeys(p.upper() for p in patterns)))
    settings = Settings(canonical, opt.min_density, max(0, min(1, opt.max_mismatch)),
                        opt.summary_only, tuple(dict.fromkeys((opt.tvr_patterns or "").upper().split())),
                        opt.tsq_pattern.upper())
    save = Path(opt.save_path)
    save.mkdir(parents=True, exist_ok=True)
    if not opt.summary_only:
        (save / "reads").mkdir(exist_ok=True)
    log_path = Path(opt.log_path) if opt.log_path else save / "log" / "run.log"
    log_path.parent.mkdir(parents=True, exist_ok=True)
    log = open(log_path, "w", encoding="utf-8")
    log.write(f"{VERSION}\nWork started at: {time.strftime('%Y-%m-%d %H:%M:%S')}\n"
              f"Engine: Python port\nThe patterns to search: {opt.patterns}\n")

    barcode = getattr(opt, 'barcode', None) or get_barcode_file_prefix(opt.input_path)
    if getattr(opt, 'barcode', None) and not re.fullmatch(r'barcode[0-9]+', barcode):
        raise ValueError('Explicit barcode must have the form barcodeNN')
    files = list_sequence_files(opt.input_path, opt.format)
    for path in files:
        log.write(path + "\n")

    subtelomeric = None
    if opt.subtelomeric_output:
        if os.path.exists(opt.subtelomeric_output):
            raise SystemExit(f"Subtelomeric FASTA already exists: {opt.subtelomeric_output}")
        Path(opt.subtelomeric_output).parent.mkdir(parents=True, exist_ok=True)
        subtelomeric = open(opt.subtelomeric_output + ".partial", "w", encoding="ascii")
        method = "variant_inclusive" if settings.tvr_patterns else "mismatch" if settings.max_mismatch > 0 else "exact"
        subtelomeric.write(f";nanotel_subtelomeric_v1 rc=0 right_edge=0 method={method}\n")
    details_writer = None if opt.summary_only else ReportDetails(save / "report_details", barcode)

    rows: list[dict] = []
    lengths: list[int] = []
    serial_start = 1
    workers = worker_count(opt.workers)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for chunk_number, chunk in enumerate(chunks(iter_records(files, opt.format), opt.nrec), start=1):
            print(f"processing chunk {chunk_number} ...", flush=True)
            lengths.extend(len(seq) for _, seq in chunk)
            results = list(pool.map(analyze_read, ((n, s, settings) for n, s in chunk),
                                    chunksize=max(1, len(chunk) // (workers * 8))))
            # Serial numbers follow R's 8 interleaved groups (sequential below 8 reads).
            groups = GROUPS if len(chunk) >= GROUPS else 1
            members = [list(range(g, len(chunk), groups)) for g in range(groups)]
            offset = serial_start
            for indices in members:
                serial = offset
                for i in indices:
                    if results[i] is None:
                        continue
                    row, details = results[i]
                    name, seq = chunk[i]
                    row = {"Serial": serial, **row}
                    rows.append(row)
                    if details_writer is not None:
                        details_writer.add(serial, name, details)
                        write_read_fasta(save / "reads" / f"{barcode}_read{serial}.fasta.gz", name, seq)
                    if subtelomeric is not None:
                        lo, hi = ((row['Telomere_start_mismatch_tvr'], row['Telomere_end_mismatch_tvr'])
                                  if settings.tvr_patterns else
                                  (row["Telomere_start_mismatch"], row["Telomere_end_mismatch"])
                                  if settings.max_mismatch > 0 else
                                  (row["Telomere_start"], row["Telomere_end"]))
                        if lo is not None and hi is not None and hi != len(seq):
                            subtelomeric.write(f">subtelo_{serial} start={hi} end={len(seq)} "
                                               f"length={len(seq)}\n{seq[hi:]}\n")
                    serial += 1
                offset += len(indices)
            if rows:
                serial_start = max(r["Serial"] for r in rows) + 1

    if details_writer is not None:
        details_writer.close()
    if subtelomeric is not None:
        subtelomeric.close()
        os.replace(opt.subtelomeric_output + ".partial", opt.subtelomeric_output)

    columns = SUMMARY_COLUMNS[:-2]
    if settings.tvr_patterns:
        columns += ['telo_density_mismatch_tvr', 'Telomere_start_mismatch_tvr',
                    'Telomere_end_mismatch_tvr', 'Telomere_length_mismatch_tvr']
        if settings.tsq_pattern in settings.tvr_patterns:
            columns += ['tsq_tandem_counts']
            for suffix in ['_tsq', '_tvr_only']:
                columns += ['telo_density'+suffix, 'Telomere_start'+suffix,
                            'Telomere_end'+suffix, 'Telomere_length'+suffix]
    columns += SUMMARY_COLUMNS[-2:] + (["repeat_coverage"] if opt.summary_only else [])
    write_csv(save / f"{barcode}_summary.csv", columns, rows)
    print(f"NanoTel summary CSV saved to: {save / f'{barcode}_summary.csv'}", flush=True)
    if not opt.summary_only:
        with open(save / f"{barcode}_reads_ids.txt", "w", encoding="utf-8") as out:
            out.writelines(r["sequence_ID"] + "\n" for r in rows)
    log.write(f"Total reads in sample: {len(lengths)}\n"
              f"Number of reads which identified as Telomeric: {len(rows)}\n")

    if opt.analysis:
        write_analysis(opt, save, barcode, rows, columns, lengths, settings)
    log.write(f"Work ended at: {time.strftime('%Y-%m-%d %H:%M:%S')}\n")
    log.close()


def write_analysis(opt, save: Path, barcode: str, rows, columns, lengths, settings) -> None:
    """Apply the R analysis filters and write descriptive and optional KM reports.

    Selected canonical exact/mismatch measurements drive filtering and KM;
    variant-inclusive lengths do not replace them. KM uses the density/start
    population before the running-median edge filter. Visible descriptive
    statistics use the final population after that filter."""
    suffix = "_mismatch" if settings.max_mismatch > 0 else ""
    c_density, c_start = "telo_density" + suffix, "Telomere_start" + suffix
    c_length = "Telomere_length" + suffix

    step1 = [r for r in rows if r[c_density] is not None and r[c_start] is not None
             and r[c_density] >= opt.min_density and r[c_start] <= opt.max_telomere_start]
    km_result = None
    if opt.include_km:
        from .kaplan_meier import fit_km_result, make_km_statistics, format_km_report, BUFFER
        km_input = [dict(sequence_length=r['sequence_length'], telomere_length=r[c_length],
                         telomere_end=r['Telomere_end' + suffix]) for r in step1]
        km_result = fit_km_result(km_input)
    # Keep R's stable ordering for equal read lengths; do not regroup ties here.
    ordered = sorted(step1, key=lambda r: -r["sequence_length"])
    lengths_so_far = []
    for r in ordered:
        lengths_so_far.append(r[c_length])
        running = float(median(lengths_so_far))
        r["TelLenMM_RunningMed"] = running
        r["SeqLen_minus_RunMed"] = r["sequence_length"] - running
    final = [r for r in ordered if r["SeqLen_minus_RunMed"] > opt.max_edge_distance]

    if not opt.summary_only:
        edge = {r["Serial"]: r["SeqLen_minus_RunMed"] for r in ordered}
        audit = []
        for r in rows:
            reasons = []
            d, s = r[c_density], r[c_start]
            if d is None:
                reasons.append("Telomere density unavailable")
            elif d < opt.min_density:
                reasons.append(f"Telomere density {d:.4f} below minimum {opt.min_density:.4f}")
            if s is None:
                reasons.append("Telomere start unavailable")
            elif s > opt.max_telomere_start:
                reasons.append(f"Telomere start {s} bp exceeds maximum {opt.max_telomere_start} bp")
            value = edge.get(r["Serial"])
            if not reasons and (value is None or value <= opt.max_edge_distance):
                reasons.append("Edge-filter measurement unavailable" if value is None else
                               "Edge filter: read length minus running median telomere length "
                               f"({r_char(value)} bp) is not greater than {opt.max_edge_distance} bp")
            audit.append({"sequence_ID": r["sequence_ID"], "Serial": r["Serial"],
                          "reason": "; ".join(reasons) if reasons else "Passed NanoTel filters"})
        (save / "report_details").mkdir(exist_ok=True)
        write_csv(save / "report_details" / f"{barcode}_filter_reasons.csv",
                  ["sequence_ID", "Serial", "reason"], audit)

    write_csv(save / f"{barcode}_filtered_sorted_summary.csv",
              columns + ["TelLenMM_RunningMed", "SeqLen_minus_RunMed"], final)

    n_reads = len(final)
    final_lengths = [r[c_length] for r in final]
    med_telo = float(median(final_lengths)) if final_lengths else None
    pct_short = (round(100 * sum(v < opt.short_telomere_threshold_bp for v in final_lengths) / n_reads, 1)
                 if n_reads else None)
    lines = [f"Results for {barcode}", "==========================================",
             f"Number of telomeric reads (post-filtration) : {fmt_bp(n_reads)}", "",
             f"Median Telomeric Length (post-filtration)  : {fmt_bp(med_telo)} bp",
             f"% of telomeres shorter than {opt.short_telomere_threshold_bp} bp : "
             f"{r_number(pct_short) if pct_short is not None else 'NA'}%"]
    if km_result is not None:
        n_complete = sum(r['sequence_length'] - r['Telomere_end' + suffix] >= BUFFER for r in final)
        n_censored = n_reads - n_complete
        censoring_pct = 100 * n_censored / n_reads if n_reads else None
        lines += [f'Complete Telomeric Reads : {fmt_bp(n_complete)}',
                  f'Incomplete Telomeric Reads : {fmt_bp(n_censored)}',
                  f'Censoring Rate : {r_char(round(censoring_pct, 1)) if censoring_pct is not None else "NA"}%',
                  '', *format_km_report(km_result)]
    if n_reads == 0:
        lines += ["", "No reads passed the NanoTel analysis filters; length and percentage "
                      "statistics are unavailable."]
    with open(save / f"{barcode}_results.txt", "w", encoding="utf-8") as out:
        out.write("\n".join(lines) + "\n")

    def number(x):
        return int(x) if isinstance(x, float) and x.is_integer() else x

    report = {"barcode": barcode,
              "number_of_telomeric_reads_post_filtration": n_reads,
              "median_telomeric_length_post_filtration_bp": number(med_telo),
              "short_telomere_threshold_bp": opt.short_telomere_threshold_bp,
              "telomeres_shorter_than_threshold_pct": number(pct_short),
              "total_read_length_median_bp": number(float(median(lengths))) if lengths else None,
              "analyzed_read_reverse_complemented": False}
    if km_result is not None:
        show = km_result['status'] == 'reportable'
        report.update(complete_telomeric_reads=n_complete, incomplete_telomeric_reads=n_censored,
                      censoring_rate_pct=censoring_pct,
                      km_median_telomeric_length_bp=km_result['median'] if show else None,
                      km_median_95_ci_lower_bp=km_result['lower'] if show else None,
                      km_median_95_ci_upper_bp=km_result['upper'] if show else None,
                      km_whole_relative_ci_width_pct=km_result['relative_ci_width_pct'],
                      km_reporting_reason=km_result['reason'])
        stats = make_km_statistics(barcode, km_input, km_result)
        # R write_csv(na=""): keep unavailable estimates blank, never export withheld values.
        write_csv(save / f'{barcode}_km_statistics.csv', list(stats),
                  [{k: '' if v is None else v for k, v in stats.items()}])
    with open(save / f"{barcode}_analysis.json", "w", encoding="utf-8") as out:
        out.write(json.dumps(report, indent=2, ensure_ascii=False) + "\n")

    if not opt.summary_only and not opt.no_plots:
        render_plots(opt, save, barcode, columns, ordered, settings)


def render_plots(opt, save: Path, barcode: str, columns, ordered, settings) -> None:
    """Save the two analysis figures NanoTel.R saves (Full mode), drawn in Python."""
    from . import plots
    plots.render(ordered, save, barcode, float(opt.max_edge_distance), settings.max_mismatch, include_km=opt.include_km)
    print("NanoTel figures saved to: " + str(save / "report_details"), flush=True)


def parse_args(argv=None):
    """Parse the NanoTel-compatible CLI and reject unsupported window lengths."""
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-i", "--input_path", required=True)
    p.add_argument("--save_path", required=True)
    p.add_argument("--log_path")
    p.add_argument("--subtelomeric_output")
    p.add_argument("--format", default="fastq", choices=["fastq", "fasta", "bam"])
    p.add_argument("--barcode", help="Explicit barcodeNN output prefix for workflow inputs")
    p.add_argument("-n", "--nrec", type=int, default=10000)
    p.add_argument("-r", "--rc", action="store_true")
    p.add_argument("--patterns", required=True)
    p.add_argument("--min_density", type=float, default=0.6)
    p.add_argument("--subseq_length", type=int, default=100)
    p.add_argument("--use_filter", action="store_true")
    p.add_argument("--check_right_edge", action="store_true")
    p.add_argument("--include_km", action="store_true")
    p.add_argument("--summary_only", action="store_true")
    p.add_argument("--tsq_pattern", default="AACCGC")
    p.add_argument("--tvr_patterns")
    p.add_argument("--max_mismatch", type=int, default=0)
    p.add_argument("--short_telomere_threshold_bp", type=int, default=2000)
    p.add_argument("--version", action="store_true")
    p.add_argument("--analysis", action="store_true")
    p.add_argument("--organism")
    p.add_argument("--max_telomere_start", type=int, default=150)
    p.add_argument("--max_edge_distance", type=int, default=134)
    p.add_argument("--workers", type=int, default=None, help="Python only: worker processes")
    p.add_argument("--no_plots", action="store_true", help="Python only: skip the two figures")
    opt = p.parse_args(argv)
    if opt.subseq_length != search.SUBSEQ_LENGTH:
        raise SystemExit("Not yet ported to Python: --subseq_length other than 100. Use NanoTel.R.")
    return opt


def main(argv=None) -> int:
    """Run the CLI, with a version-only path that does not require analysis arguments."""
    if argv is None and "--version" in sys.argv:
        print(VERSION)
        return 0
    run(parse_args(argv))
    return 0
