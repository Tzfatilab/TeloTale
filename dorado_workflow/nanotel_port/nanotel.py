"""Python port of dorado_workflow/data/NanoTel.R (command-line compatible).

Run with the same arguments the workflow passes to the R script, e.g.

    python -m dorado_workflow.nanotel_port -i FASTQ_DIR --save_path OUT \\
        --patterns CCCTAA --min_density 0.75 --max_mismatch 1 --analysis ...

Ported so far: canonical pattern search (exact and 1-mismatch), left-end
telomeres, Full and Summary modes, --analysis filtering and reports, the
subtelomeric FASTA for mapping. Not yet ported (the script stops with a clear
message): --tvr_patterns, --include_km, --rc, --use_filter, --check_right_edge.
"""
from __future__ import annotations

import argparse
import gzip
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from statistics import median

from . import search
from .search import width

VERSION = "Telomere Analyzer  version v1.1.9-beta 2026-02-19"
GROUPS = 8  # NanoTel.R splits each chunk into 8 interleaved groups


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
    suffix = {"fastq": r"\.(fastq|fq)(\.gz)?$", "fasta": r"\.(fasta|fa|fna)(\.gz)?$"}[fmt]
    rx = re.compile(suffix, re.IGNORECASE)
    path = Path(input_path)
    if path.is_dir():
        files = [str(p) for p in path.rglob("*") if p.is_file() and rx.search(p.name)]
    elif path.is_file() and rx.search(str(path)):
        files = [str(path)]
    else:
        files = []
    if not files:
        raise SystemExit(f"No {fmt} files found in: {input_path}")
    return sorted(files, key=lambda f: f.encode())   # R list.files: C-locale order


def iter_records(files: list[str], fmt: str):
    """Yield (name, sequence) from all files in order, as readDNAStringSet does."""
    for path in files:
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
    batch = []
    for record in records:
        batch.append(record)
        if len(batch) == size:
            yield batch
            batch = []
    if batch:
        yield batch


def get_barcode_file_prefix(input_path: str) -> str:
    name = Path(os.path.abspath(input_path)).name
    match = re.search(r"(barcode|bc)[_-]*[0-9]+", name, re.IGNORECASE)
    if match:
        number = re.search(r"[0-9]+", match.group(0)).group(0)
        return f"barcode{int(number):02d}"
    return re.sub(r"^_+|_+$", "", re.sub(r"[^A-Za-z0-9_-]+", "_", name))


# --------------------------------------------------------------------------- per-read analysis

@dataclass
class Settings:
    pattern: str
    min_density: float
    max_mismatch: int
    summary_only: bool


def mismatch_summary(boundary, hits: search.Hits, seq: str, pattern: str) -> str | None:
    lo, hi = boundary
    keep = (hits.ends >= lo) & (hits.starts <= hi)
    starts, ends = hits.starts[keep].tolist(), hits.ends[keep].tolist()
    observed = [seq[s - 1:e] for s, e in zip(starts, ends)]
    if any(not o for o in observed):
        return None
    full = [len(o) == len(pattern) for o in observed]
    labels = ["Mismatch" if f and o != pattern else "Canonical" for o, f in zip(observed, full)]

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

    mismatched = [o for o, f in zip(observed, full) if f and o != pattern]
    result = {"schema_version": 1, "method": "mismatch", "start": lo, "end": hi,
              "base_counts": bases, "match_counts": count_labels(labels),
              "mismatch_motifs": count_labels(list(dict.fromkeys(mismatched)))}
    return to_json(result)


def mode_details(mode: search.ModeResult, seq: str, pattern: str):
    """Density windows and motif hits exported for one method (Full mode)."""
    windows = [(w.start, w.end, w.density) for w in mode.windows]
    hits = [(pattern, seq[s - 1:e], s, e, mode.hits.max_mismatch)
            for s, e in zip(mode.hits.starts.tolist(), mode.hits.ends.tolist())]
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
    if max(width(tp), width(tp2)) < 30:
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
    details = None
    if not settings.summary_only:
        details = {"exact": mode_details(exact, seq, settings.pattern),
                   "mismatch": mode_details(mism, seq, settings.pattern)}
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
        windows = [(method, w) for method in ("exact", "mismatch") for w in details[method][0]]
        for methods, (s, e, d) in compact_rows(windows):
            self.files["density"].write(
                f'{table_field(key)},{table_field(methods)},{s},{e},{table_field(d)},'
                f'"one_based_inclusive","nanotel_analyzed_read",2\n')
        motifs = []
        for method in ("exact", "mismatch"):
            motifs.append((method, ("search_complete", "", "", None, None, "", None)))
            motifs.extend((method, ("match", motif, matched, s, e, "canonical", mm))
                          for motif, matched, s, e, mm in details[method][1])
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
    with gzip.open(path, "wt", encoding="ascii") as out:
        out.write(f">{name}\n")
        for i in range(0, len(seq), 80):
            out.write(seq[i:i + 80] + "\n")


# --------------------------------------------------------------------------- main run

SUMMARY_COLUMNS = ["Serial", "sequence_ID", "sequence_length", "telo_density", "Telomere_start",
                   "Telomere_end", "Telomere_length", "telo_density_mismatch",
                   "Telomere_start_mismatch", "Telomere_end_mismatch", "Telomere_length_mismatch",
                   "repeat_summary", "mismatch_summary"]


def run(opt) -> None:
    unsupported = [flag for flag, on in (("--tvr_patterns", opt.tvr_patterns), ("--include_km", opt.include_km),
                                         ("--rc", opt.rc), ("--use_filter", opt.use_filter),
                                         ("--check_right_edge", opt.check_right_edge)) if on]
    if unsupported:
        raise SystemExit(f"Not yet ported to Python: {', '.join(unsupported)}. Use NanoTel.R.")
    patterns = opt.patterns.split()
    if len(patterns) != 1:
        raise SystemExit("Not yet ported to Python: more than one --patterns value. Use NanoTel.R.")
    if opt.short_telomere_threshold_bp is None or opt.short_telomere_threshold_bp <= 0:
        raise SystemExit("Short telomere threshold must be greater than zero")

    settings = Settings(patterns[0].upper(), opt.min_density, max(0, min(1, opt.max_mismatch)),
                        opt.summary_only)
    save = Path(opt.save_path)
    save.mkdir(parents=True, exist_ok=True)
    if not opt.summary_only:
        (save / "reads").mkdir(exist_ok=True)
    log_path = Path(opt.log_path) if opt.log_path else save / "log" / "run.log"
    log_path.parent.mkdir(parents=True, exist_ok=True)
    log = open(log_path, "w", encoding="utf-8")
    log.write(f"{VERSION}\nWork started at: {time.strftime('%Y-%m-%d %H:%M:%S')}\n"
              f"Engine: Python port\nThe patterns to search: {opt.patterns}\n")

    barcode = get_barcode_file_prefix(opt.input_path)
    files = list_sequence_files(opt.input_path, opt.format)
    for path in files:
        log.write(path + "\n")

    subtelomeric = None
    if opt.subtelomeric_output:
        if os.path.exists(opt.subtelomeric_output):
            raise SystemExit(f"Subtelomeric FASTA already exists: {opt.subtelomeric_output}")
        Path(opt.subtelomeric_output).parent.mkdir(parents=True, exist_ok=True)
        subtelomeric = open(opt.subtelomeric_output + ".partial", "w", encoding="ascii")
        method = "mismatch" if settings.max_mismatch > 0 else "exact"
        subtelomeric.write(f";nanotel_subtelomeric_v1 rc=0 right_edge=0 method={method}\n")
    details_writer = None if opt.summary_only else ReportDetails(save / "report_details", barcode)

    rows: list[dict] = []
    lengths: list[int] = []
    serial_start = 1
    workers = opt.workers or os.cpu_count() or 1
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
                        lo, hi = ((row["Telomere_start_mismatch"], row["Telomere_end_mismatch"])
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

    columns = SUMMARY_COLUMNS + (["repeat_coverage"] if opt.summary_only else [])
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
    suffix = "_mismatch" if settings.max_mismatch > 0 else ""
    c_density, c_start = "telo_density" + suffix, "Telomere_start" + suffix
    c_length = "Telomere_length" + suffix

    step1 = [r for r in rows if r[c_density] is not None and r[c_start] is not None
             and r[c_density] >= opt.min_density and r[c_start] <= opt.max_telomere_start]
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
    with open(save / f"{barcode}_analysis.json", "w", encoding="utf-8") as out:
        out.write(json.dumps(report, indent=2, ensure_ascii=False) + "\n")

    if not opt.summary_only and not opt.no_plots:
        render_plots(opt, save, barcode, columns, ordered, settings)


def render_plots(opt, save: Path, barcode: str, columns, ordered, settings) -> None:
    """Save the two analysis figures with NanoTel.R's own plotting code (Full mode)."""
    rscript = opt.rscript or shutil.which("Rscript")
    if not rscript:
        raise SystemExit("Rscript not found: it is needed to draw the NanoTel figures "
                         "(or pass --no_plots)")
    script = Path(__file__).resolve().parents[1] / "data" / "render_nanotel_plots.R"
    with tempfile.TemporaryDirectory(prefix="nanotel_plots_") as folder:
        plot_input = Path(folder) / "plot_input.csv"
        write_csv(plot_input, columns + ["TelLenMM_RunningMed", "SeqLen_minus_RunMed"], ordered)
        command = [rscript, "--vanilla", str(script), str(plot_input), str(save), barcode,
                   r_number(float(opt.max_edge_distance)), str(settings.max_mismatch)]
        done = subprocess.run(command, capture_output=True, text=True)
        if done.returncode != 0:
            raise SystemExit("Drawing the NanoTel figures failed:\n" + done.stderr.strip())
    print("NanoTel figures saved to: " + str(save / "report_details"), flush=True)


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-i", "--input_path", required=True)
    p.add_argument("--save_path", required=True)
    p.add_argument("--log_path")
    p.add_argument("--subtelomeric_output")
    p.add_argument("--format", default="fastq", choices=["fastq", "fasta"])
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
    p.add_argument("--rscript", help="Python only: Rscript used to draw the figures")
    opt = p.parse_args(argv)
    if opt.subseq_length != search.SUBSEQ_LENGTH:
        raise SystemExit("Not yet ported to Python: --subseq_length other than 100. Use NanoTel.R.")
    return opt


def main(argv=None) -> int:
    if argv is None and "--version" in sys.argv:
        print(VERSION)
        return 0
    run(parse_args(argv))
    return 0
