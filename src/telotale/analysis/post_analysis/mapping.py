"""Mapping step: port of batch_mapping_analysis.R, mapping_functions.R and
mapping_selection.R.

For each barcode: match NanoTel reads to their alignments, apply the MAPQ
(and, for legacy full-read BAMs, reference-position) filters, rank competing
alignments by subtelomeric coverage and boundary distance, write the mapped
tables, make a filtered BAM and, when methylation is on, run modkit pileup.
"""
from __future__ import annotations

import datetime as _dt
import json
import math
import os
import re
import shutil
import subprocess
import tempfile
from collections import deque
from contextlib import closing
from threading import Thread
from pathlib import Path

from telotale.analysis.post_analysis import rtable
from telotale.analysis.post_analysis.rtable import as_character
from telotale.analysis.post_analysis.util import clean_read_id, extract_barcode_from_path, find_files_by_pattern, log_message, normalize_barcode_name, report_stage_progress, rep_str

CIGAR = re.compile(r"^([1-9][0-9]*[MIDNSHP=X])+$")
TOKEN = re.compile(r"([0-9]+)([MIDNSHP=X])")
NOT_RANKED = "Not ranked: missing or ambiguous boundary/orientation/CIGAR"


def _num(value):
    """as.numeric() of one cell."""
    if value is None or isinstance(value, bool):
        return None if value is None else float(value)
    if isinstance(value, (int, float)):
        return float(value)
    try:
        return float(value)
    except ValueError:
        return None


# ----------------------------------------------------------------- inputs

def load_alignment_summary(path):
    if not os.path.exists(path):
        raise FileNotFoundError(f"Alignment summary does not exist: {path}")
    columns, rows = rtable.read_table_tsv(path)
    drop = {"filename", "alignment_bed_hits"}
    columns = [c for c in columns if c not in drop]
    rows = [{c: r[c] for c in columns} for r in rows]
    candidates = ["alignment_mapq", "mapq", "mapping_quality", "alignment_mapping_quality"]
    mapq = next((c for c in candidates if c in columns), None)
    if mapq is None:
        raise ValueError("Alignment summary is missing a MAPQ column. Expected one of: "
                         + ", ".join(candidates) + ". Found columns: " + ", ".join(columns))
    if "alignment_mapq" not in columns:
        columns.append("alignment_mapq")
    for r in rows:
        r["alignment_mapq"] = _num(r[mapq])
    if rows and all(r["alignment_mapq"] is None for r in rows):
        raise ValueError(f"MAPQ column '{mapq}' could not be converted to numeric values")
    required = ["read_id", "alignment_direction", "alignment_genome",
                "alignment_genome_start", "alignment_genome_end"]
    missing = [c for c in required if c not in columns]
    if missing:
        raise ValueError("Alignment summary is missing required columns: " + ", ".join(missing)
                         + ". Found columns: " + ", ".join(columns))
    for r in rows:
        r["alignment_genome_start"] = _num(r["alignment_genome_start"])
        r["alignment_genome_end"] = _num(r["alignment_genome_end"])
        r["read_id_clean"] = clean_read_id(as_character(r["read_id"]) if r["read_id"] is not None else None)
    columns.append("read_id_clean")
    log_message(f"Loaded alignment data: {len(rows)} alignments")
    return columns, rows


def _bam_sam_lines(bam, *, include_header=False):
    """Stream SAM records without retaining sequence/quality/modification data.

    Drain stderr separately so verbose decoder failures cannot block stdout.
    Closing this generator early terminates the decoder, including tag probes.
    """
    command = ['samtools', 'view', *(['-h'] if include_header else []), str(bam)]
    process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                               text=True, encoding='utf-8')
    errors = deque(maxlen=20)

    def collect_errors():
        for message in process.stderr:
            errors.append(message.rstrip())

    reader = Thread(target=collect_errors, daemon=True)
    reader.start()
    try:
        yield from process.stdout
        status = process.wait()
        reader.join()
        if status:
            raise RuntimeError('samtools view failed: ' + '\n'.join(errors))
    finally:
        process.stdout.close()
        if process.poll() is None:
            process.terminate()
            try:
                process.wait(timeout=5)
            except subprocess.TimeoutExpired:
                process.kill()
                process.wait()
        reader.join(timeout=5)
        process.stderr.close()


def get_bam_read_ids(bam):
    log_message(f"Extracting read IDs from BAM: {os.path.basename(bam)}")
    ids, seen, subtelomeric = [], set(), False
    try:
        with closing(_bam_sam_lines(bam, include_header=True)) as records:
            for line in records:
                if line.startswith('@'):
                    if re.match(r"^@CO\tmapping_mode=subtelomeric(;|$)", line.rstrip('\r\n')):
                        subtelomeric = True
                    continue
                name = line.split('\t', 1)[0]
                if name not in seen:
                    seen.add(name)
                    ids.append(name)
    except MemoryError as error:
        raise RuntimeError('Not enough memory while reading BAM identifiers; mapping was not completed.') from error
    except RuntimeError as error:
        raise RuntimeError('Failed to extract read IDs from BAM: ' + str(error)) from error
    log_message(f"Extracted {len(ids)} unique read IDs from BAM")
    return ids, subtelomeric


def _source_exists(path):
    """True for an existing disk file or a present archived native source."""
    if isinstance(path, (str, bytes)):
        return os.path.exists(path)
    return path.exists()


def nanotel_source_files(directory, pattern):
    """find_files_by_pattern, also covering sources archived in source_data.zip.

    A finished run archives its NanoTel summaries; a later post-analysis
    rewrites filtered summaries on disk. Disk files take precedence over their
    archived copies, so each logical source is listed once.
    """
    from telotale.storage.discovery import source_files
    rx = re.compile(pattern)
    root = os.path.abspath(directory)

    def rank(path):
        on_disk = isinstance(path, Path)
        inside = os.path.abspath(os.fspath(path)).startswith(root + os.sep)
        return (not (on_disk and inside), not on_disk)

    # Summary file names carry the barcode; keep one copy of each, preferring
    # the requested folder, then any disk copy, then the archived one.
    chosen = {}
    for path in source_files(directory, "*.csv"):
        name = os.path.basename(path)
        # Like find_files_by_pattern: hidden files include macOS "._" AppleDouble
        # companions on external/network drives, which are not CSV data.
        if name.startswith("."):
            continue
        if rx.search(name) and (name not in chosen or rank(path) < rank(chosen[name])):
            chosen[name] = path
    found = sorted(chosen.values(), key=lambda p: str(p).encode())
    print(f"Found {len(found)} files matching pattern ' {pattern} ' in {directory} (including archived sources)")
    return found


def mapping_read_orientation(nanotel_path):
    name = os.path.basename(nanotel_path)
    analysis_name = re.sub(r"_summary\.csv$", "_analysis.json", name)
    if analysis_name == name:
        return None
    if isinstance(nanotel_path, (str, bytes)):
        nanotel_path = Path(nanotel_path)
    archived = nanotel_path.with_name(analysis_name)
    # Prefer a disk copy; an archived summary keeps its metadata in the same archive.
    candidates = [Path(os.fspath(archived))] + ([] if isinstance(archived, Path) else [archived])
    source = next((c for c in candidates if _source_exists(c)), None)
    if source is None:
        return None
    try:
        metadata = json.loads(source.read_text(encoding="utf-8"))
    except (OSError, ValueError, KeyError):
        return None
    if not isinstance(metadata, dict):
        return None
    if metadata.get("barcode") != re.sub(r"_summary\.csv$", "", os.path.basename(nanotel_path)):
        return None
    value = metadata.get("analyzed_read_reverse_complemented")
    return value if isinstance(value, bool) else None


# ----------------------------------------------------------------- candidate ranking

def mapping_candidate_metrics(row, telomere_start, telomere_end, read_length, reversed_read):
    missing = (None, None)
    cigar, strand = row.get("alignment_cigar"), row.get("alignment_direction")
    if (not isinstance(cigar, str) or not CIGAR.match(cigar) or strand not in ("+", "-")
            or not isinstance(reversed_read, bool)):
        return missing
    values = (telomere_start, telomere_end, read_length)
    if any(v is None or not math.isfinite(v) or v % 1 != 0 for v in values):
        return missing
    if telomere_start < 1 or telomere_end < telomere_start or telomere_end > read_length:
        return missing
    tokens = [(float(n), op) for n, op in TOKEN.findall(cigar)]
    ops = [op for _, op in tokens]
    core = [i for i, op in enumerate(ops) if op not in ("S", "H")]
    if not core or any(op in ("S", "H") for op in ops[min(core):max(core) + 1]):
        return missing
    consumed = [n if op in ("M", "I", "S", "H", "=", "X") else 0.0 for n, op in tokens]
    if sum(consumed) != read_length:
        return missing
    ends, total = [], 0.0
    for c in consumed:
        total += c
        ends.append(total)
    starts = [e - c for e, c in zip(ends, consumed)]
    aligned = [op in ("M", "=", "X") for op in ops]
    starts = [s for s, a in zip(starts, aligned) if a]
    ends = [e for e, a in zip(ends, aligned) if a]
    if not starts:
        return missing
    if (strand == "-") != reversed_read:
        starts, ends = [read_length - e for e in ends], [read_length - s for s in starts]
    lo, hi = telomere_start - 1, telomere_end
    gaps, left_parts, right_parts = [], [], []
    for s, e in zip(starts, ends):
        left_end = min(e, lo)
        if left_end > s:
            left_parts.append(left_end - s)
            gaps.append(("L", lo - left_end))
    for s, e in zip(starts, ends):
        right_start = max(s, hi)
        if e > right_start:
            right_parts.append(e - right_start)
            gaps.append(("R", right_start - hi))
    coverage = sum(left_parts) + sum(right_parts)
    gap_values = [g for side, g in gaps if side == "L"] + [g for side, g in gaps if side == "R"]
    return coverage, (min(gap_values) if gap_values else math.inf)


def select_mapping_candidates(columns, alignments, nanotel_columns, nanotel, reversed_read):
    extra = ["subtelomeric_aligned_bp", "boundary_gap_bp", "mapping_telomere_start_bp",
             "mapping_telomere_end_bp", "mapping_boundary_columns", "mapping_selected",
             "mapping_selection_reason"]
    audit = []
    for r in alignments:
        a = dict(r)
        a.update(subtelomeric_aligned_bp=None, boundary_gap_bp=None, mapping_telomere_start_bp=None,
                 mapping_telomere_end_bp=None, mapping_boundary_columns=None, mapping_selected=True,
                 mapping_selection_reason=NOT_RANKED)
        audit.append(a)
    out_columns = columns + extra
    if not audit:
        return out_columns, audit, audit
    pairs = [p for p in (("Telomere_start_mismatch_tvr", "Telomere_end_mismatch_tvr"),
                         ("Telomere_start_mismatch", "Telomere_end_mismatch"),
                         ("Telomere_start", "Telomere_end")) if all(c in nanotel_columns for c in p)]
    if not pairs or "sequence_length" not in nanotel_columns:
        return out_columns, audit, audit
    sources, groups = {}, {}
    for i, r in enumerate(nanotel):
        if r["read_id_clean"] is not None:
            sources.setdefault(r["read_id_clean"], []).append(i)
    for i, r in enumerate(audit):
        if r["read_id_clean"] is not None:
            groups.setdefault(r["read_id_clean"], []).append(i)
    for key, indices in groups.items():
        source = sources.get(key, [])
        if len(source) != 1:
            continue
        read = nanotel[source[0]]
        boundary = None
        for pair in pairs:
            candidate = [_num(read[c]) for c in pair]
            if all(v is not None and math.isfinite(v) for v in candidate):
                boundary = candidate
                for i in indices:
                    audit[i]["mapping_boundary_columns"] = ", ".join(pair)
                break
        if boundary is None:
            continue
        for i in indices:
            audit[i]["mapping_telomere_start_bp"] = boundary[0]
            audit[i]["mapping_telomere_end_bp"] = boundary[1]
        scores = [mapping_candidate_metrics(audit[i], boundary[0], boundary[1],
                                            _num(read["sequence_length"]), reversed_read)
                  for i in indices]
        for i, (coverage, gap) in zip(indices, scores):
            audit[i]["subtelomeric_aligned_bp"] = coverage
            audit[i]["boundary_gap_bp"] = gap
        if any(c is None or g is None for c, g in scores):
            continue
        coverage = [c for c, _ in scores]
        gap = [g for _, g in scores]
        selected = [True] * len(indices)
        best_coverage, best_gap = -math.inf, math.inf
        for j in sorted(range(len(indices)), key=lambda j: (gap[j], -coverage[j])):
            selected[j] = coverage[j] > best_coverage or (coverage[j] == best_coverage and gap[j] == best_gap)
            if coverage[j] > best_coverage:
                best_coverage, best_gap = coverage[j], gap[j]
        several = sum(selected) > 1
        for j, i in enumerate(indices):
            audit[i]["mapping_selected"] = selected[j]
            audit[i]["mapping_selection_reason"] = (
                "Not selected: another alignment has no less subtelomeric coverage and no greater "
                "boundary gap, with a strict improvement" if not selected[j] else
                "Ambiguous: equal scores or coverage/proximity trade-off" if several else
                "Selected: no competing alignment improves coverage/proximity without a trade-off")
        if all(c == 0 for c in coverage):
            for i in indices:
                audit[i]["mapping_selection_reason"] = "Not ranked: no aligned bases outside the recorded telomere"
    return out_columns, audit, [r for r in audit if r["mapping_selected"]]


# ----------------------------------------------------------------- R merge()

def _isort_with_index(x, index):
    """R's isort_with_index (src/main/sort.c): a shell sort, not stable."""
    n = len(x)
    h = 1
    while h <= n // 9:
        h = 3 * h + 1
    while h > 0:
        for i in range(h, n):
            v, iv, j = x[i], index[i], i
            while j >= h and x[j - h] > v:
                x[j], index[j] = x[j - h], index[j - h]
                j -= h
            x[j], index[j] = v, iv
        h //= 3


def _match(values, table):
    first = {}
    for i, v in enumerate(table, start=1):
        first.setdefault(v, i)
    return [first.get(v, 0) for v in values]


def r_merge(x_columns, x, y_columns, y, key):
    """merge(x, y, by = key) with R's own row order.

    The key comes first, other names present in both get .x/.y, and rows are
    ordered as merge.data.frame + .Internal(merge) order them.
    """
    shared = (set(x_columns) & set(y_columns)) - {key}
    def rename(name, suffix):
        return name + suffix if name in shared else name
    columns = [key] + [rename(c, ".x") for c in x_columns if c != key] + \
              [rename(c, ".y") for c in y_columns if c != key]
    bx, by = [r[key] for r in x], [r[key] for r in y]
    in_y = set(by)
    bxy = [v for v in bx if v in in_y]
    xi, yi = _match(bx, bxy), _match(by, bxy)
    ix, iy = list(range(1, len(x) + 1)), list(range(1, len(y) + 1))
    _isort_with_index(xi, ix)
    _isort_with_index(yi, iy)
    nx, ny = len(xi), len(yi)
    i = next((k for k in range(nx) if xi[k] > 0), nx)
    j = next((k for k in range(ny) if yi[k] > 0), ny)
    pairs = []
    while i < nx:
        value = xi[i]
        nnx = i
        while nnx < nx and xi[nnx] == value:
            nnx += 1
        while j < ny and yi[j] < value:
            j += 1
        nny = j
        while nny < ny and yi[nny] == value:
            nny += 1
        for i0 in range(i, nnx):
            for j0 in range(j, nny):
                pairs.append((ix[i0] - 1, iy[j0] - 1))
        i, j = nnx, nny
    # sort.list(bx[m$xi]): stable order of the keys (byte order for these IDs)
    pairs = [p for _, p in sorted(enumerate(pairs), key=lambda e: (str(bx[e[1][0]]).encode(), e[0]))]
    out = []
    for a, b in pairs:
        row = {key: x[a][key]}
        for c in x_columns:
            if c != key:
                row[rename(c, ".x")] = x[a][c]
        for c in y_columns:
            if c != key:
                row[rename(c, ".y")] = y[b][c]
        out.append(row)
    return columns, out


def r_unique_rows(columns, rows):
    seen, out = set(), []
    for r in rows:
        key = tuple((type(r[c]).__name__, r[c]) for c in columns)
        if key not in seen:
            seen.add(key)
            out.append(r)
    return out


# ----------------------------------------------------------------- one BAM

def process_barcode_mapping(alignment, nanotel_path, bam, output_dir, barcode_name, min_mapq,
                            head_max_start, tail_min_end, retained_nanotel_path, orientation):
    log_message(f"Processing mapping for barcode: {barcode_name}")
    for path, what in ((nanotel_path, "NanoTel detection summary"), (bam, "BAM file")):
        if not _source_exists(path):
            raise FileNotFoundError(f"{what} does not exist: {path}")
    Path(output_dir).mkdir(parents=True, exist_ok=True)
    m_columns, minimap = alignment

    n_columns, nanotel = rtable.read_csv(nanotel_path)
    print(f"Successfully read: {len(nanotel)} rows from {os.path.basename(nanotel_path)}")
    if "read_id" not in n_columns and "sequence_ID" in n_columns:
        n_columns = ["read_id" if c == "sequence_ID" else c for c in n_columns]
        nanotel = [{("read_id" if k == "sequence_ID" else k): v for k, v in r.items()} for r in nanotel]
    if "read_id" not in n_columns:
        raise ValueError(f"NanoTel summary has no read_id or sequence_ID column: {nanotel_path}")
    unwanted = {"...1", "telo_density", "Telomere_length", "running_median", "seqLen_runningMED"}
    n_columns = [c for c in n_columns if c not in unwanted]
    nanotel = [{c: r[c] for c in n_columns} for r in nanotel]
    log_message(f"Loaded NanoTel data: {len(nanotel)} reads")
    diagnostics = [("alignment_summary_rows", len(minimap)), ("nanotel_detection_rows", len(nanotel))]
    for r in nanotel:
        r["read_id_clean"] = clean_read_id(as_character(r["read_id"]) if r["read_id"] is not None else None)
    n_columns = n_columns + ["read_id_clean"]
    wanted = {r["read_id_clean"] for r in nanotel}
    rows = [r for r in minimap if r["read_id_clean"] in wanted]

    bam_ids, subtelomeric = get_bam_read_ids(bam)
    in_bam = {clean_read_id(i) for i in bam_ids}
    rows = [r for r in rows if r["read_id_clean"] in in_bam]
    log_message(f"After NanoTel matching: {len(rows)} alignments")
    diagnostics.append(("after_nanotel_read_id_match", len(rows)))
    rows = [r for r in rows if r["alignment_direction"] is not None and "*" not in str(r["alignment_direction"])]
    log_message(f"After removing unmapped: {len(rows)} alignments")
    diagnostics.append(("after_removing_unmapped", len(rows)))
    rows = [r for r in rows if r["alignment_mapq"] is not None and r["alignment_mapq"] >= min_mapq]
    diagnostics.append(("after_mapq_filtering", len(rows)))
    if not subtelomeric:
        def keep(r):
            genome = str(r["alignment_genome"]) if r["alignment_genome"] is not None else None
            def test(word, value, ok):
                if genome is None:
                    return None
                if not re.search(word, genome, re.I):
                    return False
                return None if value is None else ok(value)
            tail = test("Tail", r["alignment_genome_end"], lambda v: v >= tail_min_end)
            head = test("Head", r["alignment_genome_start"], lambda v: v <= head_max_start)
            return tail is True or head is True        # R: NA | TRUE is TRUE; filter drops NA
        rows = [r for r in rows if keep(r)]
    diagnostics.append(("after_position_filtering", len(rows)))
    log_message(f"After MAPQ/position filtering: {len(rows)} alignments")
    position_count = len(rows)

    if orientation is None:
        orientation = mapping_read_orientation(nanotel_path)
    audit_columns, audit, selected = select_mapping_candidates(m_columns, rows, n_columns, nanotel, orientation)
    candidates = Path(output_dir) / f"mapping_candidates_{barcode_name}.csv"
    rtable.write_csv(candidates, audit_columns, audit)
    unranked = sum(1 for r in audit if r["mapping_selection_reason"].startswith("Not ranked:"))
    if unranked:
        log_message(f"{unranked} alignment candidates could not be ranked; kept without guessing. "
                    f"See {candidates.name}", "WARNING")
    diagnostics.append(("after_coverage_boundary_selection", len(selected)))
    log_message(f"Mapping selection: {len(selected)} of {position_count} alignment candidates retained; "
                "ties/trade-offs remain available")
    diagnostic_file = Path(output_dir) / f"mapping_diagnostics_{barcode_name}.csv"
    rtable.write_csv(diagnostic_file, ["step", "count"],
                     [{"step": s, "count": float(c)} for s, c in diagnostics])
    if not selected:
        log_message(f"No alignments passed filters for barcode: {barcode_name}. "
                    f"Diagnostic counts saved to: {diagnostic_file}")
        return None

    merged_columns, merged = r_merge(audit_columns, selected, n_columns, nanotel, "read_id_clean")
    log_message(f"Final merged data: {len(merged)} reads")
    rtable.write_csv(Path(output_dir) / f"mapped{barcode_name}.csv", merged_columns, merged)
    id_column = "read_id.x" if "read_id.x" in merged_columns else "read_id"
    ids = list(dict.fromkeys(r[id_column] for r in merged))
    if retained_nanotel_path is not None:
        r_columns, retained = rtable.read_csv(retained_nanotel_path)
        column = "read_id" if "read_id" in r_columns else "sequence_ID"
        if column not in r_columns:
            raise ValueError("Retained NanoTel summary has no read identifier column")
        keep_ids = {clean_read_id(as_character(r[column])) for r in retained}
        ids = [i for i in ids if clean_read_id(i) in keep_ids]
    return merged_columns, merged, ids


def run_command(arguments, description, timeout=None):
    print(f"Running: {description}")
    print("Command: " + " ".join(arguments))
    try:
        done = subprocess.run(arguments, timeout=timeout)
    except subprocess.TimeoutExpired:
        raise RuntimeError(f"{description} timed out after {timeout} seconds")
    if done.returncode != 0:
        raise RuntimeError(f"{description} failed with exit code: {done.returncode}")
    print(f"{description} completed successfully")


def create_filtered_bam(ids, input_bam, output_bam):
    log_message(f"Creating filtered BAM with {len(ids)} reads")
    Path(output_bam).parent.mkdir(parents=True, exist_ok=True)
    ids_file = f"{output_bam}_temp_ids.txt"
    Path(ids_file).write_text("".join(f"{i}\n" for i in ids), encoding="utf-8")
    try:
        run_command(["samtools", "view", "-N", ids_file, "-b", "-o", str(output_bam), str(input_bam)],
                    "BAM filtering")
        run_command(["samtools", "index", str(output_bam)], "BAM indexing")
    finally:
        if os.path.exists(ids_file):
            os.remove(ids_file)
    log_message(f"Filtered BAM created: {os.path.basename(output_bam)}")


def bam_has_modified_base_tags(bam):
    try:
        with closing(_bam_sam_lines(bam)) as records:
            return any(re.search(r"\tM[Mm]:Z:|\tM[Ll]:B:C,", line) for line in records)
    except (OSError, RuntimeError) as error:
        log_message(f"Could not inspect modified-base tags in {os.path.basename(bam)} : {error}", "WARNING")
        return True


def modkit_timeout(read_count, configured=900):
    if not read_count or read_count <= 0:
        return configured
    return min(max(120, math.ceil(read_count / 1000) * 60), configured)


def run_modkit_pileup(bam, bed, threshold_c, threshold_g, threshold_m, timeout, *, reference_path=None):
    log_message(f"Running modkit pileup on: {os.path.basename(bam)}")
    Path(bed).parent.mkdir(parents=True, exist_ok=True)
    if not bam_has_modified_base_tags(bam):
        log_message(f"Skipping modkit pileup for {os.path.basename(bam)} - filtered telomeric reads "
                    "do not contain MM/ML tags", "WARNING")
        return None
    reference_arguments = []
    if reference_path is not None:
        from telotale.infrastructure.external_tools.reference_identity import fasta_dictionary, header_matches_reference
        reference = Path(reference_path).expanduser().resolve()
        sequences = fasta_dictionary(reference)
        header = subprocess.run(['samtools', 'view', '-H', str(bam)], capture_output=True,
                                text=True, check=True, timeout=30).stdout
        # Fresh BAMs were aligned above. Also reject incompatible dictionaries
        # for standalone/saved-config callers before supplying --ref to Modkit.
        if not header_matches_reference(header, sequences, require_digest=False):
            raise RuntimeError('Methylation BAM does not match the selected reference; remap the original tagged BAM.')
        reference_arguments = ['--ref', str(reference)]
    try:
        run_command(["modkit", "pileup", *reference_arguments, "--filter-threshold", f"C:{as_character(float(threshold_c))}",
                     "--filter-threshold", f"G:{as_character(float(threshold_g))}",
                     "--mod-threshold", f"m:{as_character(float(threshold_m))}", str(bam), str(bed)],
                    "Modkit pileup", timeout=timeout)
    except RuntimeError as error:
        raise RuntimeError(f"Modkit pileup failed: {error}")
    log_message(f"Modkit pileup completed: {os.path.basename(bed)}")
    return bed


def merge_pileup_bed_files(paths, barcode_name, output_dir):
    """Concatenate BED files, order by chromosome then start, write tab-separated."""
    log_message(f"Merging {len(paths)} BED files for {barcode_name}")
    records, width = [], None
    for path in paths:
        if not os.path.exists(path) or os.path.getsize(path) == 0:
            continue
        columns, rows = _read_bed(path)
        records.extend(rows)
    merged = Path(output_dir) / f"pileup-{barcode_name.lower()}.bed"
    if not records:
        merged.write_text("", encoding="utf-8")
        return str(merged)
    if records and len(records[0]) >= 3:
        def order_key(r):
            first = r[0]
            return (first.encode() if isinstance(first, str) else first, r[1])
        records = sorted(records, key=order_key)
    with open(merged, "w", encoding="utf-8") as out:
        for r in records:
            out.write("\t".join(_table_text(v) for v in r) + "\n")
    log_message(f"Merged BED file created: {merged.name} with {len(records)} total records")
    return str(merged)


def _read_bed(path):
    lines = [l.split("\t") for l in Path(path).read_text(encoding="utf-8").splitlines() if l.strip()]
    width = max(len(l) for l in lines)
    columns = list(zip(*[l + [""] * (width - len(l)) for l in lines]))
    converted = [rtable._type_convert([None if v == "NA" else v for v in col]) for col in columns]
    return None, [list(r) for r in zip(*converted)]


def _table_text(value):
    """write.table(quote = FALSE) text of one cell."""
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "TRUE" if value else "FALSE"
    return as_character(value)


# ----------------------------------------------------------------- one barcode, all BAMs

def process_barcode(configs, alignment):
    barcode = normalize_barcode_name(configs[0]["barcode_name"]).upper()
    header, preview = rtable.read_csv(configs[0]["filtered_nanotel_path"], all_character=True, n_max=1)
    if not any(c in header for c in ("read_id", "sequence_ID")):
        raise ValueError("NanoTel summary has no read_id or sequence_ID column: "
                         + str(configs[0]["filtered_nanotel_path"]))
    if not preview:
        log_message(f"Skipping mapping for {barcode} - no detected telomeric reads.")
        return {"barcode": barcode, "status": "empty"}
    log_message(f"Processing {len(configs)} BAM files for barcode: {barcode}")
    folder = Path(configs[0]["output_dir"]) / barcode
    folder.mkdir(parents=True, exist_ok=True)
    mapped_parts, filtered_bams, beds, errors = [], [], [], []
    methylation = any(bool(c.get("run_modkit_pileup")) for c in configs)
    for i, config in enumerate(configs, start=1):
        log_message(f"Processing BAM file {i} of {len(configs)} for {barcode}")
        try:
            result = process_barcode_mapping(
                alignment, config["filtered_nanotel_path"], config["bam_file_path"], folder,
                f"{barcode}_bam{i}", config["min_mapq"], config["head_max_start"], config["tail_min_end"],
                config.get("retained_nanotel_path"),
                (config.get("read_orientations") or {}).get(barcode.lower()))
            if result is None:
                log_message(f"No reads remain after mapping filters for BAM file {i} of {barcode}")
                continue
            columns, rows, ids = result
            mapped_parts.append((columns, rows))
            if not ids:
                if config.get("run_modkit_pileup"):
                    log_message(f"Mappings saved for all detected reads; no retained reads for "
                                f"methylation in {barcode}", "WARNING")
                continue
            bam = folder / f"filtered_{barcode}_bam{i}.bam"
            create_filtered_bam(ids, config["bam_file_path"], bam)
            if config.get("run_modkit_pileup"):
                bed = run_modkit_pileup(bam, folder / f"pileup-{barcode.lower()}_bam{i}.bed",
                                        config["filter_threshold_c"], config["filter_threshold_g"],
                                        config["mod_threshold_m"],
                                        modkit_timeout(len(ids), config.get("modkit_timeout_seconds") or 900),
                                        reference_path=config.get("reference_path"))
                if bed is not None:
                    beds.append(bed)
            filtered_bams.append(str(bam))
            log_message(f"Successfully processed BAM file {i} for {barcode}")
        except Exception as error:
            errors.append(str(error))
            log_message(f"Error processing BAM file {i} for {barcode} : {error}", "ERROR")
    if not mapped_parts:
        if errors:
            log_message(f"No BAM files could be processed for {barcode}", "ERROR")
            return None
        log_message(f"Skipping {barcode} - no reads remain after filtering.", "WARNING")
        return {"barcode": barcode, "status": "empty"}
    columns = mapped_parts[0][0]
    for other, _ in mapped_parts[1:]:
        if other != columns:
            raise ValueError("names do not match previous names")    # rbind() requirement
    combined = r_unique_rows(columns, [r for _, rows in mapped_parts for r in rows])
    combined_file = folder / f"mapped{barcode}_combined.csv"
    rtable.write_csv(combined_file, columns, combined)
    if len(beds) > 1:
        merged_bed = merge_pileup_bed_files(beds, barcode, folder)
    elif len(beds) == 1:
        merged_bed = str(folder / f"pileup-{barcode.lower()}.bed")
        shutil.copyfile(beds[0], merged_bed)
    else:
        merged_bed = None
        if methylation:
            log_message(f"No methylation BED file produced for {barcode}", "WARNING")
    reads = len({r["read_id_clean"] for r in combined})
    log_message(f"Completed processing for {barcode} - Total reads: {reads}")
    return {"barcode": barcode, "mapped_file": str(combined_file), "filtered_bams": filtered_bams,
            "individual_beds": beds, "merged_bed": merged_bed, "read_count": reads,
            "bam_files_processed": len(mapped_parts)}


def find_barcode_bam_files(directory):
    log_message(f"Looking for BAM files in: {directory}")
    bams = [b for b in find_files_by_pattern(directory, r"\.bam$")
            if re.search(r"barcode\d+", os.path.basename(b), re.I)
            or re.search(r"barcode\d+", os.path.basename(os.path.dirname(b)), re.I)]
    info = []
    for path in bams:
        barcode = extract_barcode_from_path(path) or extract_barcode_from_path(os.path.dirname(path))
        if barcode:
            info.append({"bam_path": path, "barcode": normalize_barcode_name(barcode)})
    log_message(f"Found {len(info)} barcode BAM files")
    return info


def run(config):
    """main_mapping_analysis(config)."""
    for key in ("alignment_summary_path", "bam_dir", "output_dir"):
        if key not in config:
            raise ValueError(f"Missing required configuration parameters: {key}")
    def setting(name, default):
        value = config.get(name)
        return default if value is None else value
    min_mapq = setting("min_mapq", 10)
    head_max_start = setting("head_max_start", 5000)
    tail_min_end = setting("tail_min_end", 35000)
    run_pileup = bool(setting("run_modkit_pileup", False))
    nanotel_dir = config.get("nanotel_input_dir") or config.get("filtered_nanotel_dir")
    if nanotel_dir is None:
        raise ValueError("Missing NanoTel detection summary directory")
    log_message("Configuration loaded successfully")
    files = nanotel_source_files(nanotel_dir, r"^barcode[0-9]+_summary\.csv$")
    if not files and config.get("nanotel_input_dir") is None:
        files = nanotel_source_files(nanotel_dir, r"filtered_summary.*\.csv$")
    output = Path(config["output_dir"])
    if not files:
        log_message(f"No NanoTel detection summaries found in: {nanotel_dir} - mapping will be "
                    "reported as empty.", "WARNING")
        write_empty_report(config, ["No NanoTel detection summary files were found."], [], [])
        return {"successful": {}, "failed": [], "skipped": []}
    bams = find_barcode_bam_files(config["bam_dir"])
    if not bams:
        raise ValueError(f"No barcode BAM files found in: {config['bam_dir']}")
    grouped = {}
    for path in files:
        raw = extract_barcode_from_path(path)
        if raw is None:
            continue
        barcode = normalize_barcode_name(raw)
        matching = [b for b in bams if b["barcode"] == barcode]
        if not matching:
            log_message(f"No matching BAM file found for: {barcode}", "WARNING")
            continue
        for i, bam in enumerate(matching, start=1):
            grouped.setdefault(barcode, []).append({
                "barcode_name": barcode.upper(), "alignment_summary_path": config["alignment_summary_path"],
                "filtered_nanotel_path": path, "bam_file_path": bam["bam_path"],
                "output_dir": config["output_dir"], "bam_index": i, "min_mapq": min_mapq,
                "head_max_start": head_max_start, "tail_min_end": tail_min_end,
                "read_orientations": config.get("read_orientations"),
                "filter_threshold_c": setting("filter_threshold_c", 0.75),
                "filter_threshold_g": setting("filter_threshold_g", 0.75),
                "mod_threshold_m": setting("mod_threshold_m", 0.75),
                "modkit_timeout_seconds": setting("modkit_timeout_seconds", 900),
                "run_modkit_pileup": run_pileup, "reference_path": config.get("reference_path")})
    if run_pileup:
        retained = nanotel_source_files(config["filtered_nanotel_dir"], r"filtered_summary.*\.csv$")
        for barcode, configs in grouped.items():
            matching = [p for p in retained if normalize_barcode_name(extract_barcode_from_path(p)) == barcode]
            if len(matching) != 1:
                raise ValueError(f"Methylation requires one retained NanoTel summary for {barcode}")
            for c in configs:
                c["retained_nanotel_path"] = matching[0]
    if not grouped:
        raise ValueError("No matching barcode configurations found")
    alignment = load_alignment_summary(config["alignment_summary_path"])
    results, failed, skipped = {}, [], []
    names = list(grouped)
    for i, barcode in enumerate(names):
        report_stage_progress("mapping-filtering", i, len(names), barcode)
        try:
            result = process_barcode(grouped[barcode], alignment)
            if result is not None and result.get("status") == "empty":
                skipped.append(barcode)
            elif result is not None:
                results[barcode] = result
            else:
                failed.append(barcode)
        except Exception as error:
            # R's handler appends to a local copy, so such barcodes are not listed.
            log_message(f"Error processing {barcode} : {error}", "ERROR")
    report_stage_progress("mapping-filtering", len(names), len(names))
    output.mkdir(parents=True, exist_ok=True)
    (output / "mapping_status.json").write_text(json.dumps(
        {"successful_barcodes": list(results), "skipped_barcodes": skipped, "failed_barcodes": failed},
        separators=(",", ":")), encoding="utf-8")
    log_message(f"Processing complete. Success: {len(results)} Skipped (no reads): {len(skipped)} "
                f"Failed: {len(failed)}")
    if not results:
        log_message("Mapping analysis produced no mapped barcodes. All detected telomeric reads were "
                    "unmapped or failed mapping filters.", "WARNING")
        write_empty_report(config, ["No mapped barcodes were produced.",
                                    "All detected telomeric reads were unmapped, did not match alignment read IDs,",
                                    "or failed the configured mapping filters."], failed, skipped)
        return {"successful": results, "failed": failed, "skipped": skipped}
    write_report(results, failed, skipped, output / "mapping_analysis_report.txt", config)
    log_message("Mapping batch analysis completed!")
    return {"successful": results, "failed": failed, "skipped": skipped}


def _header(title):
    now = _dt.datetime.now()
    return [rep_str("=", 80), title, rep_str("=", 80),
            f"Analysis date: {now:%Y-%m-%d}", f"Analysis time: {now:%H:%M:%S}"]


def _paste(value):
    return as_character(value) if not isinstance(value, (int, str)) else str(value)


def write_empty_report(config, reasons, failed, skipped):
    output = Path(config["output_dir"])
    output.mkdir(parents=True, exist_ok=True)
    lines = _header("MAPPING BATCH ANALYSIS REPORT") + [""] + reasons + [
        "", f"Failed barcodes: {', '.join(failed) if failed else 'none'}",
        f"Skipped barcodes (no reads): {', '.join(skipped)}",
        f"Alignment summary: {config['alignment_summary_path']}",
        f"Filtered NanoTel dir: {_paste(config.get('filtered_nanotel_dir')) if config.get('filtered_nanotel_dir') is not None else ''}",
        f"BAM directory: {config['bam_dir']}", rep_str("=", 80)]
    (output / "mapping_analysis_report.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_report(results, failed, skipped, path, config):
    def setting(name, default):
        value = config.get(name)
        return _paste(default if value is None else value)
    total_reads = sum(r["read_count"] for r in results.values())
    total_bams = sum(r["bam_files_processed"] for r in results.values())
    lines = _header("MAPPING BATCH ANALYSIS REPORT (Multiple BAM Files per Barcode)") + [
        "", "ANALYSIS PARAMETERS:",
        f"  Alignment summary: {config['alignment_summary_path']}",
        f"  BAM directory: {config['bam_dir']}",
        f"  Output directory: {config['output_dir']}",
        f"  Min MAPQ: {setting('min_mapq', 10)}",
        f"  Head max start: {setting('head_max_start', 5000)}",
        f"  Tail min end: {setting('tail_min_end', 35000)}",
        f"  Methylation filter C: {setting('filter_threshold_c', 0.75)}",
        f"  Methylation filter G: {setting('filter_threshold_g', 0.75)}",
        f"  Modification threshold: {setting('mod_threshold_m', 0.75)}",
        "", "PROCESSING RESULTS:",
        f"  Total barcodes attempted: {len(results) + len(failed) + len(skipped)}",
        f"  Successful barcodes: {len(results)}",
        f"  Skipped barcodes (no reads): {len(skipped)}",
        f"  Skipped barcode list: {', '.join(skipped)}",
        f"  Failed barcodes: {len(failed)}",
        f"  Total BAM files processed: {total_bams}",
        f"  Total telomeric reads processed: {total_reads}", ""]
    if failed:
        lines += ["FAILED BARCODES:", "\n".join(f"   {b}" for b in failed), ""]
    lines.append("SUCCESSFUL BARCODES:")
    pileup = bool(config.get("run_modkit_pileup"))
    for result in results.values():
        lines += [f"   {result['barcode']} :", f"    BAM files processed: {result['bam_files_processed']}",
                  f"    Telomeric reads: {result['read_count']}",
                  f"    Combined mapped file: {os.path.basename(result['mapped_file'])}",
                  f"    Individual filtered BAMs: {len(result['filtered_bams'])}"]
        if pileup:
            lines += [f"    Individual BED files: {len(result['individual_beds'])}",
                      f"    Merged BED file: {os.path.basename(result['merged_bed']) if result['merged_bed'] else 'not generated'}"]
        lines.append("")
    outputs = ["OUTPUT FILES GENERATED:", "  For each barcode:",
               "    - mapped<BARCODE>_combined.csv (combined alignment + NanoTel data)",
               "    - filtered_<BARCODE>_bam1.bam, bam2.bam, etc. (individual filtered BAMs)"]
    steps = ["NEXT STEPS:", "  1. Review combined mapped CSV files for data quality",
             "  2. Investigate any failed barcodes"]
    if pileup:
        outputs += ["    - pileup-<barcode>_bam1.bed, bam2.bed, etc. (individual methylation data when available)",
                    "    - pileup-<barcode>.bed (merged methylation data when available)"]
        steps = ["NEXT STEPS:", "  1. Review combined mapped CSV files for data quality",
                 "  2. Check merged BED files for methylation analysis", "  3. Investigate any failed barcodes"]
    lines += outputs + [""] + steps + ["", rep_str("=", 80)]
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")
    log_message(f"Mapping report saved to: {Path(path).name}")
