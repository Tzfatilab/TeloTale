"""Compare two NanoTel output folders (reference = R, candidate = Python port).

Every file in the reference folder must exist in the candidate folder with the
same content. Tables are compared cell by cell, rows matched on the read ID
column when there is one; numbers are compared with a small tolerance so that
pure formatting differences (1 vs 1.0, 0.1 vs 0.10000000001) are ignored.

BAM files are compared by their records and header (samtools view -h), leaving
out @PG lines, which record the command line and so the output paths. Other
binary files are compared byte for byte.

Usage:
    python port_check/compare_outputs.py REFERENCE_DIR CANDIDATE_DIR [--tolerance 1e-9]
        [--ignore GLOB ...] [--max-examples 10] [--report FILE]
        [--same-root REF_PATH CAND_PATH] [--ignore-line REGEX ...]

--same-root treats CAND_PATH inside the candidate's files as REF_PATH, for runs
made in different folders; --ignore-line skips text lines matching REGEX (for
timestamps), in text files only.

Exit status is 0 when everything matches and 1 otherwise.
"""
from __future__ import annotations

import argparse
import csv
import fnmatch
import gzip
import io
import json
import math
import re
import subprocess
import sys
from pathlib import Path

# Files whose content legitimately differs between runs (timestamps, logs).
DEFAULT_IGNORE = ["log/*", "logs/*", "*.log", "*run.log", "*.png", "*.pdf", "*.html",
                  "*.plotly.json", ".DS_Store", "*/.DS_Store"]
ID_COLUMNS = ["sequence_ID", "read_id", "Serial"]
csv.field_size_limit(sys.maxsize)


SETTINGS = {"roots": None, "ignore_lines": []}


def read_text(path: Path) -> str:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        text = handle.read()
    roots = SETTINGS["roots"]
    if roots and roots[1] in str(path):
        text = text.replace(roots[1], roots[0])
    return text


def kind_of(path: Path) -> str:
    name = path.name[:-3] if path.name.endswith(".gz") else path.name
    if name.endswith(".bam"):
        return "bam"
    if name.endswith((".bai", ".zip", ".xlsx", ".png", ".pdf")):
        return "binary"
    for suffix, kind in ((".csv", "table"), (".tsv", "table"), (".json", "json"),
                         (".fasta", "fasta"), (".fa", "fasta"), (".fastq", "fasta")):
        if name.endswith(suffix):
            return kind
    return "text"


def as_number(value: str):
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number


def same_value(a: str, b: str, tolerance: float) -> bool:
    if a == b:
        return True
    na, nb = (a or "").strip().upper(), (b or "").strip().upper()
    missing = {"", "NA", "NAN", "NULL", "NONE"}
    if na in missing and nb in missing:
        return True
    if na in {"TRUE", "FALSE"} and nb in {"TRUE", "FALSE"}:
        return na == nb
    x, y = as_number(a), as_number(b)
    if x is None or y is None:
        return False
    if math.isnan(x) and math.isnan(y):
        return True
    return math.isclose(x, y, rel_tol=tolerance, abs_tol=tolerance)


def load_table(path: Path):
    text = read_text(path)
    delimiter = "\t" if ".tsv" in path.name else ","
    rows = list(csv.reader(io.StringIO(text), delimiter=delimiter))
    if not rows:
        return [], []
    return rows[0], rows[1:]


def compare_tables(ref: Path, cand: Path, tolerance: float, max_examples: int) -> list[str]:
    ref_header, ref_rows = load_table(ref)
    cand_header, cand_rows = load_table(cand)
    problems = []
    missing_cols = [c for c in ref_header if c not in cand_header]
    extra_cols = [c for c in cand_header if c not in ref_header]
    if missing_cols:
        problems.append(f"columns missing in candidate: {missing_cols}")
    if extra_cols:
        problems.append(f"extra columns in candidate: {extra_cols}")
    if len(ref_rows) != len(cand_rows):
        problems.append(f"row count differs: reference {len(ref_rows)}, candidate {len(cand_rows)}")

    key = next((c for c in ID_COLUMNS if c in ref_header and c in cand_header), None)
    cand_index = {c: i for i, c in enumerate(cand_header)}
    if key:
        rk, ck = ref_header.index(key), cand_index[key]
        cand_by_key = {}
        for row in cand_rows:
            cand_by_key.setdefault(row[ck] if ck < len(row) else "", []).append(row)
        pairs, only_ref = [], []
        for row in ref_rows:
            k = row[rk] if rk < len(row) else ""
            if cand_by_key.get(k):
                pairs.append((k.split()[0] if k else k, row, cand_by_key[k].pop(0)))
            else:
                only_ref.append(k)
        only_cand = [k for k, rows in cand_by_key.items() for _ in rows]
        if only_ref:
            problems.append(f"{len(only_ref)} rows only in reference ({key}), e.g. {only_ref[:max_examples]}")
        if only_cand:
            problems.append(f"{len(only_cand)} rows only in candidate ({key}), e.g. {only_cand[:max_examples]}")
    else:
        pairs = [(f"row {i + 1}", r, c) for i, (r, c) in enumerate(zip(ref_rows, cand_rows))]

    per_column: dict[str, list[str]] = {}
    for label, ref_row, cand_row in pairs:
        for i, column in enumerate(ref_header):
            if column not in cand_index:
                continue
            a = ref_row[i] if i < len(ref_row) else ""
            j = cand_index[column]
            b = cand_row[j] if j < len(cand_row) else ""
            if not same_value(a, b, tolerance):
                per_column.setdefault(column, []).append(f"{label}: R={a[:60]!r} Py={b[:60]!r}")
    for column, diffs in per_column.items():
        problems.append(f"column {column!r}: {len(diffs)} of {len(pairs)} rows differ")
        problems.extend("    " + d for d in diffs[:max_examples])
    return problems


def compare_json(ref: Path, cand: Path, tolerance: float, max_examples: int) -> list[str]:
    problems: list[str] = []

    def walk(a, b, where):
        if len(problems) >= max_examples * 5:
            return
        if isinstance(a, dict) and isinstance(b, dict):
            for k in a.keys() | b.keys():
                if k not in b:
                    problems.append(f"{where}.{k}: missing in candidate")
                elif k not in a:
                    problems.append(f"{where}.{k}: extra in candidate")
                else:
                    walk(a[k], b[k], f"{where}.{k}")
        elif isinstance(a, list) and isinstance(b, list):
            if len(a) != len(b):
                problems.append(f"{where}: list length R={len(a)} Py={len(b)}")
            for i, (x, y) in enumerate(zip(a, b)):
                walk(x, y, f"{where}[{i}]")
        elif not same_value("" if a is None else str(a), "" if b is None else str(b), tolerance):
            problems.append(f"{where}: R={str(a)[:60]!r} Py={str(b)[:60]!r}")

    walk(json.loads(read_text(ref)), json.loads(read_text(cand)), "$")
    return problems


def read_fasta(path: Path) -> dict[str, str]:
    records, name, chunks = {}, None, []
    for line in read_text(path).splitlines():
        if line.startswith(">"):
            if name is not None:
                records[name] = "".join(chunks)
            name, chunks = line[1:].strip(), []
        elif line.strip():
            chunks.append(line.strip())
    if name is not None:
        records[name] = "".join(chunks)
    return records


def compare_fasta(ref: Path, cand: Path, tolerance: float, max_examples: int) -> list[str]:
    a, b = read_fasta(ref), read_fasta(cand)
    problems = []
    only_a, only_b = sorted(a.keys() - b.keys()), sorted(b.keys() - a.keys())
    if only_a:
        problems.append(f"{len(only_a)} records only in reference, e.g. {only_a[:max_examples]}")
    if only_b:
        problems.append(f"{len(only_b)} records only in candidate, e.g. {only_b[:max_examples]}")
    differ = [k for k in a.keys() & b.keys() if a[k] != b[k]]
    if differ:
        problems.append(f"{len(differ)} records with different sequence, e.g. {differ[:max_examples]}")
    return problems


def compare_text(ref: Path, cand: Path, tolerance: float, max_examples: int) -> list[str]:
    a, b = read_text(ref).splitlines(), read_text(cand).splitlines()
    patterns = [re.compile(p) for p in SETTINGS["ignore_lines"]]
    if patterns:
        a = [x for x in a if not any(p.search(x) for p in patterns)]
        b = [y for y in b if not any(p.search(y) for p in patterns)]
    problems = []
    if len(a) != len(b):
        problems.append(f"line count differs: R={len(a)} Py={len(b)}")
    for i, (x, y) in enumerate(zip(a, b)):
        if x.strip() != y.strip():
            problems.append(f"line {i + 1}: R={x[:80]!r} Py={y[:80]!r}")
            if len(problems) > max_examples:
                break
    return problems


def compare_bam(ref: Path, cand: Path, tolerance: float, max_examples: int) -> list[str]:
    def records(path):
        done = subprocess.run(["samtools", "view", "-h", str(path)], capture_output=True,
                              text=True, check=True)
        return [line for line in done.stdout.splitlines() if not line.startswith("@PG")]
    a, b = records(ref), records(cand)
    if a == b:
        return []
    problems = [f"BAM differs: R={len(a)} lines, Py={len(b)} lines"]
    for i, (x, y) in enumerate(zip(a, b)):
        if x != y:
            problems.append(f"line {i + 1}: R={x[:80]!r} Py={y[:80]!r}")
            break
    return problems


def compare_binary(ref: Path, cand: Path, tolerance: float, max_examples: int) -> list[str]:
    return [] if ref.read_bytes() == cand.read_bytes() else ["bytes differ"]


COMPARERS = {"bam": compare_bam, "binary": compare_binary, "table": compare_tables, "json": compare_json, "fasta": compare_fasta, "text": compare_text}


def compare_dirs(reference: Path, candidate: Path, tolerance: float, ignore: list[str],
                 max_examples: int) -> tuple[bool, list[str]]:
    def files(root: Path) -> set[str]:
        return {str(p.relative_to(root)) for p in root.rglob("*") if p.is_file()
                and not any(fnmatch.fnmatch(str(p.relative_to(root)), g) or fnmatch.fnmatch(p.name, g)
                            for g in ignore)}

    ref_files, cand_files = files(reference), files(candidate)
    lines, ok = [], True
    for missing in sorted(ref_files - cand_files):
        ok = False
        lines.append(f"MISSING  {missing}")
    for extra in sorted(cand_files - ref_files):
        lines.append(f"EXTRA    {extra}  (not in reference; not counted as a failure)")
    for name in sorted(ref_files & cand_files):
        ref_path, cand_path = reference / name, candidate / name
        try:
            problems = COMPARERS[kind_of(ref_path)](ref_path, cand_path, tolerance, max_examples)
        except Exception as error:  # report unreadable files instead of stopping
            problems = [f"could not compare: {error}"]
        if problems:
            ok = False
            lines.append(f"DIFFERS  {name}")
            lines.extend("    " + p for p in problems)
        else:
            lines.append(f"SAME     {name}")
    return ok, lines


def condense(lines: list[str]) -> list[str]:
    """Replace the SAME lines by one count per folder."""
    same: dict[str, int] = {}
    out = []
    for line in lines:
        if line.startswith("SAME"):
            folder = str(Path(line[9:]).parent)
            same[folder] = same.get(folder, 0) + 1
        else:
            out.append(line)
    for folder, count in sorted(same.items()):
        out.insert(0, f"SAME     {count} files in {'top folder' if folder == '.' else folder + '/'}")
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("reference", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--tolerance", type=float, default=1e-9)
    parser.add_argument("--ignore", nargs="*", action="extend", default=[])
    parser.add_argument("--max-examples", type=int, default=10)
    parser.add_argument("--report", type=Path)
    parser.add_argument("--verbose", action="store_true", help="list every identical file")
    parser.add_argument("--same-root", nargs=2, metavar=("REF_PATH", "CAND_PATH"))
    parser.add_argument("--ignore-line", action="append", default=[])
    args = parser.parse_args()
    SETTINGS["roots"] = args.same_root
    SETTINGS["ignore_lines"] = args.ignore_line

    ok, lines = compare_dirs(args.reference, args.candidate, args.tolerance,
                             DEFAULT_IGNORE + args.ignore, args.max_examples)
    same = sum(line.startswith("SAME") for line in lines)
    bad = sum(line.startswith(("DIFFERS", "MISSING")) for line in lines)
    if not args.verbose:
        lines = condense(lines)
    lines.append("")
    lines.append(f"RESULT: {'MATCH' if ok else 'MISMATCH'} ({same} files identical, {bad} differ or missing)")
    text = "\n".join(lines)
    print(text)
    if args.report:
        args.report.write_text(text + "\n", encoding="utf-8")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
