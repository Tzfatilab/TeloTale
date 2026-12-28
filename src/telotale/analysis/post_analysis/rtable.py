"""Small R-compatible table helpers for the r_analysis port.

Tables are lists of row dicts; every row has the same keys, in column order.
Missing values are None, logical values bool, numbers float, text str: the
same four kinds readr::read_csv and read.table produce here.

R's own CSV reader is off in the last binary digit for about one in eight
long decimal numbers; this module parses numbers exactly instead, so values
can differ from R's by about 1e-16 (tests/compare_outputs.py allows it).
"""
from __future__ import annotations

import csv
import io
import math
from telotale.storage.csv_fields import ensure_large_csv_fields
from telotale.analysis.r_format import r_char
from pathlib import Path

LOGICAL = {"T": True, "TRUE": True, "true": True, "True": True,
           "F": False, "FALSE": False, "false": False, "False": False}


# ----------------------------------------------------------------- reading

def _is_number(text: str) -> bool:
    try:
        value = float(text)
    except ValueError:
        return False
    return not math.isnan(value) or text.strip().lower() == "nan"


def _guess(values, guess_max=1000):
    """readr's column type guess: logical, double or character."""
    seen = [v for v in values[:guess_max] if v is not None]
    if not seen:
        return "logical"
    if all(v in LOGICAL for v in seen):
        return "logical"
    if all(_is_number(v) for v in seen):
        return "double"
    return "character"


def _convert(values, kind):
    if kind == "logical":
        return [None if v is None else LOGICAL.get(v) for v in values]
    if kind == "double":
        out = []
        for v in values:
            try:
                out.append(None if v is None else float(v))
            except ValueError:
                out.append(None)  # readr: parsing problem -> NA
        return out
    return values


def read_csv(path, col_types: dict | None = None, all_character=False, n_max=None):
    """readr::read_csv(path, show_col_types = FALSE) with its default guessing.

    Returns (columns, rows). col_types may force 'character' for some columns.
    """
    from telotale.storage.source_archive import ArchivedSource
    stream = (path.open(newline="", encoding="utf-8") if isinstance(path, ArchivedSource)
              else open(path, newline="", encoding="utf-8"))
    with stream as handle:
        ensure_large_csv_fields()
        reader = csv.reader(handle)
        try:
            header = next(reader)
        except StopIteration:
            return [], []
        raw = []
        for record in reader:
            if n_max is not None and len(raw) >= n_max:
                break
            if not record:
                continue  # readr skips blank lines
            raw.append(record)
    columns = _unique_names(header)
    data = {}
    for j, name in enumerate(columns):
        values = []
        for record in raw:
            text = record[j].strip() if j < len(record) else ""
            values.append(None if text in ("", "NA") else text)
        kind = "character" if all_character else (col_types or {}).get(name) or _guess(values)
        data[name] = _convert(values, kind)
    rows = [{name: data[name][i] for name in columns} for i in range(len(raw))]
    return columns, rows


def _unique_names(header):
    """readr repairs duplicate or empty names as name...j."""
    out = []
    for j, name in enumerate(header, start=1):
        if not name or header.count(name) > 1:
            name = f"{name}...{j}"
        out.append(name)
    return out


def _type_convert(values):
    """utils::type.convert as used by read.table (as.is = TRUE)."""
    seen = [v for v in values if v is not None and v != ""]
    if all(v in LOGICAL for v in seen):
        return [None if v in (None, "") else LOGICAL[v] for v in values]
    def integer(v):
        try:
            number = int(v, 10)
        except ValueError:
            return None
        return number if abs(number) <= 2147483647 else None
    if all(integer(v) is not None for v in seen):
        return [None if v in (None, "") else int(v, 10) for v in values]
    if all(_is_number(v) for v in seen):
        return [None if v in (None, "") else float(v) for v in values]
    return values


def read_table_tsv(path):
    """read.table(path, header=TRUE, sep='\\t', stringsAsFactors=FALSE, comment.char='')."""
    text = Path(path).read_text(encoding="utf-8")
    lines = [line for line in text.splitlines() if line.strip() != ""]
    if not lines:
        raise ValueError(f"no lines available in input: {path}")
    reader = csv.reader(io.StringIO("\n".join(lines)), delimiter="\t", quotechar='"')
    header, *records = list(reader)
    columns = header
    data = {}
    for j, name in enumerate(columns):
        values = [(r[j] if j < len(r) else "") for r in records]
        values = [None if v == "NA" else v for v in values]
        data[name] = _type_convert(values)
    rows = [{name: data[name][i] for name in columns} for i in range(len(records))]
    return columns, rows


# ----------------------------------------------------------------- writing

def _readr_double(value: float) -> str:
    """readr/vroom text for a double: shortest digits, its own layout rules."""
    if math.isnan(value):
        return "NA"
    if math.isinf(value):
        return "Inf" if value > 0 else "-Inf"
    if value == int(value) and abs(value) < 1e15:
        return str(int(value))
    sign = "-" if value < 0 else ""
    from decimal import Decimal
    _, digit_tuple, exponent = Decimal(repr(abs(value))).as_tuple()
    digits = "".join(map(str, digit_tuple)).lstrip("0")
    stripped = digits.rstrip("0")
    k = exponent + (len(digits) - len(stripped))
    digits = stripped or "0"
    point = len(digits) + k                                    # digits before the point
    n = len(digits)
    if k >= 0:
        body = digits + "0" * k if k <= 2 else f"{digits}e{k}"
    elif point > 0:
        body = digits[:point] + "." + digits[point:]
    elif point > -3:                                           # up to two leading zeros
        body = "0." + "0" * (-point) + digits
    else:
        body = (digits[0] + ("." + digits[1:] if n > 1 else "")) + f"e{point - 1}"
    return sign + body


def csv_cell(value) -> str:
    """One readr::write_csv cell."""
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "TRUE" if value else "FALSE"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        return _readr_double(value)
    text = str(value)
    if text == "NA":
        return "NA"  # readr writes this string unquoted, like a missing value
    if any(c in text for c in ',"\n\r'):
        return '"' + text.replace('"', '""') + '"'
    return text


def write_csv(path, columns, rows) -> None:
    """readr::write_csv(data, path)."""
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as out:
        out.write(",".join(csv_cell(c) for c in columns) + "\n")
        for row in rows:
            out.write(",".join(csv_cell(row.get(c)) for c in columns) + "\n")


# ----------------------------------------------------------------- R numerics

def r_mean(values):
    """mean(x): sum, divide, then R's one refinement pass."""
    n = len(values)
    if not n:
        return float("nan")
    total = 0.0
    for v in values:
        total += v
    s = total / n
    correction = 0.0
    for v in values:
        correction += v - s
    return s + correction / n


def r_median(values):
    """median(x, na.rm = TRUE) for numbers (None removed)."""
    xs = sorted(v for v in values if v is not None)
    n = len(xs)
    if not n:
        return None
    half = (n + 1) // 2
    if n % 2:
        return float(xs[half - 1])
    return r_mean([float(xs[half - 1]), float(xs[half])])


def r_round(x, digits=0):
    """round(x, digits) as R >= 4.0 does it: the nearer of the two candidates."""
    if x is None or math.isnan(x) or math.isinf(x):
        return x
    if x == 0 or digits + math.floor(math.log10(abs(x))) + 1 > 15:
        return x                        # R: no digits left to round at
    p = 10.0 ** digits
    lower = math.floor(x * p) / p
    upper = math.ceil(x * p) / p
    if lower == upper:
        return lower
    dl, du = x - lower, upper - x
    if dl < du:
        return lower
    if du < dl:
        return upper
    # exact tie: R keeps the candidate with an even last digit
    return lower if math.floor(x * p) % 2 == 0 else upper


def as_character(x) -> str:
    """paste()/as.character() of one value."""
    if x is None:
        return "NA"
    if isinstance(x, bool):
        return "TRUE" if x else "FALSE"
    if isinstance(x, float):
        if math.isnan(x):
            return "NaN"
        return r_char(x)
    return str(x)
