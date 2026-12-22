"""Repeat search and telomere boundary calling: a line-by-line port of NanoTel.R.

Coordinates are 1-based and inclusive, exactly as in the R script (IRanges).
Function names follow the R functions they reproduce so the two can be read
side by side. Only the code path used without TVR patterns, for a telomere at
the left (5') end of the analyzed read, is ported here.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

SUBSEQ_LENGTH = 100            # global_subseq_length (--subseq_length default)
CLASS_CCCTAA, CLASS_NONE, CLASS_SKIP = -5, 1, 0
MISSING = (-1, -1)             # IRanges(-1, -1): R's "no telomere" sentinel


def width(r: tuple[int, int]) -> int:
    return r[1] - r[0] + 1


def as_array(sequence: str) -> np.ndarray:
    return np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)


def match_pattern(subject: np.ndarray, pattern: str, max_mismatch: int):
    """Biostrings::matchPattern(fixed=TRUE) followed by trim().

    With max_mismatch > 0, Biostrings also reports hits that hang one base off
    either end of the subject (the missing base counts as the mismatch);
    trim() then clips them to the subject. Returns (starts, ends) of the
    trimmed hits as int arrays, ordered by start.
    """
    m, n = len(pattern), len(subject)
    pat = np.frombuffer(pattern.encode("ascii"), dtype=np.uint8)
    pad = max_mismatch  # bases allowed outside the subject on each side
    total = n + 2 * pad
    if total < m:
        empty = np.empty(0, dtype=np.int64)
        return empty, empty
    padded = np.zeros(total, dtype=np.uint8)  # 0 never equals a base letter
    padded[pad:pad + n] = subject
    count = total - m + 1
    mismatches = np.zeros(count, dtype=np.int16)
    for k in range(m):
        mismatches += padded[k:k + count] != pat[k]
    offsets = np.flatnonzero(mismatches <= max_mismatch)
    starts = offsets - pad + 1                 # 1-based, may be 0
    ends = starts + m - 1                      # may be n + 1
    return np.maximum(starts, 1), np.minimum(ends, n)


def reduce_ranges(starts, ends) -> list[tuple[int, int]]:
    """IRanges::reduce: merge overlapping and abutting ranges."""
    out: list[list[int]] = []
    for s, e in sorted(zip(starts, ends)):
        if out and s <= out[-1][1] + 1:
            if e > out[-1][1]:
                out[-1][1] = e
        else:
            out.append([s, e])
    return [(int(s), int(e)) for s, e in out]


@dataclass
class Hits:
    """Result of get_density_iranges for one matching mode."""
    starts: np.ndarray            # motif hits, as R keeps them in motif_matches
    ends: np.ndarray
    max_mismatch: int
    ranges: list[tuple[int, int]]  # the IRanges used for calling (mp_all)
    covered: np.ndarray = field(repr=False, default=None)  # prefix sums of covered bases

    def coverage(self, lo: int, hi: int) -> int:
        """sum(width(IRanges::intersect(IRanges(lo, hi), ranges)))."""
        lo, hi = max(lo, 1), min(hi, len(self.covered) - 1)
        if hi < lo:
            return 0
        return int(self.covered[hi] - self.covered[lo - 1])

    def density(self, r: tuple[int, int]) -> float:
        """get_sub_density."""
        return self.coverage(r[0], r[1]) / width(r)


def get_density_iranges(seq: np.ndarray, pattern: str, with_mismatch: bool) -> Hits:
    mm = 1 if with_mismatch else 0
    starts, ends = match_pattern(seq, pattern, mm)
    if mm:
        ranges = reduce_ranges(starts.tolist(), ends.tolist())   # union of trimmed hits
    else:
        ranges = list(zip(starts.tolist(), ends.tolist()))       # raw exact hits, not reduced
    marks = np.zeros(len(seq) + 2, dtype=np.int32)
    for s, e in reduce_ranges(starts.tolist(), ends.tolist()):
        marks[s] += 1
        marks[e + 1] -= 1
    inside = np.cumsum(marks)[: len(seq) + 1]     # inside[i] = 1 if base i is covered
    inside[0] = 0
    return Hits(starts, ends, mm, ranges, np.cumsum(inside))


def split_telo(length: int, sub_length: int = SUBSEQ_LENGTH) -> list[tuple[int, int]]:
    starts = list(range(1, length + 1, sub_length))
    ends = [s + sub_length - 1 for s in starts]
    if ends:
        ends[-1] = length
    if starts and length - starts[-1] < sub_length / 2:
        # R: idx[1:length(idx) - 1] drops the last window (all windows if only one)
        starts, ends = starts[:-1], ends[:-1]
        if ends:
            ends[-1] = length
    return list(zip(starts, ends))


@dataclass
class Window:
    start: int
    end: int
    density: float
    cls: int


def analyze_subtelos(length: int, hits: Hits, min_density: float) -> list[Window]:
    windows = []
    for s, e in split_telo(length):
        d = hits.density((s, e))
        cls = CLASS_CCCTAA
        if d < min_density:
            cls = CLASS_SKIP if d < 0.1 else CLASS_NONE
        windows.append(Window(s, e, d, cls))
    return windows


def find_telo_position(windows: list[Window], min_in_a_row=3, min_density_score=2.0):
    score, start, in_a_row = 0.0, -1, 0
    end_position = 0
    confirmed_end = None
    n = len(windows)
    for i, w in enumerate(windows, start=1):
        if w.cls != CLASS_CCCTAA:
            score, start, in_a_row = 0.0, -1, 0
        else:
            in_a_row += 1
            score += w.density
            if start == -1:
                start = w.start
        if in_a_row >= min_in_a_row and score >= min_density_score:
            confirmed_end = w.end
            end_position = i + 1
            break
    if end_position == 0:
        return MISSING

    end, score, in_a_row = -1, 0.0, 0
    if end_position >= n - min_in_a_row + 1:
        i = n
        w = windows[i - 1]
        while w.cls != CLASS_CCCTAA and i > end_position:
            i -= 1
            w = windows[i - 1]
        end = w.end
    else:
        for i in range(n, end_position - 1, -1):
            w = windows[i - 1]
            if w.cls != CLASS_CCCTAA:
                score, end, in_a_row = 0.0, -1, 0
            else:
                in_a_row += 1
                score += w.density
                if end == -1:
                    end = w.end
            if in_a_row >= min_in_a_row and score >= min_density_score:
                break
    end = max(end, confirmed_end)
    return (start, end)


def find_left_telo(windows: list[Window], max_diff: int = 200):
    start, end, last_i = 1, 1, 1
    for i, w in enumerate(windows, start=1):
        if w.start > max_diff:
            return MISSING
        if w.cls != CLASS_CCCTAA:
            continue
        start, last_i = w.start, i
        break
    last_i_start = last_i
    # R: for (i in last_i:nrow(subtelos)); with no windows this visits rows 1
    # and 0, which are missing, and stops at once.
    for i in range(last_i, len(windows) + 1):
        w = windows[i - 1]
        if w.cls != CLASS_CCCTAA:
            break
        end = w.end
    if start > end and windows:
        w = windows[last_i_start - 1]
        end = start + (w.end - w.start)
    return (start, end)


def get_accurate_end(telo_end: int, ranges: list[tuple[int, int]]) -> int:
    if telo_end == -1:
        return -1
    e_index = telo_end
    inside = [e for _, e in ranges if telo_end - 99 <= e <= telo_end]
    if inside:
        e_index = max(inside)
    after = [e for _, e in ranges if telo_end + 1 <= e <= telo_end + 50]
    if after:
        e_index = max(after)
    return e_index


def get_accurate_start(telo_start: int, hits: Hits) -> int:
    if telo_start == -1:
        return telo_start
    s = telo_start
    first_50 = hits.density((s, s + 49))
    starts = [a for a, _ in hits.ranges]

    def first_in(lo, hi):
        found = [a for a in starts if lo <= a <= hi]
        return min(found) if found else None

    if first_50 < 0.3:
        for lo, hi in ((s + 48, s + 99), (s + 33, s + 48)):
            found = first_in(lo, hi)
            if found is not None:
                telo_start = found
    else:
        found = first_in(s, s + 99)
        if found is not None:
            telo_start = found
        if first_50 >= 0.72:
            found = first_in(s - 36, s - 1)
            if found is not None:
                telo_start = found
    return telo_start


def search_left_patterns(seq, start_index, pattern, with_mismatch,
                         subseq_width=18, step_size=10, max_steps=4) -> int:
    n = len(seq)
    subseq_start = max(start_index - subseq_width, 1)
    new_start = start_index
    for _ in range(max_steps):
        curr_end = min(subseq_start + subseq_width - 1, n)
        starts, _ = match_pattern(seq[subseq_start - 1:curr_end], pattern, int(with_mismatch))
        if not len(starts):
            break
        new_start = int(starts.min()) + subseq_start - 1
        nxt = max(subseq_start - step_size + 1, 1)
        if nxt == subseq_start:
            break
        subseq_start = nxt
    return new_start


def search_right_patterns(seq, end_index, pattern, with_mismatch,
                          subseq_width=18, step_size=10, max_steps=4) -> int:
    n = len(seq)
    subseq_end = min(end_index + 1 + subseq_width, n)
    new_end = end_index
    for _ in range(max_steps):
        curr_start = max(subseq_end - subseq_width + 1, 1)
        _, ends = match_pattern(seq[curr_start - 1:subseq_end], pattern, int(with_mismatch))
        if not len(ends):
            break
        new_end = max(new_end, int(ends.max()) + curr_start - 1)
        nxt = min(subseq_end + step_size + 1, n)
        if nxt == subseq_end:
            break
        subseq_end = nxt
    return new_end


def find_telo_position_wrapper(seq, pattern, with_mismatch, windows, hits: Hits):
    position = find_telo_position(windows, 3, 2)
    telo_density = hits.density(position)
    num_rows = width(position) // SUBSEQ_LENGTH
    if telo_density < 0.85 and num_rows > 5:
        min_rows = num_rows - 2 if num_rows <= 7 else 7
        position = find_telo_position(windows, min_rows, 0.6 * min_rows)

    start_acc = get_accurate_start(position[0], hits)
    end_acc = get_accurate_end(position[1], hits.ranges)
    if start_acc > end_acc:
        end_acc = start_acc
    position = (start_acc, end_acc)

    if width(position) < 100:
        position = find_left_telo(windows)        # right_edge = FALSE

    if position[1] < len(seq):
        end_acc = search_right_patterns(seq, position[1], pattern, with_mismatch)
    else:
        end_acc = position[1]
    if position[0] > 1:
        start_acc = search_left_patterns(seq, position[0] - 1, pattern, with_mismatch)
    else:
        start_acc = position[0]
    if end_acc < start_acc - 1:
        raise ValueError("negative telomere width; R stops here with an IRanges error")
    return (start_acc, end_acc)


@dataclass
class ModeResult:
    hits: Hits
    windows: list[Window]
    position: tuple[int, int]


def analyze_mode(seq: np.ndarray, pattern: str, min_density: float, with_mismatch: bool) -> ModeResult:
    hits = get_density_iranges(seq, pattern, with_mismatch)
    windows = analyze_subtelos(len(seq), hits, min_density)
    position = find_telo_position_wrapper(seq, pattern, with_mismatch, windows, hits)
    return ModeResult(hits, windows, position)
