"""Repeat search and telomere boundary calling: a line-by-line port of NanoTel.R.

Coordinates are 1-based and inclusive, exactly as in the R script (IRanges).
Function names follow the R functions they reproduce so the two can be read
side by side. Canonical and exact variant searches share the original calling rules for
telomeres at the left (5') end of the analyzed read.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from telotale.analysis.nanotel.repeats import MotifMatch

SUBSEQ_LENGTH = 100            # global_subseq_length (--subseq_length default)
CLASS_CCCTAA, CLASS_NONE, CLASS_SKIP = -5, 1, 0
MISSING = (-1, -1)             # IRanges(-1, -1): R's "no telomere" sentinel


def width(r: tuple[int, int]) -> int:
    """Return the number of bases in a 1-based inclusive interval."""
    return r[1] - r[0] + 1


def as_array(sequence: str) -> np.ndarray:
    """Represent sequence letters as ASCII bytes for vectorized motif searches."""
    return np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)


def match_pattern(subject: np.ndarray, pattern: str, max_mismatch: int, *, fixed=True):
    """Biostrings::matchPattern followed by trim(); fixed=False enables IUPAC matching.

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
    if not fixed:
        codes = {'A':1,'C':2,'G':4,'T':8,'M':3,'R':5,'W':9,'S':6,'Y':10,
                 'K':12,'V':7,'H':11,'D':13,'B':14,'N':15}
        masks = np.zeros(256, dtype=np.uint8)
        for letter, mask in codes.items():
            masks[ord(letter)] = mask
        for k in range(m):
            mismatches += (masks[padded[k:k + count]] & masks[pat[k]]) == 0
    else:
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
    starts: np.ndarray            # canonical hit starts; matches also contains variants
    ends: np.ndarray
    max_mismatch: int
    ranges: list[tuple[int, int]]  # the IRanges used for calling (mp_all)
    covered: np.ndarray = field(repr=False, default=None)  # prefix sums of covered bases

    matches: tuple[MotifMatch, ...] = ()

    def coverage(self, lo: int, hi: int) -> int:
        """sum(width(IRanges::intersect(IRanges(lo, hi), ranges)))."""
        lo, hi = max(lo, 1), min(hi, len(self.covered) - 1)
        if hi < lo:
            return 0
        return int(self.covered[hi] - self.covered[lo - 1])

    def density(self, r: tuple[int, int]) -> float:
        """get_sub_density."""
        return self.coverage(r[0], r[1]) / width(r)


def hits_from_matches(length, matches, max_mismatch, *, reduce=True):
    """Build canonical hit arrays and union coverage for one matching mode.

    All selected categories contribute to coverage; starts/ends retain only
    canonical occurrences. Prefix sums make later window queries constant-time.
    reduce=False preserves raw range boundaries where the R caller does so."""
    canonical = [h for h in matches if h.role == 'canonical']
    starts = np.array([h.start for h in canonical], dtype=np.int64)
    ends = np.array([h.end for h in canonical], dtype=np.int64)
    all_starts = [h.start for h in matches]
    all_ends = [h.end for h in matches]
    merged = reduce_ranges(all_starts, all_ends)
    ranges = merged if reduce else list(zip(all_starts, all_ends))
    marks = np.zeros(length+2, dtype=np.int32)
    for start, end in merged:
        marks[start] += 1
        marks[end+1] -= 1
    inside = np.cumsum(marks)[:length+1]
    inside[0] = 0
    return Hits(starts, ends, max_mismatch, ranges, np.cumsum(inside), tuple(matches))


def canonical_patterns(pattern):
    """Normalize scalar/list canonical motifs without losing input order.

    Multiple motifs use R's list-search path, which unions all hit ranges.
    A scalar retains the original single-motif range behavior.
    """
    return tuple(dict.fromkeys(pattern.split() if isinstance(pattern, str) else pattern))


def get_density_iranges(seq: np.ndarray, pattern: str, with_mismatch: bool, tvr_patterns=()) -> Hits:
    """Search canonical hits with the selected allowance and variant hits exactly."""
    mm = 1 if with_mismatch else 0
    patterns = canonical_patterns(pattern)
    ambiguous = any(base in 'WSMKRYBDHVN' for motif in patterns for base in motif)
    text = seq.tobytes().decode('ascii')
    matches = []
    for motif in patterns:
        starts, ends = match_pattern(seq, motif, mm,
            fixed=not any(base in 'WSMKRYBDHVN' for base in motif))
        matches.extend(MotifMatch(motif, text[int(s)-1:int(e)], int(s), int(e), 'canonical', mm)
                       for s, e in zip(starts, ends))
    for motif in dict.fromkeys(tvr_patterns):
        starts, ends = match_pattern(seq, motif, 0, fixed=not any(base in 'WSMKRYBDHVN' for base in motif))
        matches.extend(MotifMatch(motif, text[int(s)-1:int(e)], int(s), int(e), 'tvr', 0)
                       for s, e in zip(starts, ends))
    return hits_from_matches(len(seq), matches, mm, reduce=bool(not isinstance(pattern, str) or len(patterns) > 1 or mm or ambiguous or tvr_patterns))


def split_telo(length: int, sub_length: int = SUBSEQ_LENGTH) -> list[tuple[int, int]]:
    """Split into density windows, merging a short final tail as NanoTel.R does.

    Keep the original boundary arithmetic, including the one-window case;
    changing these comparisons changes the telomere calls."""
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
    """One density window with the classification used by the R boundary caller."""
    start: int
    end: int
    density: float
    cls: int


def analyze_subtelos(length: int, hits: Hits, min_density: float) -> list[Window]:
    """Measure each window and classify it using the original density thresholds."""
    windows = []
    for s, e in split_telo(length):
        d = hits.density((s, e))
        cls = CLASS_CCCTAA
        if d < min_density:
            cls = CLASS_SKIP if d < 0.1 else CLASS_NONE
        windows.append(Window(s, e, d, cls))
    return windows


def find_telo_position(windows: list[Window], min_in_a_row=3, min_density_score=2.0):
    """Find qualifying window runs from the left and right of the read.

    Preserve the R search: the two ends need not belong to one uninterrupted
    run. Internal low-density gaps can therefore lie inside the returned call."""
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
    """Find the first near-left-edge run when the main call is shorter than 100 bp."""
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
    """Refine a window end using motif ends in the original backward/forward ranges."""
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
    """Refine a window start using local coverage and the original R search ranges."""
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
                         subseq_width=18, step_size=10, max_steps=4, tvr_patterns=()) -> int:
    """Extend a start using up to four local 18 bp searches, preserving R stepping."""
    n = len(seq)
    subseq_start = max(start_index - subseq_width, 1)
    new_start = start_index
    for _ in range(max_steps):
        curr_end = min(subseq_start + subseq_width - 1, n)
        segment = seq[subseq_start - 1:curr_end]
        starts = np.empty(0, dtype=np.int64)
        for motif in canonical_patterns(pattern):
            extra, _ = match_pattern(segment, motif, int(with_mismatch))
            starts = np.concatenate((starts, extra))
        for motif in tvr_patterns:
            extra, _ = match_pattern(segment, motif, 0)
            starts = np.concatenate((starts, extra))
        if not len(starts):
            break
        new_start = int(starts.min()) + subseq_start - 1
        nxt = max(subseq_start - step_size + 1, 1)
        if nxt == subseq_start:
            break
        subseq_start = nxt
    return new_start


def search_right_patterns(seq, end_index, pattern, with_mismatch,
                          subseq_width=18, step_size=10, max_steps=4, tvr_patterns=()) -> int:
    """Extend an end using up to four local 18 bp searches, preserving R stepping."""
    n = len(seq)
    subseq_end = min(end_index + 1 + subseq_width, n)
    new_end = end_index
    for _ in range(max_steps):
        curr_start = max(subseq_end - subseq_width + 1, 1)
        segment = seq[curr_start - 1:subseq_end]
        ends = np.empty(0, dtype=np.int64)
        for motif in canonical_patterns(pattern):
            _, extra = match_pattern(segment, motif, int(with_mismatch))
            ends = np.concatenate((ends, extra))
        for motif in tvr_patterns:
            _, extra = match_pattern(segment, motif, 0)
            ends = np.concatenate((ends, extra))
        if not len(ends):
            break
        new_end = max(new_end, int(ends.max()) + curr_start - 1)
        nxt = min(subseq_end + step_size + 1, n)
        if nxt == subseq_end:
            break
        subseq_end = nxt
    return new_end


def find_telo_position_wrapper(seq, pattern, with_mismatch, windows, hits: Hits, tvr_patterns=()):
    """Apply window calling, density retry, endpoint refinement and short-call fallback."""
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
        end_acc = search_right_patterns(seq, position[1], pattern, with_mismatch, tvr_patterns=tvr_patterns)
    else:
        end_acc = position[1]
    if position[0] > 1:
        start_acc = search_left_patterns(seq, position[0] - 1, pattern, with_mismatch, tvr_patterns=tvr_patterns)
    else:
        start_acc = position[0]
    if end_acc < start_acc - 1:
        raise ValueError("negative telomere width; R stops here with an IRanges error")
    return (start_acc, end_acc)


@dataclass
class ModeResult:
    """Hits, density windows and the final boundary for one independently called mode."""
    hits: Hits
    windows: list[Window]
    position: tuple[int, int]


def analyze_mode(seq: np.ndarray, pattern: str, min_density: float, with_mismatch: bool, tvr_patterns=(), hits=None) -> ModeResult:
    """Call one mode, optionally reusing already selected motif hits."""
    if hits is None:
        hits = get_density_iranges(seq, pattern, with_mismatch, tvr_patterns)
    windows = analyze_subtelos(len(seq), hits, min_density)
    position = find_telo_position_wrapper(seq, pattern, with_mismatch, windows, hits, tvr_patterns)
    return ModeResult(hits, windows, position)
