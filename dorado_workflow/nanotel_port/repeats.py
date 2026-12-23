"""Report measurements over existing NanoTel calls/hits, matching NanoTel.R.

Coordinates are 1-based inclusive. Calling and composition are deliberately
separate: priorities never change the coverage used to detect a telomere.
"""
from collections import Counter, defaultdict
from dataclasses import dataclass


@dataclass(frozen=True)
class MotifMatch:
    """One searched motif occurrence; start and end use 1-based inclusive coordinates."""
    motif: str
    matched_sequence: str
    start: int
    end: int
    role: str
    max_mismatch: int


def priorities(boundary, hits, tsq_pattern):
    """Rank hits by protection group, motif length, then category tie-breaker.

    Exact canonical hits and TSQ are protected. An ordinary TVR joins their
    group only when this occurrence belongs to at least two consecutive full
    copies inside the called interval. Longer motifs win within a group;
    equal lengths favor exact canonical, then TSQ, then ordinary TVR.
    Imperfect canonical hits have the lowest category priority."""
    lo, hi = boundary
    adjacent = defaultdict(set)
    for h in hits:
        if (h.role == 'tvr' and h.motif != tsq_pattern and h.matched_sequence == h.motif
                and lo <= h.start <= h.end <= hi and h.end-h.start+1 == len(h.motif)):
            adjacent[h.motif].add(h.start)
    result = []
    for h in hits:
        exact = h.matched_sequence == h.motif
        # Category is the final tie-breaker after protection group and length.
        tier = (
            3 if h.role == 'canonical' and exact else
            2 if h.role == 'tvr' and h.motif == tsq_pattern else
            1 if h.role == 'tvr' else
            0
        )
        size = len(h.motif)
        full = (
            h.role == 'tvr' and h.motif != tsq_pattern and exact
            and lo <= h.start <= h.end <= hi and h.end - h.start + 1 == size
        )
        tandem = full and (h.start-size in adjacent[h.motif] or h.start+size in adjacent[h.motif])
        band = 2 if tier >= 2 or tandem else 1 if tier > 0 else 0
        result.append((band, size, tier))
    return result


def select_whole_tvr_hits(boundary, hits, ranks):
    """Select whole TVRs without letting equal-ranked hits suppress each other.

    Only previously processed, higher-ranked groups block a TVR. Equal-ranked
    alternatives remain available for the composition ambiguity label.
    Canonical hits may be clipped to the boundary; TVRs must fit completely."""
    lo, hi = boundary
    blocked = bytearray(hi-lo+1)
    groups = defaultdict(list)
    for i, rank in enumerate(ranks):
        groups[rank].append(i)
    retained = set()
    # Apply blocking only after the whole rank group has been considered.
    for rank in sorted(groups, reverse=True):
        for i in groups[rank]:
            h = hits[i]
            if h.role == 'tvr' and (h.start < lo or h.end > hi or h.end-h.start+1 != len(h.motif)
                    or h.matched_sequence != h.motif or any(blocked[h.start-lo:h.end-lo+1])):
                continue
            retained.add(i)
        for i in groups[rank]:
            if i in retained and rank[2] > 0:
                a, b = max(lo, hits[i].start), min(hi, hits[i].end)
                if b >= a:
                    blocked[a-lo:b-lo+1] = b'\1'*(b-a+1)
    return [i for i in range(len(hits)) if i in retained]


def repeat_summary(boundary, hits, tsq_pattern='AACCGC', method='tvr_inclusive'):
    """Assign each base inside the call once, using the motif priority rules.

    Full and Summary exports share this calculation. Base counts describe
    the selected composition; match counts count retained motif occurrences,
    so overlapping occurrences must not be treated as additional bases."""
    lo, hi = boundary
    if hi < lo:
        return None
    hits = [h for h in hits if h.end >= lo and h.start <= hi]
    ranks = priorities(boundary, hits, tsq_pattern)
    if method == 'mismatch':
        selected = [i for i, h in enumerate(hits) if h.role == 'canonical']
    else:
        selected = select_whole_tvr_hits(boundary, hits, ranks)
    ranks = [ranks[i] for i in selected]  # retain tandem evidence from the same boundary
    hits = [hits[i] for i in selected]
    labels = []
    for h in hits:
        observed, motif = h.matched_sequence, h.motif
        if method == 'mismatch':
            if not observed:
                return None
            label = 'Mismatch' if len(observed) == len(motif) and observed != motif else 'Canonical'
        elif h.role == 'tvr' and motif == tsq_pattern:
            label = 'TSQ'
        elif not observed:
            label = motif+' (searched motif; sequence unavailable)'
        elif len(observed) != len(motif):
            label = observed+' (partial match to '+motif+')'
        elif observed != motif:
            label = 'Mismatch'
        else:
            label = motif+(' (canonical)' if h.role == 'canonical' else '')
        labels.append(label)
    # Sweep interval endpoints instead of materializing one record per base.
    # Removal at end + 1 preserves inclusive coordinates.
    events = defaultdict(list)
    for i, h in enumerate(hits):
        events[max(lo, h.start)].append((i, True))
        events[min(hi, h.end)+1].append((i, False))
    active = set()
    bases = {}
    cuts = sorted(events)
    for index, start in enumerate(cuts[:-1]):
        for i, add in events[start]:
            if add:
                active.add(i)
            else:
                active.discard(i)
        if not active:
            continue
        if method == 'mismatch':
            label = 'Canonical' if any(labels[i] == 'Canonical' for i in active) else labels[next(iter(active))]
        else:
            best = max(ranks[i] for i in active)
            winners = {labels[i] for i in active if ranks[i] == best}
            label = (
                min(winners) if len(winners) == 1 or best[2] >= 2 else
                'Overlapping TVRs (equal length)' if best[2] == 1 else
                'Overlapping motifs (equal priority)'
            )
        bases[label] = bases.get(label, 0)+cuts[index+1]-start
    bases['Unassigned bases'] = hi-lo+1-sum(bases.values())
    counts = lambda values: dict(sorted(Counter(values).items()))
    result = dict(schema_version=1, method=method, start=lo, end=hi,
                  base_counts=bases, match_counts=counts(labels))
    if method == 'mismatch':
        result['mismatch_motifs'] = counts(set(h.matched_sequence for h in hits
            if len(h.matched_sequence) == len(h.motif) and h.matched_sequence != h.motif))
    else:
        result['composition_policy'] = 'canonical_tsq_tandem_tvr_v1'
        result['tvr_motifs'] = counts(h.motif for h in hits if h.role == 'tvr')
    return result


def union_ranges(ranges):
    """Merge overlapping or adjacent 1-based inclusive intervals."""
    result = []
    for lo, hi in sorted(ranges):
        if result and lo <= result[-1][1]+1:
            result[-1] = (result[-1][0], max(result[-1][1], hi))
        else:
            result.append((lo, hi))
    return result


def intersection_size(first, second):
    """Count shared bases in two sorted, internally disjoint interval lists."""
    total = i = j = 0
    while i < len(first) and j < len(second):
        a, b = first[i]
        c, d = second[j]
        total += max(0, min(b, d)-max(a, c)+1)
        if b < d:
            i += 1
        else:
            j += 1
    return total


def repeat_coverage(read_id, boundary, hits, tsq_pattern='AACCGC'):
    """Report raw union coverage before composition priorities are applied.

    These categories may overlap: canonical_bp + tvr_bp is not a composition
    total. overlap_bp records their intersection. TSQ is included in tvr_bp;
    ordinary_tvr_bp excludes TSQ-covered bases, matching the R export."""
    lo, hi = boundary
    if hi < lo:
        return None
    def ranges(role):
        return union_ranges((max(lo, h.start), min(hi, h.end)) for h in hits
            if h.start <= hi and h.end >= lo and
            (h.role == 'tvr' and h.motif == tsq_pattern if role == 'tsq' else h.role == role))
    canonical, tvr, tsq = ranges('canonical'), ranges('tvr'), ranges('tsq')
    size = lambda rs: sum(b-a+1 for a, b in rs)
    c, t, q, overlap = size(canonical), size(tvr), size(tsq), intersection_size(canonical, tvr)
    denominator = hi-lo+1
    return dict(tsq_pattern=tsq_pattern, tsq_bp=q, ordinary_tvr_bp=t-q,
        schema_version=2, definition='union_coverage_tvr_interval_v2', read_id=read_id,
        method='tvr_inclusive', convention='one_based_inclusive', space='nanotel_analyzed_read',
        start=lo, end=hi, denominator_bp=denominator, canonical_bp=c, tvr_bp=t,
        overlap_bp=overlap, unassigned_bp=denominator-c-t+overlap,
        canonical_pct=100*c/denominator, tvr_pct=100*t/denominator,
        tvr_motifs=list(dict.fromkeys(h.motif for h in hits if h.role == 'tvr' and h.end >= lo and h.start <= hi)))


def tsq_tandems(boundary, hits, tsq_pattern='AACCGC'):
    """Count non-overlapping TSQ arrays with at least two consecutive full copies.

    Group starts by motif phase first, then prefer longer arrays when phases
    overlap. This uses raw exact hits, independently of composition priorities."""
    lo, hi = boundary
    if lo < 1 or hi < lo:
        return None
    size = len(tsq_pattern)
    phases = defaultdict(list)
    for start in sorted({h.start for h in hits if h.role == 'tvr' and h.motif == tsq_pattern
            and h.matched_sequence == tsq_pattern and h.end-h.start+1 == size
            and h.start >= lo and h.end <= hi}):
        phases[start % size].append(start)
    runs = []
    for starts in phases.values():
        groups = []
        for start in starts:
            if groups and start == groups[-1][-1]+size:
                groups[-1].append(start)
            else:
                groups.append([start])
        runs.extend((len(group), group[0]) for group in groups if len(group) >= 2)
    accepted, counts = [], Counter()
    for copies, start in sorted(runs, key=lambda item: (-item[0], item[1])):
        end = start+copies*size-1
        if any(start <= b and end >= a for a, b in accepted):
            continue
        accepted.append((start, end))
        counts[copies] += 1
    return dict(schema_version=1, motif=tsq_pattern, start=lo, end=hi,
                counts=[dict(repeats=n, count=counts[n]) for n in sorted(counts)])
