"""TSQ search identity and disjoint base coverage, separate from ordinary TVRs."""
from telotale.storage.models import Fact, Availability as A, unavailable
from telotale.reports.shared.populations import population_reads
from telotale.reports.shared.matching_settings import (
    repeat_options, tsq_pattern, tsq_enabled, ordinary_tvr_enabled, variants_enabled, variant_panel_title, displayed_methods, measurement_method
)


def union_length(ranges):
    total = 0
    end = -1
    for a, b in sorted(ranges):
        total += max(0, b - max(a, end))
        end = max(end, b)
    return total


def separate_read_categories(importer, barcode):
    """Retain searched-motif provenance; TSQ bases take precedence over TVR bases.

    Both percentages use the same combined interval, so they never double-count
    each other. Independent telomere boundaries must come from NanoTel exports.
    """
    settings = Fact(A.AVAILABLE, importer.metadata.get('settings', {}))
    pattern = tsq_pattern(settings)
    tsq, tvr = tsq_enabled(settings), ordinary_tvr_enabled(settings)
    for read in barcode.reads:
        evidence = importer.meta_evidence or read.evidence
        read.metrics['tsq_requested'] = Fact(A.AVAILABLE, tsq, evidence=evidence) if tsq is not None else unavailable('TSQ selection not recorded')
        read.metrics['ordinary_tvr_requested'] = Fact(A.AVAILABLE, tvr, evidence=evidence) if tvr is not None else unavailable('TVR selection not recorded')
        read.metrics['tsq_pattern'] = Fact(A.AVAILABLE, pattern, evidence=evidence)
        track = read.tracks.get('motifs')
        if not track or track.status != A.AVAILABLE:
            # New compact exports carry separately validated base counts.
            # Old combined percentages cannot be split without motif coordinates.
            if tsq is True and read.metrics.get('tsq_pct', unavailable('Missing')).status != A.AVAILABLE:
                old = read.metrics.get('tvr_pct')
                if tvr is False and old and old.status == A.AVAILABLE:
                    read.metrics['tsq_pct'] = old
                    read.metrics['tsq_bp'] = read.metrics['tvr_bp']
                    read.metrics['tvr_pct'] = Fact(A.AVAILABLE, 0, unit='%', evidence=old.evidence)
                    read.metrics['tvr_bp'] = Fact(A.AVAILABLE, 0, unit='bp', evidence=old.evidence)
                    read.calls['tsq_inclusive'] = read.calls['tvr_inclusive']
                else:
                    read.metrics['tvr_pct'] = unavailable('Legacy combined coverage cannot separate TSQ and TVRs')
                    read.metrics['tvr_bp'] = unavailable('Legacy combined coverage cannot separate TSQ and TVRs')
            continue
        for hit in track.value['matches']:
            if hit['role'] == 'tvr' and hit['motif'] == pattern:
                hit['category'] = 'tsq'
        interval = read.calls.get('tvr_inclusive', {}).get('interval')
        if not interval or interval.status != A.AVAILABLE or 'tvr_inclusive' not in track.value['methods']:
            continue
        lo, hi = interval.value['start'], interval.value['end']
        tsq_ranges, tvr_ranges = [], []
        for hit in track.value['matches']:
            if hit['method'] != 'tvr_inclusive' or hit['role'] != 'tvr':
                continue
            a, b = max(lo, hit['start']), min(hi, hit['end'])
            if b > a:
                (tsq_ranges if hit.get('category') == 'tsq' else tvr_ranges).append((a, b))
        s, t = union_length(tsq_ranges), union_length(tsq_ranges + tvr_ranges) - union_length(tsq_ranges)
        for prefix, bases in [('tsq', s), ('tvr', t)]:
            for suffix, value, unit in [('bp', bases, 'bp'), ('pct', 100 * bases / (hi - lo), '%')]:
                read.metrics[prefix + '_' + suffix] = Fact(A.AVAILABLE, value, unit=unit,
                    population='disjoint_variant_coverage_combined_interval',
                    origin='presentation_aggregate', evidence=track.evidence)
        if tsq is True and tvr is False:
            read.calls['tsq_inclusive'] = read.calls['tvr_inclusive']


def tsq_read_count(barcode, settings, population='after'):
    if tsq_enabled(settings) is not True:
        return None
    reads = population_reads(barcode, population)
    if reads is None:
        return None
    count = 0
    for read in reads:
        if read is None:
            return None
        fact = read.metrics.get('tsq_pct')
        if fact and fact.status == A.AVAILABLE:
            count += fact.value > 0
            continue
        compact = read.metrics.get('repeat_summary')
        if compact and compact.status == A.AVAILABLE:
            count += bool(compact.value['tvr_motifs'].get(tsq_pattern(settings)))
        else:
            return None
    return count
