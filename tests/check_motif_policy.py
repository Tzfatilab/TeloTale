"""Characterize native and historical motif selection before policy extraction.

Native coordinates are 1-based inclusive; report tracks are 0-based half-open.
Only adapters convert them. Sequences are controlled telomeric patterns, not
patient data. Reconstruction is compared without a native compact summary.
"""
from collections import Counter
import csv
from pathlib import Path
import tempfile
from dataclasses import replace
from types import SimpleNamespace
import random
import unittest

from telotale.analysis.nanotel import repeats as native
from telotale.analysis.nanotel import search
from telotale.reports.barcode import repeats as report
from telotale.reports.interactive.repeat_summary import summarize_tracks
from telotale.storage.models import Availability as A, Barcode, Fact
from telotale.reports.interactive.importers import ResultImporter
from tests.check_detail_import import read_record


def hit(motif, start, role='tvr', observed=None, end=None):
    return native.MotifMatch(motif, motif if observed is None else observed, start,
                             start+len(motif)-1 if end is None else end, role, 1)


def report_hits(hits, tsq):
    return [dict(motif=h.motif, matched_sequence=h.matched_sequence,
                 start=h.start-1, end=h.end, role=h.role, max_mismatch=h.max_mismatch,
                 category='tsq' if h.role == 'tvr' and h.motif == tsq else h.role,
                 method='tvr_inclusive', source_index=i) for i, h in enumerate(hits)]


class MotifPolicyChecks(unittest.TestCase):
    def compare(self, boundary, hits, tsq='AACCGC'):
        lo, hi = boundary
        hits = [h for h in hits if h.end >= lo and h.start <= hi]
        converted = report_hits(hits, tsq)
        selected = report.select_whole_tvr_hits(lo-1, hi, converted, tsq)
        ranks = native.priorities(boundary, hits, tsq)
        native_indices = native.select_whole_tvr_hits(boundary, hits, ranks)
        self.assertEqual(native_indices, [h['source_index'] for h in selected])
        for h in selected:
            self.assertEqual(ranks[h['source_index']],
                             report.motif_priority_key(report.motif_hit_priority(h, '')))
        expected = native.repeat_summary(boundary, hits, tsq)
        read = SimpleNamespace(
            tracks={'motifs': Fact(A.AVAILABLE, dict(methods=['tvr_inclusive'], matches=converted))},
            calls={'tvr_inclusive': {'interval': Fact(A.AVAILABLE, dict(start=lo-1, end=hi))}},
            metrics={'tsq_pattern': Fact(A.AVAILABLE, tsq)})
        reconstructed = summarize_tracks(read)
        # Report sweep includes harmless zero-width endpoint entries; no bases or
        # labels with positive coverage may differ from the native export.
        self.assertEqual(Counter(expected['base_counts']), Counter(reconstructed['base_counts']))
        for key in ('start', 'end', 'match_counts', 'tvr_motifs', 'composition_policy', 'method', 'schema_version'):
            self.assertEqual(expected[key], reconstructed[key], key)
        return expected, selected

    def test_canonical_and_tsq_priority_are_fixed(self):
        summary, _ = self.compare((1, 6), [hit('CCCTAA', 1, 'canonical'), hit('CCCTAA', 1)])
        self.assertEqual(summary['base_counts']['CCCTAA (canonical)'], 6)
        summary, _ = self.compare((1, 6), [hit('AACCGC', 1), hit('AACCGC', 1, 'canonical')])
        self.assertEqual(summary['base_counts']['AACCGC (canonical)'], 6)

    def test_tandem_promotion_is_local_and_requires_two_full_copies(self):
        canonical = hit('CCCTAA', 1, 'canonical')
        isolated = [canonical, hit('CCCTAAG', 1)]
        _, selected = self.compare((1, 28), isolated)
        self.assertEqual([h['role'] for h in selected], ['canonical'])
        summary, selected = self.compare((1, 28), isolated+[hit('CCCTAAG', 8), hit('CCCTAAG', 22)])
        self.assertEqual(summary['base_counts']['CCCTAAG'], 21)
        self.assertFalse(selected[-1]['repeat_tandem'])

    def test_overlaps_ties_duplicates_and_mismatches(self):
        fixtures = [
            [hit('AAAA', 1), hit('AAAT', 1)],
            [hit('AAAA', 1), hit('AAAA', 1)],
            [hit('CCCTAA', 1, 'canonical', 'CCCTAG'), hit('CCCTAG', 1)],
            [hit('CCCTAA', 1, 'canonical'), hit('CCCTAAG', 1, observed='CCCTTAG')],
            [hit('CCCTAA', 1, 'canonical', observed='')],
            [hit('CCCTAA', 1, 'canonical', observed='CCCTA', end=5)],
            [hit('AAAAAA', 1), hit('AAAA', 1), hit('AAAA', 5)],
        ]
        for hits in fixtures:
            with self.subTest(hits=hits):
                self.compare((1, 14), hits)
        summary, _ = self.compare((1, 4), fixtures[0])
        self.assertEqual(summary['base_counts']['Overlapping TVRs (equal length)'], 4)

    def test_coordinate_origins_clipping_and_empty_hits(self):
        for offset in (0, 1, 37, 1000):
            hits = [replace(h, start=h.start+offset, end=h.end+offset) for h in
                    [hit('CCCTAA', 1, 'canonical'), hit('CCCTAAG', 5), hit('CCCTAAG', 12)]]
            for lo, hi in ((1, 20), (2, 13), (6, 6)):
                with self.subTest(offset=offset, boundary=(lo, hi)):
                    self.compare((lo+offset, hi+offset), hits)
        summary, _ = self.compare((1, 1), [])
        self.assertEqual(summary['base_counts']['Unassigned bases'], 1)
        self.assertIsNone(native.repeat_summary((1, 0), []))

    def test_sequence_patterns_forward_reverse_and_incomplete_reads(self):
        forward = 'CCCTAA'*12+'CCCTAAG'*4+'AACCGC'*3+'GATTACA'
        reverse = forward.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
        for sequence, canonical, tsq, variants in (
            (forward, 'CCCTAA', 'AACCGC', ('CCCTAAG', 'AACCGC')),
            (reverse, 'TTAGGG', 'GCGGTT', ('CTTAGGG', 'GCGGTT')),
            ('A', 'CCCTAA', 'AACCGC', ('CCCTAAG',)),
            ('CCCTA', 'CCCTAA', 'AACCGC', ('CCCTAAG',)),
            ('CCCTAA'*4+'CCCTAG'*2, 'CCCTAA', 'AACCGC', ('CCCTAN', 'CCCTAR')),
        ):
            for mismatch in (False, True):
                with self.subTest(sequence=sequence, mismatch=mismatch):
                    matches = search.get_density_iranges(search.as_array(sequence), canonical, mismatch, variants).matches
                    self.compare((1, len(sequence)), matches, tsq)
        self.assertEqual(search.get_density_iranges(search.as_array(''), 'CCCTAA', True).matches, ())

    def test_seeded_competing_intervals(self):
        rng = random.Random(20261228)
        for case in range(150):
            hits = []
            for _ in range(rng.randrange(25)):
                motif = rng.choice(('CCCTAA', 'AACCGC', 'CCCTAAG', 'AAAA', 'CCCTAG'))
                hits.append(hit(motif, rng.randrange(1, 35), rng.choice(('canonical', 'tvr')),
                                observed=motif if rng.random() < .8 else motif[:-1]+'T'))
            with self.subTest(case=case):
                self.compare((3, 32), hits)

    def test_historical_metadata_and_cached_tandem_are_adapter_responsibilities(self):
        # A historical category/label may identify TSQ even without the searched
        # pattern setting. Native analysis knows TSQ from the pattern itself.
        historical = dict(motif='AACCGC', matched_sequence='AACCGC', role='tvr', category='tsq')
        self.assertEqual(report.motif_hit_priority(historical, ''), (2, 6, False))
        historical.pop('category')
        self.assertEqual(report.motif_hit_priority(historical, 'TSQ'), (2, 6, False))
        converted = report_hits([hit('CCCTAAG', 1), hit('CCCTAAG', 8)], 'AACCGC')
        selected = report.select_whole_tvr_hits(0, 14, converted)
        # Reprocessing a selected subset retains evidence from its original call.
        cached = report.select_whole_tvr_hits(0, 14, selected[:1])
        self.assertTrue(cached[0]['repeat_tandem'])
        self.assertFalse(report.select_whole_tvr_hits(0, 15, cached)[0]['repeat_tandem'])

    def test_adapters_use_the_same_coordinate_free_policy(self):
        self.assertIs(native.motif_priority_key, report.motif_priority_key)
        self.assertIs(native.motif_tier, report.motif_tier)
        self.assertEqual(native.COMPOSITION_POLICY, report.COMPOSITION_POLICY)

    def test_historical_per_read_csv_reconstructs_without_compact_summary(self):
        hits = [hit('CCCTAA', 1, 'canonical'), hit('CCCTAAG', 1), hit('CCCTAAG', 8), hit('AACCGC', 15)]
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)/'barcode01/report_details'
            folder.mkdir(parents=True)
            fields = ['read_id', 'method', 'record_type', 'convention', 'space',
                      'motif', 'matched_sequence', 'start', 'end', 'role', 'max_mismatch']
            read = read_record(length=40)
            read.calls['tvr_inclusive'] = {'interval': Fact(A.AVAILABLE, dict(start=0, end=24))}
            read.metrics['tsq_pattern'] = Fact(A.AVAILABLE, 'AACCGC')
            common = dict(read_id=read.original_id, method='tvr_inclusive',
                          convention='one_based_inclusive', space='nanotel_analyzed_read')
            with (folder/'read1_motifs.csv').open('w', newline='') as stream:
                writer = csv.DictWriter(stream, fieldnames=fields)
                writer.writeheader()
                writer.writerow(dict(common, record_type='search_complete'))
                for h in hits:
                    writer.writerow(dict(common, record_type='match', motif=h.motif,
                                         matched_sequence=h.matched_sequence, start=h.start,
                                         end=h.end, role=h.role, max_mismatch=h.max_mismatch))
            importer = ResultImporter(directory)
            try:
                importer.motif_details(Barcode('barcode', 'barcode01', [read]))
                self.assertEqual(read.tracks['motifs'].status, A.AVAILABLE)
                actual = summarize_tracks(read)
                expected = native.repeat_summary((1, 24), hits)
                self.assertEqual(Counter(actual['base_counts']), Counter(expected['base_counts']))
                for key in ('match_counts', 'tvr_motifs', 'start', 'end', 'composition_policy'):
                    self.assertEqual(actual[key], expected[key])
            finally:
                importer.close()
