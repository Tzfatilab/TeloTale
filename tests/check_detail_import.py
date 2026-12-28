"""Report detail import retains native values, identities and row provenance."""
import csv
import gzip
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
from telotale.reports.interactive.importers import ResultImporter, import_results, _valid_motif_sequence, _valid_short_motif
from telotale.reports.interactive.identities import ReadIndex
from telotale.reports.interactive.coordinates import interval_endpoints
from telotale.storage.models import Availability as A, Barcode, Fact, Read, unavailable
from telotale.storage.track_store import StoredFact


def read_record(serial=1, identifier=None, length=12000):
    return Read(str(serial), identifier or f'read-{serial} full header', 'barcode',
                {'read_length': Fact(A.AVAILABLE, length), 'read_number': Fact(A.AVAILABLE, serial)},
                {'exact': {}, 'mismatch': {}}, unavailable('not supplied'),
                unavailable('not supplied'), {}, [])


def write_batch(root, count=3, hits=2):
    """Small native compact export; aliases expand to separate saved methods."""
    folder = Path(root) / 'barcode01' / 'report_details'
    folder.mkdir(parents=True, exist_ok=True)
    with gzip.open(folder / 'barcode01_reads_index.csv.gz', 'wt', newline='', encoding='utf-8') as stream:
        writer = csv.writer(stream)
        writer.writerow(['schema_version', 'read_key', 'read_id'])
        for serial in range(1, count + 1):
            writer.writerow([2, serial, f'read-{serial} full header'])
    path = folder / 'barcode01_reads_motifs.csv.gz'
    with gzip.open(path, 'wt', newline='', encoding='utf-8') as stream:
        writer = csv.writer(stream)
        writer.writerow(['read_id', 'method', 'record_type', 'convention', 'space', 'motif',
                         'matched_sequence', 'start', 'end', 'role', 'max_mismatch', 'schema_version'])
        for serial in range(1, count + 1):
            common = [serial, 'exact|mismatch', 'search_complete', 'one_based_inclusive', 'nanotel_analyzed_read']
            writer.writerow(common + ['', '', '', '', '', '', 2])
            for position in range(hits):
                writer.writerow([serial, 'exact|mismatch', 'match', 'one_based_inclusive',
                                 'nanotel_analyzed_read', 'CCCTAA', 'CCCTAA', 6 * position + 1,
                                 6 * position + 6, 'canonical', 0, 2])
    return path


class DetailImportChecks(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.messages = []
        self.importer = ResultImporter(self.root, progress=self.messages.append)
        self.addCleanup(self.importer.close)

    def test_csv_values_and_evidence_match_dictreader_with_blanks_quotes_and_short_rows(self):
        text = '\ufeffmotif,matched_sequence,role,method,note\r\nCCCTAA,CCCTAA,canonical,exact,"a,b"\r\n\r\nCCCTAA,CCCTAA,canonical,exact,"two\nlines"\r\nCCCTAA\r\n'
        path = self.root / 'native.csv'
        path.write_bytes(text.encode('utf-8'))
        expected = list(csv.DictReader(io.StringIO(text.lstrip('\ufeff'), newline='')))
        for stream in (False, True):
            _, rows, _ = self.importer.csv_table(path, stream=stream)
            rows = list(rows)
            self.assertEqual([row for row, _ in rows], expected)
            self.assertEqual([ev.row for _, ev in rows], [2, 3, 4])
            self.assertTrue(all(ev.fields == [] for _, ev in rows))
        self.assertIn('3 records (complete)', self.messages[-1])

    def test_pool_shares_repeated_strings_without_losing_unique_or_long_values(self):
        path = self.root / 'motifs.csv'
        values = [f'ACGT{number}' for number in range(4200)] + ['A' * 200, 'CCCTAA', 'CCCTAA']
        with path.open('w', newline='') as stream:
            writer = csv.writer(stream)
            writer.writerow(['motif', 'role'])
            writer.writerows((value, 'canonical') for value in values)
        _, rows, _ = self.importer.csv_table(path, stream=True)
        rows = list(rows)
        self.assertEqual([row['motif'] for row, _ in rows], values)
        self.assertIs(rows[0][0]['role'], rows[-1][0]['role'])
        repeated = self.root / 'repeated.csv'
        repeated.write_text('motif\nCCCTAA\nCCCTAA\n')
        rows = list(self.importer.csv_table(repeated, stream=True)[1])
        self.assertIs(rows[0][0]['motif'], rows[1][0]['motif'])

    def test_archived_gzip_detail_rows_keep_values_and_provenance(self):
        import zipfile
        from telotale.storage.saved_sources import ArchivedDetail
        path = write_batch(self.root, count=1, hits=1)
        archive = path.parent.parent / 'report_details.zip'
        with zipfile.ZipFile(archive, 'w') as book:
            book.write(path, path.name)
        native = list(self.importer.csv_table(path, stream=True)[1])
        saved = list(self.importer.csv_table(ArchivedDetail(archive, path.name), stream=True)[1])
        self.assertEqual([row for row, _ in native], [row for row, _ in saved])
        self.assertEqual([ev.row for _, ev in native], [ev.row for _, ev in saved])
        self.assertNotEqual(native[0][1].source_id, saved[0][1].source_id)
        source = self.importer.sources[saved[0][1].source_id]
        self.assertIn('!/', source.path)

    def test_legacy_per_read_export_keeps_serial_and_matches(self):
        folder = self.root / 'barcode01/report_details'
        folder.mkdir(parents=True)
        path = folder / 'read1_motifs.csv'
        path.write_text('read_id,method,record_type,convention,space,motif,matched_sequence,start,end,role,max_mismatch\n'
                        'read-1 full header,exact,search_complete,one_based_inclusive,nanotel_analyzed_read,,,,,,\n'
                        'read-1 full header,exact,match,one_based_inclusive,nanotel_analyzed_read,CCCTAA,CCCTAA,1,6,canonical,0\n')
        barcode = Barcode('barcode', 'barcode01', [read_record()])
        self.importer.motif_details(barcode)
        fact = barcode.reads[0].tracks['motifs']
        self.assertEqual(fact.status, A.AVAILABLE)
        self.assertEqual(fact.value['methods'], ['exact'])
        self.assertEqual(fact.value['matches'][0]['end'], 6)
        self.assertEqual([ev.row for ev in fact.evidence], [2, 3])

    def test_invalid_csv_columns_still_raise(self):
        for text in ('a,a\n1,2\n', '', 'a\n1,2\n'):
            with self.subTest(text=text):
                path = self.root / 'invalid.csv'
                path.write_text(text)
                with self.assertRaises(ValueError):
                    _, rows, _ = self.importer.csv_table(path, stream=True)
                    list(rows)

    def test_compact_aliases_keep_all_hits_and_native_row_references(self):
        write_batch(self.root)
        barcode = Barcode('barcode', 'barcode01', [read_record(i) for i in range(1, 4)])
        self.importer.motif_details(barcode)
        self.assertEqual(barcode.warnings, [])
        for offset, read in enumerate(barcode.reads):
            fact = read.tracks['motifs']
            self.assertEqual(fact.status, A.AVAILABLE)
            self.assertEqual(fact.value['methods'], ['exact', 'mismatch'])
            self.assertEqual(len(fact.value['matches']), 4)
            self.assertEqual([hit['method'] for hit in fact.value['matches']], ['exact', 'mismatch'] * 2)
            self.assertEqual([hit['start'] for hit in fact.value['matches']], [0, 0, 6, 6])
            self.assertEqual([ev.row for ev in fact.evidence], [2 + offset * 3] * 2 + [3 + offset * 3] * 2 + [4 + offset * 3] * 2)
        first = barcode.reads[0].tracks['motifs'].value['matches'][0]
        last = barcode.reads[-1].tracks['motifs'].value['matches'][-1]
        self.assertIs(first['motif'], last['motif'])

    def test_duplicate_completion_and_invalid_sequences_still_invalidate_tracks(self):
        for mutation in ('duplicate', 'bad_sequence', 'out_of_bounds'):
            with self.subTest(mutation=mutation):
                path = write_batch(self.root, count=1, hits=1)
                with gzip.open(path, 'rt') as stream:
                    lines = stream.readlines()
                if mutation == 'duplicate':
                    lines.append(lines[1])
                elif mutation == 'bad_sequence':
                    lines[-1] = lines[-1].replace('CCCTAA', 'CCCTXA')
                else:
                    lines[-1] = lines[-1].replace(',1,6,', ',1,999999,')
                with gzip.open(path, 'wt') as stream:
                    stream.writelines(lines)
                importer = ResultImporter(self.root)
                try:
                    barcode = Barcode('barcode', 'barcode01', [read_record()])
                    importer.motif_details(barcode)
                    self.assertEqual(barcode.reads[0].tracks['motifs'].status, A.INVALID)
                finally:
                    importer.close()

    def test_unique_join_matches_existing_resolution_for_reordered_and_ambiguous_reads(self):
        reads = [read_record(1, 'same full'), read_record(2, 'same full'), read_record(3, 'other full')]
        index = ReadIndex(reads)
        for identifier, serial in [('same full', None), ('same', '1'), ('same', '1'), ('other', '3'),
                                   ('same full', '2'), ('missing', 1), ('same', 'bad'), ('same', '2')]:
            expected = index.find(identifier, serial)
            self.assertIs(index.find_unique(identifier, serial), expected[0] if len(expected) == 1 else None)

    def test_validation_cache_still_rejects_bad_motifs_and_is_bounded(self):
        _valid_short_motif.cache_clear()
        for value in ('CCCTAA', 'ACGTWSMKRYBDHVN', 'ccctaa', '', 'CCCTAX', 'CCCTAA\n'):
            import re
            self.assertEqual(_valid_motif_sequence(value), bool(re.fullmatch(r'[ACGTWSMKRYBDHVN]+', value)))
        for number in range(5000):
            _valid_motif_sequence(str(number))
        self.assertLessEqual(_valid_short_motif.cache_info().currsize, 4096)
        before = _valid_short_motif.cache_info()
        self.assertTrue(_valid_motif_sequence('A' * 10000))
        self.assertFalse(_valid_motif_sequence('A' * 10000 + 'X'))
        self.assertEqual(_valid_short_motif.cache_info(), before)

    def test_grouped_detail_rows_expand_to_the_existing_public_contract(self):
        path = write_batch(self.root, count=2, hits=3)
        headers, rows, source = self.importer.detail_table(path)
        expected = list(rows)
        grouped_headers, grouped, grouped_source = self.importer.detail_table(path, group_methods=True)
        actual = [(dict(row, method=method), ev) for row, ev in grouped for method in row['method']]
        self.assertEqual((grouped_headers, grouped_source), (headers, source))
        self.assertEqual(actual, expected)
        self.assertIsNot(actual[2][0], actual[3][0])

    def test_mixed_overlapping_and_reverse_orientation_motifs_keep_exact_order_and_bounds(self):
        path = write_batch(self.root, count=1, hits=0)
        methods = 'exact|mismatch|tvr_inclusive|tvr_only|tsq_inclusive'
        # Coordinates are on the already analyzed sequence. Import must not
        # reverse-complement TTAGGG or choose between overlapping observations.
        observations = [('CCCTAA', 'CCCTAA', 1, 6, 'canonical', '0'),
                        ('CCCTAA', 'CCCTAT', 4, 9, 'canonical', '1'),
                        ('TTAGGG', 'TTAGGG', 11995, 12000, 'tvr', '0'),
                        ('AACCGC', 'AACCGC', 4, 9, 'tvr', '0')]
        with gzip.open(path, 'rt', newline='') as stream:
            headers = next(csv.reader(stream))
        with gzip.open(path, 'wt', newline='') as stream:
            writer = csv.writer(stream)
            writer.writerow(headers)
            writer.writerow([1, methods, 'search_complete', 'one_based_inclusive', 'nanotel_analyzed_read',
                             '', '', '', '', '', '', 2])
            for motif, matched, start, end, role, allowance in observations:
                writer.writerow([1, methods, 'match', 'one_based_inclusive', 'nanotel_analyzed_read',
                                 motif, matched, start, end, role, allowance, 2])
        read = read_record()
        read.calls.update({method: {} for method in methods.split('|')})
        with patch('telotale.reports.interactive.importers.interval_endpoints', wraps=interval_endpoints) as convert:
            self.importer.motif_details(Barcode('barcode', 'barcode01', [read]))
        fact = read.tracks['motifs']
        self.assertEqual(fact.status, A.AVAILABLE)
        self.assertEqual(fact.value, {'methods': sorted(methods.split('|')), 'matches': [
            dict(method=method, motif=motif, matched_sequence=matched, role=role,
                 max_mismatch=int(allowance), start=start - 1, end=end)
            for motif, matched, start, end, role, allowance in observations for method in methods.split('|')]})
        self.assertEqual(convert.call_count, len(observations))
        self.assertEqual([ev.row for ev in fact.evidence], [n for n in range(2, 7) for _ in range(5)])
        self.assertTrue(all(hit['start'] >= 0 and hit['end'] <= 12000 for hit in fact.value['matches']))

    def test_partial_method_availability_and_invalid_rows_still_invalidate(self):
        for field, value in [('method', 'exact|tvr_only'), ('convention', 'zero_based_half_open'),
                             ('space', 'raw_read'), ('start', '0'), ('start', '1.5'),
                             ('end', 'inf'), ('matched_sequence', 'CCCTA'), ('role', 'unknown'),
                             ('max_mismatch', '2')]:
            with self.subTest(field=field, value=value):
                path = write_batch(self.root, count=1, hits=1)
                with gzip.open(path, 'rt', newline='') as stream:
                    reader = csv.DictReader(stream)
                    headers, rows = reader.fieldnames, list(reader)
                rows[-1][field] = value
                with gzip.open(path, 'wt', newline='') as stream:
                    writer = csv.DictWriter(stream, headers)
                    writer.writeheader()
                    writer.writerows(rows)
                read = read_record()
                self.importer.motif_details(Barcode('barcode', 'barcode01', [read]))
                self.assertEqual(read.tracks['motifs'].status, A.INVALID)

    def test_multiple_barcodes_and_consecutive_projects_do_not_share_motif_state(self):
        for project, motif in [('first', 'CCCTAA'), ('second', 'TTAGGG')]:
            root = self.root / project
            first = write_batch(root, count=1, hits=1)
            with gzip.open(first, 'rt') as stream:
                text = stream.read().replace('CCCTAA', motif)
            with gzip.open(first, 'wt') as stream:
                stream.write(text)
            second = root / 'barcode02/report_details'
            second.mkdir(parents=True)
            for path in first.parent.iterdir():
                (second / path.name.replace('barcode01', 'barcode02')).write_bytes(path.read_bytes())
            importer = ResultImporter(root)
            try:
                for label in ('barcode01', 'barcode02'):
                    read = read_record()
                    barcode = Barcode('barcode', label, [read])
                    importer.motif_details(barcode)
                    self.assertEqual(barcode.warnings, [])
                    self.assertEqual([h['motif'] for h in read.tracks['motifs'].value['matches']], [motif, motif])
            finally:
                importer.close()

    def test_summary_uses_saved_summaries_and_only_imports_missing_read_tracks(self):
        write_batch(self.root, count=2, hits=1)
        self.importer.metadata['stages'] = {'summary_only': True}
        reads = [read_record(1), read_record(2)]
        marker = Fact(A.AVAILABLE, 'preserved summary')
        reads[0].metrics['_repeat_summary_export'] = marker
        reads[0].tracks['motifs'] = marker
        self.importer.motif_details(Barcode('barcode', 'barcode01', reads))
        self.assertIs(reads[0].tracks['motifs'], marker)
        self.assertEqual(len(reads[1].tracks['motifs'].value['matches']), 2)
        reads[1].metrics['_repeat_summary_export'] = marker
        with patch.object(self.importer, 'files', side_effect=AssertionError('Summary should not open details')):
            self.importer.motif_details(Barcode('barcode', 'barcode01', reads))

    def test_grouped_hits_keep_ambiguous_join_warnings_and_recovery_evidence(self):
        path = write_batch(self.root, count=1, hits=1)
        barcode = Barcode('barcode', 'barcode01', [read_record(1), read_record(1)])
        self.importer.motif_details(barcode)
        self.assertEqual(barcode.warnings, [f'{path.name}: unmatched or ambiguous motif read ID'] * 4)
        (path.parent/'motif_recovery.json').write_text('{}')
        read = read_record()
        self.importer.motif_details(Barcode('barcode', 'barcode01', [read]))
        self.assertEqual([ev.row for ev in read.tracks['motifs'].evidence], [2, None, 2, 3, 3])

    def test_grouped_compact_schema_and_alias_validation_still_raise(self):
        for old, new in [(',exact|mismatch,', ',exact|exact,'),
                         (',exact|mismatch,', ',exact|unknown,'), (',2\n', ',3\n')]:
            with self.subTest(replacement=new):
                path = write_batch(self.root, count=1, hits=1)
                with gzip.open(path, 'rt') as stream:
                    text = stream.read()
                with gzip.open(path, 'wt') as stream:
                    stream.write(text.replace(old, new))
                with self.assertRaises(ValueError):
                    self.importer.motif_details(Barcode('barcode', 'barcode01', [read_record()]))

    def test_grouped_import_checks_cancellation_during_large_hit_stream(self):
        from telotale.infrastructure.system.cancellation import WorkflowCancelled
        write_batch(self.root, count=1, hits=3000)
        converted = 0
        def convert(*args, **kwargs):
            nonlocal converted
            converted += 1
            return interval_endpoints(*args, **kwargs)
        def check():
            if converted >= 256:
                raise WorkflowCancelled()
        self.importer.check_cancelled = check
        with patch('telotale.reports.interactive.importers.interval_endpoints', side_effect=convert):
            with self.assertRaises(WorkflowCancelled):
                self.importer.motif_details(Barcode('barcode', 'barcode01', [read_record(length=30000)]))
        self.assertLessEqual(converted, 512)

    def test_full_import_spills_density_before_motifs_and_keeps_failed_reads(self):
        results = self.root / 'results'
        nanotel = results / 'nanotel'
        nanotel.mkdir(parents=True)
        (results / 'reports').mkdir()
        (results / 'reports/post_analysis_config.json').write_text(json.dumps({
            'nanotel_analysis': {'summary_only': False, 'max_mismatch': 1, 'include_km': False, 'tvr_patterns': []}}))
        (nanotel / 'barcode01_summary.csv').write_text(
            'sequence_ID,Serial,sequence_length,telo_density_mismatch,Telomere_start_mismatch,Telomere_length_mismatch\n'
            'read-1 full header,1,12000,0.95,1,600\n'
            'read-2 full header,2,12000,0.95,1,600\n')
        (nanotel / 'filtered_summaryBARCODE01.csv').write_text(
            'sequence_ID,Serial,sequence_length,telo_density_mismatch,Telomere_start_mismatch,Telomere_length_mismatch\n'
            'read-1 full header,1,12000,0.95,1,600\n')
        path = write_batch(nanotel, count=2)
        density = path.parent / 'barcode01_reads_density.csv'
        density.write_text('read_id,Serial,method,convention,space,start,end,density\n'
                           'read-1 full header,1,mismatch,one_based_inclusive,nanotel_analyzed_read,1,100,0.95\n'
                           'read-2 full header,2,mismatch,one_based_inclusive,nanotel_analyzed_read,1,100,0.9\n')
        original = ResultImporter.motif_details
        observed = []
        def observe(importer, barcode):
            observed.extend(isinstance(read.tracks['density'], StoredFact) for read in barcode.reads)
            return original(importer, barcode)
        with patch.object(ResultImporter, 'motif_details', observe):
            run = import_results(results)
        try:
            self.assertEqual(observed, [True, True])
            self.assertEqual(len(run.barcodes[0].reads), 2)
            self.assertEqual([r.tracks['density'].value[0]['density'] for r in run.barcodes[0].reads], [0.95, 0.9])
            self.assertTrue(all(len(r.tracks['motifs'].value['matches']) == 4 for r in run.barcodes[0].reads))
        finally:
            run._track_store.close()


if __name__ == '__main__':
    unittest.main()
