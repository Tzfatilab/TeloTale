"""Report detail import retains native values, identities and row provenance."""
import csv
import gzip
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / 'dorado_gui')]
from dorado_workflow.reports.interactive.importers import ResultImporter, import_results, _valid_motif_sequence, _valid_short_motif
from dorado_workflow.reports.interactive.identities import ReadIndex
from dorado_workflow.reports.interactive.models import Availability as A, Barcode, Fact, Read, unavailable
from dorado_workflow.reports.storage.track_store import StoredFact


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
        from dorado_workflow.reports.storage.saved_sources import ArchivedDetail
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
