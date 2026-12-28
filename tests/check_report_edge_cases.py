"""Edge cases for report source indexing, sequence lookup and failed exports."""
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import zipfile

ROOT = Path(__file__).resolve().parents[1]
from telotale.storage.saved_sources import source_folders, referenced_details
from telotale.reports.reads.density import saved_read_sequence
from telotale.storage.html_stream import TrackSpool


class ReportEdgeCases(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.nanotel = self.root/'results/nanotel'
        self.nanotel.mkdir(parents=True)

    def manifest(self, value, text=None):
        path = self.nanotel/'report_sources.json'
        path.write_text(json.dumps(value) if text is None else text, encoding='utf-8')
        return path

    def workbook_fixture(self, summary=False):
        from tests.check_report_locations import ReportLocationChecks
        case = ReportLocationChecks()
        case.setUp()
        self.addCleanup(case.doCleanups)
        case.sources(summary=summary)
        return case

    def test_long_excel_text_is_lossless_in_full_and_summary_without_changing_sources(self):
        from openpyxl import load_workbook
        from telotale.reports.exports.dashboard_workbook import write_dashboard_workbook
        for summary in (False, True):
            with self.subTest(summary=summary):
                case = self.workbook_fixture(summary)
                destination = case.results/'report.xlsx'
                write_dashboard_workbook(case.imported(), destination, case.results)
                with destination.open('rb') as stream:
                    baseline = load_workbook(stream, read_only=True, data_only=False)
                    original_summary = list(baseline['Barcode summary'].values)
                    original_reads = list(baseline['barcode01'].values)
                    baseline.close()
                text = '=FORMULA() '+('CCCTAA, "variant" \n'*2200)+'END'
                case.rows[0][0] = text
                case.sources(summary=summary)
                before = {path: path.read_bytes() for path in case.nanotel.glob('*.csv')}
                write_dashboard_workbook(case.imported(), destination, case.results)
                book = load_workbook(destination, read_only=True, data_only=False)
                try:
                    self.assertEqual(list(book['Barcode summary'].values), original_summary)
                    actual_reads = [list(row) for row in book['barcode01'].values]
                    actual_reads[1][1] = original_reads[1][1]
                    self.assertEqual([tuple(row) for row in actual_reads], original_reads)
                    parts = list(book['Long text'].values)[1:]
                    self.assertEqual(''.join(part[6] for part in parts), text)
                    self.assertEqual([part[4] for part in parts], list(range(1, len(parts)+1)))
                    self.assertTrue(all(part[5] == len(parts) for part in parts))
                    self.assertTrue(all(part[:4] == ('barcode01', 2, 2, 'Read ID') for part in parts))
                    self.assertIn("'Long text'!G2:", book['barcode01']['B2'].value)
                    self.assertEqual(book['barcode01']['B2'].data_type, 's')
                    self.assertEqual(book['Long text']['G2'].data_type, 's')
                    self.assertTrue(all(len(part[6].encode('utf-16-le')) <= 65534 for part in parts))
                    self.assertTrue(all(part[6].count('\n') <= 253 for part in parts))
                    self.assertIn('Long text', dict(book['Definitions'].values))
                finally:
                    book.close()
                self.assertEqual({path: path.read_bytes() for path in before}, before)
                self.assertTrue((case.results/'barcode_summary.pdf').is_file())
                self.assertFalse(destination.with_suffix('.tmp.xlsx').exists())

    def test_long_values_in_multiple_barcodes_keep_distinct_cell_references(self):
        from openpyxl import load_workbook
        from telotale.reports.exports.dashboard_workbook import write_dashboard_workbook
        case = self.workbook_fixture()
        expected = ['first '+('A'*35000), 'second '+('T'*50000)]
        for row, text in zip(case.rows, expected):
            row[0] = text
        case.sources()
        for source in list(case.nanotel.glob('*.csv')):
            (source.parent/source.name.replace('barcode01', 'barcode02')).write_bytes(source.read_bytes())
        destination = case.results/'report.xlsx'
        write_dashboard_workbook(case.imported(), destination, case.results)
        book = load_workbook(destination, read_only=True)
        try:
            grouped = {}
            for sheet, row, column, field, part, total, text in list(book['Long text'].values)[1:]:
                grouped.setdefault((sheet, row, column), []).append(text)
            self.assertEqual(set(grouped), {(barcode, row, 2) for barcode in ('barcode01', 'barcode02') for row in (2, 3)})
            for barcode in ('barcode01', 'barcode02'):
                for row, text in enumerate(expected, 2):
                    self.assertEqual(''.join(grouped[barcode, row, 2]), text)
                    self.assertIn('Full text:', book[barcode].cell(row, 2).value)
        finally:
            book.close()

    def test_reports_only_rebuild_completes_with_long_text_and_preserves_sources(self):
        from openpyxl import load_workbook
        from telotale.reports.publication import rebuild_reports
        from telotale.storage.discovery import source_files
        case = self.workbook_fixture()
        case.rows[0][0] = 'read-one '+('A'*40000)
        case.sources()
        before = {path.name: path.read_bytes() for path in case.nanotel.glob('*.csv')}
        dashboard = rebuild_reports(case.run)
        self.assertTrue(dashboard.is_file())
        self.assertTrue((case.results/'barcode_summary.pdf').is_file())
        book = load_workbook(case.results/'nanotel_results.xlsx', read_only=True)
        try:
            self.assertEqual(''.join(row[6] for row in list(book['Long text'].values)[1:]), case.rows[0][0])
        finally:
            book.close()
        for name, contents in before.items():
            self.assertEqual(next(source_files(case.nanotel, name)).read_bytes(), contents)

    def test_excel_text_limit_boundary_and_supplementary_characters(self):
        from openpyxl import load_workbook
        from telotale.reports.exports.dashboard_workbook import write_dashboard_workbook
        for text, split in (('A'*32767, False), ('A'*32768, True), ('\U0001f9ec'*20000, True)):
            with self.subTest(length=len(text), split=split):
                case = self.workbook_fixture()
                case.rows[0][0] = text
                case.sources()
                destination = case.results/'report.xlsx'
                write_dashboard_workbook(case.imported(), destination, case.results)
                book = load_workbook(destination, read_only=True)
                try:
                    self.assertEqual('Long text' in book.sheetnames, split)
                    actual = ''.join(row[6] for row in list(book['Long text'].values)[1:]) if split else book['barcode01']['B2'].value
                    self.assertEqual(actual, text)
                finally:
                    book.close()

    def test_cancelled_long_text_export_preserves_existing_workbook_and_cleans_scratch(self):
        from telotale.infrastructure.system.cancellation import WorkflowCancelled
        from telotale.reports.exports.dashboard_workbook import write_dashboard_workbook
        case = self.workbook_fixture()
        case.rows[0][0] = 'A'*70000
        case.sources()
        run = case.imported()
        destination = case.results/'report.xlsx'
        destination.write_bytes(b'previous workbook')
        def check():
            import inspect
            if any(frame.function == 'preserve_long_text' for frame in inspect.stack()):
                raise WorkflowCancelled()
        with self.assertRaises(WorkflowCancelled):
            write_dashboard_workbook(run, destination, case.results, check_cancelled=check)
        self.assertEqual(destination.read_bytes(), b'previous workbook')
        self.assertFalse(destination.with_suffix('.tmp.xlsx').exists())
        self.assertFalse(list(case.run.rglob('worksheet-*.xml')))

    def test_compact_tracks_round_trip_without_changing_any_read_values(self):
        import copy
        from telotale.storage.html_stream import compact_track_payload, expand_track_payload
        samples = [[n, n+1, .5] for n in range(500)]
        groups = [dict(label='CCCTAA (canonical)', searched_motif='CCCTAA', role='canonical',
                       color='#7438dc', positions=[[n, n+6] for n in range(500)])]
        data = dict(sequence='CCCTAA'*1000, density={'exact': samples, 'mismatch': copy.deepcopy(samples)},
                    motifs=groups, motifs_by_method={'exact': groups, 'tvr_inclusive': copy.deepcopy(groups)},
                    intervals={'exact': [0, 6000]}, alignments=[{'reference': 'chr1', 'mapq': 60}])
        original = copy.deepcopy(data)
        packed = compact_track_payload(data)
        self.assertEqual(data, original)
        self.assertEqual(expand_track_payload(json.loads(json.dumps(packed))), original)
        self.assertLess(len(json.dumps(packed)), len(json.dumps(original)))
        self.assertEqual(compact_track_payload({'sequence': 'ACGT'}), {'sequence': 'ACGT'})
        for value in (-1, 999, True):
            malformed = dict(packed, motifs={'$track_array': value})
            with self.assertRaises(ValueError):
                expand_track_payload(malformed)
        for version in (999, True):
            with self.assertRaises(ValueError):
                expand_track_payload(dict(packed, _track_payload_version=version))
        typed = dict(data, density={'integer': [[0,1,1]]*500, 'float': [[0,1,1.0]]*500,
                                   'boolean': [[0,1,True]]*500})
        decoded = expand_track_payload(json.loads(json.dumps(compact_track_payload(typed))))
        self.assertEqual(json.dumps(decoded), json.dumps(typed))

    def test_full_retains_every_read_summary_has_only_filtered_browser_and_export_cells(self):
        import re
        from tests.check_detail_import import read_record
        from telotale.storage.models import Barcode, Fact, Availability as A
        from telotale.reports.reads.browser import reads_section, read_populations
        reads = [read_record(1), read_record(2)]
        barcode = Barcode('barcode', 'barcode01', reads)
        barcode.metrics['filtered_length_records'] = Fact(A.AVAILABLE, [
            dict(read_id=reads[0].id, original_id=reads[0].original_id, length_bp=600)])
        rows, excluded = read_populations(barcode)
        def payload(text, name):
            return json.loads(re.search(r'class="'+name+r'">(.*?)</script>', text).group(1))
        with patch('telotale.reports.reads.browser.read_track_data',
                   side_effect=lambda read, folder: {'sequence': read.original_id}) as tracks:
            full = reads_section(barcode, show_completeness=False)
        self.assertEqual([call.args[0].id for call in tracks.call_args_list], ['1', '2'])
        self.assertEqual([r['id'] for r in payload(full, 'read-data')+payload(full, 'read-details')], ['1', '2'])
        with patch('telotale.reports.reads.browser.read_track_data', side_effect=AssertionError('No Summary tracks')), \
             patch('telotale.reports.reads.browser.saved_filter_reasons', side_effect=AssertionError('No unused annotations')):
            summary = reads_section(barcode, summary_only=True, show_completeness=False)
        self.assertEqual(payload(summary, 'read-details'), [])
        self.assertEqual([r['id'] for r in payload(summary, 'read-data')], ['1'])
        self.assertNotIn('id="read-tracks-', summary)
        export = payload(summary, 'read-export-data')
        restored = [dict(zip(export['columns'], row)) for row in export['rows']]
        self.assertEqual(restored, [{key: row.get(key) for key in export['columns']} for row in excluded])
        self.assertTrue({'sequence', 'motifs', 'source_note', 'mapping_assignments'}.isdisjoint(export['columns']))
        # HTML rendering must not remove or reorder the shared scientific model.
        self.assertEqual([r.id for r in barcode.reads], ['1', '2'])
        self.assertEqual(read_populations(barcode), (rows, excluded))

    def test_summary_rows_are_built_without_full_annotations_and_have_an_independent_cache(self):
        from tests.check_detail_import import read_record
        from telotale.storage.models import Barcode, Fact, Availability as A
        from telotale.reports.reads.browser import read_populations, SUMMARY_EXPORT_COLUMNS
        for summary_first in (False, True):
            barcode = Barcode('barcode', 'barcode01', [read_record(1), read_record(2)])
            from telotale.reports.barcode.repeats import COMPOSITION_POLICY
            for read in barcode.reads:
                read.calls['tvr_inclusive'] = {'interval': Fact(A.AVAILABLE, {'start': 0, 'end': 600})}
                read.tracks['motifs'] = Fact(A.AVAILABLE, {'methods': ['tvr_inclusive'], 'matches': [
                    {'method': 'tvr_inclusive', 'role': 'tvr', 'motif': 'CCCTAG',
                     'start': 100, 'end': 106, 'matched_sequence': 'CCCTAG', 'max_mismatch': 0}]})
                read.metrics['repeat_summary'] = Fact(A.AVAILABLE, {
                    'composition_policy': COMPOSITION_POLICY, 'tvr_motifs': {'CCCTAG': 1},
                    'base_counts': {'CCCTAA (canonical)': 594, 'CCCTAG': 6}})
                read.alignments = Fact(A.AVAILABLE, [{'chromosome': Fact(A.AVAILABLE, 'chr1'),
                                                     'arm': Fact(A.AVAILABLE, 'p')}])
            barcode.metrics['filtered_length_records'] = Fact(A.AVAILABLE, [
                dict(read_id='1', original_id=barcode.reads[0].original_id, length_bp=600)])
            modes = (True, False) if summary_first else (False, True)
            populations = {}
            for mode in modes:
                if mode:
                    with patch('telotale.reports.reads.browser.Counter', side_effect=AssertionError('Summary motif counts')):
                        populations[mode] = read_populations(barcode, summary_only=mode)
                else:
                    populations[mode] = read_populations(barcode)
            for full_rows, summary_rows in zip(populations[False], populations[True]):
                self.assertEqual([r['id'] for r in full_rows], [r['id'] for r in summary_rows])
                for full, summary in zip(full_rows, summary_rows):
                    self.assertEqual(summary, {key: full.get(key) for key in (*SUMMARY_EXPORT_COLUMNS, 'source_serial')})
                    self.assertTrue({'motifs', 'mapping_assignments', 'source_note', 'tvr_bp', 'tsq_bp'}.isdisjoint(summary))
            self.assertIs(read_populations(barcode), populations[False])
            self.assertIs(read_populations(barcode, summary_only=True), populations[True])

    def test_offline_javascript_decodes_tracks_lazily_and_preserves_workbook_cells(self):
        import subprocess
        from tests.check_methylation_viewer import find_node
        from telotale.storage.html_stream import compact_track_payload
        node = find_node()
        if not node:
            self.skipTest('Node.js is required for offline payload interaction checks')
        groups = [dict(label='CCCTAA', searched_motif='CCCTAA', role='canonical',
                       positions=[[n,n+6] for n in range(500)])]
        data = dict(sequence='CCCTAA'*1000, density={}, motifs=groups,
                    motifs_by_method={'tvr_inclusive': groups}, intervals={'exact': [0,6000]})
        assets = ROOT/'src/telotale/reports/assets'
        script = r"""
const fs=require('fs'),vm=require('vm'),assert=require('assert');
const input=JSON.parse(fs.readFileSync(0,'utf8'));
global.window=global;const nodes={one:{textContent:JSON.stringify(input.packed)},two:{textContent:JSON.stringify(input.packed)}};
global.document={getElementById:id=>nodes[id.replace('read-tracks-','')]};
vm.runInThisContext(input.density);
assert.deepStrictEqual(window.reportExpandTrackPayload(input.packed),input.data);
assert.deepStrictEqual(window.reportExpandTrackPayload(input.data),input.data);
let parses=0;const parse=JSON.parse;JSON.parse=text=>{parses++;return parse(text);};
window.reportReadTracks({id:'one'});window.reportReadTracks({id:'one'});assert.strictEqual(parses,1);
window.reportReadTracks({id:'two'});window.reportReadTracks({id:'one'});assert.strictEqual(parses,3);
assert.deepStrictEqual(window.reportReadTracks({track_data:input.packed}),input.data);
assert.throws(()=>window.reportExpandTrackPayload({...input.packed,motifs:{$track_array:-1}}));
JSON.parse=parse;
const missing={id:'absent'};assert.strictEqual(window.reportReadTracks(missing),null);assert.match(missing.track_error,/missing/);
assert.strictEqual(window.reportReadTracks(null),null);
nodes.broken={textContent:'{invalid'};const broken={id:'broken'};
assert.strictEqual(window.reportReadTracks(broken),null);assert.match(broken.track_error,/decoded/);
// Cache identity is the source node: consecutive documents may reuse read IDs.
nodes.one={textContent:JSON.stringify({...input.packed,sequence:'independent project'})};
assert.strictEqual(window.reportReadTracks({id:'one'}).sequence,'independent project');
const start=input.workbook.indexOf('    const readSheet='),end=input.workbook.indexOf('    // Function: sheets.',start);
const context={window:{reportShortFilterReason:v=>v},unavailable:'Unavailable',
 valid:v=>typeof v==='number'&&Number.isFinite(v)&&v>=0,scalar:v=>v??'Unavailable',
 rowsFor:p=>p.filtered,identity:p=>({id:'barcode01'})};
const sheet=vm.runInNewContext(input.workbook.slice(start,end)+';readSheet;',context);
const filtered=[{id:'p',header:'passed',label:'Read 1',length:1000,filtration_reason:'-'}];
const extra=[{id:'f',header:'failed',label:'Read 2',length:900,filtration_reason:'Too short',
 exact_length:100,mismatch_length:120,tvr_length:130,tsq_length:140,canonical_start:1,mismatch_start:1,
 exact_density:.9,mismatch_density:.95,tvr:5,canonical:90,tsq:2,tvr_patterns:['CCCTGA'],chromosomes:['chr1p']}];
const columns=Object.keys(extra[0]),compact={columns,rows:extra.map(r=>columns.map(k=>r[k]))};
const page=packed=>({dataset:{tvrEnabled:'true',tsqEnabled:'true',mismatchEnabled:'true'},filtered,
 querySelector:selector=>selector==='script.read-export-data'?(packed?{textContent:JSON.stringify(compact)}:null):
 {textContent:JSON.stringify(extra)}});
for(const before of [true,false])assert.strictEqual(JSON.stringify(sheet(page(false),before)),JSON.stringify(sheet(page(true),before)));
console.log('offline decoding, bounded cache and export cells match');
"""
        result = subprocess.run([node, '-e', script], input=json.dumps(dict(
            data=data, packed=compact_track_payload(data), density=(assets/'read_density.js').read_text(),
            workbook=(assets/'report_workbook.js').read_text())), text=True, capture_output=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_direct_legacy_fasta_is_in_source_index(self):
        folder = self.nanotel/'barcode01'
        folder.mkdir()
        (folder/'barcode01_read1.fasta').write_text('>read-1\nCCCTAA\n')
        self.assertEqual(source_folders(self.nanotel).get('barcode01'), folder)
        self.assertEqual(saved_read_sequence(folder, 1, 'read-1', 6), 'CCCTAA')

    def test_manifest_replacement_with_same_size_and_timestamp_is_fresh(self):
        a, b = self.root/'original_a', self.root/'original_b'
        a.mkdir(); b.mkdir()
        path = self.manifest({'barcode01': str(a)})
        stamp = path.stat()
        self.assertEqual(source_folders(self.nanotel)['barcode01'], a)
        self.manifest({'barcode01': str(b)})
        self.assertEqual(path.stat().st_size, stamp.st_size)
        os.utime(path, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))
        self.assertEqual(source_folders(self.nanotel)['barcode01'], b)

    def test_empty_local_reads_folder_does_not_hide_original_details(self):
        original = self.root/'original/barcode01'
        (original/'reads').mkdir(parents=True)
        (original/'reads/read1.fasta').write_text('>read-1\nCCCTAA\n')
        (self.nanotel/'barcode01/reads').mkdir(parents=True)
        self.manifest({'barcode01': str(original)})
        self.assertEqual(source_folders(self.nanotel)['barcode01'], original)

    def test_plot_only_local_folder_does_not_hide_refiltering_sources(self):
        original=self.root/'original/barcode01';original.mkdir(parents=True)
        local=self.nanotel/'barcode01/report_details';local.mkdir(parents=True)
        (local/'barcode01_telomere_histogram.plotly.json').write_text('{}')
        self.manifest({'barcode01':str(original)})
        self.assertEqual(source_folders(self.nanotel)['barcode01'],original)

    def test_conflicting_local_barcode_folders_are_rejected(self):
        for folder in (self.nanotel/'barcode01', self.nanotel.parent/'supporting_data/barcode01'):
            (folder/'reads').mkdir(parents=True)
            (folder/'reads/read1.fasta').write_text('>read-1\nCCCTAA\n')
        with self.assertRaisesRegex(ValueError, '[Dd]uplicate|[Cc]onflict|[Aa]mbiguous'):
            source_folders(self.nanotel)

    def test_moved_project_uses_local_details_over_stale_absolute_path(self):
        local = self.nanotel.parent/'supporting_data/barcode01'
        (local/'reads').mkdir(parents=True)
        (local/'reads/read1.fasta').write_text('>read-1\nCCCTAA\n')
        self.manifest({'barcode01': str(self.root/'no-longer-here/barcode01')})
        self.assertEqual(source_folders(self.nanotel)['barcode01'], local)

    def test_missing_original_details_fail_explicitly(self):
        missing = self.root/'missing/barcode01'
        self.manifest({'barcode01': str(missing)})
        with self.assertRaisesRegex(FileNotFoundError, 'unavailable'):
            list(referenced_details(self.nanotel))

    def test_summary_import_survives_missing_optional_original_details(self):
        from telotale.reports.interactive.importers import import_results
        reports=self.nanotel.parent/'reports';reports.mkdir()
        (reports/'post_analysis_config.json').write_text(json.dumps({'nanotel_analysis':{'summary_only':True,'max_mismatch':1}}))
        (self.nanotel/'barcode01_summary.csv').write_text(
            'sequence_ID,Serial,sequence_length,telo_density_mismatch,Telomere_start_mismatch,Telomere_length_mismatch\n'
            'read-1,1,5000,0.95,10,2000\n')
        self.manifest({'barcode01':str(self.root/'missing/barcode01')})
        run=import_results(self.nanotel.parent)
        self.assertEqual(len(run.barcodes),1)
        self.assertEqual(len(run.barcodes[0].reads),1)
        self.assertTrue(any('unavailable' in warning for warning in run.warnings))

    def test_duplicate_json_barcodes_are_rejected(self):
        text = '{"barcode01": "first", "barcode01": "second"}'
        self.manifest(None, text)
        with self.assertRaisesRegex(ValueError, '[Dd]uplicate'):
            source_folders(self.nanotel)

    def test_invalid_manifest_schema_has_clear_error(self):
        for value in ([], {'barcode01': None}, {'barcode01': ''}, {'barcode01': 5}):
            with self.subTest(value=value):
                self.manifest(value)
                with self.assertRaisesRegex(ValueError, '[Ss]ource|[Mm]anifest|[Rr]eference'):
                    source_folders(self.nanotel)

    def test_archived_bom_manifest_is_read_without_extraction(self):
        archive = self.nanotel.parent/'supporting_data/source_data.zip'
        archive.parent.mkdir()
        original = self.root/'original/barcode01'
        original.mkdir(parents=True)
        with zipfile.ZipFile(archive, 'w') as book:
            book.writestr('nanotel/report_sources.json', '\ufeff'+json.dumps({'barcode01':str(original)}))
        self.assertEqual(source_folders(self.nanotel)['barcode01'], original)
        self.assertFalse((self.nanotel/'report_sources.json').exists())

    def test_relative_manifest_path_is_relative_to_manifest_not_cwd(self):
        original = self.nanotel.parent/'external/barcode01'
        original.mkdir(parents=True)
        self.manifest({'barcode01': '../external/barcode01'})
        self.assertEqual(source_folders(self.nanotel)['barcode01'], original.resolve())

    def test_bad_fasta_and_invalid_identifiers_remain_unavailable(self):
        folder = self.root/'barcode01'
        folder.mkdir()
        fasta = folder/'read1.fasta'
        for text in ('>\nCCCTAA\n', '>other\nCCCTAA\n', '>read-1\nCCCTA\n', '>read-1\nCCCTAA\n>other\nA\n'):
            with self.subTest(text=text):
                fasta.write_text(text)
                self.assertIsNone(saved_read_sequence(folder, 1, 'read-1', 6))
        fasta.write_text('>read-1\nCCCTAA\n')
        for serial in (float('inf'), float('nan'), 1.5, True, -1, 0):
            with self.subTest(serial=serial):
                self.assertIsNone(saved_read_sequence(folder, serial, 'read-1', 6))
        for header in ('', ' ', None):
            with self.subTest(header=header):
                self.assertIsNone(saved_read_sequence(folder, 1, header, 6))

    def test_corrupt_gzip_can_fall_back_to_valid_plain_fasta(self):
        folder=self.root/'barcode01';folder.mkdir()
        # Valid gzip header followed by invalid deflate data raises zlib.error.
        (folder/'read1.fasta.gz').write_bytes(b'\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\xff\x07garbage')
        (folder/'read1.fasta').write_text('>read-1\nCCCTAA\n')
        self.assertEqual(saved_read_sequence(folder, 1, 'read-1', 6), 'CCCTAA')

    def test_unreadable_fasta_stat_remains_unavailable(self):
        with patch.object(Path,'is_file',side_effect=PermissionError('file inaccessible')):
            self.assertIsNone(saved_read_sequence(self.root,1,'read-1',6))

    def test_spool_invalid_markers_preserve_previous_report(self):
        destination=self.root/'report.html';destination.write_text('previous')
        for invalid in ('<!--nanotel-track:3-->', '<!--nanotel-track:0--><!--nanotel-track:0-->', 'no marker'):
            with self.subTest(invalid=invalid):
                with TrackSpool(directory=self.root) as spool:
                    spool.add('read-1', {'sequence':'CCCTAA'})
                    with self.assertRaises(ValueError):
                        spool.publish(destination,invalid)
                self.assertEqual(destination.read_text(),'previous')
                self.assertFalse(list(self.root.glob('report.html.*.tmp')))

    def test_spool_rename_failure_preserves_old_report_and_cleans_temp(self):
        destination=self.root/'report.html';destination.write_text('previous')
        with TrackSpool(directory=self.root) as spool:
            marker=spool.add('read-1', {'sequence':'CCCTAA'})
            with patch('telotale.storage.html_stream.os.replace',side_effect=PermissionError('file open in another program')):
                with self.assertRaises(PermissionError):
                    spool.publish(destination,marker)
        self.assertEqual(destination.read_text(),'previous')
        self.assertFalse(list(self.root.glob('report.html.*.tmp')))

    def test_empty_project_cannot_replace_existing_report_with_empty_dashboard(self):
        from types import SimpleNamespace
        from telotale.reports.publication import rebuild_reports
        destination=self.nanotel/'previous.html';destination.write_text('previous complete report')
        with patch('telotale.reports.publication.import_results',return_value=SimpleNamespace(barcodes=[])), \
             patch('telotale.reports.exports.barcode_summary_pdf.validate_pdf_dependencies'):
            with self.assertRaisesRegex(FileNotFoundError,'No saved NanoTel barcode'):
                rebuild_reports(self.root)
        self.assertEqual(destination.read_text(),'previous complete report')

    def test_worksheet_start_failure_does_not_leak_xml_or_mask_error(self):
        from openpyxl import Workbook
        from telotale.reports.exports.workbook_io import configure_sheet_scratch, close_streaming_workbook
        book=Workbook(write_only=True);sheet=book.create_sheet('Reads')
        with patch('openpyxl.worksheet._writer.WorksheetWriter',side_effect=OSError(28,'No space left on device')):
            configure_sheet_scratch(sheet,self.root)
            with self.assertRaisesRegex(OSError,'No space'):
                sheet.append(['value'])
        close_streaming_workbook(book)
        self.assertFalse(list(self.root.glob('worksheet-*.xml')))

    def test_worksheet_header_write_failure_closes_generator_and_cleans_xml(self):
        from openpyxl import Workbook
        from telotale.reports.exports.workbook_io import configure_sheet_scratch, close_streaming_workbook
        book=Workbook(write_only=True);sheet=book.create_sheet('Reads')
        configure_sheet_scratch(sheet,self.root)
        with patch('openpyxl.worksheet._writer.WorksheetWriter.write_top',side_effect=OSError(28,'No space left on device')):
            with self.assertRaisesRegex(OSError,'No space'):
                sheet.append(['value'])
        close_streaming_workbook(book)
        self.assertFalse(list(self.root.glob('worksheet-*.xml')))

    def test_same_input_cannot_be_assigned_to_two_barcodes(self):
        from telotale.storage.inputs import input_files
        real=self.root/'real';real.mkdir()
        (real/'reads.fastq').write_text('@r\nCCCTAA\n+\nIIIIII\n')
        inputs=self.root/'input';inputs.mkdir()
        try:
            (inputs/'barcode01').symlink_to(real,target_is_directory=True)
            (inputs/'barcode02').symlink_to(real,target_is_directory=True)
        except OSError as error:
            self.skipTest(f'Symlink creation unavailable: {error}')
        with self.assertRaisesRegex(ValueError,'barcode01.*barcode02|barcode02.*barcode01'):
            list(input_files(inputs,('*.fastq',)))

    def test_unreadable_gui_input_is_reported_as_validation_error(self):
        from telotale.application.validation import validate_input_directories
        folder=self.root/'input';folder.mkdir()
        with patch('telotale.storage.inputs.input_files',side_effect=PermissionError('Cannot read folder')):
            errors=validate_input_directories(None,str(folder),None)
        self.assertEqual(len(errors),1)
        self.assertIn('Cannot read',errors[0])


if __name__=='__main__':
    unittest.main(verbosity=2)
