"""Small correctness checks for the opt-in large synthetic stress harness.

These validate instrumentation/fixtures, not production-scale performance.
The actual A/B/C workloads are explicit commands in tests/README.md.
"""
import csv
import gzip
import os
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from telotale.analysis.nanotel.nanotel import Settings, analyze_read
from telotale.analysis.post_analysis import rtable
from tests.synthetic_report_data import generate_fixture, file_digest
from tests.stress_reports import payload_sizes, private_tmp, temporal_python_peak


class SyntheticStressChecks(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)

    def generate(self, name):
        target = self.root / name
        with patch('builtins.print'):
            generate_fixture(target, 'A', records=96, template_count=8)
        return target

    def test_motif_fingerprints_ignore_clone_roots_but_detect_values_and_provenance(self):
        from tests.incremental_reports import write_motif_fingerprints
        from telotale.storage.models import Evidence, Fact, Source, Availability as A
        read = SimpleNamespace(original_id='read one', warnings=[], tracks={'motifs': Fact(A.AVAILABLE,
            {'methods': ['exact'], 'matches': [dict(method='exact', motif='CCCTAA',
                matched_sequence='CCCTAA', role='canonical', max_mismatch=0, start=0, end=6)]},
            evidence=[Evidence('source', 2)])})
        barcode = SimpleNamespace(label='barcode01', reads=[read], warnings=[])
        outputs = []
        for name in ('before', 'after'):
            root = self.root/name
            source = Source('source', (root/'nanotel/report_details.zip').as_posix()+'!/motifs.csv.gz', 'digest', 'csv')
            run = SimpleNamespace(barcodes=[barcode], sources=[source])
            output = self.root/(name+'.csv')
            write_motif_fingerprints(run, root, output)
            outputs.append(output.read_bytes())
        self.assertEqual(*outputs)
        fact = read.tracks['motifs']
        for field, value in [('start', 1), ('method', 'mismatch'), ('matched_sequence', 'CCCTAT')]:
            original = fact.value['matches'][0][field]
            fact.value['matches'][0][field] = value
            write_motif_fingerprints(run, root, output)
            self.assertNotEqual(output.read_bytes(), outputs[0])
            fact.value['matches'][0][field] = original
        fact.evidence[0].row = 3
        write_motif_fingerprints(run, root, output)
        self.assertNotEqual(output.read_bytes(), outputs[0])
        fact.reason = 'Detailed tracks retained in native exports'
        with self.assertRaisesRegex(ValueError, 'before publication'):
            write_motif_fingerprints(run, root, output)

    def test_full_and_summary_keep_identical_scientific_aggregates(self):
        import json
        from telotale.reports.interactive.importers import import_results
        from telotale.reports.overview.comparisons import comparison_data
        from telotale.reports.shared.measurement_statistics import barcode_table_statistics, method_statistics
        fixture = self.root/'modes'
        with patch('builtins.print'):
            generate_fixture(fixture, 'A', records=24, template_count=8, barcode_count=2, full_tracks=True)
        results = fixture/'results'
        full = import_results(results)
        config = results/'reports/post_analysis_config.json'
        settings = json.loads(config.read_text())
        settings['nanotel_analysis']['summary_only'] = True
        config.write_text(json.dumps(settings))
        try:
            summary = import_results(results)
            for before, after in zip(full.barcodes, summary.barcodes):
                self.assertEqual([r.original_id for r in before.reads], [r.original_id for r in after.reads])
                self.assertEqual(before.metrics['filtered_length_records'].value, after.metrics['filtered_length_records'].value)
                self.assertEqual(barcode_table_statistics(before, full.settings), barcode_table_statistics(after, summary.settings))
                for population in ('before', 'after'):
                    for method in ('exact', 'mismatch', 'tvr_inclusive', 'tsq_inclusive'):
                        self.assertEqual(method_statistics(before, full.settings, method, population),
                                         method_statistics(after, summary.settings, method, population))
            a, b = comparison_data(full), comparison_data(summary)
            # Full coordinates are intentionally absent in Summary; composition
            # totals, motif prevalence and chromosome aggregates must still match.
            for data in (a, b):
                for entry in data['composition']:
                    entry.pop('positions')
            self.assertEqual(a, b)
        finally:
            if getattr(full, '_track_store', None):
                full._track_store.close()

    def test_fixed_seed_reproduces_scientific_sources_and_sequence_bytes(self):
        first, second = self.generate('first'), self.generate('second')
        self.assertEqual((first/'expected.csv').read_bytes(), (second/'expected.csv').read_bytes())
        for name in ['results/nanotel/barcode01/barcode01_summary.csv',
                     'results/nanotel/barcode01/reads/barcode01_read1.fasta.gz']:
            self.assertEqual(file_digest(first/name), file_digest(second/name))
        with self.assertRaises(FileExistsError):
            generate_fixture(first, 'A', records=96, template_count=8)

    def test_saved_read_measurements_match_fresh_native_detection(self):
        fixture = self.generate('native')
        folder = fixture/'results/nanotel/barcode01'
        _, rows = rtable.read_csv(folder/'barcode01_summary.csv')
        row = rows[0]
        with gzip.open(folder/'reads/barcode01_read1.fasta.gz', 'rt') as stream:
            header = stream.readline().strip()[1:]
            sequence = ''.join(line.strip() for line in stream)
        actual, _ = analyze_read((header, sequence, Settings('CCCTAA', .75, 1, False)))
        for field, value in actual.items():
            self.assertEqual(row[field], value, field)
        with gzip.open(folder/'report_details/barcode01_reads_density.csv.gz', 'rt') as stream:
            density = list(csv.DictReader(stream))
        self.assertEqual({int(item['read_id']) for item in density}, {1, 2, 3, 4})
        self.assertTrue(all(item['schema_version'] == '2' for item in density))

    def test_embedded_json_counts_exclude_script_wrappers_and_javascript(self):
        path = self.root/'synthetic.html'
        path.write_text('<script>var x=123;</script>'
            '<script type="application/json" id="read-tracks-one">{"x":1}</script>'
            '<script type="application/json" id="table">[1,2]</script>', encoding='utf-8')
        sizes = payload_sizes(path)
        self.assertEqual(sizes['embedded_read_scripts'], 1)
        self.assertEqual(sizes['embedded_read_bytes'], 7)
        self.assertEqual(sizes['embedded_json_bytes'], 12)
        self.assertEqual(sizes['html_bytes'], path.stat().st_size)

    def test_python_peak_excludes_native_allocations_and_handles_live_intervals(self):
        def interval(first, last, size):
            return SimpleNamespace(allocated_before_snapshot=first,
                deallocated_before_snapshot=last, n_bytes=size)
        python = SimpleNamespace(allocator=2, intervals=[interval(0, 2, 100), interval(1, None, 50)])
        native = SimpleNamespace(allocator=6, intervals=[interval(0, None, 1000)])
        self.assertEqual(temporal_python_peak([python, native], {2}), 150)
        self.assertEqual(temporal_python_peak([], {2}), 0)

    def test_tmp_mount_is_refused_without_a_distinct_private_namespace(self):
        with patch.dict(os.environ, {}, clear=True), \
             patch('os.readlink', return_value='mnt:[123]'), \
             patch('subprocess.run') as command:
            with self.assertRaisesRegex(RuntimeError, 'isolated namespace'):
                private_tmp()
        command.assert_not_called()


class IncrementalReportChecks(unittest.TestCase):
    def test_controlled_barcode_partitions_preserve_read_inputs_and_selected_ids(self):
        import json
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            fixtures = []
            for count in (1, 2):
                fixture = root/str(count)
                with patch('builtins.print'):
                    generate_fixture(fixture, 'A', records=16, template_count=8,
                                     barcode_count=count, full_tracks=True)
                records, selected = {}, set()
                for path in (fixture/'results/nanotel').glob('barcode*/barcode*_summary.csv'):
                    for row in csv.DictReader(path.read_text().splitlines()):
                        row.pop('Serial')
                        records[row['sequence_ID']] = row
                for path in (fixture/'results/nanotel').glob('filtered_summary*.csv'):
                    selected.update(row['read_id'] for row in csv.DictReader(path.read_text().splitlines()))
                fixtures.append((records, selected))
                config=json.loads((fixture/'results/reports/post_analysis_config.json').read_text())
                self.assertEqual(config['nanotel_analysis']['tvr_patterns'], ['AACCGC','CCCTAAG'])
            self.assertEqual(*fixtures)

    def test_payload_breakdown_includes_failed_reads_and_inline_plotly(self):
        import json
        from tests.report_measurements import audit_payload
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'report.html'
            text='<style>body{}</style><script>Plotly.newPlot("g",[{"x":[1]}],{},{});</script>'
            for cls, identity in [('read-data','p'),('read-details','f')]:
                text+='<script type="application/json" class="'+cls+'">'+json.dumps([{'id':identity}])+'</script>'
            track=dict(sequence='ACGT',density={'exact':[[0,4,1]],'mismatch':[[0,4,1]]},motifs=None,motifs_by_method={})
            for identity in ('p','f'):
                text+='<script type="application/json" id="read-tracks-'+identity+'">'+json.dumps(track)+'</script>'
            path.write_text(text,encoding='utf-8')
            result=audit_payload(path)
            self.assertEqual(result['track_scripts'],2)
            self.assertEqual(result['metadata_passed_reads'],1)
            self.assertEqual(result['metadata_excluded_reads'],1)
            self.assertEqual(result['sequence_passed_bytes'],result['sequence_excluded_bytes'])
            self.assertGreater(result['plotly_inline_json_bytes'],0)
            self.assertGreater(result['within_read_duplicate_density_bytes'],0)
            self.assertEqual(result['html_bytes'],result['html_markup_bytes']+result['json_script_bytes']+result['javascript_bytes']+result['css_bytes'])

    def test_generator_timing_excludes_consumer_work(self):
        from tests.report_measurements import StageMeasurements
        with tempfile.TemporaryDirectory() as directory:
            measures=StageMeasurements(Path(directory)/'results',Path(directory),120)
            def source():
                yield 1
                yield 2
            with patch.object(measures,'check'), patch('tests.report_measurements.time.perf_counter',side_effect=[0,1,1000,1001,2000,2001]):
                self.assertEqual(list(measures.timed('source_discovery',source)()),[1,2])
            self.assertEqual(measures.times['source_discovery'],3)

    def test_runtime_budget_uses_cancellation_contract(self):
        from tests.report_measurements import StageMeasurements, BenchmarkStop
        from telotale.infrastructure.system.cancellation import WorkflowCancelled
        measures=StageMeasurements(Path('results'),Path('output'),-1)
        with self.assertRaises(WorkflowCancelled):
            measures.check()
        self.assertIsInstance(BenchmarkStop('explicit budget'),WorkflowCancelled)


if __name__ == '__main__':
    unittest.main()
