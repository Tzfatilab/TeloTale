"""Consistent minimum-read-length selection across execution and report modes."""
import csv
from pathlib import Path
import random
import tempfile
from types import SimpleNamespace
import unittest

from telotale.analysis.post_analysis import filtering, rtable
from telotale.application.execution import run
from telotale.application.models import RunMode, RunOperation, RunRequest
from telotale.application.options import apply_run_options
from telotale.infrastructure.configuration.config import ConfigManager
from telotale.storage.discovery import source_files


def apply_minimum(config, requested):
    """Exercise the form-to-configuration boundary with real configuration merging."""
    manager = ConfigManager(config_data=config)
    manager.set_organism('human')
    apply_run_options(
        SimpleNamespace(config_manager=manager), organism='human',
        methylation_type='None', non_pod5_trim_status='trimmed',
        summary_only=False, tvr_mode='None', tvr_manual='', allow_mismatch=True,
        read_length=requested, max_distance_edge='', max_telomere_start='',
        min_density_threshold='', short_telomere_threshold='')
    return manager.get_nanotel_params()


class MinimumReadLengthChecks(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix='telotale-minimum-filter-')
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.config = ConfigManager().config
        self.input = self.root / 'input'
        self.input.mkdir()
        # All four rows pass density/start/edge filters, isolating the length rule.
        columns = ['sequence_ID', *filtering.REQUIRED]
        rows = [dict(zip(columns, [name, 1, 1, 20, length])) for name, length in (
            ('below_minimum', 80), ('at_minimum', 100),
            ('detectable_short', 860), ('detectable_long', 4480))]
        rtable.write_csv(self.input / 'barcode01_summary.csv', columns, rows)

    def selected_ids(self, params):
        configured = {'max_edge_distance': 50, **params, 'input_dir': str(self.input),
                      'output_dir': str(self.root / 'filtered')}
        processed = filtering.run(configured)
        return [row['read_id'] for row in processed['barcode01'][1]]

    def test_explicit_minimum_overrides_saved_canonical_and_legacy_values(self):
        self.config['nanotel'].update(min_read_length=2000, read_length=3000)
        params = apply_minimum(self.config, '100')
        self.assertEqual(params['min_read_length'], 100)
        self.assertEqual(self.selected_ids(params),
                         ['detectable_long', 'detectable_short', 'at_minimum'])

    def test_explicit_minimum_overrides_organism_default(self):
        self.config['organism_specific']['human']['nanotel'] = {'min_read_length': 2500}
        params = apply_minimum(self.config, '100')
        self.assertEqual(params['min_read_length'], 100)
        self.assertIn('detectable_short', self.selected_ids(params))

    def test_absent_form_value_preserves_bundled_default(self):
        for value in ('', '   '):
            with self.subTest(value=value):
                params = apply_minimum(self.config, value)
                self.assertEqual(params['min_read_length'], 2000)
                self.assertEqual(self.selected_ids(params), ['detectable_long'])

    def test_absent_form_value_preserves_explicit_config_value(self):
        self.config['nanotel']['min_read_length'] = 100
        self.assertEqual(self.selected_ids(apply_minimum(self.config, '')),
                         ['detectable_long', 'detectable_short', 'at_minimum'])

    def test_zero_is_an_explicit_minimum(self):
        params = apply_minimum(self.config, '0')
        self.assertEqual(params['min_read_length'], 0)
        self.assertEqual(self.selected_ids(params),
                         ['detectable_long', 'detectable_short', 'at_minimum', 'below_minimum'])

    def test_canonical_config_wins_over_conflicting_legacy_alias(self):
        for canonical, legacy, expected in (
                (100, 2000, ['detectable_long', 'detectable_short', 'at_minimum']),
                (2000, 100, ['detectable_long']),
                (0, 2000, ['detectable_long', 'detectable_short', 'at_minimum', 'below_minimum'])):
            with self.subTest(canonical=canonical, legacy=legacy):
                self.assertEqual(self.selected_ids({'min_read_length': canonical,
                                                    'read_length': legacy}), expected)

    def test_legacy_only_config_remains_supported(self):
        self.assertEqual(self.selected_ids({'read_length': 100}),
                         ['detectable_long', 'detectable_short', 'at_minimum'])

    def test_no_minimum_keeps_existing_optional_filter_behavior(self):
        self.assertEqual(self.selected_ids({}),
                         ['detectable_long', 'detectable_short', 'at_minimum', 'below_minimum'])

    def test_below_threshold_is_excluded_for_length_only(self):
        self.selected_ids(apply_minimum(self.config, '100'))
        with (self.root / 'filtered/barcode01_filtration_reasons.csv').open(newline='') as stream:
            reasons = {row['read_id']: row['reason'] for row in csv.DictReader(stream)}
        self.assertEqual(reasons['below_minimum'], 'Read length 80 bp below minimum 100 bp')
        self.assertEqual(reasons['at_minimum'], 'Passed filters')
        self.assertEqual(reasons['detectable_short'], 'Passed filters')


class ReadLengthExecutionChecks(unittest.TestCase):
    """Use real detection, filtering, archived sources and report publication; no stage mocks."""
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix='telotale-minimum-run-')
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        rng = random.Random(271828)
        reference = ''.join(rng.choices('ACGT', k=24000))
        reference_path = self.root / 'reference.fasta'
        reference_path.write_text('>chr1p\n' + reference + '\n', encoding='ascii')
        reads = self.root / 'input/barcode01'
        reads.mkdir(parents=True)
        sequences = {
            'detectable_short': 'CCCTAA' * 60 + reference[1000:1500],
            'detectable_long': 'CCCTAA' * 80 + reference[3000:7000],
        }
        self.assertEqual(len(sequences['detectable_short']), 860)
        with (reads / 'reads.fastq').open('w') as stream:
            for name, sequence in sequences.items():
                stream.write(f'@{name}\n{sequence}\n+\n' + 'I' * len(sequence) + '\n')
        self.config = ConfigManager().config
        self.config['paths']['references']['human'] = str(reference_path)
        self.config['nanotel'].update(workers=2, include_km=False, read_length=2000)

    def execute(self, mode, *, requested='', summary=False, project='', configured=False):
        request = RunRequest(
            operation=RunOperation.READS if configured else RunOperation.AUTOMATIC,
            apply_options=not configured, mode=mode, trial_name='minimum-length',
            fastq_path=str(self.root / 'input'), project_path=str(project),
            output_dir=str(self.root / f'{mode.value}-{requested or "saved"}-{summary}'),
            organism='human', do_nanotel=True, non_pod5_trim_status='trimmed',
            allow_mismatch=True, read_length=requested, summary_only=summary,
            config_data=self.config)
        result = run(request)
        self.assertTrue(result.success, result)
        self.assertTrue(result.reports_succeeded, result)
        results = result.output_paths['results_dir']
        sources = list(source_files(results / 'nanotel', 'filtered_summary*.csv'))
        self.assertEqual(len(sources), 1)
        with sources[0].open(encoding='utf-8-sig', newline='') as stream:
            ids = [row['read_id'] for row in csv.DictReader(stream)]
        return results, ids

    def assert_modes_select_same_ids(self, summary):
        fresh, fresh_ids = self.execute(RunMode.NEW, requested='100', summary=summary)
        _, refilter_ids = self.execute(RunMode.REFILTER, requested='100',
                                      summary=summary, project=fresh)
        expected = ['detectable_long', 'detectable_short']
        self.assertEqual(fresh_ids, expected)
        self.assertEqual(refilter_ids, expected)
        self.assertEqual(fresh_ids, refilter_ids)
        print(f'Minimum read length {"Summary" if summary else "Full"}: new={fresh_ids}; refilter={refilter_ids}')

    def test_full_new_and_refilter_select_identical_read_ids_at_100_bp(self):
        self.assert_modes_select_same_ids(summary=False)

    def test_summary_new_and_refilter_select_identical_read_ids_at_100_bp(self):
        self.assert_modes_select_same_ids(summary=True)

    def test_config_driven_new_and_refilter_select_identical_read_ids(self):
        self.config['nanotel']['min_read_length'] = 100
        fresh, fresh_ids = self.execute(RunMode.NEW, configured=True)
        _, refilter_ids = self.execute(RunMode.REFILTER, requested='100', project=fresh)
        self.assertEqual(fresh_ids, ['detectable_long', 'detectable_short'])
        self.assertEqual(refilter_ids, fresh_ids)

    def test_default_and_explicit_refilter_override_use_original_population(self):
        fresh, fresh_ids = self.execute(RunMode.NEW)
        _, retained_ids = self.execute(RunMode.REFILTER, project=fresh)
        self.assertEqual(fresh_ids, ['detectable_long'])
        self.assertEqual(retained_ids, fresh_ids)
        _, overridden_ids = self.execute(RunMode.REFILTER, requested='100', project=fresh)
        self.assertEqual(overridden_ids, ['detectable_long', 'detectable_short'])


if __name__ == '__main__':
    unittest.main()
