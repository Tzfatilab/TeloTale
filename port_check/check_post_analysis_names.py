"""Post-analysis package names, saved snapshots and legacy-profile migration."""
import copy
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import zipfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from dorado_workflow.managers.config_manager import ConfigManager
from dorado_workflow.managers.path_manager import PathManager
from dorado_workflow.processors.post_analyzer import PostAnalyzer
from dorado_workflow.processors.r_analyzer import RAnalyzer
from dorado_workflow.utils.post_analysis_config import saved_pipeline_config
from dorado_workflow.reports.interactive.importers import ResultImporter


def configured_profile(profile):
    base = json.loads((ROOT/'dorado_workflow/configs/default_config.json').read_text())
    base.pop('post_analysis', None)
    base['organism_specific'] = {}
    base.update(profile)
    return ConfigManager(config_data=base)


class PostAnalysisNames(unittest.TestCase):
    def test_legacy_profile_retains_nested_settings_and_custom_paths(self):
        profile = {'r_analysis': {'run_nanotel_analysis': False,
                   'mapping': {'min_mapq': 37, 'head_max_start': 1234}},
                   'directory_structure': {'r_analysis': 'custom results',
                                           'mapping_output': 'maps'}}
        original = copy.deepcopy(profile)
        config = configured_profile(profile)
        self.assertEqual(profile, original)
        self.assertNotIn('r_analysis', config.config)
        self.assertFalse(config.get_post_analysis_params()['run_nanotel_analysis'])
        self.assertEqual(config.get_mapping_analysis_params()['min_mapq'], 37)
        self.assertEqual(config.get_r_analysis_params(), config.get_post_analysis_params())
        paths = PathManager('run', '/tmp/example with spaces', config)
        expected = Path('/tmp/example with spaces/run/custom results')
        self.assertEqual(paths.get_post_analysis_dir_path(), expected)
        self.assertEqual(paths.get_r_analysis_dir_path(), expected)
        self.assertEqual(paths.get_mapping_output_dir_path(), expected/'maps')

    def test_current_profile_wins_conflicts_without_losing_legacy_values(self):
        config = configured_profile({
            'r_analysis': {'mapping': {'min_mapq': 30, 'filter_threshold_c': .42}},
            'post_analysis': {'mapping': {'min_mapq': 40}},
            'directory_structure': {'r_analysis': 'old', 'post_analysis': 'current'}})
        self.assertEqual(config.get_mapping_analysis_params()['min_mapq'], 40)
        self.assertEqual(config.get_mapping_analysis_params()['filter_threshold_c'], .42)
        self.assertEqual(config.get_directory_structure()['post_analysis'], 'current')

    def test_gui_profile_migration_precedes_merging_new_defaults(self):
        from dorado_gui.core.settings_store import merge_profile
        defaults = ConfigManager().config
        supplied = {'r_analysis': {'mapping': {'min_mapq': 47}},
                    'directory_structure': {'r_analysis': 'my saved results'}}
        original = copy.deepcopy(supplied)
        merged = merge_profile(defaults, supplied)
        self.assertEqual(merged['post_analysis']['mapping']['min_mapq'], 47)
        self.assertEqual(merged['directory_structure']['post_analysis'], 'my saved results')
        self.assertNotIn('r_analysis', merged)
        self.assertEqual(supplied, original)

    def test_invalid_analysis_sections_fail_clearly(self):
        for section in ('r_analysis', 'post_analysis'):
            with self.subTest(section=section), self.assertRaisesRegex(ValueError, 'JSON object'):
                ConfigManager(config_data={section: []})

    def test_saved_snapshot_names_and_precedence_reach_report_importer(self):
        with tempfile.TemporaryDirectory() as tmp:
            results = Path(tmp)/'results'
            reports = results/'reports'
            reports.mkdir(parents=True)
            old = reports/'r_pipeline_config.json'
            new = reports/'post_analysis_config.json'
            old.write_text(json.dumps({'organism': 'mouse', 'nanotel_analysis': {'summary_only': True}}))
            self.assertEqual(saved_pipeline_config(results), old)
            importer = ResultImporter(results)
            self.assertTrue(importer.metadata['stages']['summary_only'])
            new.write_text(json.dumps({'organism': 'human', 'nanotel_analysis': {'summary_only': False}}))
            self.assertEqual(saved_pipeline_config(results), new)
            importer = ResultImporter(results)
            self.assertEqual(importer.metadata['organism'], 'human')
            self.assertFalse(importer.metadata['stages']['summary_only'])
            self.assertTrue(old.exists())

    def test_legacy_processor_import_is_the_same_implementation(self):
        self.assertIs(RAnalyzer, PostAnalyzer)

    def test_cli_accepts_both_spellings_with_the_same_options(self):
        for command in ('post-analysis', 'r-analysis'):
            completed = subprocess.run([sys.executable, '-m', 'dorado_workflow.main', command, '--help'],
                                       cwd=ROOT, capture_output=True, text=True)
            self.assertEqual(completed.returncode, 0, completed.stderr)
            self.assertIn('--no-filtration', completed.stdout)
            self.assertIn('--no-methylation', completed.stdout)

    def test_summary_archive_validates_after_empty_nanotel_directory_removed(self):
        from dorado_workflow.main import setup_context
        with tempfile.TemporaryDirectory() as tmp:
            context = setup_context('archived', tmp)
            try:
                analyzer = PostAnalyzer(context)
                archive = context.path_manager.get_results_dir_path()/'supporting_data/source_data.zip'
                archive.parent.mkdir(parents=True)
                with zipfile.ZipFile(archive, 'w') as output:
                    output.writestr('nanotel/barcode01_summary.csv', 'sequence_ID\nread1\n')
                self.assertFalse(analyzer.nanotel_output_dir.exists())
                self.assertTrue(analyzer._validate_nanotel_summaries())
            finally:
                for handler in list(context.logger.logger.handlers):
                    handler.close()
                    context.logger.logger.removeHandler(handler)

    def test_new_package_launcher_is_importable(self):
        from dorado_workflow.post_analysis.pipeline import cli
        self.assertTrue(callable(cli))
        self.assertFalse((ROOT/'dorado_workflow/r_analysis_port').exists())


if __name__ == '__main__':
    unittest.main(verbosity=2)
