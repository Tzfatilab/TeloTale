"""Explicit local/CI quality groups; check_ modules are never default-discovered.

Qt cases execute one per child interpreter. External tools are mandatory in their
own groups; headless tool skips are printed and covered by the integration job.
Large synthetic stress workloads and authentic POD5/GPU qualification are opt-in.
"""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
FAST = (
    'check_architecture', 'check_dependency_boundaries', 'check_execution_contracts',
    'check_report_coordination', 'check_post_analysis_names', 'check_quality_gates',
)
HEADLESS = (
    'check_application_execution', 'check_post_analysis_execution',
    'check_read_length_propagation', 'check_project_source_inspection',
    'check_project_source_restore', 'check_project_mapping_sources',
    'check_settings_bundled_paths', 'check_trim_status_and_archived_sources',
    'check_report_locations', 'check_report_recovery', 'check_report_edge_cases',
    'check_detail_import', 'check_flat_summary_methylation', 'check_direct_bam',
    'check_bam_mapping_stream', 'check_methylation_routing', 'check_alignment_policy',
    'check_command_executor', 'check_preparation', 'check_summary_cancellation',
    'check_stress_reports', 'check_motif_policy', 'check_genomic_mapping',
)
QT = (
    'check_bam_methylation_ui', 'check_report_mode_ui', 'check_execution_log',
    'check_completion_dialog', 'check_execution_contracts_ui',
    'check_summary_progress_ui', 'check_preparation_ui',
)
CLI = (
    'check_unified_run', 'check_execution_contracts_cli', 'check_tvr_cli',
    'check_km_cli', 'check_multiple_canonical_cli', 'check_methylation_viewer',
)
SCIENTIFIC = (
    'check_tvr_port', 'check_km_port', 'check_methylation_port', 'check_methylation_cli',
)
INTEGRATION = (
    'check_alignment_policy', 'check_direct_bam', 'check_bam_mapping_stream',
    'check_preparation', 'check_trim_status_and_archived_sources',
)
INDEX_COMPAT = (
    'check_alignment_policy.BamIndexPublicationChecks',
    'check_alignment_policy.RealAlignmentPolicyChecks.test_mapped_bam_reuse_never_invokes_any_aligner_and_keeps_source_unchanged',
    'check_alignment_policy.RealAlignmentPolicyChecks.test_new_and_replaced_indexes_are_usable_for_region_queries',
    'check_alignment_policy.RealAlignmentPolicyChecks.test_repeated_reuse_preserves_original_bam_and_linked_source_index',
    'check_alignment_policy.RealAlignmentPolicyChecks.test_coordinate_sort_derivative_is_logged_without_realigning',
)


def validate_inventory() -> None:
    """Fail when a new check module has not been assigned to a required group."""
    classified = set(FAST + HEADLESS + QT + CLI + SCIENTIFIC) | {'check_methylation_bam_tools'}
    actual = {path.stem for path in (ROOT / 'tests').glob('check_*.py')}
    if actual != classified:
        raise RuntimeError(f'Unclassified checks: {sorted(actual-classified)}; missing checks: {sorted(classified-actual)}')


def require_tools(*names: str) -> None:
    missing = [name for name in names if not shutil.which(name)]
    if missing:
        raise RuntimeError('Required quality-gate tools not on PATH: ' + ', '.join(missing))


def command(*arguments: str, timeout: int = 600) -> None:
    print('QUALITY:', ' '.join(arguments), flush=True)
    subprocess.run([sys.executable, *arguments], cwd=ROOT, check=True, timeout=timeout,
                   env={**os.environ, 'QT_QPA_PLATFORM': 'offscreen', 'PYTHONUTF8': '1'})


def unit_checks(names: tuple[str, ...], *, required: bool = False) -> None:
    """Report skips explicitly; required real-tool jobs reject every skip."""
    suites = []
    for name in names:
        suite = unittest.defaultTestLoader.loadTestsFromName('tests.' + name)
        if not suite.countTestCases():
            raise RuntimeError(f'No unittest cases in required group member: {name}')
        suites.append(suite)
    suite = unittest.TestSuite(suites)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    for test, reason in result.skipped:
        print(f'EXPLICIT SKIP: {test.id()}: {reason}', flush=True)
    if not result.wasSuccessful() or required and result.skipped:
        raise RuntimeError('Required test group failed or skipped a required integration check')


def test_ids(suite):
    for item in suite:
        if isinstance(item, unittest.TestSuite):
            yield from test_ids(item)
        else:
            yield item.id()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('group', choices=('fast', 'headless', 'qt', 'cli', 'scientific', 'integration', 'index-compat'))
    args = parser.parse_args()
    validate_inventory()
    os.environ['QT_QPA_PLATFORM'] = 'offscreen'
    if args.group == 'fast':
        command('-m', 'pip', 'check')
        command('-m', 'ruff', 'check', 'src/telotale', 'tests')
        # Compile source without writing caches or traversing generated outputs.
        for directory in (ROOT / 'src/telotale', ROOT / 'tests'):
            for path in directory.rglob('*.py'):
                compile(path.read_text(encoding='utf-8-sig'), str(path), 'exec')
        unit_checks(FAST)
    elif args.group == 'headless':
        unit_checks(HEADLESS)
    elif args.group == 'qt':
        # Importing test modules in the parent is discovery only; every Qt case
        # executes in a fresh interpreter, including preparation/shutdown cases.
        for module in QT:
            suite = unittest.defaultTestLoader.loadTestsFromName('tests.' + module)
            names = list(test_ids(suite))
            if not names:
                raise RuntimeError(f'No Qt cases in required group member: {module}')
            for name in names:
                command('-m', 'unittest', name, '-v', timeout=120)
    elif args.group == 'cli':
        require_tools('node')
        for module in CLI:
            command('-m', 'tests.' + module)
    elif args.group == 'scientific':
        require_tools('Rscript')
        for module in SCIENTIFIC:
            command('-m', 'tests.' + module, timeout=1200)
    elif args.group == 'integration':
        require_tools('samtools', 'minimap2', 'modkit')
        unit_checks(INTEGRATION, required=True)
        command('-m', 'tests.check_methylation_bam_tools')
    else:
        require_tools('samtools')
        unit_checks(INDEX_COMPAT, required=True)


if __name__ == '__main__':
    main()
