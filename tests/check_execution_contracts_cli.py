"""CLI New, Refilter and Reports workflows in Full and Summary report modes."""
import csv
import json
from pathlib import Path
import subprocess
import sys
from tests.check_read_length_propagation import ReadLengthExecutionChecks
from telotale.storage.discovery import source_files


def main():
    fixture = ReadLengthExecutionChecks()
    fixture.setUp()
    try:
        config = fixture.config
        config['nanotel']['min_read_length'] = 100
        path = fixture.root/'cli-config.json'
        path.write_text(json.dumps(config), encoding='utf-8')
        def command(*arguments):
            process = subprocess.run([sys.executable, '-m', 'telotale.cli', *map(str, arguments)],
                                     capture_output=True, text=True, timeout=90)
            assert process.returncode == 0, process.stdout + process.stderr
            assert 'Traceback' not in process.stdout + process.stderr
        def ids(results):
            source = next(source_files(results/'nanotel', 'filtered_summary*.csv'))
            return [row['read_id'] for row in csv.DictReader(source.read_text(encoding='utf-8-sig').splitlines())]
        for summary in (False, True):
            label = 'summary' if summary else 'full'
            report_flag = '--summary-only' if summary else '--full'
            name = 'CLI-'+label
            output = fixture.root/'cli-new'
            command('fastq', name, fixture.root/'input', '--config', path, '--output-dir', output,
                    '--organism', 'human', '--trim-status', 'trimmed', '--no-mapping', report_flag)
            results = output/name/'results'
            expected = ['detectable_long', 'detectable_short']
            assert ids(results) == expected
            workbook = 'nanotel_summary.xlsx' if summary else 'nanotel_results.xlsx'
            assert (results/workbook).is_file()
            before = next(source_files(results/'nanotel', 'barcode01_summary.csv')).read_bytes()
            command('reports', results)
            assert next(source_files(results/'nanotel', 'barcode01_summary.csv')).read_bytes() == before
            refilter = fixture.root/('cli-refilter-'+label)
            command('reanalyze' if summary else 'refilter', results, '--config', path, '--output-dir', refilter,
                    '--min-read-length', '100', '--trim-status', 'trimmed', report_flag)
            saved = list(refilter.glob('*/results'))
            assert len(saved) == 1
            assert ids(saved[0]) == expected
            assert (saved[0]/workbook).is_file()
            assert (saved[0]/'barcode_summary.pdf').is_file()
            print(f'CLI {label}: New/Refilter identical selected IDs {expected}; Reports preserves source bytes', flush=True)
        print('PASS: six real CLI operations, canonical grouped contracts, Full/Summary reports, 860 bp inclusion and source preservation.')
    finally:
        fixture.doCleanups()


if __name__ == '__main__':
    main()
