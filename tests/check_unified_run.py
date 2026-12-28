"""Exercise all unified modes on generated FASTQ reads, without external alignment."""
from pathlib import Path
import tempfile
from unittest.mock import patch
from telotale.application.execution import run
from telotale.application.models import RunRequest, RunMode
from telotale.application.events import EventKind
from telotale.infrastructure.configuration.config import ConfigManager
from telotale.storage.discovery import source_files
from tests.check_tvr_port import cases


def main():
    with tempfile.TemporaryDirectory(prefix='telotale-unified-') as directory:
        root=Path(directory)
        reads=root/'input with spaces/barcode01'
        reads.mkdir(parents=True)
        selected=[case for case in cases(0) if case['name'] in {'canonical-mm1','tandem-longer-mm1','tsq-only-mm1','tsq-and-tvr-mm1'}]
        assert selected
        with (reads/'reads.fastq').open('w') as stream:
            for case in selected:
                sequence=case['sequence']
                stream.write('@'+case['name']+'\n'+sequence+'\n+\n'+'I'*len(sequence)+'\n')
        config=ConfigManager().config
        config['nanotel']['workers']=2
        config['nanotel']['min_read_length']=100
        events=[]
        fresh=run(RunRequest(fastq_path=str(reads.parent), output_dir=str(root/'new runs'),
            organism='human', do_nanotel=True, non_pod5_trim_status='trimmed',
            allow_mismatch=True, tvr_mode='manual', tvr_manual='AACCGC CCCTAAG',
            read_length='100', min_density_threshold='0', config_data=config), log_cb=print, event_cb=events.append)
        assert fresh.success, fresh
        assert fresh.reports_succeeded is True, fresh
        results=fresh.output_paths['results_dir']
        original=next(source_files(results/'nanotel','barcode01_summary.csv')).read_bytes()
        assert fresh.output_paths['dashboard'].is_file()
        assert (results/'nanotel_results.xlsx').is_file()
        assert (results/'barcode_summary.pdf').is_file()
        assert any(event.kind==EventKind.PROGRESS and event.total for event in events)
        with patch('telotale.application.execution.WorkflowOperator', side_effect=AssertionError('Reports mode must not construct scientific stages')):
            rebuilt=run(RunRequest(mode=RunMode.REPORTS, project_path=str(results)))
        assert rebuilt.success and rebuilt.reports_succeeded is True
        assert next(source_files(results/'nanotel','barcode01_summary.csv')).read_bytes()==original
        refiltered=run(RunRequest(mode=RunMode.REFILTER, project_path=str(results),
            output_dir=str(root/'refiltered'), organism='human', summary_only=True,
            read_length='100', min_density_threshold='0', non_pod5_trim_status='trimmed', config_data=config))
        assert refiltered.success and refiltered.reports_succeeded is True, refiltered
        updated=refiltered.output_paths['results_dir']
        assert (updated/'nanotel_summary.xlsx').is_file()
        assert (updated/'barcode_summary.pdf').is_file()
        assert next(source_files(updated/'nanotel','barcode01_summary.csv')).read_bytes()==original
        summary_rebuilt=run(RunRequest(mode=RunMode.REPORTS, project_path=str(updated)))
        assert summary_rebuilt.success and summary_rebuilt.reports_succeeded is True
        print('PASS: unified New/Refilter/Reports modes, Full/Summary exports, typed progress, source equivalence and report-only isolation.')


if __name__=='__main__':main()
