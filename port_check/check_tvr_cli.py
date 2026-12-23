"""Exercise Python TVR/TSQ CLI outputs and dashboard import without R.

Run: python port_check/check_tvr_cli.py
"""
from pathlib import Path
import csv
import gzip
import json
import subprocess
import sys
import tempfile

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from port_check.check_tvr_port import cases
from dorado_workflow.reports.interactive.importers import import_results
from dorado_workflow.reports.overview.dashboard import render_screen
from dorado_workflow.processors.nanotel import NanoTelProcessor


def main(include_km=False, canonical='CCCTAA'):
    base_settings={'engine':'python','telomere_pattern':'CCCTAA','tvr_patterns':['AACCGC','CCCTAAG']}
    assert NanoTelProcessor.choose_engine(base_settings)[0]=='python'
    assert NanoTelProcessor.choose_engine({**base_settings,'engine':'r'})[0]=='python'  # legacy preference is ignored
    assert NanoTelProcessor.choose_engine({**base_settings,'include_km':True})[0]=='python'
    assert NanoTelProcessor.choose_engine({**base_settings,'telomere_pattern':'CCCTAA TTAGGG'})[0]=='python'
    with tempfile.TemporaryDirectory(prefix='telotale-tvr-cli-') as folder:
        base=Path(folder);inputs=base/'input/barcode01';inputs.mkdir(parents=True)
        names={'canonical-mm1','tandem-longer-mm1','tsq-only-mm1','tsq-and-tvr-mm1','no-hits-mm1','tandem-and-isolated-mm1'}
        selected=[case for case in cases(0) if case['name'] in names]
        with (inputs/'reads.fasta').open('w') as f:
            for case in selected:f.write('>'+case['name']+'\n'+case['sequence']+'\n')
        records=[]
        for mode in ['full','summary']:
            results=base/mode/'results';out=results/'nanotel/barcode01';out.mkdir(parents=True)
            fasta=out/'subtelomeric_barcode01.fasta'
            command=[sys.executable,'-m','dorado_workflow.nanotel_port','-i',str(inputs),'--format','fasta',
                '--save_path',str(out),'--patterns',canonical,'--tvr_patterns','AACCGC CCCTAAG',
                '--max_mismatch','1','--min_density','.75','--workers','2','--analysis',
                '--subtelomeric_output',str(fasta)]
            if include_km:command.append('--include_km')
            if mode=='summary':command.append('--summary_only')
            subprocess.run(command,check=True,cwd=ROOT)
            with (out/'barcode01_summary.csv').open() as f:rows=list(csv.DictReader(f))
            assert len(rows)==5  # the non-telomeric fixture is omitted
            assert any(json.loads(row['repeat_summary'])['base_counts'].get('TSQ',0)>0
                       for row in rows if row['repeat_summary']!='NA')
            assert 'method=variant_inclusive' in fasta.read_text().splitlines()[0]
            lines=fasta.read_text().splitlines()[1:]
            mapping={int(lines[i].split()[0].split('_')[-1]):lines[i+1] for i in range(0,len(lines),2)}
            for row in rows:
                serial=int(row['Serial'])
                end=int(row['Telomere_end_mismatch_tvr']) if row['Telomere_end_mismatch_tvr']!='NA' else None
                seq=next(c['sequence'] for c in selected if c['name']==row['sequence_ID'])
                if end is not None and end<len(seq):assert mapping[serial]==seq[end:]
            if include_km:
                from dorado_workflow.reports.exports.kaplan_meier import write_km_run_statistics
                with (out/'barcode01_km_statistics.csv').open() as handle:
                    km_rows=list(csv.DictReader(handle))
                assert len(km_rows)==1 and km_rows[0]['km_status'] in ('reportable','too_wide','non_estimable')
                report=json.loads((out/'barcode01_analysis.json').read_text())
                assert 'km_median_telomeric_length_bp' in report
                assert 'Complete Telomeric Reads' in (out/'barcode01_results.txt').read_text()
                write_km_run_statistics([out/'barcode01_km_statistics.csv'],results/'nanotel')
                assert (results/'nanotel/km_run_statistics.csv').exists()
                if mode=='full':
                    figure=json.loads((out/'report_details/barcode01_telomere_histogram.plotly.json').read_text())
                    assert 'read_completeness' in figure['layout']['meta']
                    assert len(figure['layout']['meta']['read_completeness'])==len(list(csv.DictReader((out/'barcode01_filtered_sorted_summary.csv').open())))
            records.append(rows)
            reports=results/'reports';reports.mkdir()
            config={'organism':'human','run_mapping_analysis':False,'run_methylation_analysis':False,
                'nanotel_analysis':{'telomere_pattern':canonical,'max_mismatch':1,
                    'tvr_patterns':['AACCGC','CCCTAAG'],'tsq1_pattern':'AACCGC','summary_only':mode=='summary','include_km':include_km}}
            (reports/'post_analysis_config.json').write_text(json.dumps(config))
            run=import_results(results,progress=lambda message:None)
            try:
                html=render_screen(run,results_root=results,summary_only=mode=='summary')
                assert 'TSQ' in html and 'Export' in html
                assert len(run.barcodes[0].reads)==5
                if mode=='full':
                    with gzip.open(out/'report_details/barcode01_reads_motifs.csv.gz','rt') as f:motifs=list(csv.DictReader(f))
                    assert any('tvr_inclusive' in r['method'] and r['role']=='tvr' for r in motifs)
                    assert not any('tsq_inclusive' in r['method'] or 'tvr_only' in r['method'] for r in motifs)
                    with gzip.open(out/'report_details/barcode01_reads_density.csv.gz','rt') as f:density=list(csv.DictReader(f))
                    assert any('tsq_inclusive' in r['method'] for r in density)
                    assert any('tvr_only' in r['method'] for r in density)
                    assert len(list((out/'report_details').glob('*_coverage.json')))==5
                    assert (out/'report_details/barcode01_telomere_plot.plotly.json').exists()
                    assert (out/'report_details/barcode01_telomere_histogram.plotly.json').exists()
                    assert all(read.tracks['motifs'].status=='available' and read.tracks['density'].status=='available' for read in run.barcodes[0].reads)
                else:assert not (out/'reads').exists()
            finally:
                store=getattr(run,'_track_store',None)
                if store:store.close()
        assert len(records[0])==len(records[1])
        for full,summary in zip(*records):
            for key in full:assert full[key]==summary[key],(key,full[key],summary[key])
        print('PASS: two-worker CLI, Full/Summary measurements, mapping FASTA, independent tracks, importer and dashboard assembly.')

if __name__=='__main__':main()
