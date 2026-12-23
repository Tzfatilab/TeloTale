"""Compare methylation processing with current R functions; no modkit required.

The input is saved/synthetic 18-column pileup BED. This validates processing
AFTER pileup, not a fresh modkit analysis of modified-base BAM records.
"""
import argparse
import json
import math
import random
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from dorado_workflow.post_analysis import methylation as py
from port_check.check_km_port import equal


def record(position, strand='+', fraction=.5, score=10, modification='m', chromosome='chr1'):
    return [chromosome,position,position+1,modification,score,strand,position,position+1,'0,0,0',10,None if fraction is None else fraction*100,5,5,0,0,0,0,0]


def write_bed(path,records):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(''.join('\t'.join('NA' if v is None else str(v) for v in r)+'\n' for r in records),encoding='utf-8')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rscript',default=shutil.which('Rscript') or r'C:\Program Files\R\R-4.3.1\bin\Rscript.exe')
    parser.add_argument('--real-bed',action='append',default=[])
    args=parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='telotale-methylation-') as tmp:
        base=Path(tmp);cases=[]
        def add(name,files,mapping=None):
            directory=base/name;directory.mkdir()
            for filename,records in files.items():write_bed(directory/filename,records)
            cases.append(dict(name=name,directory=str(directory),barcode_mapping=mapping,
                              head_max_pos=5000,tail_min_pos=145000,reference_length=150000))
        boundary=[record(p,s) for s in ['+','-','.',None] for p in [0,4999,5000,144998,144999,145000,149999,150000]]
        add('boundaries',{'pileup-barcode01.bed':boundary})
        add('values',{'pileup-barcode01.bed':[record(i,fraction=f,score=s,modification=m) for i,(f,s,m) in enumerate([
            (0.,0,'m'),(.5,10,'m'),(.50001,20,'m'),(.75,15,'m'),(.75001,12,'m'),(1.,None,'m'),(None,30,'m'),(.4,10,'h')])]})
        add('all-missing-values',{'pileup-barcode01.bed':[record(10,fraction=None,score=None)]})
        add('all-h',{'pileup-barcode01.bed':[record(10,modification='h')]})
        add('merged-precedence',{'pileup-barcode01.bed':[record(10)],'pileup-barcode01_bam1.bed':[record(11)],'pileup-barcode01_bam2.bed':[record(12)]})
        add('empty-last',{'pileup-barcode01.bed':[record(10)],'pileup-barcode01_bam1.bed':[]})
        add('individual-only',{'pileup-barcode01_bam1.bed':[record(10,fraction=1.)],
                               'pileup-barcode01_bam2.bed':[record(20,fraction=0.)]})
        add('empty-individual-last',{'pileup-barcode01_bam1.bed':[record(10)],'pileup-barcode01_bam2.bed':[]})
        add('duplicate-merged',{'a/pileup-barcode01.bed':[record(10)],'b/pileup-barcode01.bed':[record(20)]})
        add('mapping',{'pileup-barcode02.bed':[record(11,chromosome='chr2')],'pileup-barcode01.bed':[record(10)]},
            [{'barcode':'barcode01','cell_line':'Sample <A>'},{'barcode':'barcode01','cell_line':'Sample B'}])
        add('unknown-barcode',{'pileup-unknown.bed':[record(10)]})
        rng=random.Random(20261223)
        for i in range(50):
            add('random-'+str(i),{f'pileup-barcode{b:02d}.bed':[
                record(rng.choice([rng.randrange(6000),rng.randrange(144000,151000)]),rng.choice(['+','-']),
                    rng.choice([None,0.,.5,.75,1.,rng.random()]),rng.choice([None,0,10,20,500]),rng.choice(['m','m','h']),rng.choice(['chr1','chr2','chrX']))
                for _ in range(rng.randrange(1,100))] for b in range(1,4)})
        for i,path in enumerate(args.real_bed):
            directory=base/('real-'+str(i));directory.mkdir();shutil.copyfile(path,directory/'pileup-barcode01.bed')
            cases.append(dict(name='real-'+str(i),directory=str(directory),head_max_pos=5000,tail_min_pos=145000,reference_length=150000))
        (base/'cases.json').write_text(json.dumps(cases),encoding='utf-8')
        subprocess.run([args.rscript,str(ROOT/'port_check/methylation_oracle.R'),str(ROOT/'dorado_workflow/r_analysis'),str(base/'cases.json'),str(base/'r.json')],check=True)
        refs=json.loads((base/'r.json').read_text(encoding='utf-8'))
        for case,ref in zip(cases,refs):
            try:
                samples=py.process_all_bed_files(py.find_pileup_bed_files(case['directory'],case.get('barcode_mapping')))
                if not samples or not any(samples):raise ValueError('No BED records')
                standardized=py.standardize_methylation_data(samples)
                filtered=py.filter_telomeric_regions(standardized,case['head_max_pos'],case['tail_min_pos'],case['reference_length'])
                result=dict(name=case['name'],standardized=standardized,filtered=filtered,summary=py.create_methylation_summary(filtered),
                            interactive=py.prepare_interactive_data(filtered),processed_files=len(samples))
            except (ValueError,OSError):
                assert 'error' in ref,(case['name'],ref)
                continue
            assert 'error' not in ref,(case['name'],ref)
            equal(py._json_safe(result),ref,case['name'])
        # Multiple-BAM regression: merged rows are authoritative and never duplicated.
        multi=base/'regression';write_bed(multi/'pileup-barcode01_bam1.bed',[record(10,fraction=1.)])
        write_bed(multi/'pileup-barcode01_bam2.bed',[record(20,fraction=0.)])
        def read_multi():
            return py.standardize_methylation_data(py.process_all_bed_files(py.find_pileup_bed_files(multi)))
        unmerged=read_multi();assert len(unmerged)==2
        assert py.create_methylation_summary(unmerged)[0]['mean_fraction_modified']==.5
        write_bed(multi/'pileup-barcode01.bed',[record(30,fraction=.75)])
        merged=read_multi();assert len(merged)==1 and merged[0]['start_pos']==31
        write_bed(multi/'pileup-barcode01.bed',[])
        assert read_multi()==[]  # An empty merged export never revives stale individual data.
        # Known units: raw 100 means 100%, while 50 and 75 are not above their strict thresholds.
        unit_rows=py.standardize_methylation_data([[dict(zip(py.BED_COLUMNS,record(i,fraction=f)),barcode='barcode01',cell_line='A')
                    for i,f in enumerate([0,.5,.5001,.75,.7501,1])]])
        equal([r['fraction_modified'] for r in unit_rows], [0,.5,.5001,.75,.7501,1], 'BED percentage normalization')
        unit_summary=py.create_methylation_summary(unit_rows)[0]
        assert unit_summary['sites_above_50pct']==4 and unit_summary['sites_above_75pct']==2
        assert py.prepare_interactive_data(unit_rows)[-1]['fraction_modified_pct']==100
        malformed=base/'malformed/pileup-barcode01.bed'
        write_bed(malformed,[record(10)[:-1]])
        try:py.process_all_bed_files(py.find_pileup_bed_files(malformed.parent))
        except py.BedSchemaError:pass
        else:raise AssertionError('Malformed input must not silently produce partial output')
        print('PASS:',len(cases),'R/Python methylation cases; coordinates, strand filters, h exclusion, missing values, grouped statistics, viewer values and multi-BAM selection without data loss or double counting.')

if __name__=='__main__':main()
