"""Compare Python TVR/TSQ calls, composition and tracks against current R.

Run from the repository: python port_check/check_tvr_port.py [--random N]
Requires R with NanoTel's installed dependencies for the independent oracle.
The check writes only to a temporary directory; source data are never modified.
"""
import argparse
import dataclasses
import gzip
import json
import math
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from dorado_workflow.nanotel_port.nanotel import Settings, analyze_read
from dorado_workflow.nanotel_port import search


def cases(random_count=60):
    examples = [
        ('canonical', 'CCCTAA'*60, ['CCCTAAG','AACCGC']),
        ('no-variants', 'CCCTAA'*60, []),
        ('canonical-multiple-tvr', 'CCCTAA'*60, ['CCCTAACCCTAA']),
        ('ambiguous-subject', 'CCCTAA'*20+'CCCTNN'*30, ['CCCTAN','CCCTAR']),
        ('isolated-longer', 'CCCTAA'*50+'CCCTAAG'+'CCCTAA'*10, ['CCCTAAG']),
        ('tandem-longer', 'CCCTAA'*50+'CCCTAAG'*10, ['CCCTAAG']),
        ('tsq-only', 'AACCGC'*90, ['AACCGC']),
        ('tsq-and-tvr', 'CCCTAA'*50+'AACCGC'*15+'CCCTAAG'*10, ['AACCGC','CCCTAAG']),
        ('internal-island', 'CCCTAA'*60+'G'*500+'CCCTAAG'*50, ['CCCTAAG']),
        ('no-hits', 'GATTACA'*80, ['AACCGC','CCCTAAG']),
        ('short', 'CCCTAAG'*2, ['CCCTAAG']),
        ('one-base', 'A', ['AACCGC']),
        ('duplicate-motifs', 'CCCTAA'*60+'AACCGC'*10, ['CCCTAA','AACCGC','AACCGC']),
        ('ambiguous', 'CCCTAA'*40+'CCCTAG'*30, ['CCCTAN','CCCTAR']),
        ('equal-length', 'CCCTAA'*50+'CCCTAG'*15, ['CCCTAN','CCCTAR','CCCTAG']),
        ('only-short-tvr', 'CCCTA'*100, ['CCCTA']),
        ('long-motif', 'CCCTAA'*40+'CCCTAAGCCCTAAGCCCTAA'*8, ['CCCTAAGCCCTAAGCCCTAA']),
        ('tandem-and-isolated', 'CCCTAAG'*8+'CCCTAA'*10+'CCCTAAG'+'CCCTAA'*40, ['CCCTAAG']),
        ('boundary-clipped', 'CCCTAAG'*40, ['CCCTAAG','CCCTAA']),
    ]
    result=[]
    for name, sequence, variants in examples:
        for mismatch in [0,1]:
            result.append(dict(name=name+'-mm'+str(mismatch), sequence=sequence+'GATTACA'*60,
                variants=variants, canonical='CCCTAA', mismatch=mismatch, tsq='AACCGC', density=.75))
    # Self-overlapping TSQ arrays need a separate phase-aware tandem case.
    result.append(dict(name='self-overlapping-tsq',sequence='CCCTAA'*50+'AAAA'*30+'GCGC'*50,
        variants=['AAAA'],canonical='CCCTAA',mismatch=1,tsq='AAAA',density=.75))
    rng=random.Random(7192)
    for i in range(random_count):
        motifs=['CCCTAA','AACCGC','CCCTAAG','CCCTAG','CCCTA','CCCTAN']
        seq=''.join(rng.choice('ACGT') for _ in range(rng.choice([0,1,20,100,230])))
        for _ in range(rng.randrange(1,8)):
            seq+=rng.choice(motifs[:-1])*rng.randrange(1,50)
            if rng.random()<.35:seq+=''.join(rng.choice('ACGT') for _ in range(rng.randrange(1,150)))
        seq+=''.join(rng.choice('ACGT') for _ in range(rng.randrange(0,500)))
        result.append(dict(name='random-'+str(i),sequence=seq,variants=rng.sample(motifs[1:],rng.randrange(1,5)),
            canonical='CCCTAA',mismatch=i%2,tsq='AACCGC',density=rng.choice([.6,.75,.9])))
    return result


def equal(a,b,path=''):
    # jsonlite represents an empty named list as [], rather than {}.
    if a in ([],{}) and b in ([],{}):return
    if isinstance(a,(int,float)) and isinstance(b,(int,float)):
        assert math.isclose(a,b,rel_tol=1e-12,abs_tol=1e-12),(path,a,b)
    elif isinstance(a,dict) and isinstance(b,dict):
        assert set(a)==set(b),(path,'keys',set(a)^set(b))
        for key in a:equal(a[key],b[key],path+'/'+key)
    elif isinstance(a,list) and isinstance(b,list):
        assert len(a)==len(b),(path,'length',len(a),len(b))
        for i,(x,y) in enumerate(zip(a,b)):equal(x,y,path+'/'+str(i))
    else:assert a==b,(path,a,b)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--random',type=int,default=60)
    parser.add_argument('--rscript',default=shutil.which('Rscript'))
    parser.add_argument('--real-fasta',type=Path,help='Also compare saved *.fasta.gz read sequences')
    parser.add_argument('--real-limit',type=int,default=6)
    opts=parser.parse_args()
    if not opts.rscript:parser.error('Rscript is required for the reference comparison')
    fixtures=cases(opts.random)
    for patterns in [('CCCTAA','TTAGGG'), ('CCCTAA','CCCTAAA'), ('CCCTAA','CCCTAA'), ('CCCTAR','CCCTAA')]:
        for mismatch in (0,1):
            for variants in ([], ['AACCGC','CCCTAAG']):
                for seq in ['CCCTAA'*60+'TTAGGG'*30, 'CCCTAAA'*70, 'G'*19+'CCCTAA'*45+'AACCGC'*15+'CCCTAAG'*8+'G'*100]:
                    fixtures.append(dict(name='multi-'+str(len(fixtures)),sequence=seq,canonical=list(patterns),
                        mismatch=mismatch,variants=variants,tsq='AACCGC',density=.75))
    if opts.real_fasta:
        paths=sorted(opts.real_fasta.glob('*.fasta.gz'))[:opts.real_limit]
        assert paths, 'No real-read FASTA files found'
        for i,path in enumerate(paths):
            with gzip.open(path,'rt',encoding='ascii') as handle:
                sequence=''.join(line.strip() for line in handle if not line.startswith('>'))
            fixtures.append(dict(name='real-'+path.stem,sequence=sequence,
                variants=['AACCGC','CCCTAAG','CCCTAG'],canonical='CCCTAA',mismatch=i%2,tsq='AACCGC',density=.75))
    with tempfile.TemporaryDirectory(prefix='telotale-tvr-port-') as folder:
        folder=Path(folder);request=folder/'cases.json';response=folder/'r-results.json'
        request.write_text(json.dumps(fixtures),encoding='utf-8')
        subprocess.run([opts.rscript,'--vanilla',str(ROOT/'port_check/tvr_oracle.R'),
            str(ROOT/'dorado_workflow/data/NanoTel.R'),str(request),str(response)],check=True,cwd=ROOT)
        reference=json.loads(response.read_text(encoding='utf-8'))
        matched=errors=0
        for case,expected in zip(fixtures,reference):
            settings=Settings(case['canonical'],case['density'],case['mismatch'],True,
                tuple(dict.fromkeys(case['variants'])),case['tsq'])
            try:result=analyze_read((case['name'],case['sequence'],settings))
            except ValueError:
                assert 'error' in expected,(case['name'],'Python failed but R succeeded')
                errors+=1;continue
            assert 'error' not in expected,(case['name'],expected.get('error'))
            row=expected['row'][0]
            if row['sequence_ID'] is None:
                assert result is None,(case['name'],'R omitted read but Python retained it')
                matched+=1;continue
            assert result is not None,(case['name'],'Python omitted R read')
            actual=result[0]
            for key,value in row.items():
                if key=='Serial':continue
                got=actual.get(key)
                if key in {'repeat_summary','mismatch_summary','repeat_coverage','tsq_tandem_counts'}:
                    value=json.loads(value) if value else None
                    got=json.loads(got) if got else None
                equal(value,got,case['name']+'/'+key)
            full=analyze_read((case['name'],case['sequence'],dataclasses.replace(settings,summary_only=False)))
            for key in actual:
                if key!='repeat_coverage':equal(actual[key],full[0].get(key),case['name']+'/Full-Summary/'+key)
            details=full[1]
            for track in expected['details']:
                method=track['method'];windows,hits=details[method]
                equal(track['windows'],[list(w) for w in windows],case['name']+'/'+method+'/windows')
                expected_hits=track['hits']
                actual_hits=[dict(motif=h[0],matched_sequence=h[1],start=h[2],end=h[3],role=h[4],max_mismatch=h[5]) for h in hits]
                equal(expected_hits,actual_hits,case['name']+'/'+method+'/hits')
            matched+=1
        print(f'PASS: {matched} R/Python read cases; {errors} matching original boundary errors; calls, composition, tandems, windows, hits and Full/Summary parity.')

if __name__=='__main__':main()
