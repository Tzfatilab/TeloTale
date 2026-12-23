"""Independent survival::survfit/NanoTel KM parity checks; requires R survival."""
import argparse
import json
import shutil
import math
import random
import subprocess
import sys
import tempfile
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from dorado_workflow.nanotel_port.kaplan_meier import fit_km_result, survival_curve, make_km_statistics, format_km_report, assess_km_result


def equal(a, b, path=''):
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        assert math.isclose(a,b,rel_tol=1e-11,abs_tol=1e-12), (path,a,b)
    elif isinstance(a,dict):
        assert a.keys()==b.keys(), (path,a.keys(),b.keys())
        for k in a: equal(a[k],b[k],path+'/'+k)
    elif isinstance(a,list):
        assert len(a)==len(b),(path,len(a),len(b))
        for i,(x,y) in enumerate(zip(a,b)): equal(x,y,path+'/'+str(i))
    else: assert a==b,(path,a,b)


def cases():
    def rows(lengths,events):
        return [dict(telomere_length=t,telomere_end=t,sequence_length=t+(50 if e else 49)) for t,e in zip(lengths,events)]
    output=[]
    def add(name,t,e): output.append(dict(name=name,rows=rows(t,e)))
    add('empty',[],[])
    add('one-event',[100],[1]);add('one-censored',[100],[0])
    add('all-censored',[100,200,300,400],[0]*4)
    add('median-plateau',[100,200,300,400],[1]*4)
    add('tied-event-censor',[100,100,200,300],[1,0,1,0])
    add('constant',[100]*100,[1]*100)
    add('narrow',list(range(950,1050)),[1]*100)
    add('zero',[0,0,0,1,2],[1]*5)
    add('near-ties',[100,100+1e-8,200,300],[1,0,1,1])
    output.append(dict(name='missing',rows=[dict(telomere_length=None,telomere_end=100,sequence_length=200),dict(telomere_length=200,telomere_end=None,sequence_length=300),dict(telomere_length=300,telomere_end=300,sequence_length=400)]))
    output.append(dict(name='all-missing-events',rows=[dict(telomere_length=100,telomere_end=None,sequence_length=200)]))
    output.append(dict(name='all-missing-lengths',rows=[dict(telomere_length=None,telomere_end=100,sequence_length=200)]))
    rng=random.Random(20261223)
    for i in range(200):
        n=rng.randrange(1,300)
        add('random-'+str(i),[rng.randrange(0,500)*6 for _ in range(n)],[rng.randrange(2) for _ in range(n)])
    return output


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rscript', default=shutil.which('Rscript') or (r'C:\Program Files\R\R-4.3.1\bin\Rscript.exe' if sys.platform=='win32' else 'Rscript'))
    options=parser.parse_args()
    tests=cases()
    with tempfile.TemporaryDirectory(prefix='telotale-km-') as tmp:
        tmp=Path(tmp);(tmp/'cases.json').write_text(json.dumps(tests),encoding='utf-8')
        subprocess.run([options.rscript,str(ROOT/'port_check/km_oracle.R'),str(ROOT/'dorado_workflow/data/NanoTel.R'),str(tmp/'cases.json'),str(tmp/'r.json')],check=True)
        expected=json.loads((tmp/'r.json').read_text(encoding='utf-8'))
        for case,ref in zip(tests,expected):
            result=fit_km_result(case['rows'])
            r={k:(v[0] if isinstance(v,list) and k!='warnings' else v) for k,v in ref['result'].items()}
            r.setdefault('reason',None)
            equal(result,r,case['name']+'/result')
            equal(format_km_report(result),ref['text'],case['name']+'/text')
            stats={k:(v[0] if isinstance(v,list) else v) for k,v in ref['statistics'][0].items()}
            equal(make_km_statistics('barcode01',case['rows'],result),stats,case['name']+'/statistics')
            if ref['curve'] is not None:
                rows=case['rows']
                events=[int(r['sequence_length']-r['telomere_end']>=50) if r['sequence_length'] is not None and r['telomere_end'] is not None else None for r in rows]
                equal(survival_curve([r['telomere_length'] for r in rows],events),ref['curve'],case['name']+'/curve')
        # Reporting limits use unrounded width, and validate independently of fit failures.
        assert assess_km_result(100,90,110)['status']=='reportable'
        assert assess_km_result(100,90,110.01)['status']=='too_wide'
        assert 'unrounded' in assess_km_result(100,90,110.01)['reason']
        for limit in (0,-1,None,float('inf')):
            try: fit_km_result([],limit)
            except ValueError: pass
            else: raise AssertionError(limit)
    print(f'PASS: {len(tests)} R/Python KM fits, curves, confidence limits, reporting statuses, text and CSV rows')

if __name__=='__main__': main()
