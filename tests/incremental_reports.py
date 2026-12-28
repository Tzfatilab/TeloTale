"""Bounded, sequential synthetic report investigation, never a production claim.

No tracing/profiling dependency is used. This reuses the existing synthetic
fixtures, native filtering, publication, scientific snapshots and Excel checks.
All generated sources/CSV metrics stay outside the checkout. An optional frozen
importer enables paired before/after comparisons without changing the checkout.
"""
import argparse
from contextlib import ExitStack
import csv
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import time
from unittest.mock import patch

from telotale.reports import publication
from tests.synthetic_report_data import generate_fixture, file_digest
from tests.stress_reports import run_snapshot, _validate_exports, private_tmp
from tests.report_measurements import StageMeasurements, BenchmarkStop, audit_payload, write_row

SCALES = ((1,1000,120),(2,5000,180),(6,10000,240),(12,30000,300),(24,65000,420),(24,130000,600))


def read_row(path):
    with Path(path).open() as stream:return next(csv.DictReader(stream))


def write_motif_fingerprints(run, results, destination):
    """Hash every motif fact and annotation, excluding only clone-root location.

    Evidence order, row numbers, source contents, method/hit order and every
    motif value are retained. Capture before publication releases native tracks;
    the caller records and subtracts this optional verification time.
    """
    from dataclasses import asdict
    import hashlib
    sources = {source.id: dict(asdict(source), id=None,
               path=source.path.removeprefix(results.as_posix()+'/')) for source in run.sources}
    with destination.open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['barcode', 'read_id', 'sha256', 'matches'])
        for barcode in run.barcodes:
            for read in barcode.reads:
                fact = read.tracks.get('motifs')
                if fact is not None and fact.reason == 'Detailed tracks retained in native exports':
                    raise ValueError('Capture motif fingerprints before publication releases detailed tracks')
                value = None if fact is None else fact.value
                record = None if fact is None else {name: getattr(fact, name) for name in
                    ('status', 'value', 'unit', 'population', 'origin', 'reason')}
                if fact is not None:
                    record['evidence'] = [dict(source=sources[ev.source_id], row=ev.row, fields=ev.fields)
                                          for ev in fact.evidence]
                payload = dict(fact=record, read_warnings=read.warnings, barcode_warnings=barcode.warnings)
                digest = hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(',', ':')).encode()).hexdigest()
                writer.writerow([barcode.label, read.original_id, digest,
                                 len(value['matches']) if isinstance(value, dict) and 'matches' in value else 0])


def worker(fixture, output, seconds, *, summary=False, pressure=False, stop_at='', fail_at='', basic=False, referenced=False, profile_import=False, baseline_importer=None, motif_snapshot=False):
    import resource  # Worker is Linux-only; module remains importable for unit tests.
    if output.exists():raise FileExistsError(output)
    output.mkdir(parents=True)
    started=time.perf_counter()
    info=read_row(fixture/'fixture.csv')
    with (fixture/'expected.csv').open() as stream:
        expected={row['barcode']:row for row in csv.DictReader(stream)}
    # Copying only hardlinks is safe: publication unlinks/moves its own names.
    # Configuration edits below MUST replace the linked inode, never write through.
    shutil.copytree(fixture/'results',output/'results',copy_function=os.link)
    results=output/'results'
    if referenced:
        retained=output/'retained_fixture_links'
        retained.mkdir()
        references={}
        for folder in (results/'nanotel').glob('barcode*'):
            if not folder.is_dir():continue
            references[folder.name]=str(fixture/'results/nanotel'/folder.name)
            for name in ('reads','report_details'):
                original=folder/name
                if original.exists():
                    target=retained/folder.name/name
                    target.parent.mkdir(parents=True,exist_ok=True)
                    original.rename(target)
        (results/'nanotel/report_sources.json').write_text(json.dumps(references),encoding='utf-8')
    if summary:
        config=results/'reports/post_analysis_config.json'
        value=json.loads(config.read_text())
        value['nanotel_analysis']['summary_only']=True
        config.unlink();config.write_text(json.dumps(value),encoding='utf-8')
    pressure_info=private_tmp() if pressure else {}
    measurements=StageMeasurements(results,output,seconds,stop_at=stop_at,fail_at=fail_at)
    measurements.basic_observation=basic
    metrics=dict(info,mode='Summary' if summary else 'Full',memory_profiler='none',
        python_version=sys.version.split()[0],fixture=str(fixture),seconds_budget=seconds,
        observation='basic' if basic else 'stages',source_variant='referenced' if referenced else 'local',
        rss_budget_bytes=3*1024**3,scratch_budget_bytes=6*1024**3,html_budget_bytes=750*1024**2,
        sampling_interval_seconds=1,clone_seconds=time.perf_counter()-started,**pressure_info)
    loaded=[];fingerprints=[]
    motif_verification_seconds = 0.0
    profiler=None
    if profile_import:
        import cProfile
        profiler=cProfile.Profile()
    metrics['diagnostic_import_profile']=profile_import
    report_started=time.perf_counter()
    try:
        with ExitStack() as stack:
            if baseline_importer:
                import importlib.util
                from telotale.reports.interactive.importers import ResultImporter
                spec = importlib.util.spec_from_file_location('benchmark_baseline_importer', baseline_importer)
                baseline = importlib.util.module_from_spec(spec)
                spec.loader.exec_module(baseline)
                for name in ('csv_table', 'detail_table', 'motif_details'):
                    stack.enter_context(patch.object(ResultImporter, name, getattr(baseline.ResultImporter, name)))
            measurements.instrument(stack)
            original=publication.import_results
            def imported(*args,**kwargs):
                nonlocal motif_verification_seconds
                run=profiler.runcall(original,*args,**kwargs) if profiler else original(*args,**kwargs)
                loaded.append(run)
                fingerprints.append(run_snapshot(run,expected))
                if motif_snapshot:
                    verification_started = time.perf_counter()
                    write_motif_fingerprints(run, results, output/'motif_fingerprints.csv')
                    motif_verification_seconds += time.perf_counter() - verification_started
                return run
            stack.enter_context(patch.object(publication,'import_results',imported))
            dashboard=publication.publish_run_report(results,results/'nanotel',
                progress=measurements.progress,check_cancelled=measurements.check)
            measurements.check()
            assert len(loaded)==1
            assert run_snapshot(loaded[0],expected)==fingerprints[0]
            measurements.sample()
        metrics['report_wall_with_verification_seconds'] = time.perf_counter()-report_started
        metrics['motif_verification_seconds'] = motif_verification_seconds
        metrics['report_seconds'] = metrics['report_wall_with_verification_seconds'] - motif_verification_seconds
        metrics['dashboard_seconds']=measurements.dashboard_seconds
        metrics['report_peak_rss_os_bytes']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024
        metrics['html_bytes']=dashboard.stat().st_size
        if metrics['html_bytes']>750*1024**2:raise BenchmarkStop('750 MiB HTML budget exceeded')
        measurements.stage='post_run_payload_audit_and_export_validation'
        verification=time.perf_counter()
        metrics.update(audit_payload(dashboard))
        assert metrics.get('track_scripts',0)==(0 if summary else int(info['records']))
        assert metrics.get('metadata_passed_reads',0)==int(info['selected'])
        _validate_exports(output,fixture,expected,'nanotel_summary.xlsx' if summary else 'nanotel_results.xlsx')
        for barcode,control in expected.items():
            assert file_digest(fixture/'results/nanotel'/barcode/f'{barcode}_summary.csv')==control['summary_sha256']
            assert file_digest(fixture/'results/nanotel'/f'filtered_summary{barcode.upper()}.csv')==control['filtered_sha256']
        metrics.update(verification_seconds=time.perf_counter()-verification,
            selected_ids_unchanged=True,scientific_sources_unchanged=True,excel_reads_validated=int(info['records']),status='passed')
    except BaseException as error:
        metrics.update(status='stopped' if isinstance(error,(BenchmarkStop,KeyboardInterrupt)) else 'failed',
            error_type=type(error).__name__,error=str(error),report_seconds=time.perf_counter()-report_started,
            stopped_stage=measurements.interrupted_stage or measurements.stage,
            completed=measurements.completed)
        if stop_at and isinstance(error,BenchmarkStop) and str(error)=='Explicit cancellation probe at '+stop_at:metrics['status']='cancel_probe_passed'
        if fail_at and isinstance(error,OSError) and str(error)=='Explicit failure probe at '+fail_at:metrics['status']='failure_probe_passed'
        print(type(error).__name__,str(error),flush=True)
    finally:
        for run in loaded:
            store=getattr(run,'_track_store',None)
            if store:store.close()
        measurements.stop.set()
        metrics.setdefault('report_peak_rss_os_bytes',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024)
        metrics.update(measurements.counts)
        metrics.update({f'peak_temporary_{key}_bytes':value for key,value in measurements.peak_temporary.items()})
        metrics.update(peak_rss_sampled_bytes=measurements.peak_rss,peak_tree_rss_sampled_bytes=measurements.peak_tree_rss,
            peak_temporary_total_bytes=measurements.peak_total_temporary,
            track_store_gets=measurements.store_gets,track_store_cache_misses=measurements.store_misses,
            sequence_requests=sum(measurements.sequence_requests.values()),
            repeated_sequence_requests=sum(n-1 for n in measurements.sequence_requests.values()),
            sequence_file_opens=sum(measurements.sequence_opens.values()),
            repeated_sequence_file_opens=sum(n-1 for n in measurements.sequence_opens.values()),
            total_seconds=time.perf_counter()-started)
        scratch=output/'processing/report_temp'
        if pressure and metrics.get('status')=='passed':
            metrics['pressure_verified']=bool(pressure_info.get('tmp_enospc_control')) and measurements.peak_temporary['processing']>pressure_info['tmp_capacity_bytes'] and measurements.peak_temporary['system_tmp']<pressure_info['tmp_available_bytes']
            if not metrics['pressure_verified']:metrics['status']='pressure_not_representative'
        metrics['remaining_scratch_files']=len(list(scratch.iterdir())) if scratch.is_dir() else 0
        metrics['open_tracked_temporary_handles']=sum(handle is not None and not handle.closed for _,handle,_,_ in measurements.temporary_files)
        metrics['remaining_named_temporary_files']=sum(path is not None and path.exists() for _,_,path,_ in measurements.temporary_files)
        if metrics['remaining_scratch_files'] or metrics['open_tracked_temporary_handles'] or metrics['remaining_named_temporary_files']:
            metrics['status']='cleanup_failed'
        metrics['fixture_sources_unchanged']=all(
            file_digest(fixture/'results/nanotel'/barcode/f'{barcode}_summary.csv')==control['summary_sha256']
            and file_digest(fixture/'results/nanotel'/f'filtered_summary{barcode.upper()}.csv')==control['filtered_sha256']
            for barcode,control in expected.items())
        if profiler:
            import pstats
            profiler.dump_stats(output/'import-diagnostic.prof')
            records=pstats.Stats(profiler).stats
            with (output/'profile_functions.csv').open('w',newline='') as stream:
                writer=csv.writer(stream);writer.writerow(['file','line','function','primitive_calls','total_calls','self_seconds','cumulative_seconds'])
                for (file,line,function),(primitive,total,own,cumulative,_) in sorted(records.items(),key=lambda item:item[1][3],reverse=True)[:80]:
                    writer.writerow([file,line,function,primitive,total,own,cumulative])
        measurements.save()
        write_row(output/'metrics.csv',metrics)
        print('FINISHED',output.name,metrics['status'],round(metrics['total_seconds'],2),flush=True)
    return metrics


def controlled_case(root,fixture,output,seconds,*,summary=False,pressure=False,stop_at='',fail_at='',basic=False,referenced=False,profile_import=False,baseline_importer=None,motif_snapshot=False):
    """Own one process group; always reap it, including interrupted controllers."""
    command=[sys.executable,'-m','tests.incremental_reports','worker',str(fixture),str(output),'--seconds',str(seconds)]
    if baseline_importer:command+=['--baseline-importer',str(baseline_importer)]
    if motif_snapshot:command.append('--motif-snapshot')
    if summary:command.append('--summary')
    if basic:command.append('--basic')
    if referenced:command.append('--referenced')
    if profile_import:command.append('--profile-import')
    if stop_at:command+=['--stop-at',stop_at]
    if fail_at:command+=['--fail-at',fail_at]
    env=dict(os.environ,PYTHONUTF8='1')
    if pressure:
        env.update(TELOTALE_STRESS_PARENT_MOUNT=os.readlink('/proc/self/ns/mnt'),TELOTALE_STRESS_PARENT_PID=str(os.getpid()))
        command=['unshare','--mount','--fork',*command,'--private-tmp']
    log=root/(output.name+'.log')
    started=time.perf_counter();interrupted=False
    with log.open('w') as stream:
        process=subprocess.Popen(command,stdout=stream,stderr=subprocess.STDOUT,env=env,start_new_session=True)
        try:
            while process.poll() is None:
                elapsed=time.perf_counter()-started
                if elapsed>seconds:
                    interrupted=True;os.killpg(process.pid,signal.SIGINT)
                    try:process.wait(timeout=15)
                    except subprocess.TimeoutExpired:
                        os.killpg(process.pid,signal.SIGTERM)
                        try:process.wait(timeout=5)
                        except subprocess.TimeoutExpired:os.killpg(process.pid,signal.SIGKILL);process.wait()
                    break
                time.sleep(.5)
        finally:
            if process.poll() is None:
                os.killpg(process.pid,signal.SIGINT)
                try:process.wait(timeout=10)
                except subprocess.TimeoutExpired:os.killpg(process.pid,signal.SIGKILL);process.wait()
    if not (output/'metrics.csv').exists():
        row=read_row(output/'state.csv') if (output/'state.csv').exists() else {}
        row.update(status='forced_stop' if interrupted else 'worker_error',returncode=process.returncode,controller_seconds=time.perf_counter()-started)
        output.mkdir(exist_ok=True)
        write_row(output/'metrics.csv',row)
    result=read_row(output/'metrics.csv')
    result.update(controller_wall_seconds=time.perf_counter()-started,controller_interrupted=interrupted,returncode=process.returncode)
    write_row(output/'metrics.csv',result)
    print(output.name,result['status'],'wall',round(time.perf_counter()-started,2),'s',flush=True)
    if result['status'] not in {'passed','failure_probe_passed','cancel_probe_passed'}:
        print('\n'.join(log.read_text().splitlines()[-8:]),flush=True)
    return result


def generate(root,barcodes,reads):
    fixture=root/f'fixture-{barcodes}b-{reads}r'
    if fixture.exists():
        if not (fixture/'fixture.csv').is_file() or not (fixture/'expected.csv').is_file():
            raise FileExistsError('Incomplete fixture; refusing to silently reuse: '+str(fixture))
        info=read_row(fixture/'fixture.csv')
        if int(info['barcodes'])!=barcodes or int(info['records'])!=reads:
            raise ValueError('Fixture dimensions do not match requested control')
        return fixture
    # A fresh bounded child prevents a failed detector/fixture write from leaving
    # an unattended worker. No previous production dataset is searched or loaded.
    with (root/(fixture.name+'.log')).open('w') as log:
        subprocess.run([sys.executable,'-m','tests.incremental_reports','generate',str(fixture),
                        '--barcodes',str(barcodes),'--reads',str(reads)],check=True,stdout=log,stderr=subprocess.STDOUT,
                       timeout=120+reads/1000)
    return fixture


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    commands=parser.add_subparsers(dest='command',required=True)
    generation=commands.add_parser('generate');generation.add_argument('output',type=Path)
    generation.add_argument('--barcodes',type=int,required=True);generation.add_argument('--reads',type=int,required=True)
    for name in ('case','worker'):
        item=commands.add_parser(name);item.add_argument('fixture',type=Path);item.add_argument('output',type=Path)
        item.add_argument('--seconds',type=float,required=True);item.add_argument('--summary',action='store_true')
        item.add_argument('--private-tmp',action='store_true');item.add_argument('--stop-at',default='');item.add_argument('--fail-at',default='')
        item.add_argument('--basic',action='store_true');item.add_argument('--referenced',action='store_true')
        item.add_argument('--baseline-importer',type=Path,help='Frozen local importer for paired comparisons only')
        item.add_argument('--motif-snapshot',action='store_true',help='Fingerprint complete motif facts before publication releases tracks')
        item.add_argument('--profile-import',action='store_true',help='Separate small diagnostic only; never normal scaling runs')
    args=parser.parse_args()
    if sys.platform!='linux':parser.error('Use Linux/WSL; /proc and process groups are required')
    if args.command=='generate':
        print(generate_fixture(args.output,'A',records=args.reads,barcode_count=args.barcodes,full_tracks=True),flush=True)
    elif args.command=='case':
        result=controlled_case(args.output.parent,args.fixture,args.output,args.seconds,summary=args.summary,
            pressure=args.private_tmp,stop_at=args.stop_at,fail_at=args.fail_at,basic=args.basic,referenced=args.referenced,profile_import=args.profile_import,baseline_importer=args.baseline_importer,motif_snapshot=args.motif_snapshot)
        if result['status'] not in {'passed','failure_probe_passed','cancel_probe_passed'}:raise SystemExit(1)
    else:
        result=worker(args.fixture,args.output,args.seconds,summary=args.summary,
            pressure=args.private_tmp,stop_at=args.stop_at,fail_at=args.fail_at,basic=args.basic,referenced=args.referenced,profile_import=args.profile_import,baseline_importer=args.baseline_importer,motif_snapshot=args.motif_snapshot)
        if result['status'] not in {'passed','failure_probe_passed','cancel_probe_passed'}:raise SystemExit(1)


if __name__=='__main__':main()
