"""Lightweight report-only observation: no allocation tracing or data substitution.

Stage times are inclusive and self times, not additive nested totals. Generator
work is timed only while advancing the iterator. RSS/scratch sampling is 1 Hz;
only known temporary files and /proc child/status files are inspected.
"""
from collections import Counter
from contextlib import ExitStack
from functools import wraps
from html.parser import HTMLParser
import builtins
import csv
import hashlib
import importlib
import inspect
import io
import json
import os
from pathlib import Path
import re
import sys
import tempfile
import time
from unittest.mock import patch
import zipfile

from telotale.infrastructure.system.cancellation import WorkflowCancelled
from tests.stress_reports import ReportMeasurements, rss_bytes


class BenchmarkStop(WorkflowCancelled):
    """A test budget or explicitly requested cancellation, never scientific failure."""
    def __init__(self, message):
        RuntimeError.__init__(self, message)


def write_row(path: Path, row: dict) -> None:
    temporary = path.with_suffix('.partial')
    with temporary.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(row))
        writer.writeheader()
        writer.writerow(row)
    os.replace(temporary, path)


def alias_patch(stack: ExitStack, original, replacement) -> None:
    """Observe imported aliases as well as definitions, without changing results."""
    for name, module in list(sys.modules.items()):
        if module is None or not name.startswith(('telotale.', 'plotly.')):
            continue
        for attribute, value in list(vars(module).items()):
            if value is original:
                stack.enter_context(patch.object(module, attribute, replacement))


def process_tree_rss(pid: int) -> int:
    total = 0
    pending = [pid]
    while pending:
        current = pending.pop()
        try:
            for line in Path(f'/proc/{current}/status').read_text().splitlines():
                if line.startswith('VmRSS:'):
                    total += int(line.split()[1])*1024
                    break
            pending.extend(map(int, Path(f'/proc/{current}/task/{current}/children').read_text().split()))
        except (FileNotFoundError, ProcessLookupError):
            pass
    return total


class StageMeasurements(ReportMeasurements):
    def __init__(self, results: Path, output: Path, seconds: float, *, stop_at='', fail_at=''):
        super().__init__(results, 3)
        self.output, self.seconds = output, seconds
        self.started = time.perf_counter()
        self.frames = []
        self.times, self.self_times, self.calls = Counter(), Counter(), Counter()
        self.sequence_requests, self.sequence_opens = Counter(), Counter()
        self.stage, self.completed = 'startup', ''
        self.stop_at, self.fail_at = stop_at, fail_at
        self.reason = ''
        self.interrupted_stage = ''
        self.peak_tree_rss = 0
        self.store_gets = self.store_misses = 0
        self.peak_total_temporary = 0
        self.temp_locations = Counter()

    def check(self):
        if self.reason:
            raise BenchmarkStop(self.reason)
        if time.perf_counter()-self.started > self.seconds:
            raise BenchmarkStop(f'Wall-clock budget {self.seconds}s exceeded at {self.stage}')
        super().check()

    def progress(self, message):
        if isinstance(message, str):
            if message.startswith('Stage progress:'):
                self.completed = message
            if ('Dashboard:' in message or message.startswith(('Excel:', 'PDF:', 'Summary:'))):
                self.stage = message
        super().progress(message)

    def _sample(self):
        while not self.stop.wait(1):
            self.sample()

    def sample(self):
        current = rss_bytes()
        self.peak_rss = max(self.peak_rss, current)
        self.peak_tree_rss = max(self.peak_tree_rss, process_tree_rss(os.getpid()))
        if current > self.max_rss:
            self.reason = '3 GiB RSS budget exceeded'
        sizes, seen = Counter(), set()
        for label, handle, path, inode in list(self.temporary_files):
            try:
                info = os.fstat(handle.fileno()) if handle is not None else path.stat()
            except (OSError, ValueError):
                continue
            key = (info.st_dev, info.st_ino)
            if info.st_ino != inode or key in seen:
                continue
            seen.add(key)
            sizes[label] += info.st_size
        for label, size in sizes.items():
            self.peak_temporary[label] = max(self.peak_temporary[label], size)
        total = sum(sizes.values())
        self.peak_total_temporary = max(self.peak_total_temporary, total)
        if total > 6*1024**3:
            self.reason = '6 GiB tracked scratch budget exceeded'
        frames = self.frames[:]
        write_row(self.output/'state.csv', dict(elapsed_seconds=time.perf_counter()-self.started,
            stage=frames[-1][0] if frames else self.stage,
            completed=self.completed, rss_bytes=current, temporary_bytes=total,
            reason=self.reason, **self.counts))

    def _temp_call(self, original, kind, *args, **kwargs):
        result = super()._temp_call(original, kind, *args, **kwargs)
        directory = str(Path(kwargs.get('dir') or tempfile.gettempdir()).resolve())
        self.temp_locations[(kind, directory)] += 1
        return result

    def timed(self, name, function):
        def invoke(operation):
            self.check()
            if self.stop_at == name:
                self.interrupted_stage = name
                raise BenchmarkStop('Explicit cancellation probe at '+name)
            if self.fail_at == name:
                self.interrupted_stage = name
                raise OSError('Explicit failure probe at '+name)
            started = time.perf_counter()
            frame = [name, 0.0]
            self.frames.append(frame)
            self.calls[name] += 1
            try:
                return operation()
            except BaseException as error:
                if not isinstance(error, StopIteration) and not self.interrupted_stage:
                    self.interrupted_stage = name
                raise
            finally:
                elapsed = time.perf_counter()-started
                self.frames.pop()
                self.times[name] += elapsed
                self.self_times[name] += elapsed-frame[1]
                if self.frames:
                    self.frames[-1][1] += elapsed
        if name == 'source_discovery' or inspect.isgeneratorfunction(function):
            @wraps(function)
            def generator(*args, **kwargs):
                iterator = function(*args, **kwargs)
                while True:
                    try:
                        value = invoke(lambda: next(iterator))
                    except StopIteration:
                        return
                    yield value
            return generator
        @wraps(function)
        def observed(*args, **kwargs):
            return invoke(lambda: function(*args, **kwargs))
        return observed

    def instrument(self, stack):
        # Import optional renderers before observation; cold imports are recorded
        # by the controller's whole-worker wall time, not mislabeled as plotting.
        targets = {
            'telotale.storage.discovery': [('source_files','source_discovery')],
            'telotale.storage.saved_sources': [('source_folders','source_folders')],
            'telotale.storage.models': [('validate','model_validation')],
            'telotale.reports.interactive.importers': [('import_results','source_import')],
            'telotale.reports.reads.density': [('saved_read_sequence','sequence_retrieval'),('read_track_data','track_preparation')],
            'telotale.reports.reads.browser': [('read_populations','read_populations'),('reads_section','read_html')],
            'telotale.reports.overview.comparisons': [('comparison_data','aggregation'),('comparison_figures','comparison_figures')],
            'telotale.reports.barcode.length_plots': [('length_plot_sections','length_plots')],
            'telotale.reports.overview.dashboard': [('render_screen','html_construction')],
            'telotale.reports.exports.document': [('prepare_run_report','html_links')],
            'telotale.reports.exports.dashboard_workbook': [('write_dashboard_workbook','excel_generation')],
            'telotale.reports.exports.barcode_summary_pdf': [('write_barcode_summary_pdf','pdf_generation')],
            'telotale.storage.source_archive': [('pack_sources','source_archiving')],
            'telotale.storage.archive': [('pack_details','detail_archiving')],
            'plotly.io._json': [('to_json_plotly','plotly_serialization')],
        }
        for name in targets:
            importlib.import_module(name)
        super().instrument(stack)
        if getattr(self, 'basic_observation', False):
            return
        for name, entries in targets.items():
            module = sys.modules[name]
            for attribute, stage in entries:
                original = getattr(module, attribute)
                alias_patch(stack, original, self.timed(stage, original))
        from telotale.reports.interactive.importers import ResultImporter
        from telotale.storage.html_stream import TrackSpool
        from telotale.storage.track_store import TrackStore
        from plotly.graph_objects import Figure
        for cls, entries in (
            (ResultImporter, [('__init__','source_metadata'),('run','source_loading'),('read','read_import'),
                              ('density_details','density_import'),('motif_details','motif_import'),('_spill_tracks','temporary_spill')]),
            (TrackSpool, [('add','track_json_write'),('publish','html_writing')]),
            (Figure, [('__init__','plot_creation'),('add_traces','plot_traces'),('update_layout','plot_layout')]),
        ):
            for attribute, stage in entries:
                stack.enter_context(patch.object(cls, attribute, self.timed(stage, getattr(cls, attribute))))
        original_get = TrackStore.get
        reload_track = self.timed('temporary_reload', original_get)
        def get(store, position):
            self.store_gets += 1
            missing = position not in store.cache
            self.store_misses += missing
            return reload_track(store, position) if missing else original_get(store, position)
        stack.enter_context(patch.object(TrackStore, 'get', get))
        density = sys.modules['telotale.reports.reads.density']
        original_sequence = density.saved_read_sequence
        def sequence(*args, **kwargs):
            self.sequence_requests[repr(args[:3])] += 1
            return original_sequence(*args, **kwargs)
        alias_patch(stack, original_sequence, sequence)
        def opened(original):
            @wraps(original)
            def opening(file, *args, **kwargs):
                name = str(file)
                mode = args[0] if args else kwargs.get('mode','r')
                if isinstance(mode,str) and mode.startswith('r'):
                    if name.endswith('report_sources.json'):
                        self.counts['manifest_file_reads'] += 1
                    if name.endswith(('.fasta.gz','.fa.gz','.fasta','.fa')):
                        self.sequence_opens[name] += 1
                return original(file, *args, **kwargs)
            return opening
        stack.enter_context(patch.object(builtins, 'open', opened(builtins.open)))
        stack.enter_context(patch.object(io, 'open', opened(io.open)))
        original_zip, original_member = zipfile.ZipFile.__init__, zipfile.ZipFile.open
        def zip_init(archive, file, mode='r', *args, **kwargs):
            kind = ('sources' if 'source_data' in str(file) else 'details'
                    if 'report_details' in str(file) else 'workbook_or_other')
            self.counts[f'archive_open_{kind}_{mode}'] += 1
            result = original_zip(archive, file, mode, *args, **kwargs)
            if mode != 'r' and ('.summary-report-' in str(file) or str(file).endswith(('.partial.zip','.tmp'))):
                info = os.fstat(archive.fp.fileno())
                self.temporary_files.append(('results', None, Path(file), info.st_ino))
            return result
        def zip_member(archive, name, *args, **kwargs):
            member = name.filename if isinstance(name, zipfile.ZipInfo) else str(name)
            mode = args[0] if args else kwargs.get('mode','r')
            if member.endswith('report_sources.json'):
                self.counts['manifest_archive_reads' if mode == 'r' else 'manifest_archive_writes'] += 1
            return original_member(archive, name, *args, **kwargs)
        stack.enter_context(patch.object(zipfile.ZipFile, '__init__', zip_init))
        stack.enter_context(patch.object(zipfile.ZipFile, 'open', zip_member))
        original_replace = os.replace
        def replaced(source, destination):
            value = original_replace(source, destination)
            if '.summary-report-' in str(destination):
                path = Path(destination)
                self.temporary_files.append(('results', None, path, path.stat().st_ino))
            return value
        stack.enter_context(patch.object(os, 'replace', replaced))
        original_dumps = json.dumps
        serialize_figure = self.timed('figure_json_serialization', original_dumps)
        def dumps(value, *args, **kwargs):
            figure = isinstance(value, dict) and (
                ('data' in value and 'layout' in value) or
                ('filtered' in value and isinstance(value['filtered'], dict) and 'figure' in value['filtered']))
            return serialize_figure(value, *args, **kwargs) if figure else original_dumps(value, *args, **kwargs)
        stack.enter_context(patch.object(json, 'dumps', dumps))

    def save(self):
        with (self.output/'stages.csv').open('w', newline='') as stream:
            writer = csv.writer(stream)
            writer.writerow(['stage','calls_or_generator_advances','inclusive_seconds','self_seconds'])
            for name in sorted(self.times):
                writer.writerow([name,self.calls[name],self.times[name],self.self_times[name]])
        with (self.output/'temporary_locations.csv').open('w', newline='') as stream:
            writer = csv.writer(stream);writer.writerow(['kind','directory','allocations'])
            for (kind,path),count in self.temp_locations.items():writer.writerow([kind,path,count])


def encoded_bytes(value):
    return len(json.dumps(value,ensure_ascii=True,separators=(',',':')).encode())


class PayloadAudit(HTMLParser):
    """Post-run accounting; never included in report-stage timings."""
    def __init__(self):
        super().__init__(convert_charrefs=False)
        self.tag, self.attrs, self.parts = None, {}, []
        self.counts, self.passed = Counter(), set()
        self.sequences = set()

    def handle_starttag(self, tag, attrs):
        if tag in ('script','style'):
            self.tag,self.attrs,self.parts=tag,dict(attrs),[]

    def handle_data(self, data):
        if self.tag:self.parts.append(data)

    def handle_endtag(self, tag):
        if tag != self.tag:return
        text=''.join(self.parts);size=len(text.encode())
        if tag=='style':self.counts['css_bytes']+=size
        elif self.attrs.get('type')=='application/json':
            self.counts['json_script_bytes']+=size
            value=json.loads(text)
            identity=self.attrs.get('id','')
            classes=self.attrs.get('class','').split()
            if 'read-data' in classes or 'read-details' in classes:
                passed='read-data' in classes
                self.counts['metadata_passed_bytes' if passed else 'metadata_excluded_bytes']+=size
                for row in value or []:
                    if passed:self.passed.add(row['id'])
                    self.counts['metadata_passed_reads' if passed else 'metadata_excluded_reads']+=1
            elif 'read-export-data' in classes:
                self.counts['export_only_metadata_bytes']+=size
                self.counts['export_only_metadata_reads']+=len(value.get('rows',[]))
            elif identity.startswith('read-tracks-'):
                from telotale.storage.html_stream import expand_track_payload
                self.counts['compact_track_scripts']+=int('_track_payload_version' in value)
                value=expand_track_payload(value)
                group='passed' if identity[len('read-tracks-'):] in self.passed else 'excluded'
                self.counts['track_scripts']+=1
                self.counts['tracks_'+group+'_bytes']+=size
                for key,item in value.items():
                    category=('sequence' if key=='sequence' else 'density' if key=='density' else
                              'motifs' if key in ('motifs','motifs_by_method','repeat_composition') else 'other_tracks')
                    self.counts[category+'_bytes']+=encoded_bytes(item)
                self.counts['sequence_'+group+'_bytes']+=encoded_bytes(value.get('sequence'))
                sequence=value.get('sequence')
                if sequence:
                    digest=hashlib.sha256(sequence.encode()).digest()
                    if digest in self.sequences:self.counts['repeated_synthetic_sequence_bytes']+=encoded_bytes(sequence)
                    self.sequences.add(digest)
                seen=set()
                for samples in value.get('density',{}).values():
                    raw=json.dumps(samples,separators=(',',':'))
                    if raw in seen:self.counts['within_read_duplicate_density_bytes']+=len(raw.encode())
                    seen.add(raw)
                if value.get('motifs') is not None and value['motifs'] in value.get('motifs_by_method',{}).values():
                    self.counts['within_read_duplicate_motif_bytes']+=encoded_bytes(value['motifs'])
            elif 'length-population-figures' in classes:
                self.counts['plotly_population_json_bytes']+=size
                for population in value.values():
                    figure=population.get('figure',{})
                    for key in ('visdat','cur_data','attrs','source','highlight'):
                        if key in figure:
                            self.counts['plotly_legacy_metadata_compact_value_bytes']+=encoded_bytes(figure[key])
            elif isinstance(value,dict) and 'data' in value and 'layout' in value:
                self.counts['plotly_json_script_bytes']+=size
            else:self.counts['other_json_script_bytes']+=size
        else:
            self.counts['javascript_bytes']+=size
            decoder=json.JSONDecoder()
            for found in re.finditer(r'Plotly\.newPlot\s*\(',text):
                pos=found.end()
                try:
                    for number in range(4):
                        pos+=len(text[pos:])-len(text[pos:].lstrip())
                        start=pos
                        _,pos=decoder.raw_decode(text,pos)
                        if number:self.counts['plotly_inline_json_bytes']+=len(text[start:pos].encode())
                        pos+=len(text[pos:])-len(text[pos:].lstrip())
                        if number<3:
                            if text[pos]!=',':break
                            pos+=1
                except (ValueError,IndexError):
                    self.counts['dynamic_or_library_newPlot_calls']+=1
        self.tag,self.parts=None,[]


def audit_payload(path):
    parser=PayloadAudit()
    with Path(path).open(encoding='utf-8') as stream:
        for block in iter(lambda:stream.read(1024*1024),''):parser.feed(block)
    parser.close()
    values=dict(parser.counts)
    values['html_bytes']=Path(path).stat().st_size
    values['html_markup_bytes']=values['html_bytes']-sum(values.get(k,0) for k in ('json_script_bytes','javascript_bytes','css_bytes'))
    values['javascript_assets_and_glue_bytes']=values.get('javascript_bytes',0)-values.get('plotly_inline_json_bytes',0)
    return values
