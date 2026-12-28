"""Opt-in synthetic report stress tests; never search for production datasets.

Run ``python -m tests.stress_reports --help``. All fixtures/results live under an
explicit synthetic workspace, outside the repository. Metrics are written as CSV. Instrumentation observes real services, never replaces
their data/analysis with mocks. Traced timings include instrumentation overhead.
"""
from __future__ import annotations

import argparse
from collections import Counter
from contextlib import ExitStack, nullcontext
import csv
import errno
import gc
import hashlib
from html.parser import HTMLParser
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from threading import Event, Thread
import time
import traceback
import tracemalloc
from unittest.mock import patch

from telotale.reports import publication
from telotale.reports.interactive import importers
from telotale.storage import discovery, saved_sources
from telotale.storage.models import Run
from tests.synthetic_report_data import generate_fixture, file_digest, id_digest


class JsonPayloadSizes(HTMLParser):
    """Count embedded JSON bytes incrementally, including per-read track scripts."""
    def __init__(self) -> None:
        super().__init__(convert_charrefs=False)
        self.kind = None
        self.json_bytes = self.read_bytes = self.read_scripts = 0

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        attrs = dict(attrs)
        if tag == 'script' and attrs.get('type') == 'application/json':
            self.kind = 'read' if attrs.get('id', '').startswith('read-tracks-') else 'other'
            self.read_scripts += self.kind == 'read'

    def handle_endtag(self, tag: str) -> None:
        if tag == 'script':
            self.kind = None

    def handle_data(self, data: str) -> None:
        if self.kind:
            size = len(data.encode('utf-8'))
            self.json_bytes += size
            self.read_bytes += size if self.kind == 'read' else 0


def payload_sizes(path: Path) -> dict[str, int]:
    parser = JsonPayloadSizes()
    with path.open(encoding='utf-8') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), ''):
            parser.feed(block)
    parser.close()
    return dict(html_bytes=path.stat().st_size, embedded_json_bytes=parser.json_bytes,
                embedded_read_bytes=parser.read_bytes, embedded_read_scripts=parser.read_scripts)


def rss_bytes() -> int:
    """Linux process RSS; no extra performance dependency is needed."""
    with open('/proc/self/status') as stream:
        for line in stream:
            if line.startswith('VmRSS:'):
                return int(line.split()[1]) * 1024
    return 0


class ReportMeasurements:
    """Observe discovery/IO boundaries and sample live anonymous scratch files."""
    def __init__(self, results: Path, max_rss_gib: float) -> None:
        self.results = results
        self.max_rss = int(max_rss_gib * 1024**3)
        self.counts = Counter()
        self.temporary_files = []
        self.peak_temporary = Counter()
        self.peak_rss = 0
        self.limit_exceeded = False
        self.stop = Event()
        self.stage_started = self.dashboard_seconds = None
        self.original_walk = os.walk

    def check(self) -> None:
        if self.limit_exceeded:
            raise MemoryError('Synthetic stress worker exceeded its explicit RSS safety limit')

    def progress(self, message: str) -> None:
        self.check()
        if 'building charts and HTML' in message:
            self.stage_started = time.perf_counter()
        if 'Dashboard: HTML saved' in message and self.stage_started is not None:
            self.dashboard_seconds = time.perf_counter() - self.stage_started
        if ('barcode loading' in message or 'Dashboard: operation:' in message
                or 'saved data loaded' in message or 'HTML saved' in message):
            print(message, flush=True)

    def _sample(self):
        while not self.stop.wait(.25):
            current = rss_bytes()
            self.peak_rss = max(self.peak_rss, current)
            self.limit_exceeded |= current > self.max_rss
            sizes = Counter()
            inodes = set()
            for label, handle, path, inode in list(self.temporary_files):
                try:
                    info = os.fstat(handle.fileno()) if handle is not None else path.stat()
                except (OSError, ValueError):
                    continue
                key = (info.st_dev, info.st_ino)
                if info.st_ino != inode or key in inodes:
                    continue
                inodes.add(key)
                sizes[label] += info.st_size
            for label, size in sizes.items():
                self.peak_temporary[label] = max(self.peak_temporary[label], size)

    def _temp_call(self, original, kind, *args, **kwargs):
        value = original(*args, **kwargs)
        directory = Path(kwargs.get('dir') or tempfile.gettempdir()).resolve()
        label = 'processing' if directory.is_relative_to(self.results.parent / 'processing') else (
            'results' if directory.is_relative_to(self.results) else 'system_tmp')
        if kind == 'file':
            self.temporary_files.append((label, value, None, os.fstat(value.fileno()).st_ino))
        else:
            descriptor, name = value
            self.temporary_files.append((label, None, Path(name), os.fstat(descriptor).st_ino))
        self.counts['temporary_allocations_' + label] += 1
        return value

    def instrument(self, stack: ExitStack) -> None:
        def counted(name, function):
            def observe(*args, **kwargs):
                self.counts[name] += 1
                return function(*args, **kwargs)
            return observe
        # Replace existing imported aliases as well as their defining module.
        # Calls, values and generators remain the original implementation.
        targets = [(discovery.source_files, 'source_files_calls'),
                   (saved_sources.source_folders, 'source_folders_calls')]
        for original, name in targets:
            wrapper = counted(name, original)
            for module_name, module in list(sys.modules.items()):
                if not module_name.startswith('telotale.') or module is None:
                    continue
                for attribute, value in list(vars(module).items()):
                    if value is original:
                        stack.enter_context(patch.object(module, attribute, wrapper))
        original_files = importers.ResultImporter.files
        def files(importer, *args, **kwargs):
            self.counts['importer_files_calls'] += 1
            self.counts['importer_index_builds'] += getattr(importer, '_file_index', None) is None
            return original_files(importer, *args, **kwargs)
        stack.enter_context(patch.object(importers.ResultImporter, 'files', files))
        def walk(*args, **kwargs):
            self.counts['os_walk_calls'] += 1
            for entry in self.original_walk(*args, **kwargs):
                self.counts['walk_directories_visited'] += 1
                self.counts['walk_files_seen'] += len(entry[2])
                yield entry
        stack.enter_context(patch('os.walk', walk))
        stack.enter_context(patch('os.scandir', counted('scandir_calls', os.scandir)))
        original_rglob = Path.rglob
        def rglob(path, *args, **kwargs):
            self.counts['path_rglob_calls'] += 1
            return original_rglob(path, *args, **kwargs)
        stack.enter_context(patch.object(Path, 'rglob', rglob))
        for name, kind in [('TemporaryFile', 'file'), ('mkstemp', 'named')]:
            original = getattr(tempfile, name)
            def allocate(*args, _original=original, _kind=kind, **kwargs):
                return self._temp_call(_original, _kind, *args, **kwargs)
            stack.enter_context(patch.object(tempfile, name, allocate))
        thread = Thread(target=self._sample, daemon=True)
        thread.start()
        stack.callback(thread.join)
        stack.callback(self.stop.set)


def run_snapshot(run: Run, expected: dict[str, dict[str, str]]) -> str:
    """Check selected original IDs and fingerprint all imported scientific calls."""
    digest = hashlib.sha256()
    for barcode in run.barcodes:
        expected_barcode = expected[barcode.label]
        ids = {read.id: read.original_id for read in barcode.reads}
        selected = barcode.metrics['filtered_length_records']
        if selected.status != 'available':
            raise AssertionError(f'{barcode.label}: filtered population unavailable')
        actual_ids = [ids[record['read_id']] for record in selected.value]
        assert id_digest(actual_ids) == expected_barcode['selected_sha256'], barcode.label
        assert len(actual_ids) == int(expected_barcode['selected']), barcode.label
        assert len(barcode.reads) == int(expected_barcode['records']), barcode.label
        for read in barcode.reads:
            calls = [(method, key, fact.status, fact.value) for method, values in sorted(read.calls.items())
                     for key, fact in sorted(values.items()) if key in {'reported_length', 'interval'}]
            digest.update(repr((read.original_id, read.metrics['read_length'].value, calls)).encode())
    return digest.hexdigest()


def private_tmp() -> dict[str, int | bool]:
    """Fill only a private mount namespace, never the system-wide /tmp."""
    parent_namespace = os.environ.get('TELOTALE_STRESS_PARENT_MOUNT')
    current = os.readlink('/proc/self/ns/mnt')
    parent_pid = os.environ.get('TELOTALE_STRESS_PARENT_PID')
    if not parent_namespace or current == parent_namespace or not parent_pid:
        raise RuntimeError('Refusing to mount /tmp outside an isolated namespace')
    if os.readlink(f'/proc/{int(parent_pid)}/ns/mnt') != parent_namespace:
        raise RuntimeError('Private mount parent no longer matches the waiting controller')
    subprocess.run(['mount', '--make-rprivate', '/'], check=True)
    subprocess.run(['mount', '-t', 'tmpfs', '-o', 'size=16m,mode=1777',
                    'telotale-synthetic-stress', '/tmp'], check=True)
    tempfile.tempdir = '/tmp'
    filler = Path('/tmp/synthetic-pressure.bin')
    with filler.open('wb') as stream:
        stream.write(b'0' * (14 * 1024**2))
    failed = False
    try:
        with tempfile.TemporaryFile(dir='/tmp') as stream:
            for _ in range(32):
                stream.write(b'0' * 1024**2)
            stream.flush()
    except OSError as error:
        if error.errno != errno.ENOSPC:
            raise
        failed = True
    if not failed:
        raise AssertionError('Small /tmp control failed to reproduce ENOSPC')
    stat = os.statvfs('/tmp')
    return dict(tmp_capacity_bytes=stat.f_blocks*stat.f_frsize,
                tmp_available_bytes=stat.f_bavail*stat.f_frsize, tmp_enospc_control=True)


def _validate_exports(output: Path, fixture: Path, expected: dict[str, dict],
                      workbook_name: str = 'nanotel_results.xlsx') -> None:
    """Verify retained native bytes and all Excel read IDs/lengths/filter statuses."""
    from openpyxl import load_workbook
    sources = {p.name: p for p in discovery.source_files(output / 'results', '*.csv')}
    original_sources = fixture / 'results' / 'nanotel'
    book = load_workbook(output / 'results' / workbook_name, read_only=True, data_only=True)
    try:
        for barcode, control in expected.items():
            summary_name = f'{barcode}_summary.csv'
            filtered_name = f'filtered_summary{barcode.upper()}.csv'
            for name, key in [(summary_name, 'summary_sha256'), (filtered_name, 'filtered_sha256')]:
                assert file_digest(sources[name]) == control[key], name
            with (original_sources / barcode / summary_name).open() as rows:
                raw = {row['sequence_ID']: row for row in csv.DictReader(rows)}
            with (original_sources / filtered_name).open() as rows:
                passed = {row['read_id'] for row in csv.DictReader(rows)}
            records = iter(book[barcode].values)
            headers = next(records)
            seen, actual_passed = set(), set()
            for values in records:
                row = dict(zip(headers, values))
                identifier = row['Read ID']
                assert identifier not in seen and identifier in raw, (barcode, identifier)
                seen.add(identifier)
                source = raw[identifier]
                for title, field, scale in [
                    ('Total read length (kb)', 'sequence_length', 1000),
                    ('Canonical telomere length (kb)', 'Telomere_length', 1000),
                    ('Telomere length including mismatch (kb)', 'Telomere_length_mismatch', 1000),
                    ('Canonical repeat density (%)', 'telo_density', 1),
                    ('Repeat density including mismatch (%)', 'telo_density_mismatch', 1),
                ]:
                    if source[field] == 'NA':
                        assert row[title] == 'Unavailable', (barcode, identifier, title)
                    else:
                        assert abs(row[title] - float(source[field])/scale) < 1e-9, (barcode, identifier, title)
                if row['Filtration status'] == 'Passed':
                    actual_passed.add(identifier)
            assert seen == set(raw), barcode
            assert actual_passed == passed, barcode
    finally:
        book.close()
    pdf = output / 'results' / 'barcode_summary.pdf'
    with pdf.open('rb') as stream:
        assert stream.read(5) == b'%PDF-'



def temporal_python_peak(records, python_allocators: set[int]) -> int:
    """Reconstruct peak live Python bytes at profiler snapshot boundaries.

    Intervals come from the profiler, not from model-size estimates. Native
    allocator records are excluded; short-lived allocations between snapshots
    are covered by the separate exact tracked-heap peak, not this sampled value.
    """
    changes = Counter()
    for record in records:
        if record.allocator not in python_allocators:
            continue
        for interval in record.intervals:
            changes[interval.allocated_before_snapshot] += interval.n_bytes
            if interval.deallocated_before_snapshot is not None:
                changes[interval.deallocated_before_snapshot] -= interval.n_bytes
    current = peak = 0
    for _, change in sorted(changes.items()):
        current += change
        peak = max(peak, current)
    return peak


def run_report(fixture: Path, output: Path, *, max_rss_gib: float, pressure: bool, memory_profiler: str = 'tracemalloc') -> dict[str, object]:
    """Publish a real Full report on a fresh hardlinked synthetic fixture copy."""
    if sys.platform != 'linux':
        raise RuntimeError('This RSS and private-/tmp harness requires Linux; run inside WSL/Ubuntu.')
    import resource  # Linux-only OS peak RSS, after the platform guard.
    if output.exists():
        raise FileExistsError(f'Refusing to replace benchmark output: {output}')
    with (fixture / 'fixture.csv').open() as stream:
        info = next(csv.DictReader(stream))
    with (fixture / 'expected.csv').open() as stream:
        expected = {row['barcode']: row for row in csv.DictReader(stream)}
    started = time.perf_counter()
    tmp_info = private_tmp() if pressure else {}
    output.mkdir(parents=True)
    # Only this explicitly generated fixture is cloned. Publication can unlink/
    # move its copies while original scientific source bytes stay unchanged.
    copy_started = time.perf_counter()
    shutil.copytree(fixture / 'results', output / 'results', copy_function=os.link)
    clone_seconds = time.perf_counter() - copy_started
    results = output / 'results'
    measurements = ReportMeasurements(results, max_rss_gib)
    metrics = dict(info, scenario='C' if pressure else info['scenario'], synthetic_only=True,
        python_version=sys.version.split()[0], platform=sys.platform, fixture=str(fixture),
        clone_seconds=clone_seconds, rss_limit_bytes=measurements.max_rss,
        sampling_interval_seconds=.25, memory_profiler=memory_profiler, **tmp_info)
    original_import = publication.import_results
    loaded = []
    before = []
    def observe_import(*args, **kwargs):
        run = original_import(*args, **kwargs)
        before.append(run_snapshot(run, expected))
        loaded.append(run)
        return run
    memory_context = nullcontext()
    profile_path = output / 'allocations.bin'
    if memory_profiler == 'memray':
        import memray
        memory_context = memray.Tracker(profile_path, trace_python_allocators=True,
                                        memory_interval_ms=250)
        metrics['memory_profiler_version'] = memray.__version__
    else:
        tracemalloc.start(1)
        metrics['tracemalloc_frames'] = 1
    report_started = time.perf_counter()
    try:
        with memory_context, ExitStack() as stack:
            measurements.instrument(stack)
            stack.enter_context(patch.object(publication, 'import_results', observe_import))
            dashboard = publication.publish_run_report(results, results / 'nanotel',
                progress=measurements.progress, check_cancelled=measurements.check)
            assert len(loaded) == 1
            assert run_snapshot(loaded[0], expected) == before[0], 'Imported scientific calls changed during publication'
        metrics['report_processing_seconds'] = time.perf_counter() - report_started
        if tracemalloc.is_tracing():
            metrics['peak_python_bytes'] = tracemalloc.get_traced_memory()[1]
            tracemalloc.stop()
        metrics['dashboard_generation_seconds'] = measurements.dashboard_seconds
        metrics.update(payload_sizes(dashboard))
        assert metrics['embedded_read_scripts'] == int(info['records']), 'Missing filtered/unfiltered read payloads'
        _validate_exports(output, fixture, expected)
        for barcode, control in expected.items():
            assert file_digest(fixture / 'results/nanotel' / barcode / f'{barcode}_summary.csv') == control['summary_sha256']
            assert file_digest(fixture / 'results/nanotel' / f'filtered_summary{barcode.upper()}.csv') == control['filtered_sha256']
        assert not list((output / 'processing/report_temp').iterdir()), 'Scratch files were not cleaned'
        if pressure:
            assert measurements.peak_temporary['processing'] > 16 * 1024**2
            assert measurements.peak_temporary['system_tmp'] < metrics['tmp_available_bytes']
        metrics['scientific_sources_unchanged'] = True
        metrics['selected_ids_unchanged'] = True
        metrics['all_excel_reads_validated'] = int(info['records'])
        metrics['status'] = 'passed'
    except BaseException as error:
        metrics.update(status='failed', error_type=type(error).__name__, error=str(error),
            report_processing_seconds=time.perf_counter()-report_started,
            peak_python_bytes=tracemalloc.get_traced_memory()[1] if tracemalloc.is_tracing() else None)
        traceback.print_exc()
    finally:
        if tracemalloc.is_tracing():
            tracemalloc.stop()
        metrics.update(measurements.counts)
        metrics.update({f'peak_temporary_{key}_bytes': value for key, value in measurements.peak_temporary.items()})
        metrics['peak_rss_sampled_bytes'] = measurements.peak_rss
        metrics['peak_rss_os_bytes'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024
        if memory_profiler == 'memray' and profile_path.is_file():
            loaded.clear()
            gc.collect()
            analysis_started = time.perf_counter()
            with memray.FileReader(profile_path) as reader:
                metrics['peak_tracked_heap_bytes'] = reader.metadata.peak_memory
                records = reader.get_temporal_allocation_records()
                metrics['peak_python_sampled_bytes'] = temporal_python_peak(records, {
                    memray.AllocatorType.PYMALLOC_MALLOC, memray.AllocatorType.PYMALLOC_CALLOC,
                    memray.AllocatorType.PYMALLOC_REALLOC})
            metrics['allocation_profile_bytes'] = profile_path.stat().st_size
            metrics['profile_analysis_seconds'] = time.perf_counter() - analysis_started
        metrics['total_processing_seconds'] = time.perf_counter() - started
        with (output / 'metrics.csv').open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(metrics)); writer.writeheader(); writer.writerow(metrics)
        print('SYNTHETIC METRICS', metrics, flush=True)
    return metrics


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    generate = commands.add_parser('generate', help='Generate synthetic saved-report sources with real native calls/filtering')
    generate.add_argument('scenario', choices=['A', 'B'])
    generate.add_argument('destination', type=Path)
    generate.add_argument('--records', type=int, help='Override only for harness development; not the required scale run')
    generate.add_argument('--templates', type=int, default=96)
    run = commands.add_parser('run', help='Measure actual report publication and verify every Excel read')
    run.add_argument('fixture', type=Path)
    run.add_argument('output', type=Path)
    run.add_argument('--max-rss-gib', type=float, default=5)
    run.add_argument('--memory-profiler', choices=['tracemalloc', 'memray'], default='tracemalloc',
                     help='memray is an optional Linux test-environment dependency')
    run.add_argument('--private-tmp', action='store_true', help='Linux private mount namespace: 16 MiB /tmp, 2 MiB initially free')
    args = parser.parse_args()
    if args.command == 'generate':
        print(generate_fixture(args.destination.resolve(), args.scenario,
            records=args.records, template_count=args.templates), flush=True)
        return
    if args.private_tmp and sys.platform != 'linux':
        parser.error('--private-tmp requires Linux/WSL mount namespaces')
    if args.private_tmp and 'TELOTALE_STRESS_PARENT_MOUNT' not in os.environ:
        env = dict(os.environ, TELOTALE_STRESS_PARENT_MOUNT=os.readlink('/proc/self/ns/mnt'),
                   TELOTALE_STRESS_PARENT_PID=str(os.getpid()))
        result = subprocess.run(['unshare', '--mount', '--fork', sys.executable,
            '-m', 'tests.stress_reports', *sys.argv[1:]], env=env)
        raise SystemExit(result.returncode)
    result = run_report(args.fixture.resolve(), args.output.resolve(),
        max_rss_gib=args.max_rss_gib, pressure=args.private_tmp, memory_profiler=args.memory_profiler)
    if result['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
