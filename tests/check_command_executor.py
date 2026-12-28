"""Subprocess ownership, cancellation and bounded-output regression tests."""
from collections import deque
import ctypes
import hashlib
import io
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import time
import tracemalloc
import unittest
from unittest.mock import patch

from telotale.application.events import encode_event, PipelineEvent, EventKind
from telotale.infrastructure.external_tools.commands import CommandExecutor
from telotale.infrastructure.external_tools.shell import format_command
from telotale.infrastructure.system.cancellation import WorkflowCancelled


class RecordingLogger:
    """Count live notifications without accidentally retaining the stress stream."""
    def __init__(self, directory):
        self.log_file_path = Path(directory) / 'workflow.log'
        self.history = []
        self.lines = deque(maxlen=8)
        self.line_count = self.max_line_length = 0
        self.events = []
        self.event_error = None

    def register_command(self, *args, **kwargs):
        self.history.append({'status': 'running', 'updates': 0})
        return len(self.history) - 1

    def _mark(self, index, status, **kwargs):
        self.history[index].update(status=status, **kwargs)
        self.history[index]['updates'] += 1

    def mark_command_success(self, index, **kwargs): self._mark(index, 'success', **kwargs)
    def mark_command_failed(self, index, error, **kwargs): self._mark(index, 'failed', error=error, **kwargs)
    def mark_command_cancelled(self, index): self._mark(index, 'cancelled')
    def info(self, line, **kwargs):
        self.line_count += 1
        self.max_line_length = max(self.max_line_length, len(line))
        self.lines.append(line)
    def warning(self, line): self.lines.append(line)
    def event(self, event):
        if self.event_error:
            raise self.event_error
        self.events.append(event)


def process_alive(pid):
    """Inspect the OS, rather than trusting executor flags or mocked handles."""
    if os.name == 'nt':
        from ctypes import wintypes
        api = ctypes.WinDLL('kernel32', use_last_error=True)
        api.OpenProcess.argtypes = [wintypes.DWORD, wintypes.BOOL, wintypes.DWORD]
        api.OpenProcess.restype = wintypes.HANDLE
        api.WaitForSingleObject.argtypes = [wintypes.HANDLE, wintypes.DWORD]
        api.CloseHandle.argtypes = [wintypes.HANDLE]
        handle = api.OpenProcess(0x100000, False, pid)
        if not handle:
            return False
        try:
            return api.WaitForSingleObject(handle, 0) == 258
        finally:
            api.CloseHandle(handle)
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    status = Path(f'/proc/{pid}/stat')
    return not status.exists() or status.read_text().split(') ', 1)[1][0] != 'Z'


class CommandExecutorChecks(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix='telotale-process-tests-')
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.logger = RecordingLogger(self.root)
        self.executor = CommandExecutor(self.logger, output_tail_bytes=4096,
                                        output_tail_lines=40, cleanup_timeout=0.2)
        self.processes = []
        original = self.executor.popen
        def start(*args, **kwargs):
            process = original(*args, **kwargs)
            self.processes.append(process)
            return process
        self.executor.popen = start
        self.addCleanup(self.emergency_cleanup)

    def emergency_cleanup(self):
        for process in reversed(self.processes):
            if process.poll() is None:
                self.executor._terminate_tree(process)
                process.wait(timeout=3)

    def command(self, script):
        return format_command([sys.executable, '-u', '-c', script])

    def assert_reaped(self, *extra_pids):
        pids = [process.pid for process in self.processes] + list(extra_pids)
        deadline = time.monotonic() + 2
        while any(process_alive(pid) for pid in pids) and time.monotonic() < deadline:
            time.sleep(0.01)
        self.assertTrue(self.processes, 'The test must actually start a process')
        for pid in pids:
            self.assertFalse(process_alive(pid), f'Owned process {pid} is still active')
        for process in self.processes:
            self.assertIsNotNone(process.poll())
            watcher = getattr(process, '_telotale_watcher', None)
            self.assertTrue(watcher is None or not watcher.is_alive())
            for stream in (process.stdin, process.stdout, process.stderr):
                self.assertTrue(stream is None or stream.closed)
        self.assertEqual(self.logger.history[-1]['updates'], 1)

    def test_invalid_limits_cannot_disable_the_memory_or_wait_bound(self):
        for options in ({'output_tail_bytes': 0}, {'output_tail_bytes': 0.5},
                        {'output_tail_lines': 0}, {'output_tail_lines': 0.5},
                        {'cleanup_timeout': float('inf')}, {'cleanup_timeout': float('nan')}):
            with self.subTest(options=options), self.assertRaises(ValueError):
                CommandExecutor(self.logger, **options)

    def test_success_preserves_small_captures_and_full_logs(self):
        result = self.executor.execute(self.command("import sys;print('out');print('err',file=sys.stderr)"), capture_output=True)
        self.assertEqual((result.returncode, result.stdout, result.stderr), (0, 'out\n', 'err\n'))
        self.assertFalse(result.stdout_truncated)
        self.assertEqual(result.stdout_log_path.read_bytes(), b'out\r\n' if os.name == 'nt' else b'out\n')
        self.assertTrue(result.stderr_log_path.is_file())
        self.assertTrue(result.stdout_log_path.is_relative_to(self.root / 'commands'))
        self.assert_reaped()

    def test_uncaptured_console_output_remains_visible_and_logged(self):
        console = io.StringIO()
        with patch('sys.stdout', console):
            result = self.executor.execute(self.command("print('visible')"))
        self.assertEqual(console.getvalue().replace('\r\n', '\n'), 'visible\n')
        self.assertIsNone(result.stdout)
        self.assertIn('visible', result.stdout_log_path.read_text())
        self.assert_reaped()

    def test_run_process_explicit_pipe_remains_a_capture(self):
        result = self.executor.run_process([sys.executable, '-c', "print('captured')"],
                                           stdout=subprocess.PIPE, text=True)
        self.assertEqual(result.stdout, 'captured\n')
        self.logger.history.append({'updates': 1})
        self.assert_reaped()

    def test_retry_cleans_each_attempt_and_preserves_history(self):
        counter = self.root / 'attempt'
        script = ("from pathlib import Path;"
                  f"p=Path({str(counter)!r});n=int(p.read_text())+1 if p.exists() else 1;"
                  "p.write_text(str(n));print(n);raise SystemExit(0 if n==3 else 7)")
        result = self.executor.execute_with_retry(self.command(script), capture_output=True)
        self.assertEqual(result.stdout.strip(), '3')
        self.assertEqual([entry['status'] for entry in self.logger.history], ['failed', 'failed', 'success'])
        self.assertTrue(all(entry['updates'] == 1 for entry in self.logger.history))
        self.assert_reaped()

    def test_execute_safe_returns_existing_failure_shape(self):
        self.assertEqual(self.executor.execute_safe(self.command('raise SystemExit(5)')), (False, None))
        self.assert_reaped()

    def test_nonzero_preserves_exit_code_error_tail_and_logs(self):
        with self.assertRaises(subprocess.CalledProcessError) as caught:
            self.executor.execute(self.command("import sys;print('diagnostic');print('failure',file=sys.stderr);sys.exit(7)"), capture_output=True)
        self.assertEqual(caught.exception.returncode, 7)
        self.assertIn('failure', caught.exception.stderr)
        self.assertTrue(caught.exception.stderr_log_path.is_file())
        self.assertEqual(self.logger.history[-1]['status'], 'failed')
        self.assert_reaped()

    def test_nonzero_without_check_returns_code_and_records_failure(self):
        result = self.executor.execute(self.command('raise SystemExit(9)'), check=False)
        self.assertEqual(result.returncode, 9)
        self.assertEqual(self.logger.history[-1]['status'], 'failed')
        self.assert_reaped()

    def test_processing_exception_stops_parent_and_grandchild(self):
        pid_file = self.root / 'child.pid'
        script = ("import subprocess,sys,time;from pathlib import Path;"
                  "p=subprocess.Popen([sys.executable,'-c','import time;time.sleep(120)']);"
                  f"Path({str(pid_file)!r}).write_text(str(p.pid));print('ready',flush=True);time.sleep(120)")
        failure = ValueError('output transform failed')
        def transform(line): raise failure
        with self.assertRaises(ValueError) as caught:
            self.executor.execute(self.command(script), stream_output=True, gui_output_transform=transform)
        self.assertIs(caught.exception, failure)
        self.assertIn('ready', caught.exception.stdout_log_path.read_text())
        self.assertEqual(self.logger.history[-1]['status'], 'failed')
        self.assert_reaped(int(pid_file.read_text()))

    def test_callback_exception_is_propagated_and_child_reaped(self):
        event = encode_event(PipelineEvent(EventKind.PROGRESS, stage='test', completed=1, total=2))
        self.logger.event_error = RuntimeError('event callback failed')
        with self.assertRaisesRegex(RuntimeError, 'event callback failed'):
            self.executor.execute(self.command(f"import time;print({event!r},flush=True);time.sleep(120)"), stream_output=True)
        self.assert_reaped()

    def test_decode_exception_keeps_raw_log_and_reaps_child(self):
        with patch('locale.getpreferredencoding', return_value='utf-8'):
            with self.assertRaises(UnicodeDecodeError) as caught:
                self.executor.execute(self.command("import os,time;os.write(1,b'\\xff\\n');time.sleep(120)"), stream_output=True)
        self.assertTrue(caught.exception.stdout_log_path.read_bytes().startswith(b'\xff\n'))
        self.assert_reaped()

    def test_keyboard_interrupt_also_cleans_up(self):
        def transform(line): raise KeyboardInterrupt()
        with self.assertRaises(KeyboardInterrupt):
            self.executor.execute(self.command("import time;print('ready',flush=True);time.sleep(120)"),
                                  stream_output=True, gui_output_transform=transform)
        self.assert_reaped()

    def test_silent_command_cancellation(self):
        ready = self.root / 'ready'
        self.executor.stop_callback = ready.exists
        with self.assertRaises(WorkflowCancelled):
            self.executor.execute(self.command(f"from pathlib import Path;import time;Path({str(ready)!r}).touch();time.sleep(120)"), stream_output=True)
        self.assertEqual(self.logger.history[-1]['status'], 'cancelled')
        self.assert_reaped()

    def test_pipeline_failure_stops_every_stage(self):
        with self.assertRaises(subprocess.CalledProcessError) as caught:
            self.executor.execute_pipeline([[sys.executable, '-c', 'import time;time.sleep(120)'],
                                            [sys.executable, '-c', "import sys;print('stage failed',file=sys.stderr);sys.exit(6)"]])
        self.assertEqual(caught.exception.returncode, 6)
        self.assertIn('stage failed', caught.exception.stderr)
        self.assertEqual(len(caught.exception.stderr_log_paths), 2)
        self.assert_reaped()

    def test_pipeline_callback_error_does_not_disappear_in_reader_thread(self):
        def output_filter(line): raise ValueError('pipeline callback failed')
        with self.assertRaisesRegex(ValueError, 'pipeline callback failed'):
            self.executor.execute_pipeline([[sys.executable, '-u', '-c', "import sys,time;print('ready',file=sys.stderr,flush=True);time.sleep(120)"],
                                            [sys.executable, '-c', 'import time;time.sleep(120)']], gui_output_filter=output_filter)
        self.assert_reaped()

    def test_partial_pipeline_launch_failure_cleans_up_started_stage(self):
        with self.assertRaises(OSError):
            self.executor.execute_pipeline([[sys.executable, '-c', 'import time;time.sleep(120)'],
                                            [str(self.root / 'missing-program')]])
        self.assert_reaped()

    def test_pipeline_cancellation_cleans_up_every_stage(self):
        ready = self.root / 'ready'
        self.executor.stop_callback = ready.exists
        with self.assertRaises(WorkflowCancelled):
            self.executor.execute_pipeline([[sys.executable, '-c', f"from pathlib import Path;import time;Path({str(ready)!r}).touch();time.sleep(120)"],
                                            [sys.executable, '-c', 'import time;time.sleep(120)']])
        self.assert_reaped()

    def test_graceful_stop_has_bounded_kill_fallback(self):
        script = ("import signal,time;signal.signal(signal.SIGINT,signal.SIG_IGN);"
                  "signal.signal(getattr(signal,'SIGBREAK',signal.SIGTERM),signal.SIG_IGN);"
                  "print('ready',flush=True);time.sleep(120)")
        def transform(line): raise ValueError('stop')
        started = time.monotonic()
        with self.assertRaises(ValueError):
            self.executor.execute(self.command(script), stream_output=True, gui_output_transform=transform)
        self.assertLess(time.monotonic() - started, 4)
        self.assert_reaped()

    def test_normal_parent_exit_does_not_leave_background_child(self):
        pid_file = self.root / 'child.pid'
        script = ("import subprocess,sys;from pathlib import Path;"
                  "p=subprocess.Popen([sys.executable,'-c','import time;time.sleep(120)']);"
                  f"Path({str(pid_file)!r}).write_text(str(p.pid))")
        self.executor.execute(self.command(script), capture_output=True)
        self.assert_reaped(int(pid_file.read_text()))

    def test_exited_parent_with_writing_child_does_not_keep_log_drain_alive(self):
        child = "import os,time;block=b'x'*65536;exec('while True: os.write(1,block);time.sleep(0.001)')"
        pid_file = self.root / 'child.pid'
        script = ("import subprocess,sys;from pathlib import Path;"
                  f"p=subprocess.Popen([sys.executable,'-c',{child!r}]);"
                  f"Path({str(pid_file)!r}).write_text(str(p.pid))")
        started = time.monotonic()
        self.executor.execute(self.command(script), capture_output=True)
        self.assertLess(time.monotonic() - started, 4)
        self.assert_reaped(int(pid_file.read_text()))

    def test_timeout_stops_process(self):
        with self.assertRaises(subprocess.TimeoutExpired):
            self.executor.run_process([sys.executable, '-c', 'import time;time.sleep(120)'], capture_output=True, timeout=0.2)
        # run_process intentionally has no command-history registration.
        self.logger.history.append({'updates': 1})
        self.assert_reaped()

    def test_streaming_still_delivers_live_lines_and_events(self):
        event = encode_event(PipelineEvent(EventKind.PROGRESS, stage='test', completed=1, total=2))
        result = self.executor.execute(self.command(f"print('first');print({event!r});print('last')"),
                                       stream_output=True, gui_output_transform=lambda line: line.upper())
        self.assertIsNone(result.stdout)
        self.assertEqual(len(self.logger.events), 1)
        self.assertTrue(any('last' in line for line in self.logger.lines))
        self.assertIn(event, result.stdout_log_path.read_text())
        self.assert_reaped()

    def test_hundreds_of_thousands_of_stdout_and_stderr_lines_use_bounded_memory(self):
        script = ("import os,threading;block=b'x'*78+b'\\n';block*=100;"
                  "write=lambda fd,last:([os.write(fd,block) for _ in range(3000)],os.write(fd,last));"
                  "t=threading.Thread(target=write,args=(2,b'LAST STDERR\\n'));t.start();"
                  "write(1,b'LAST STDOUT\\n');t.join()")
        tracemalloc.start()
        try:
            result = self.executor.execute(self.command(script), capture_output=True)
            peak = tracemalloc.get_traced_memory()[1]
        finally:
            tracemalloc.stop()
        self.assertLess(peak, 6 * 1024 * 1024)
        for name in ('stdout', 'stderr'):
            text = getattr(result, name)
            self.assertLessEqual(len(text.encode()), 4096)
            self.assertLessEqual(len(text.splitlines()), 40)
            self.assertTrue(getattr(result, name + '_truncated'))
            self.assertIn('LAST ' + name.upper(), text)
            path = getattr(result, name + '_log_path')
            last = ('LAST ' + name.upper() + '\n').encode()
            self.assertEqual(path.stat().st_size, 79 * 100 * 3000 + len(last))
            expected = hashlib.sha256()
            for _ in range(3000): expected.update((b'x' * 78 + b'\n') * 100)
            expected.update(last)
            actual = hashlib.sha256()
            with path.open('rb') as stream:
                for chunk in iter(lambda: stream.read(65536), b''): actual.update(chunk)
            self.assertEqual(actual.digest(), expected.digest())
        print(f'Bounded dual-stream capture: 600,002 lines, {peak:,} peak Python bytes; complete log hashes match.')
        self.assert_reaped()

    def test_unterminated_output_is_bounded_and_live(self):
        script = "import os;block=b'x'*65536;[os.write(1,block) for _ in range(320)]"
        tracemalloc.start()
        try:
            result = self.executor.execute(self.command(script), stream_output=True)
            peak = tracemalloc.get_traced_memory()[1]
        finally:
            tracemalloc.stop()
        self.assertLess(peak, 6 * 1024 * 1024)
        self.assertLessEqual(self.logger.max_line_length, 8192 + 4)
        self.assertGreater(self.logger.line_count, 1000)
        self.assertEqual(result.stdout_log_path.stat().st_size, 65536 * 320)
        self.assertTrue(result.stdout_truncated)
        self.assert_reaped()

    def test_large_pipeline_data_is_passed_directly_without_capture(self):
        producer = "import os;block=b'x'*65536;[os.write(1,block) for _ in range(512)]"
        consumer = "import sys;size=sum(len(c) for c in iter(lambda:sys.stdin.buffer.read(65536),b''));print(size)"
        tracemalloc.start()
        try:
            result = self.executor.execute_pipeline([[sys.executable, '-c', producer], [sys.executable, '-c', consumer]])
            peak = tracemalloc.get_traced_memory()[1]
        finally:
            tracemalloc.stop()
        self.assertLess(peak, 6 * 1024 * 1024)
        self.assertEqual(int(result.stdout_log_path.read_text()), 65536 * 512)
        self.assertIsNone(result.output_logs[0]['stdout'])
        self.assertLess(sum(path.stat().st_size for path in result.stdout_log_path.parent.iterdir()), 1000)
        self.assert_reaped()

    def test_live_callback_can_acknowledge_running_child(self):
        ack = self.root / 'ack'
        script = ("from pathlib import Path;import time;print('ready',flush=True);"
                  f"ack=Path({str(ack)!r});deadline=time.monotonic()+3;"
                  "exec('while not ack.exists() and time.monotonic()<deadline: time.sleep(0.01)');"
                  "print('acknowledged' if ack.exists() else 'timed out');raise SystemExit(0 if ack.exists() else 8)")
        def transform(line):
            if line == 'ready': ack.touch()
            return line
        self.executor.execute(self.command(script), stream_output=True, gui_output_transform=transform)
        self.assertTrue(ack.is_file())
        self.assert_reaped()

    def test_binary_run_process_preserves_small_capture_bytes(self):
        result = self.executor.run_process([sys.executable, '-c', "import os;os.write(1,b'\\xff\\x00');os.write(2,b'\\xfe')"], capture_output=True)
        self.assertEqual(result.stdout, b'\xff\x00')
        self.assertEqual(result.stderr, b'\xfe')
        self.logger.history.append({'updates': 1})
        self.assert_reaped()

    def test_pipeline_large_diagnostics_are_complete_and_error_tail_is_bounded(self):
        producer = "import os;block=(b'a'*78+b'\\n')*100;[os.write(2,block) for _ in range(2000)];os.write(1,b'data')"
        consumer = "import os,sys;sys.stdin.buffer.read();block=(b'b'*78+b'\\n')*100;[os.write(2,block) for _ in range(2000)];os.write(2,b'FINAL PIPELINE ERROR\\n');sys.exit(7)"
        tracemalloc.start()
        try:
            with self.assertRaises(subprocess.CalledProcessError) as caught:
                self.executor.execute_pipeline([[sys.executable, '-c', producer], [sys.executable, '-c', consumer]])
            peak = tracemalloc.get_traced_memory()[1]
        finally:
            tracemalloc.stop()
        error = caught.exception
        self.assertEqual(error.returncode, 7)
        self.assertLess(peak, 6 * 1024 * 1024)
        self.assertLessEqual(len(error.stderr.encode()), 4096)
        self.assertLessEqual(len(error.stderr.splitlines()), 40)
        self.assertIn('FINAL PIPELINE ERROR', error.stderr)
        self.assertTrue(error.stderr_truncated)
        self.assertEqual(error.stderr_log_paths[0].stat().st_size, 79 * 100 * 2000)
        self.assertEqual(error.stderr_log_paths[1].stat().st_size, 79 * 100 * 2000 + len(b'FINAL PIPELINE ERROR\n'))
        print(f'Bounded pipeline diagnostics: 400,001 lines, {peak:,} peak Python bytes; complete logs retained.')
        self.assert_reaped()

    def test_managed_blocking_read_cancels_and_propagates_watcher_errors(self):
        for callback_fails in (False, True):
            with self.subTest(callback_fails=callback_fails):
                ready = self.root / f'ready-{callback_fails}'
                def stop():
                    if ready.exists() and callback_fails:
                        raise ValueError('cancellation callback failed')
                    return ready.exists()
                self.executor.stop_callback = stop
                script = f"from pathlib import Path;import time;Path({str(ready)!r}).touch();time.sleep(10)"
                expected = ValueError if callback_fails else WorkflowCancelled
                started = time.monotonic()
                with self.assertRaises(expected):
                    with self.executor.managed_process([sys.executable, '-c', script],
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True) as process:
                        self.assertEqual(process.stdout.read(), '')
                self.assertLess(time.monotonic() - started, 3)
                self.logger.history.append({'updates': 1})
                self.assert_reaped()

    def test_managed_data_stream_exception_reaps_process(self):
        with self.assertRaisesRegex(ValueError, 'bad record'):
            with self.executor.managed_process([sys.executable, '-u', '-c', "import time;print('record');time.sleep(120)"],
                                                stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True) as process:
                self.assertEqual(process.stdout.readline().strip(), 'record')
                raise ValueError('bad record')
        self.logger.history.append({'updates': 1})
        self.assert_reaped()


if __name__ == '__main__':
    unittest.main()
