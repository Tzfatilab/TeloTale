"""Run external tools with owned process trees and bounded, disk-backed diagnostics."""
from contextlib import contextmanager, ExitStack
import locale
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import threading
import time
from typing import Optional, List, Callable
from uuid import uuid4

from telotale.infrastructure.system.cancellation import WorkflowCancelled
from telotale.infrastructure.external_tools.shell import format_command
from telotale.infrastructure.external_tools._output import OutputFile, OutputTail
from telotale.infrastructure.external_tools._processes import WindowsJob, cleanup_processes, signal_tree
from telotale.infrastructure.configuration.constants import PROCESS_POLL_INTERVAL_SECONDS


class CommandExecutor:
    """Execute tools, retaining complete logs and only bounded diagnostic tails.

    Captured stdout/stderr remain strings for execute(), but may be tails when
    the configured byte/line limit is exceeded. Results and exceptions expose
    *_truncated flags, *_log_path(s), output_logs and stdout_tail/stderr_tail.
    Consumers needing complete data must stream the corresponding log file.
    """
    def __init__(self, logger, *, output_tail_bytes=65536, output_tail_lines=1000,
                 cleanup_timeout=2.0, output_log_dir=None):
        if (type(output_tail_bytes) is not int or type(output_tail_lines) is not int
                or output_tail_bytes <= 0 or output_tail_lines <= 0
                or not math.isfinite(cleanup_timeout) or cleanup_timeout <= 0):
            raise ValueError('Output limits and cleanup timeout must be positive')
        self.logger = logger
        self.stop_callback = None
        self.output_tail_bytes = int(output_tail_bytes)
        self.output_tail_lines = int(output_tail_lines)
        self.cleanup_timeout = float(cleanup_timeout)
        self.output_log_dir = Path(output_log_dir) if output_log_dir is not None else None

    def check_cancelled(self):
        """Propagate cooperative cancellation in the owning execution thread."""
        if self.stop_callback and self.stop_callback():
            raise WorkflowCancelled()

    @staticmethod
    def _terminate_tree(process):
        """Compatibility helper for low-level process owners requesting a kill."""
        signal_tree(process, force=True)

    def popen(self, command, **kwargs):
        """Start a tree-owned process; low-level callers must close/reap it.

        Prefer managed_process() for streamed data or execute()/execute_pipeline()
        for commands. The watcher keeps low-level blocking reads cancellable.
        """
        watch_cancellation = kwargs.pop('_watch_cancellation', True)
        self.check_cancelled()
        job = WindowsJob() if os.name == 'nt' else None
        if os.name == 'nt':
            # Assign the job while the primary thread is suspended: even a fast
            # shell cannot spawn an unowned child before job assignment.
            kwargs['creationflags'] = kwargs.get('creationflags', 0) | subprocess.CREATE_NEW_PROCESS_GROUP | 4
        else:
            kwargs['start_new_session'] = True
        process = None
        try:
            process = subprocess.Popen(command, **kwargs)
            if job is not None:
                process._telotale_job = job
                job.assign_and_resume(process)
            if self.stop_callback and watch_cancellation:
                process._telotale_watch_stop = threading.Event()
                def watch():
                    try:
                        while not process._telotale_watch_stop.wait(PROCESS_POLL_INTERVAL_SECONDS):
                            if process.poll() is not None:
                                return
                            if self.stop_callback():
                                process._telotale_cancelled = True
                                signal_tree(process, force=True)
                                return
                    except BaseException as error:
                        process._telotale_watch_error = error
                        signal_tree(process, force=True)
                process._telotale_watcher = threading.Thread(target=watch, daemon=True)
                process._telotale_watcher.start()
        except BaseException as error:
            try:
                if job is not None:
                    job.close()
                if process is not None:
                    process.kill()
                    process.wait(timeout=self.cleanup_timeout)
                    for stream in (process.stdin, process.stdout, process.stderr):
                        if stream is not None:
                            stream.close()
            except BaseException as cleanup_error:
                error.cleanup_error = cleanup_error
            raise
        return process

    @contextmanager
    def _owned_processes(self, processes):
        """Preserve the original error if cleanup also encounters an OS failure."""
        try:
            yield
        except BaseException as error:
            try:
                cleanup_processes(processes, self.cleanup_timeout)
            except BaseException as cleanup_error:
                error.cleanup_error = cleanup_error
            raise
        else:
            cleanup_processes(processes, self.cleanup_timeout)

    def _new_log_directory(self):
        if self.output_log_dir is None:
            log_file = getattr(self.logger, 'log_file_path', None)
            if isinstance(log_file, (str, os.PathLike)):
                base = Path(log_file).parent / 'commands'
            else:
                base = Path(tempfile.mkdtemp(prefix='telotale-command-logs-'))
        else:
            base = self.output_log_dir
        directory = base / uuid4().hex
        directory.mkdir(parents=True, exist_ok=False)
        return directory

    @contextmanager
    def managed_process(self, command, **kwargs):
        """Own a caller-consumed data stream; spool stderr to disk to avoid deadlock.

        stdout remains a pipe for incremental SAM processing. stderr is a seekable
        log, exposed through stderr_tail(); it must never be read wholesale.
        """
        processes = []
        with ExitStack() as stack, self._owned_processes(processes):
            if kwargs.get('stderr') == subprocess.PIPE:
                directory = self._new_log_directory()
                stderr_path = directory / 'stderr.log'
                kwargs['stderr'] = stack.enter_context(stderr_path.open('wb', buffering=0))
                self.logger.info(f'Full command stderr: {stderr_path}', gui_visible=False)
            else:
                stderr_path = None
            process = self.popen(command, **kwargs)
            processes.append(process)
            process.stderr_log_path = stderr_path
            yield process
            watcher_error = getattr(process, '_telotale_watch_error', None)
            if watcher_error is not None:
                raise watcher_error
            if getattr(process, '_telotale_cancelled', False):
                raise WorkflowCancelled()
            self.check_cancelled()

    def stderr_tail(self, process):
        """Read bounded diagnostics from a managed data process's complete log."""
        path = process.stderr_log_path
        if path is None:
            return ''
        with path.open('rb') as stream:
            size = stream.seek(0, os.SEEK_END)
            stream.seek(max(0, size - self.output_tail_bytes))
            tail = OutputTail(self.output_tail_bytes, self.output_tail_lines)
            tail.append(stream.read(self.output_tail_bytes))
            return tail.text()

    def _relay_line(self, line, gui_output_filter, gui_output_transform, event_transform):
        line = line.rstrip()
        if not line:
            return
        from telotale.contracts.events import decode_event
        try:
            event = decode_event(line)
        except (TypeError, ValueError) as error:
            self.logger.warning(f'Invalid progress event from command: {error}')
            return
        if event is not None:
            self.logger.event(event_transform(event) if event_transform else event)
            return
        gui_line = gui_output_transform(line) if gui_output_transform else line
        visible = gui_line is not None
        if gui_output_filter:
            visible = visible and gui_output_filter(line)
        self.logger.info(f'    {line}', gui_visible=visible,
                         gui_message=f'    {gui_line}' if visible else None)

    def _run_logged(self, commands, *, pipeline=False, capture_output=False,
                    stream_output=False, check=False, timeout=None,
                    gui_output_filter=None, gui_output_transform=None,
                    event_transform=None, **kwargs):
        """Drain disk-backed diagnostics while OS pipes carry intermediate data."""
        directory = self._new_log_directory()
        self.logger.info(f'Full command output: {directory}', gui_visible=False)
        processes, outputs, records = [], [], []
        encoding = kwargs.get('encoding') or locale.getpreferredencoding(False)
        text_mode = bool(kwargs.get('text') or kwargs.get('universal_newlines') or kwargs.get('encoding'))
        diagnostics = OutputTail(self.output_tail_bytes, self.output_tail_lines, 'utf-8' if pipeline else encoding)
        command_text = ' | '.join(format_command(command) for command in commands) if pipeline else commands[0]
        started = time.monotonic()
        capture_stdout = capture_output or kwargs.get('stdout') == subprocess.PIPE
        capture_stderr = capture_output or kwargs.get('stderr') == subprocess.PIPE

        def console(stream, data):
            binary = getattr(stream, 'buffer', None)
            if binary is not None:
                binary.write(data)
            else:
                stream.write(data.decode(encoding, errors='replace'))
            stream.flush()

        def metadata(target):
            target.output_encoding = 'utf-8' if pipeline else encoding
            target.output_logs = records
            target.stdout_log_path = Path(records[-1]['stdout']) if records and records[-1]['stdout'] else None
            target.stderr_log_paths = tuple(Path(record['stderr']) for record in records if record['stderr'])
            target.stderr_log_path = target.stderr_log_paths[-1] if target.stderr_log_paths else None
            stdout = next((output for output in reversed(outputs) if output.path == target.stdout_log_path), None)
            target.stdout_tail = stdout.tail.text() if stdout else ''
            target.stderr_tail = '' if stream_output and not pipeline else diagnostics.text()
            target.stdout_truncated = stdout.tail.truncated if stdout else False
            target.stderr_truncated = diagnostics.truncated if not stream_output or pipeline else False
            target.process_returncodes = tuple(process.returncode for process in processes)
            return target

        def refresh_tails():
            # On failure, seek directly to the tail: never replay a large log.
            diagnostics.data.clear()
            diagnostics.total = 0
            diagnostic_total = 0
            for output in outputs:
                size = output.reader.seek(0, os.SEEK_END)
                output.reader.seek(max(0, size - self.output_tail_bytes))
                output.tail.data = bytearray(output.reader.read(self.output_tail_bytes))
                output.tail.total = size
                if output.combined_tail is diagnostics:
                    diagnostics.append(output.tail.data)
                    diagnostic_total += size
            diagnostics.total = diagnostic_total

        with ExitStack() as stack:
            try:
                with self._owned_processes(processes):
                    for index, command in enumerate(commands):
                        previous = processes[-1] if processes else None
                        options = dict(kwargs)
                        combined = stream_output and not pipeline
                        stdout_file = stderr_file = None
                        def make_output(name, relay=None, diagnostic=False, raw_relay=None):
                            output = OutputFile(directory / f'{index + 1}-{name}.log', stack,
                                self.output_tail_bytes, self.output_tail_lines,
                                encoding='utf-8' if pipeline else encoding,
                                errors='replace' if pipeline or not text_mode else options.get('errors', 'strict'),
                                relay=relay, combined_tail=diagnostics if diagnostic else None, raw_relay=raw_relay)
                            outputs.append(output)
                            return output
                        def relay(line):
                            self._relay_line(line, gui_output_filter, gui_output_transform, event_transform)
                        if pipeline and index < len(commands) - 1:
                            options['stdout'] = subprocess.PIPE
                        elif options.get('stdout') in (None, subprocess.PIPE):
                            stdout_file = make_output('stdout', relay if stream_output and not pipeline else None,
                                                      diagnostic=combined, raw_relay=(
                                (lambda data: console(sys.stdout, data))
                                if not pipeline and not stream_output and not capture_stdout and options.get('stdout') is None else None))
                            options['stdout'] = stdout_file.writer
                        if combined:
                            options['stderr'] = subprocess.STDOUT
                            stderr_file = stdout_file
                        elif options.get('stderr') in (None, subprocess.PIPE):
                            stderr_file = make_output('stderr', relay if pipeline else None, diagnostic=True,
                                raw_relay=(lambda data: console(sys.stderr, data))
                                if not pipeline and not capture_stderr and options.get('stderr') is None else None)
                            options['stderr'] = stderr_file.writer
                        if pipeline:
                            options['stdin'] = previous.stdout if previous else None
                        process = self.popen(command, _watch_cancellation=False, **options)
                        processes.append(process)
                        records.append({'stage': index + 1, 'stdout': str(stdout_file.path) if stdout_file else None,
                                        'stderr': str(stderr_file.path) if stderr_file else None,
                                        'combined': combined})
                        if previous and previous.stdout:
                            previous.stdout.close()
                        if process.stdin is not None:
                            process.stdin.close()
                    pause = threading.Event()
                    descendants_stopped = False
                    while True:
                        self.check_cancelled()
                        if timeout is not None and time.monotonic() - started >= timeout:
                            raise subprocess.TimeoutExpired(command_text, timeout)
                        progress = False
                        for output in outputs:
                            progress = output.drain() or progress
                        codes = [process.poll() for process in processes]
                        failed = next((i for i, code in enumerate(codes) if code not in (None, 0)), None)
                        if pipeline and failed is not None:
                            raise subprocess.CalledProcessError(codes[failed], format_command(commands[failed]))
                        if all(code is not None for code in codes):
                            if not descendants_stopped:
                                # A shell may exit while a background child keeps
                                # writing. Stop its owned tree before draining logs.
                                for process in reversed(processes):
                                    signal_tree(process, force=True)
                                descendants_stopped = True
                            if not progress:
                                break
                        if not progress:
                            pause.wait(PROCESS_POLL_INTERVAL_SECONDS)
                    for output in outputs:
                        output.finish()
                    self.check_cancelled()
                result = metadata(subprocess.CompletedProcess(command_text, processes[-1].returncode))
                stdout = next((output for output in reversed(outputs) if output.path == result.stdout_log_path), None)
                if capture_stdout:
                    result.stdout = (result.stdout_tail if text_mode else stdout.tail.bytes()) if stdout else None
                if capture_stderr:
                    result.stderr = result.stderr_tail if text_mode else diagnostics.bytes()
                if check and result.returncode:
                    raise subprocess.CalledProcessError(result.returncode, command_text,
                                                        output=result.stdout_tail, stderr=result.stderr_tail)
                return result
            except BaseException as error:
                try:
                    refresh_tails()
                    metadata(error)
                except Exception:
                    # A secondary disk/diagnostic failure must not hide the cause.
                    error.output_logs = records
                if isinstance(error, (subprocess.CalledProcessError, subprocess.TimeoutExpired)):
                    error.output = getattr(error, 'stdout_tail', '')
                    error.stderr = getattr(error, 'stderr_tail', '')
                    if not text_mode and not pipeline:
                        stdout = next((output for output in reversed(outputs) if output.path == getattr(error, 'stdout_log_path', None)), None)
                        error.output = stdout.tail.bytes() if stdout else None
                        error.stderr = diagnostics.bytes()
                raise

    def run_process(self, command, *, check=False, capture_output=False, timeout=None, **kwargs):
        """Cancellation-aware run with bounded captures and complete disk logs."""
        if capture_output and ('stdout' in kwargs or 'stderr' in kwargs):
            raise ValueError('stdout/stderr may not be supplied with capture_output')
        return self._run_logged([command], capture_output=capture_output, check=check, timeout=timeout, **kwargs)

    def _execute_tracked(self, command, operation, *, cwd=None, captured=False, output_level='debug'):
        self.check_cancelled()
        index = self.logger.register_command(command, cwd=cwd)
        recorded = False
        try:
            result = self._run_logged(cwd=cwd, **operation)
            if captured and (result.stdout_truncated or result.stderr_truncated):
                self.logger.warning('Captured output is a bounded tail; complete output: ' + str(result.output_logs))
            recorded = True
            if result.returncode:
                self.logger.mark_command_failed(index, 'Command returned a non-zero exit code',
                    returncode=result.returncode, stdout=result.stdout_tail, stderr=result.stderr_tail)
            else:
                self.logger.mark_command_success(index, returncode=result.returncode,
                    stdout=result.stdout if captured else None, stderr=result.stderr if captured else None,
                    output_level=output_level)
            return result
        except BaseException as error:
            if not recorded:
                recorded = True
                try:
                    if isinstance(error, WorkflowCancelled):
                        self.logger.mark_command_cancelled(index)
                    else:
                        self.logger.mark_command_failed(index, str(error),
                            returncode=getattr(error, 'returncode', None),
                            stdout=getattr(error, 'stdout_tail', None), stderr=getattr(error, 'stderr_tail', None))
                except Exception:
                    # Logging must not replace a callback/decoder/cancellation error.
                    pass
            raise

    def execute(self, command: str, capture_output: bool = False, check: bool = True,
                cwd: Optional[Path] = None, log_captured_output: bool = False,
                stream_output: bool = False, gui_output_filter: Optional[Callable] = None,
                gui_output_transform: Optional[Callable] = None, event_protocol: bool = False,
                event_transform: Optional[Callable] = None) -> subprocess.CompletedProcess:
        """Execute a shell command; capture tails are explicitly flagged when truncated.

        Streamed commands keep stdout/stderr merged, including their complete raw
        log. GUI filters/transforms affect presentation only. All error paths own
        and reap the process tree before recording the outcome and propagating.
        """
        if capture_output and stream_output:
            raise ValueError('capture_output and stream_output cannot both be enabled')
        return self._execute_tracked(command, dict(commands=[command], shell=True, text=True,
            capture_output=capture_output, stream_output=stream_output, check=check,
            gui_output_filter=gui_output_filter,
            gui_output_transform=gui_output_transform, event_transform=event_transform,
            env={**os.environ, 'TELOTALE_EVENTS': '1'} if event_protocol else None),
            cwd=cwd, captured=capture_output,
            output_level='info' if log_captured_output else 'debug')

    def execute_pipeline(self, commands, gui_output_filter=None):
        """Pass intermediate binary data directly, spooling diagnostics to disk.

        Every stage must succeed. Failure, cancellation or a callback error stops
        every owned stage. stderr tails are bounded; output_logs identifies each
        stage's complete diagnostics and the final stdout log.
        """
        if not commands:
            raise ValueError('Pipeline must contain at least one command')
        commands = [[str(argument) for argument in command] for command in commands]
        text = ' | '.join(format_command(command) for command in commands)
        return self._execute_tracked(text, dict(commands=commands, pipeline=True,
            gui_output_filter=gui_output_filter))

    def execute_safe(self, command: str, capture_output: bool = False,
                     cwd: Optional[Path] = None) -> tuple[bool, Optional[subprocess.CompletedProcess]]:
        """
        Execute a command without raising exceptions on failure.
        Useful for optional or non-critical commands.

        Args:
            command: Shell command to execute
            capture_output: If True, capture stdout/stderr
            cwd: Working directory for command execution

        Returns:
            Tuple of (success: bool, result: CompletedProcess or None)
        """
        try:
            result = self.execute(command, capture_output=capture_output,
                                  check=True, cwd=cwd)
            return (True, result)
        except subprocess.CalledProcessError:
            return (False, None)

    def execute_with_retry(self, command: str, max_retries: int = 3,
                           capture_output: bool = False,
                           cwd: Optional[Path] = None) -> subprocess.CompletedProcess:
        """
        Execute a command with retry logic.

        Args:
            command: Shell command to execute
            max_retries: Maximum number of retry attempts
            capture_output: If True, capture stdout/stderr
            cwd: Working directory for command execution

        Returns:
            subprocess.CompletedProcess object

        Raises:
            subprocess.CalledProcessError: If all retries fail
        """
        last_exception = None

        for attempt in range(max_retries):
            try:
                if attempt > 0:
                    self.logger.warning(f"Retry attempt {attempt + 1}/{max_retries}")

                return self.execute(command, capture_output=capture_output,
                                    check=True, cwd=cwd)
            except subprocess.CalledProcessError as e:
                last_exception = e
                if attempt < max_retries - 1:
                    continue

        # All retries failed
        raise last_exception

    def check_tool_available(self, tool_name: str) -> bool:
        """
        Check if a command-line tool is available in PATH.

        Args:
            tool_name: Name of the tool to check

        Returns:
            True if tool is available, False otherwise
        """
        tool_path = shutil.which(tool_name)

        if tool_path:
            self.logger.debug(f"Found {tool_name}: {tool_path}")
            return True

        self.logger.debug(f"Tool not found: {tool_name}")
        return False


    def validate_tools(self, required_tools: List[str]) -> tuple[bool, List[str]]:
        """
        Validate that all required tools are available.

        Args:
            required_tools: List of required tool names

        Returns:
            Tuple of (all_available: bool, missing_tools: List[str])
        """
        missing_tools = []

        for tool in required_tools:
            if not self.check_tool_available(tool):
                missing_tools.append(tool)
                self.logger.error(f"Required tool not found: {tool}")

        if missing_tools:
            self.logger.error(f"Missing tools: {', '.join(missing_tools)}")
            return (False, missing_tools)

        self.logger.info(f"All required tools available: {', '.join(required_tools)}")
        return (True, [])

    def __repr__(self) -> str:
        """String representation of CommandExecutor.

        Inputs:
            None; uses instance state.

        Returns:
            Readable string describing the instance.
        """
        return f"CommandExecutor(logger={self.logger})"
