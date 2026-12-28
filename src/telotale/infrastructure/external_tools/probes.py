"""Cancellable, time-bounded metadata probes using the shared command executor."""
from contextlib import contextmanager
from pathlib import Path
import tempfile
import time

from telotale.infrastructure.external_tools.commands import CommandExecutor
from telotale.infrastructure.logging.logger import WorkflowLogger


class MissingToolError(FileNotFoundError):
    """A required inspection tool is unavailable, rather than an input path."""


@contextmanager
def probe_executor(executor=None, *, check_cancelled=None, timeout=30):
    """Provide a command executor with cooperative cancellation and a deadline.

    Args:
        executor: Shared executor, or None to create an inspection executor.
        check_cancelled: Optional callback that raises when inspection is cancelled.
        timeout: Probe time budget in seconds, checked by executor operations.

    Yields:
        CommandExecutor using the deadline and the caller's cancellation checks.

    Raises:
        TimeoutError: The deadline expires when the executor checks cancellation.
        WorkflowCancelled: Inspection is cancelled by the caller or executor.

    Restores the executor's previous stop callback on exit and closes the
    inspection logger only when this context created it."""
    logger = None
    if executor is None:
        directory = Path(tempfile.mkdtemp(prefix='telotale-inspection-'))
        logger = WorkflowLogger(directory / 'inspection.log', log_level='ERROR')
        executor = CommandExecutor(logger)
    previous = executor.stop_callback
    deadline = time.monotonic() + timeout
    def stopped():
        if check_cancelled is not None:
            check_cancelled()
        if previous is not None and previous():
            return True
        if time.monotonic() >= deadline:
            raise TimeoutError(f'Input inspection exceeded {timeout:g} seconds')
        return False
    executor.stop_callback = stopped
    try:
        executor.check_cancelled()
        yield executor
    finally:
        executor.stop_callback = previous
        if logger is not None:
            logger.close()
