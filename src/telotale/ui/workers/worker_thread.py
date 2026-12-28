"""Qt adapter for the shared application execution service."""
from threading import Event
from PySide6.QtCore import QObject, Signal
from telotale.application.execution import run_outcome as execute_run
from telotale.application.models import RunRequest


class WorkerThread(QObject):
    """Execute an owned request outside the UI thread and forward notifications."""
    log = Signal(str)
    done = Signal(bool, str)
    report_ready = Signal(str)
    event = Signal(object)

    def __init__(self, request: RunRequest):
        super().__init__()
        self.request = request
        self._stop_requested = Event()

    def stop(self):
        """Request cooperative cancellation without touching widgets or subprocesses."""
        self._stop_requested.set()
        self.log.emit('Stop requested by user')

    def run(self):
        """Forward the application outcome; Qt signals marshal updates to the UI thread."""
        self.log.emit('Run started')
        outcome = execute_run(self.request, log_cb=self.log.emit,
                              stop_cb=self._stop_requested.is_set,
                              report_cb=self.report_ready.emit, event_cb=self.event.emit)
        if outcome.error_details:
            self.log.emit(outcome.error_details)
        self.done.emit(outcome.success, outcome.message)
