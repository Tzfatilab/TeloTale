"""Qt adapter for cancellable input preparation, using the existing worker pattern."""
from dataclasses import dataclass
from threading import Event
from PySide6.QtCore import QObject, Signal, Slot
from telotale.application.preparation import prepare_inputs, preparation_failure
from telotale.infrastructure.system.cancellation import WorkflowCancelled


@dataclass(frozen=True)
class PreparationOutcome:
    generation: int
    request: object
    value: object = None
    error: object = None
    cancelled: bool = False


class PreparationWorker(QObject):
    """Own a request/cancellation event and transfer results through queued signals."""
    status = Signal(int, str)
    completed = Signal(object)
    finished = Signal()

    def __init__(self, generation, request):
        super().__init__()
        self.generation = generation
        self.request = request
        self._stop = Event()

    def stop(self):
        self._stop.set()

    @Slot()
    def run(self):
        try:
            value = prepare_inputs(self.request, stop_cb=self._stop.is_set, progress=lambda message: self.status.emit(self.generation, message))
            outcome = PreparationOutcome(self.generation, self.request, value=value,
                                         cancelled=self._stop.is_set())
        except WorkflowCancelled:
            outcome = PreparationOutcome(self.generation, self.request, cancelled=True)
        except Exception as error:
            outcome = PreparationOutcome(self.generation, self.request, error=preparation_failure(error))
        finally:
            # The outcome is emitted before finished so GUI cleanup sees it first.
            if 'outcome' not in locals():
                outcome = PreparationOutcome(self.generation, self.request, cancelled=True)
            self.completed.emit(outcome)
            self.finished.emit()
