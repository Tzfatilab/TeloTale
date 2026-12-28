"""GUI-thread coordination for one cancellable preparation worker at a time."""
from dataclasses import replace
from PySide6.QtCore import QThread, QTimer, Qt
from PySide6.QtWidgets import QApplication
from telotale.ui.workers.preparation_worker import PreparationWorker


class PreparationSection:
    """Serialize preparation, ignore stale results and keep all widget work here."""
    def _initialize_preparation(self):
        self.preparation_thread = None
        self.preparation_worker = None
        self._preparation_generation = 0
        self._pending_preparation = None
        self._preparation_outcome = None
        self._preparation_request = None
        self._close_after_preparation = False
        QApplication.instance().aboutToQuit.connect(self._shutdown_preparation)

    def _is_preparing(self):
        # Include the interval before queued thread-finished cleanup is delivered.
        return self.preparation_thread is not None

    def _invalidate_preparation(self):
        self._preparation_generation += 1
        self._pending_preparation = None
        if self.preparation_worker is not None:
            self.preparation_worker.stop()

    def _on_preparation_input_changed(self):
        self._invalidate_preparation()
        if hasattr(self, 'input_status'):
            self.input_status.clear()
            self.input_status.hide()
        if self._is_preparing():
            self._show_preparation_status('Stopping previous input inspection...')

    def _queue_preparation(self, request):
        if self._close_after_preparation:
            return
        current = self._pending_preparation[1] if self._pending_preparation else self._preparation_request
        if self._is_preparing() and current == request and (
                self._pending_preparation is not None
                or self.preparation_worker.generation == self._preparation_generation):
            return
        self._preparation_generation += 1
        generation = self._preparation_generation
        self._set_preparing_controls(True)
        self._show_preparation_status('Preparing analysis...')
        if self._is_preparing():
            self.preparation_worker.stop()
            self._pending_preparation = (generation, request)
        else:
            self._launch_preparation(generation, request)

    def _launch_preparation(self, generation, request):
        self._pending_preparation = None
        self._preparation_outcome = None
        self._preparation_request = request
        thread = QThread(self)
        worker = PreparationWorker(generation, request)
        self.preparation_thread, self.preparation_worker = thread, worker
        worker.moveToThread(thread)
        thread.started.connect(worker.run)
        # Receivers are registered @Slot methods on the concrete AppWindow.
        worker.status.connect(self._on_preparation_status, Qt.QueuedConnection)
        worker.completed.connect(self._on_preparation_completed, Qt.QueuedConnection)
        # Queue quit to the GUI-owned QThread so run() returns before teardown.
        # Shutdown separately requests quit before joining when the UI loop exits.
        worker.finished.connect(thread.quit, Qt.QueuedConnection)
        worker.finished.connect(worker.deleteLater)
        thread.finished.connect(self._preparation_finished, Qt.QueuedConnection)
        thread.finished.connect(thread.deleteLater)
        thread.start()

    def _on_preparation_status(self, generation, message):
        if generation == self._preparation_generation and not self._close_after_preparation:
            self._show_preparation_status(message)

    def _show_preparation_status(self, message):
        if hasattr(self, 'input_status'):
            self.input_status.setText(message)
            self.input_status.setVisible(bool(message))
        self._show_busy_progress(message)

    def _set_preparing_controls(self, preparing):
        if hasattr(self, 'run_btn'):
            self.run_btn.setEnabled(not preparing and not self._is_workflow_running())
            self.cancel_btn.setEnabled(True)

    def _on_preparation_completed(self, outcome):
        self._preparation_outcome = outcome

    def _preparation_finished(self):
        if self.preparation_thread is None:
            return
        # finished is emitted before Qt completes thread-local cleanup. Join that
        # final teardown before releasing the last Python worker reference.
        self.preparation_thread.wait()
        outcome = self._preparation_outcome
        self.preparation_thread = None
        self.preparation_worker = None
        self._preparation_request = None
        self._preparation_outcome = None
        if self._close_after_preparation:
            self._pending_preparation = None
            QTimer.singleShot(0, self.close)
            return
        if self._pending_preparation is not None:
            generation, request = self._pending_preparation
            self._launch_preparation(generation, request)
            return
        self._set_preparing_controls(False)
        if outcome is None or outcome.generation != self._preparation_generation or outcome.cancelled:
            self._show_preparation_status('Input preparation cancelled.')
            self.progress_bar.setRange(0, 100)
            self.progress_bar.setValue(0)
            return
        if outcome.error is not None:
            error = outcome.error
            message = error.message + (f'\nInspection log: {error.log_path}' if error.log_path else '')
            self._show_preparation_status(message)
            self.progress_bar.setRange(0, 100)
            self.progress_bar.setValue(0)
            self._append_log(message)
            if error.category == 'unexpected':
                self._append_log(error.details)
            if outcome.request.purpose == 'run':
                self._show_error_dialog('Input preparation failed', [message])
            return
        self._continue_prepared_run(outcome)

    def _continue_prepared_run(self, outcome):
        inputs = dict(outcome.request.inputs)
        request = outcome.request.run_request
        flags = dict(do_nanotel=request.do_nanotel, do_basecalling=request.do_basecalling)
        prepared = outcome.value
        for warning in prepared.warnings:
            self._append_log('Input inspection warning: ' + warning)
        if not self._prompt_non_pod5_trim_status(inputs, flags, prepared):
            self._show_preparation_status('Input preparation cancelled.')
            self.progress_bar.setRange(0, 100)
            self.progress_bar.setValue(0)
            return
        if not self._detect_bam_metadata(inputs, flags, prepared.bam, request.run_bam_methylation):
            self._show_preparation_status('Input preparation failed.')
            self.progress_bar.setRange(0, 100)
            self.progress_bar.setValue(0)
            return
        if outcome.generation != self._preparation_generation:
            return
        request = replace(request, state=replace(request.state, trim_status=self.non_pod5_trim_status,
                          bam_is_aligned=self.bam_is_aligned,
                          bam_has_modifications=self.bam_has_modifications))
        self.input_status.hide()
        self._start_workflow(inputs, flags, request=request)

    def _cancel_preparation(self):
        self._invalidate_preparation()
        self._show_preparation_status('Stopping input preparation...')

    def _shutdown_preparation(self):
        """Application exit waits for cooperative cleanup; never destroy a live QThread."""
        self._pending_preparation = None
        if self.preparation_worker is not None:
            self.preparation_worker.stop()
        if self.preparation_thread is not None:
            self.preparation_thread.quit()
            self.preparation_thread.wait()
            self.preparation_thread = None
            self.preparation_worker = None
