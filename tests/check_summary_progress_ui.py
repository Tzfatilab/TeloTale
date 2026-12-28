"""Real Qt/engine Summary progress, responsiveness and cancellation integration."""
import os
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
import threading
import time
import unittest
# Exercise real rendering, but initialize third-party lazy imports before Qt's
# import/source-inspection hook is installed. Cold library startup is a separate,
# non-interruptible limitation; it must not dominate this event-delivery test.
from plotly.graph_objects import Bar, Figure
from telotale.reports.exports.barcode_summary_pdf import validate_pdf_dependencies
Figure(Bar(x=[], y=[])).to_html(include_plotlyjs=False)
validate_pdf_dependencies()

from PySide6.QtCore import QThread,QTimer,Slot,Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication
from telotale.application.events import EventKind
from telotale.application.models import RunMode,RunRequest
from telotale.ui.workers.worker_thread import WorkerThread
from tests import check_execution_log
from tests.check_summary_cancellation import SummaryFixture


class SummaryHost(check_execution_log.LogHost):
    def __init__(self,cancel_at=None):
        super().__init__()
        self.events=[]
        self.threads=[]
        self.outcome=None
        self.cancel_at=cancel_at
        self.worker=None

    @Slot(object)
    def receive(self,event):
        self.events.append(event)
        self.threads.append(threading.get_ident())
        self._on_pipeline_event(event)
        if event.stage==self.cancel_at:
            self.worker.stop()

    @Slot(bool,str)
    def completed(self,success,message):
        self.outcome=(success,message)


class SummaryProgressUiChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])

    def exercise(self,cancel_at=None):
        fixture=SummaryFixture()
        self.addCleanup(fixture.close)
        host=SummaryHost(cancel_at)
        thread=QThread()
        worker=WorkerThread(RunRequest(mode=RunMode.REPORTS,project_path=str(fixture.results)))
        worker.moveToThread(thread)
        host.worker=worker
        thread.started.connect(worker.run)
        worker.event.connect(host.receive,Qt.QueuedConnection)
        worker.done.connect(host.completed,Qt.QueuedConnection)
        worker.done.connect(thread.quit,Qt.QueuedConnection)
        worker.done.connect(worker.deleteLater)
        ticks=[]
        timer=QTimer(host)
        timer.setInterval(10)
        timer.timeout.connect(lambda:ticks.append(time.monotonic()))
        timer.start()
        try:
            thread.start()
            deadline=time.monotonic()+60
            while thread.isRunning() and time.monotonic()<deadline:QTest.qWait(10)
            self.assertFalse(thread.isRunning(),'Summary worker did not finish')
            thread.wait()
            self.app.processEvents()
            self.assertIsNotNone(host.outcome)
            self.assertTrue(host.events)
            self.assertEqual(set(host.threads),{threading.get_ident()})
            self.assertGreater(len(ticks),2)
            maximum_gap = max((b-a for a,b in zip(ticks,ticks[1:])), default=0)
            print(f'Summary GUI heartbeat: {len(ticks)} ticks; maximum gap {maximum_gap*1000:.1f} ms', flush=True)
            self.assertTrue(host.progress_stage_label.text())
            fixture.assert_clean(self)
            return fixture,host
        finally:
            timer.stop()
            if thread.isRunning():
                worker.stop()
                thread.quit()
                thread.wait()
            thread.deleteLater()
            host.close()
            host.deleteLater()
            self.app.processEvents()

    def test_gui_receives_real_summary_stage_counts_and_completed_state(self):
        fixture,host=self.exercise()
        self.assertTrue(host.outcome[0],host.outcome)
        stages={event.stage for event in host.events}
        self.assertTrue({'Validating input data','Generating plots','Rendering HTML','Publishing reports'}<=stages)
        self.assertTrue(any(event.kind==EventKind.PROGRESS and event.unit=='barcodes' for event in host.events))
        self.assertEqual(host.events[-1].kind,EventKind.COMPLETED)
        self.assertTrue((fixture.results/'nanotel_summary.xlsx').is_file())

    def test_gui_cancel_before_dashboard_has_cancelled_terminal_event(self):
        fixture,host=self.exercise('Dashboard charts')
        self.assertFalse(host.outcome[0])
        self.assertIn('Cancelled',host.outcome[1])
        self.assertEqual(host.events[-1].kind,EventKind.CANCELLED)
        self.assertNotIn(EventKind.REPORT_READY,[event.kind for event in host.events])
        self.assertNotIn(EventKind.COMPLETED,[event.kind for event in host.events])
        self.assertFalse(list(fixture.results.glob('Dashboard*.html')))


if __name__=='__main__':unittest.main()
