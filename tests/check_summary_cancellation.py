"""Cooperative Summary cancellation, progress events and report integrity."""
import csv
import os
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from openpyxl import Workbook, load_workbook
from telotale.application.events import EventKind
from telotale.application.execution import run as execute_run
from telotale.application.models import RunMode, RunRequest
from telotale.infrastructure.system.cancellation import WorkflowCancelled
from telotale.reports.summary import publish_summary_report, recovery_workbook
from telotale.reports.interactive.importers import import_results, ResultImporter
from telotale.reports.overview.dashboard import write_summary_dashboard
from telotale.storage.layout import atomic_text
from telotale.storage.models import validate
from tests import check_report_locations


class SummaryLogger:
    def __init__(self):
        self.events, self.lines = [], []
        self.on_event = None

    def info(self, message, **kwargs):
        self.lines.append(message)

    def event(self, event):
        self.events.append(event)
        if self.on_event:
            self.on_event(event)


class SummaryFixture:
    """Controlled original sources; no sequence analysis or external tools."""
    def __init__(self):
        self.case = check_report_locations.ReportLocationChecks()
        self.case.setUp()
        self.case.sources(summary=True)
        self.results, self.nanotel = self.case.results, self.case.nanotel
        self.stopped = False
        self.logger = SummaryLogger()
        self.context = SimpleNamespace(path_manager=SimpleNamespace(
            get_results_dir_path=lambda:self.results,
            get_nanotel_output_dir_path=lambda:self.nanotel,
            get_post_analysis_dir_path=lambda:self.results),
            command_executor=SimpleNamespace(check_cancelled=self.check),
            config_manager=SimpleNamespace(get_nanotel_params=lambda:self.case.params),
            logger=self.logger)

    def check(self):
        if self.stopped:
            raise WorkflowCancelled()

    def close(self):
        self.case.doCleanups()

    def previous(self):
        from telotale.reports.shared.report_identity import summary_dashboard_path
        from reportlab.pdfgen.canvas import Canvas
        html = summary_dashboard_path(self.results)
        html.write_text('<html><body>Previous complete Summary</body></html>')
        book = Workbook()
        book.active.title = 'Prior report'
        book.active.append(['previous', 123])
        book.save(self.results/'nanotel_summary.xlsx')
        book.close()
        pdf = self.results/'barcode_summary.pdf'
        canvas = Canvas(str(pdf))
        canvas.drawString(40, 700, 'Previous complete report')
        canvas.save()
        return {path:path.read_bytes() for path in (html,self.results/'nanotel_summary.xlsx',pdf)}

    def assert_clean(self, test):
        test.assertFalse(list(self.results.glob('.summary-report-*')))
        test.assertFalse(list(self.results.rglob('*.tmp.xlsx')))
        test.assertFalse(list(self.results.rglob('*.tmp.pdf')))
        scratch=self.results.parent/'processing/report_temp'
        test.assertFalse(scratch.exists() and list(scratch.iterdir()))


class SummaryCancellationChecks(unittest.TestCase):
    def setUp(self):
        self.fixture = SummaryFixture()
        self.addCleanup(self.fixture.close)
        self.f=self.fixture

    def publish(self):
        return publish_summary_report(self.f.context)

    def assert_previous(self, previous):
        for path, content in previous.items():
            self.assertEqual(path.read_bytes(),content,path.name)
        self.f.assert_clean(self)
        self.assertNotIn(EventKind.COMPLETED,[e.kind for e in self.f.logger.events])
        self.assertNotIn(EventKind.REPORT_READY,[e.kind for e in self.f.logger.events])

    def test_pre_cancelled_does_not_load_sources_or_create_workspace(self):
        previous=self.f.previous()
        self.f.stopped=True
        with patch('telotale.reports.interactive.importers.import_results') as load:
            with self.assertRaises(WorkflowCancelled):self.publish()
        load.assert_not_called()
        self.assertEqual(self.f.logger.events,[])
        self.assert_previous(previous)

    def test_original_audit_cancellation_prevents_renderer_entry(self):
        previous=self.f.previous()
        self.f.logger.on_event=lambda event:setattr(self.f,'stopped',True) if event.stage=='Dashboard charts' else None
        with patch('telotale.reports.overview.dashboard.write_summary_dashboard') as render:
            with self.assertRaises(WorkflowCancelled):self.publish()
        render.assert_not_called()
        self.assert_previous(previous)

    def test_cancellation_at_each_major_stage_preserves_existing_reports(self):
        stages=['Loading summary sources','Validating input data','Aggregating barcode results',
                'Generating plots','Building the dashboard','Rendering HTML',
                'Exporting summary tables','Publishing reports','Archiving report sources']
        for stage in stages:
            with self.subTest(stage=stage):
                previous=self.f.previous()
                self.f.stopped=False
                self.f.logger=SummaryLogger()
                self.f.context.logger=self.f.logger
                self.f.logger.on_event=lambda event,target=stage:setattr(self.f,'stopped',True) if event.stage==target else None
                with self.assertRaises(WorkflowCancelled):self.publish()
                self.assertIn(stage,[e.stage for e in self.f.logger.events])
                self.assert_previous(previous)

    def test_cancel_during_csv_rows_closes_reader_and_archive_resources(self):
        path=self.f.nanotel/'large.csv'
        path.write_text('id,value\n'+''.join(f'r{i},{i}\n' for i in range(2000)))
        original=csv.reader
        count=0
        def rows(*args,**kwargs):
            nonlocal count
            for row in original(*args,**kwargs):
                count+=1
                if count==300:self.f.stopped=True
                yield row
        importer=ResultImporter(self.f.results,check_cancelled=self.f.check)
        try:
            with patch('telotale.reports.interactive.importers.csv.reader',side_effect=rows):
                with self.assertRaises(WorkflowCancelled):importer.csv_table(path)
        finally:importer.close()
        self.assertGreaterEqual(count,300)
        self.assertLess(count,600)
        path.unlink()  # Windows refuses this if an input handle remains open.
        self.f.assert_clean(self)

    def test_cancel_inside_model_validation_traversal(self):
        model=import_results(self.f.results)
        visits=[]
        def check():
            visits.append(1)
            if len(visits)==2:raise WorkflowCancelled()
        with self.assertRaises(WorkflowCancelled):validate(model,check_cancelled=check)
        self.assertEqual(len(visits),2)
        validate(model)  # Cancellation did not mutate imported scientific facts.

    def test_cancel_inside_barcode_aggregation(self):
        previous=self.f.previous()
        from telotale.reports.overview.comparisons import comparison_data
        checks=[]
        def aggregate(run,progress=None,check_cancelled=None):
            def check():
                checks.append(1)
                if len(checks)==3:self.f.stopped=True
                check_cancelled()
            return comparison_data(run,progress=progress,check_cancelled=check)
        with patch('telotale.reports.overview.comparisons.comparison_data',side_effect=aggregate):
            with self.assertRaises(WorkflowCancelled):self.publish()
        self.assertGreaterEqual(len(checks),3)
        self.assert_previous(previous)

    def test_cancel_after_one_atomic_histogram_does_not_render_the_next(self):
        previous=self.f.previous()
        def render(requests):
            self.assertEqual(len(requests),1)
            self.f.stopped=True
            return {}
        with patch('telotale.analysis.nanotel.plots.render_requests',side_effect=render) as plots:
            with self.assertRaises(WorkflowCancelled):self.publish()
        self.assertEqual(plots.call_count,1)
        self.assert_previous(previous)

    def test_cancel_after_uninterruptible_render_returns_prevents_html_export(self):
        previous=self.f.previous()
        model=import_results(self.f.results)
        def render(*args,**kwargs):
            self.f.stopped=True
            return '<html>complete in-memory page</html>'
        with patch('telotale.reports.overview.dashboard.render_summary',side_effect=render), \
             patch('telotale.reports.overview.dashboard.atomic_text') as write:
            with self.assertRaises(WorkflowCancelled):
                write_summary_dashboard(model,next(iter(previous)),check_cancelled=self.f.check)
        write.assert_not_called()
        self.assert_previous(previous)

    def test_cancel_during_chunked_html_write_preserves_previous_file(self):
        previous=self.f.previous()
        path=next(iter(previous))
        checks=[]
        def check():
            checks.append(1)
            if len(checks)==3:raise WorkflowCancelled()
        with self.assertRaises(WorkflowCancelled):atomic_text(path,'x'*(3*1024*1024),check_cancelled=check)
        self.assert_previous(previous)
        self.assertFalse(list(self.f.results.glob(path.name+'.*.tmp')))

    def test_cancel_after_workbook_save_before_pdf_returns_keeps_outputs(self):
        previous=self.f.previous()
        def pdf(*args,**kwargs):
            self.f.stopped=True
            raise WorkflowCancelled()
        with patch('telotale.reports.exports.barcode_summary_pdf.write_barcode_summary_pdf',side_effect=pdf):
            with self.assertRaises(WorkflowCancelled):self.publish()
        self.assert_previous(previous)

    def test_cancel_mid_publication_restores_all_previous_report_bytes(self):
        previous=self.f.previous()
        original=os.replace
        installed=[]
        def replace(src,dst):
            value=original(src,dst)
            if Path(dst).parent==self.f.results and Path(dst).name=='nanotel_summary.xlsx':
                installed.append(Path(dst))
                self.f.stopped=True
            return value
        with patch('telotale.reports.exports.summary_files.os.replace',side_effect=replace):
            with self.assertRaises(WorkflowCancelled):self.publish()
        self.assertTrue(installed)
        self.assert_previous(previous)

    def test_cancel_during_finalization_removes_new_reports_and_preserves_sources(self):
        sources={path:path.read_bytes() for path in self.f.nanotel.glob('*.csv')}
        def finalize(*args):raise WorkflowCancelled()
        with patch('telotale.reports.summary._finalize_sources',side_effect=finalize):
            with self.assertRaises(WorkflowCancelled):self.publish()
        self.assertFalse(list(self.f.results.glob('*.xlsx')))
        self.assertFalse(list(self.f.results.glob('*.pdf')))
        self.assertFalse(list(self.f.results.glob('Dashboard*.html')))
        for path,content in sources.items():self.assertEqual(path.read_bytes(),content)
        self.f.assert_clean(self)

    def test_publication_io_failure_restores_previous_reports(self):
        previous=self.f.previous()
        original=os.replace
        def replace(src,dst):
            if Path(dst)==self.f.results/'barcode_summary.pdf' and Path(src).parent.name!='previous':
                raise OSError('Controlled publication failure')
            return original(src,dst)
        with patch('telotale.reports.exports.summary_files.os.replace',side_effect=replace):
            with self.assertRaisesRegex(OSError,'Controlled publication'):self.publish()
        self.assert_previous(previous)

    def test_legacy_source_reference_cancel_closes_workbook_iterator(self):
        from telotale.storage.saved_sources import _source_folders, _reference
        path = self.f.results / 'legacy-sources.xlsx'
        book = Workbook()
        sheet = book.active
        sheet.title = '_source_Report sources'
        sheet.append(['Barcode', 'Original detail folder'])
        for number in range(1000):
            sheet.append([f'barcode{number:04d}', f'original/barcode{number:04d}'])
        book.save(path)
        book.close()
        visited = []
        def reference(*args):
            visited.append(1)
            if len(visited) == 300:
                self.f.stopped = True
            return _reference(*args)
        with patch('telotale.storage.saved_sources._reference', side_effect=reference):
            try:
                _source_folders(path, workbook=True, check_cancelled=self.f.check)
            except WorkflowCancelled as cancelled:
                # Keep the real exception frame alive while testing Windows handles.
                self.assertIsNotNone(cancelled.__traceback__)
                path.unlink()
            else:
                self.fail('Source-reference traversal ignored cancellation')
        self.assertGreaterEqual(len(visited), 300)
        self.assertLess(len(visited), 600)

    def test_rollback_io_failure_keeps_prior_report_backup_for_recovery(self):
        from telotale.reports.exports.summary_files import SummaryReportFiles
        target = self.f.results / 'prior.html'
        target.write_bytes(b'previous complete report')
        original = os.replace
        def replace(source, destination):
            if Path(source).parent.name == 'previous':
                raise OSError('Controlled rollback failure')
            result = original(source, destination)
            self.f.stopped = True
            return result
        with patch('telotale.reports.exports.summary_files.os.replace', side_effect=replace):
            with self.assertRaisesRegex(OSError, 'Backups retained in') as error:
                with SummaryReportFiles(self.f.results, self.f.check) as files:
                    (files.directory / target.name).write_bytes(b'new complete report')
                    files.install([target.name], lambda message: None)
        self.assertIn(str(files.directory), str(error.exception))
        self.assertEqual((files.directory / 'previous' / target.name).read_bytes(),
                         b'previous complete report')
        self.assertEqual(files.directory.resolve().parent, self.f.results.resolve())

    def test_recovery_never_swallows_cancellation(self):
        self.f.stopped=True
        with self.assertRaises(WorkflowCancelled):recovery_workbook(self.f.context)

    def test_success_has_ordered_stages_actual_counts_and_expected_outputs(self):
        workbook=self.publish()
        self.assertTrue(workbook.is_file())
        self.assertTrue((self.f.results/'barcode_summary.pdf').read_bytes().startswith(b'%PDF'))
        html=next(self.f.results.glob('Dashboard_Summary_*.html')).read_text(encoding='utf-8')
        self.assertIn('data-summary-only="true"',html)
        stages=[e.stage for e in self.f.logger.events if e.kind==EventKind.STAGE]
        expected=['Loading summary sources','Validating input data','Aggregating barcode results',
                  'Generating plots','Building the dashboard','Rendering HTML','Publishing reports','Archiving report sources']
        self.assertEqual([stages.index(name) for name in expected],sorted(stages.index(name) for name in expected))
        counts=[e for e in self.f.logger.events if e.kind==EventKind.PROGRESS]
        self.assertTrue(counts)
        self.assertTrue(all(e.total==1 and 0<=e.completed<=1 and e.unit=='barcodes' for e in counts))
        self.assertTrue(any(e.message=='barcode01' for e in counts))
        self.assertLess(len(self.f.logger.events),100)
        book=load_workbook(workbook,read_only=True,data_only=True)
        try:self.assertIn('Barcode summary',book.sheetnames)
        finally:book.close()
        self.f.assert_clean(self)

    def test_no_progress_or_success_is_emitted_after_cancel_event(self):
        def cancel(event):
            if event.stage=='Generating plots':self.f.stopped=True
        self.f.logger.on_event=cancel
        with self.assertRaises(WorkflowCancelled):self.publish()
        self.assertEqual(self.f.logger.events[-1].stage,'Generating plots')
        self.assertEqual(self.f.logger.events[-1].kind,EventKind.STAGE)
        self.assertIsNone(self.f.logger.events[-1].percent)
        self.assertNotIn(EventKind.COMPLETED,[event.kind for event in self.f.logger.events])
        self.f.assert_clean(self)

    def test_summary_rebuild_uses_same_cancellation_and_terminal_state(self):
        self.f.previous()
        events=[]
        def event(value):
            events.append(value)
            if value.stage=='Dashboard charts':self.f.stopped=True
        with patch('telotale.reports.overview.dashboard.write_summary_dashboard') as renderer:
            with self.assertRaises(WorkflowCancelled):
                execute_run(RunRequest(mode=RunMode.REPORTS,project_path=str(self.f.results)),
                            stop_cb=lambda:self.f.stopped,event_cb=event)
        renderer.assert_not_called()
        self.assertEqual(events[-1].kind,EventKind.CANCELLED)
        self.assertNotIn(EventKind.COMPLETED,[e.kind for e in events])
        self.assertNotIn(EventKind.REPORT_READY,[e.kind for e in events])
        self.f.assert_clean(self)

    def test_cli_summary_rebuild_remains_compatible(self):
        result=subprocess.run([sys.executable,'-m','telotale.cli','reports',str(self.f.results)],
                              capture_output=True,text=True,timeout=60)
        self.assertEqual(result.returncode,0,result.stdout+result.stderr)
        self.assertIn('Reports rebuilt from saved results',result.stdout)
        self.assertIn('publishing',result.stdout)
        self.assertTrue((self.f.results/'nanotel_summary.xlsx').is_file())
        self.f.assert_clean(self)


if __name__=='__main__':unittest.main()
