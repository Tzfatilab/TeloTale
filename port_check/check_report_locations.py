"""Final reports live directly in results; legacy projects and source lookups still work."""
import csv
import json
from pathlib import Path
import re
import sys
import tempfile
import unittest
from urllib.parse import unquote

from openpyxl import Workbook, load_workbook

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from dorado_workflow.operators.report_publication import rebuild_reports
from dorado_workflow.processors.project_sources import ProjectSources
from dorado_workflow.reports.exports.workbook import NanoTelWorkbookWriter
from dorado_workflow.reports.interactive.importers import import_results, ResultImporter
from dorado_workflow.reports.shared.report_identity import report_directory, report_workbook_candidates, summary_dashboard_path
from dorado_workflow.reports.storage.analysis_metadata import analysis_rows
from dorado_workflow.reports.storage.saved_sources import source_folders
from dorado_workflow.reports.storage.source_tables import retained_text


class ReportLocationChecks(unittest.TestCase):
    def setUp(self):
        self.folder = tempfile.TemporaryDirectory()
        self.addCleanup(self.folder.cleanup)
        self.run = Path(self.folder.name) / "Test run with spaces"
        self.results = self.run / "results"
        self.nanotel = self.results / "nanotel"
        self.nanotel.mkdir(parents=True)
        self.params = dict(telomere_pattern="CCCTAA", max_mismatch=1, tvr_patterns=[],
                           min_density=0.75, density_threshold=0.75, max_telomere_start=134,
                           min_read_length=2000, short_telomere_threshold_bp=2000,
                           input_trim_status="untrimmed", summary_only=False, include_km=False)
        self.headers = ["sequence_ID", "Serial", "sequence_length", "telo_density",
                        "telo_density_mismatch", "Telomere_start", "Telomere_length",
                        "Telomere_start_mismatch", "Telomere_length_mismatch"]
        self.rows = [["read-one", 1, 5000, .9, .95, 10, 1200, 10, 1500],
                     ["read-two", 2, 7000, .9, .95, 10, 3100, 10, 3400]]

    def sources(self, summary=False):
        self.params["summary_only"] = summary
        reports = self.results / "reports"
        reports.mkdir(exist_ok=True)
        config = dict(organism="human", nanotel_analysis=self.params,
                      run_nanotel_analysis=True, run_mapping_analysis=False, run_methylation_analysis=False)
        (reports / "post_analysis_config.json").write_text(json.dumps(config))
        for name in ("barcode01_summary.csv", "filtered_summarybarcode01.csv"):
            with (self.nanotel / name).open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(self.headers)
                writer.writerows(self.rows)

    def imported(self):
        run = import_results(self.results)
        if getattr(run, "_track_store", None) is not None:
            self.addCleanup(run._track_store.close)
        return run

    def legacy_workbook(self, destination):
        destination.parent.mkdir(parents=True, exist_ok=True)
        book = Workbook()
        book.remove(book.active)
        for title in ("_source_barcode01", "_source_filtered_barcode01"):
            sheet = book.create_sheet(title)
            sheet.append(self.headers)
            for row in self.rows:
                sheet.append(row)
        sheet = book.create_sheet("_source_Run metadata")
        sheet.append(["Field", "Part", "Value"])
        sheet.append(["settings", 1, json.dumps(dict(nanotel_analysis=self.params, organism="human"))])
        sheet.append(["organism", 1, json.dumps("human")])
        sheet = book.create_sheet("_source_NanoTel analysis facts")
        sheet.append(["Barcode", "Source field", "Value"])
        sheet.append(["barcode01", "canonical_call.length", 1200])
        sheet = book.create_sheet("_source_NanoTel text outputs")
        sheet.append(["Filename", "Part", "Content"])
        sheet.append(["nanotel/barcode01/barcode01_results.txt", 1, "original scientific text"])
        book.save(destination)
        book.close()

    def test_paths_keep_standard_run_and_standalone_folders_separate(self):
        self.assertEqual(report_directory(self.results), self.results)
        self.assertEqual(summary_dashboard_path(self.results).parent, self.results)
        standalone = self.run / "custom-export"
        self.assertEqual(report_directory(standalone), standalone)
        paths = report_workbook_candidates(self.results)
        self.assertEqual(len(paths), len(set(paths)))
        self.assertEqual(paths[0], self.results / "nanotel_results.xlsx")
        self.assertIn(self.nanotel / "nanotel_results.xlsx", paths)

    def test_full_publication_rebuild_and_links_at_results_root(self):
        self.sources()
        barcode = self.nanotel / "barcode01"
        barcode.mkdir()
        note = barcode / "notes.html"
        note.write_text("<html><body>saved barcode notes</body></html>")
        dashboard = rebuild_reports(self.run)
        self.assertEqual(dashboard.parent, self.results)
        self.assertTrue((self.results / "nanotel_results.xlsx").is_file())
        self.assertTrue((self.results / "barcode_summary.pdf").read_bytes().startswith(b"%PDF"))
        self.assertFalse((self.nanotel / "nanotel_results.xlsx").exists())
        self.assertFalse(list(self.nanotel.glob("Dashboard_*.html")))
        links = re.findall(r'href="([^"]*notes[.]html)"', dashboard.read_text(encoding="utf-8"))
        self.assertEqual(len(links), 1)
        saved_note = next(self.results.rglob("notes.html"))
        self.assertEqual((dashboard.parent / unquote(links[0])).resolve(), saved_note.resolve())
        self.assertTrue((dashboard.parent / unquote(links[0])).is_file())
        source = ProjectSources.inspect(self.run)
        self.assertEqual(source.workbook, self.results / "nanotel_results.xlsx")
        rebuilt = rebuild_reports(self.results)
        self.assertEqual(rebuilt, dashboard)
        run = self.imported()
        self.assertEqual(len(run.barcodes[0].reads), 2)
        self.assertEqual(ProjectSources.inspect(self.run).params["telomere_pattern"], "CCCTAA")

    def test_summary_publication_and_workbook_writer_share_root(self):
        self.sources(summary=True)
        run = self.imported()
        written = NanoTelWorkbookWriter(self.nanotel, self.results).write(run=run)
        self.assertEqual(written, self.results / "nanotel_summary.xlsx")
        dashboard = rebuild_reports(self.nanotel)
        self.assertEqual(dashboard, summary_dashboard_path(self.results))
        self.assertTrue((self.results / "nanotel_summary.xlsx").is_file())
        self.assertTrue((self.results / "barcode_summary.pdf").is_file())
        self.assertFalse((self.run / "nanotel_summary.xlsx").exists())
        self.assertIn('data-summary-only="true"', dashboard.read_text(encoding="utf-8"))
        self.assertEqual(rebuild_reports(self.run), dashboard)

    def test_real_post_analysis_publishes_outputs_used_by_gui(self):
        from dorado_workflow.main import setup_context
        from dorado_workflow.operators.workflow_operator import WorkflowOperator
        for summary in (False, True):
            with self.subTest(summary=summary):
                trial = "Summary pipeline" if summary else "Full pipeline"
                context = setup_context(trial, base_output_dir=str(self.run.parent), organism="human", log_level="ERROR")
                try:
                    context.config_manager.update_nanotel_params(dict(self.params, summary_only=summary))
                    nanotel = context.path_manager.get_nanotel_output_dir_path()
                    nanotel.mkdir(parents=True, exist_ok=True)
                    with (nanotel / "barcode01_summary.csv").open("w", newline="") as stream:
                        writer = csv.writer(stream)
                        writer.writerow(self.headers)
                        writer.writerows(self.rows)
                    operator = WorkflowOperator(context)
                    result = operator.run_post_analysis(run_filtration=True, run_mapping=False, run_methylation=False)
                    self.assertTrue(result.success, result.error)
                    report = operator.get_result("report")
                    self.assertIsNotNone(report)
                    self.assertTrue(report.success, report.error)
                    for key in ("dashboard", "nanotel_workbook", "barcode_summary_pdf"):
                        path = Path(report.get_output(key))
                        self.assertTrue(path.is_file(), str(path))
                        self.assertEqual(path.parent, context.path_manager.get_results_dir_path())
                finally:
                    for handler in list(context.logger.logger.handlers):
                        handler.close()
                        context.logger.logger.removeHandler(handler)

    def test_workbook_only_sources_at_new_location(self):
        book = self.results / "nanotel_results.xlsx"
        self.legacy_workbook(book)
        source = ProjectSources.inspect(self.results)
        self.assertEqual(source.workbook, book)
        self.assertIn("barcode01", source.summaries)
        run = self.imported()
        self.assertEqual(len(run.barcodes[0].reads), 2)
        self.assertEqual(analysis_rows(self.results, include_native=False)[0][0]["Value"], 1200)
        self.assertEqual(retained_text(self.results, "barcode01_results.txt"), "original scientific text")

    def test_run_level_workbook_remains_readable(self):
        old = self.run / "nanotel_results.xlsx"
        self.legacy_workbook(old)
        self.assertEqual(ProjectSources.inspect(self.results).workbook, old)
        self.assertEqual(len(self.imported().barcodes[0].reads), 2)

    def test_old_workbook_locations_remain_readable(self):
        for relative in ("nanotel/nanotel_results.xlsx", "nanotel_summary.xlsx"):
            with self.subTest(relative=relative):
                path = self.results / relative
                self.legacy_workbook(path)
                self.assertEqual(ProjectSources.inspect(self.run).workbook, path)
                run = self.imported()
                self.assertEqual(len(run.barcodes[0].reads), 2)
                path.unlink()

    def test_legacy_report_workbook_sources_and_relative_read_references_survive_rebuilds(self):
        original = self.run / "original_details" / "barcode01"
        original.mkdir(parents=True)
        legacy = self.results / "nanotel_results.xlsx"
        self.legacy_workbook(legacy)
        book = load_workbook(legacy)
        sheet = book.create_sheet("_source_Report sources")
        sheet.append(["Barcode", "Original detail folder"])
        sheet.append(["barcode01", "../original_details/barcode01"])
        book.save(legacy)
        book.close()
        self.assertEqual(source_folders(self.nanotel)["barcode01"], original)
        dashboard = rebuild_reports(self.run)
        self.assertEqual(dashboard.parent, self.results)
        backup = self.results / "reports/post_analysis_sources/nanotel_summary.xlsx"
        self.assertTrue(backup.is_file())
        self.assertEqual(source_folders(self.nanotel)["barcode01"], original)
        self.assertEqual(ProjectSources.inspect(self.run).workbook, backup)
        self.assertEqual(len(self.imported().barcodes[0].reads), 2)
        self.assertEqual(rebuild_reports(self.run), dashboard)
        self.assertEqual(source_folders(self.nanotel)["barcode01"], original)
        self.assertEqual(len(self.imported().barcodes[0].reads), 2)
        self.assertEqual(retained_text(self.results, "barcode01_results.txt"), "original scientific text")

    def test_presentation_workbook_does_not_hide_older_original_population(self):
        old = self.nanotel / "nanotel_results.xlsx"
        self.legacy_workbook(old)
        current = self.results / "nanotel_results.xlsx"
        book = Workbook()
        book.active.title = "barcode01"
        book.active.append(["Read", "Telomere length (kb)"])
        book.active.append([1, 1.5])
        book.save(current)
        book.close()
        self.assertEqual(ProjectSources.inspect(self.run).workbook, old)
        self.assertEqual(len(self.imported().barcodes[0].reads), 2)

    def test_new_workbook_precedes_legacy_and_sibling_runs_are_not_scanned(self):
        self.legacy_workbook(self.nanotel / "nanotel_results.xlsx")
        new = self.results / "nanotel_results.xlsx"
        self.legacy_workbook(new)
        sibling = self.run.parent / "Other run"
        sibling.mkdir()
        (sibling / "nanotel_results.xlsx").write_bytes(b"not a workbook")
        importer = ResultImporter(self.results)
        try:
            books = importer.files("nanotel_results.xlsx")
            self.assertEqual(books[0], new)
            self.assertEqual(len(books), 2)
        finally:
            importer.close()
        self.assertEqual(ProjectSources.inspect(self.run).workbook, new)


if __name__ == "__main__":
    unittest.main()
