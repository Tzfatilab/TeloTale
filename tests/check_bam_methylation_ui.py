"""BAM methylation opt-in, validation and worker routing without analysis jobs."""
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
ROOT = Path(__file__).resolve().parents[1]
from PySide6.QtCore import Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication
from telotale.ui.app_window import AppWindow
from telotale.application import execution as pipeline_runner
from telotale.application.models import RunResult, RunRequest


class BamMethylationUiChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self):
        self.folder = tempfile.TemporaryDirectory()
        self.addCleanup(self.folder.cleanup)
        self.window = AppWindow(settings_path=Path(self.folder.name) / "profiles.json")
        self.window.selected_workflows = {"nanotel"}
        self.window._select_input("bam")

    def tearDown(self):
        self.window.close()
        self.window.deleteLater()
        self.app.processEvents()

    def test_default_off_bam_only_and_disabled_without_nanotel(self):
        w = self.window
        self.assertFalse(w.bam_methylation.isChecked())
        self.assertTrue(w.nanotel_options_card.isAncestorOf(w.bam_methylation_control))
        self.assertFalse(w.input_path.parentWidget().isAncestorOf(w.bam_methylation_control))
        self.assertFalse(w.bam_methylation_control.isHidden())
        self.assertTrue(w.bam_methylation.isEnabled())
        w._toggle_workflow("nanotel")
        self.assertFalse(w.bam_methylation.isEnabled())
        self.assertFalse(w._bam_methylation_requested())
        w._toggle_workflow("nanotel")
        self.assertTrue(w.bam_methylation.isEnabled())
        for kind in ("fastq", "pod5"):
            w._select_input(kind)
            self.assertTrue(w.bam_methylation_control.isHidden())
            self.assertFalse(w._bam_methylation_requested())

    def test_switch_keyboard_does_not_silently_request_mapping(self):
        w = self.window
        QTest.keyClick(w.bam_methylation, Qt.Key_Space)
        self.assertTrue(w._bam_methylation_requested())
        self.assertFalse(w.nanotel_mapping.isChecked())
        w.nanotel_mapping.nextCheckState()
        self.assertTrue(w.nanotel_mapping.isChecked())
        with patch('telotale.ui.widgets.advanced_controls.QMessageBox.warning') as warning:
            w.nanotel_mapping.nextCheckState()
        warning.assert_not_called()
        self.assertFalse(w.nanotel_mapping.isChecked())

    def test_missing_or_unknown_tags_block_only_when_requested(self):
        w = self.window
        for tags in (False, None, True):
            inspection = dict(is_aligned=False, has_modifications=tags, bam_files=1, errors=[])
            for enabled in (False, True):
                with self.subTest(tags=tags, enabled=enabled), patch.object(w, "_show_error_dialog") as error:
                    w.bam_methylation.setChecked(enabled)
                    accepted = w._detect_bam_metadata({"bam": "input"}, {"do_nanotel": True}, inspection)
                    self.assertEqual(accepted, not enabled or tags is True)
                    self.assertEqual(error.called, enabled and tags is not True)

    def test_worker_carries_choice_and_ignores_hidden_bam_switch(self):
        w = self.window
        w.bam_methylation.setChecked(True)
        for kind in ("bam", "fastq", "pod5"):
            w._select_input(kind)
            if kind == "pod5":
                w._toggle_workflow("basecalling")
                w._toggle_workflow("nanotel")
            inputs = w._get_selected_inputs()
            worker = w._build_worker(inputs, w._build_workflow_flags(inputs))
            self.assertEqual(worker.request.run_bam_methylation, kind == "bam")
            with patch("telotale.ui.workers.worker_thread.execute_run", return_value=RunResult(0, "done")) as run:
                worker.run()
            self.assertEqual(run.call_args.args[0].run_bam_methylation, kind == "bam")
            worker.deleteLater()

    def test_bam_flag_reaches_workflow_and_no_post_analysis_settings_change(self):
        for enabled in (False, True):
            with self.subTest(enabled=enabled), patch.object(pipeline_runner, "_setup_pipeline_context") as setup, patch.object(pipeline_runner, "apply_run_options"), patch.object(pipeline_runner, "WorkflowOperator") as operator, patch.object(pipeline_runner, "_dispatch_workflow", return_value=True) as dispatch, patch.object(pipeline_runner, "_finish_pipeline_run", return_value=RunResult(0, "done")):
                setup.return_value.config_manager.get_nanotel_params.return_value = {}
                operator.return_value.get_result.return_value = None
                result = pipeline_runner.run(RunRequest(output_dir="output", organism="mouse",
                    bam_path="input", do_basecalling=False, do_nanotel=True,
                    bam_is_aligned=False, bam_has_modifications=True,
                    run_bam_methylation=enabled, non_pod5_trim_status="trimmed"))
                self.assertEqual(result.exit_code, 0)
                self.assertEqual(dispatch.call_args.kwargs["has_methylation"], enabled)
                self.assertFalse(dispatch.call_args.kwargs["nanotel_mapping"])


if __name__ == "__main__":
    unittest.main()
