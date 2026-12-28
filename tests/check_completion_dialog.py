"""Completion messages stay centered over the visible execution window."""
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from PySide6.QtCore import QTimer
from PySide6.QtWidgets import QApplication, QMessageBox
from telotale.ui.app_window import AppWindow


class CompletionDialogChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self):
        self.folder = tempfile.TemporaryDirectory()
        self.window = AppWindow(settings_path=Path(self.folder.name)/"profiles.json")
        self.window.resize(700, 500)
        self.window.move(30, 35)
        self.window.show()
        self.app.processEvents()

    def tearDown(self):
        self.window.close()
        self.window.deleteLater()
        self.app.processEvents()
        self.folder.cleanup()

    def capture_completion(self, report=False):
        if report:
            path = Path(self.folder.name)/"dashboard.html"
            path.write_text("<html></html>", encoding="utf-8")
            self.window._completed_report_path = str(path)
        observed = []
        original_exec = QMessageBox.exec

        def execute(dialog):
            def inspect_and_close():
                observed.append((dialog.parentWidget(), dialog.frameGeometry(),
                                 [button.text() for button in dialog.buttons()]))
                dialog.reject()
            QTimer.singleShot(20, inspect_and_close)
            return original_exec(dialog)

        with patch.object(QMessageBox, "exec", execute):
            self.window._on_workflow_done(True, "Workflow completed successfully")
        self.assertEqual(len(observed), 1)
        return observed[0]

    def assert_centered(self, observed, parent):
        actual_parent, geometry, _ = observed
        self.assertIs(actual_parent, parent)
        expected = parent.frameGeometry().center()
        actual = geometry.center()
        self.assertLessEqual(abs(actual.x()-expected.x()), 1)
        self.assertLessEqual(abs(actual.y()-expected.y()), 1)

    def test_centers_over_moved_execution_log_with_dashboard_button(self):
        self.window._open_execution_log_dialog()
        self.window.log_dialog.resize(600, 300)
        self.window.log_dialog.move(130, 180)
        self.app.processEvents()
        observed = self.capture_completion(report=True)
        self.assert_centered(observed, self.window.log_dialog)
        self.assertIn("Open Dashboard", observed[2])
        self.assertEqual(self.window.progress_bar.value(), 100)

    def test_centers_over_main_window_without_execution_log(self):
        self.assert_centered(self.capture_completion(), self.window)

    def test_hidden_execution_log_uses_main_window(self):
        self.window._open_execution_log_dialog()
        self.window.log_dialog.hide()
        self.assert_centered(self.capture_completion(), self.window)


if __name__ == "__main__":
    unittest.main()
