"""Report-only mode locks every unused control and can return to refiltering."""
import os
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from pathlib import Path
import sys
import unittest
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/'dorado_gui')]
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication,QWidget,QVBoxLayout,QComboBox,QPushButton
from PySide6.QtTest import QTest
from gui.sections.advanced_section import AdvancedSection
from gui.sections.output_section import OutputSection
from gui.ui_styles import apply_global_style


class ReportModeHost(QWidget,AdvancedSection,OutputSection):
    def __init__(self):
        super().__init__()
        apply_global_style(self)
        self.selected_workflows={'post_analysis'}
        self.organism=QComboBox()
        self.organism.addItems(['human','mouse'])
        self.organism_card=QWidget()
        self.basecalling_options_card=QWidget()
        self.nanotel_options_card=self._build_nanotel_options()
        layout=QVBoxLayout(self)
        layout.addWidget(self.nanotel_options_card)
        layout.addWidget(self._build_output())
        self.output_input['edit'].setText('original output folder')
        self._update_advanced_options_state()
        self.resize(660,340)
        self.show()

    def _create_folder_button(self,callback):
        return QPushButton('Browse')


class ReportModeUiChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app=QApplication.instance() or QApplication([])

    def setUp(self):
        self.host=ReportModeHost()
        self.app.processEvents()

    def tearDown(self):
        self.host.close()
        self.host.deleteLater()
        self.app.processEvents()

    def test_modes_are_exclusive_and_refilter_is_default(self):
        h=self.host
        self.assertTrue(h.refilter_saved_reads.isChecked())
        self.assertFalse(h.rebuild_reports_only.isChecked())
        QTest.mouseClick(h.rebuild_reports_only,Qt.LeftButton)
        self.assertTrue(h.rebuild_reports_only.isChecked())
        self.assertFalse(h.refilter_saved_reads.isChecked())
        self.assertTrue(h.rebuild_reports_only.isEnabled())
        self.assertIn('locked',h.report_mode_help.text())

    def test_reports_only_blocks_editing_summary_and_output_browse(self):
        h=self.host
        fields=[h.read_length,h.max_telomere_start,h.min_density_threshold,h.short_telomere_threshold]
        values=[field.text() for field in fields]
        h.summary_only.setChecked(True)
        h.rebuild_reports_only.setChecked(True)
        for field,value in zip(fields,values):
            self.assertFalse(field.isEnabled())
            QTest.keyClicks(field,'999')
            self.assertEqual(field.text(),value)
        self.assertFalse(h.summary_only_control.isEnabled())
        QTest.mouseClick(h.summary_only,Qt.LeftButton)
        QTest.keyClick(h.summary_only,Qt.Key_Space)
        self.assertTrue(h.summary_only.isChecked())
        for key in ('edit','button','label'):
            self.assertFalse(h.output_input[key].isEnabled())

    def test_refilter_restores_interactivity_without_resetting_values(self):
        h=self.host
        h.read_length.setText('3210')
        h.summary_only.setChecked(True)
        h.rebuild_reports_only.setChecked(True)
        h.refilter_saved_reads.setChecked(True)
        for widget in (h.read_length,h.max_telomere_start,h.min_density_threshold,
                       h.short_telomere_threshold,h.summary_only_control,h.summary_only,
                       *[h.output_input[key] for key in ('edit','button','label')]):
            self.assertTrue(widget.isEnabled())
        self.assertEqual(h.read_length.text(),'3210')
        self.assertTrue(h.summary_only.isChecked())
        self.assertEqual(h.output_input['edit'].text(),'original output folder')

    def test_leaving_reanalysis_clears_reports_only_mode(self):
        h=self.host
        h.rebuild_reports_only.setChecked(True)
        h.selected_workflows={'nanotel'}
        h._update_advanced_options_state()
        self.assertFalse(h.rebuild_reports_only.isChecked())
        self.assertTrue(h.refilter_saved_reads.isChecked())
        self.assertTrue(h.report_mode_widget.isHidden())
        self.assertTrue(h.read_length.isEnabled())
        self.assertTrue(h.summary_only.isEnabled())


if __name__=='__main__':
    unittest.main()
