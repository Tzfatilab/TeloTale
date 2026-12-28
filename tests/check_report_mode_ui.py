"""New-analysis options stay editable without saved-project GUI controls."""
import os
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from pathlib import Path
import sys
import unittest
ROOT=Path(__file__).resolve().parents[1]
from PySide6.QtWidgets import QApplication, QWidget, QVBoxLayout, QComboBox, QPushButton
from telotale.ui.sections.advanced_section import AdvancedSection
from telotale.ui.sections.output_section import OutputSection
from telotale.ui.ui_styles import apply_global_style


class ReportModeHost(QWidget,AdvancedSection,OutputSection):
    def __init__(self):
        super().__init__()
        apply_global_style(self)
        self.selected_workflows={'nanotel'}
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

    def test_saved_report_controls_are_not_created(self):
        for name in ('refilter_saved_reads', 'rebuild_reports_only', 'report_mode_widget'):
            self.assertFalse(hasattr(self.host, name))

    def test_analysis_parameters_summary_and_output_remain_editable(self):
        h = self.host
        for widget in (h.read_length, h.max_telomere_start, h.min_density_threshold,
                       h.short_telomere_threshold, h.summary_only_control, h.summary_only,
                       *[h.output_input[key] for key in ('edit', 'button', 'label')]):
            self.assertTrue(widget.isEnabled())
        h.read_length.setText('100')
        h.summary_only.setChecked(True)
        h._update_advanced_options_state()
        self.assertEqual(h.read_length.text(), '100')
        self.assertTrue(h.summary_only.isChecked())
        self.assertEqual(h.output_input['edit'].text(), 'original output folder')

    def test_nanotel_options_follow_only_nanotel_selection(self):
        h = self.host
        h.selected_workflows = {'basecalling'}
        h._update_advanced_options_state()
        self.assertFalse(h.nanotel_options_card.isEnabled())
        h.selected_workflows.add('nanotel')
        h._update_advanced_options_state()
        self.assertTrue(h.nanotel_options_card.isEnabled())


if __name__=='__main__':
    unittest.main()
