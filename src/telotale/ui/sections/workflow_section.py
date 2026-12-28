from telotale.infrastructure.configuration.design import qt_style
from PySide6.QtWidgets import QLabel, QVBoxLayout, QHBoxLayout

from telotale.ui.ui_styles import make_card, make_help_button
from telotale.ui.widgets.selection_widgets import SelectCard, SelectionGrid


class WorkflowSection:
    """Mixin that builds the Analysis Steps card and provides workflow state helpers."""

    def _build_workflow(self):
        """
        Build the 'Analysis Steps' card containing selectable workflow step cards.

        Args:
            None

        Returns:
            QWidget: styled card widget with selectable workflow steps.
        """
        box = make_card("Analysis Steps")

        layout = QVBoxLayout()
        layout.setSpacing(14)

        subtitle = self.workflow_subtitle = QLabel("Select the analysis steps to run")
        subtitle.setStyleSheet(qt_style('\n            color: #6b7280;\n            font-size: 12px;\n            background-color: white;\n        '))
        layout.addWidget(subtitle)

        row = SelectionGrid(2, spacing=16)

        # Container of SelectCard widgets for each workflow step
        self.workflow_cards = {}

        workflow_items = [
            (
                "basecalling",
                "Basecalling (Dorado)",
                "Convert POD5 to BAM using Dorado."
            ),
            (
                "nanotel",
                "NanoTel Analysis",
                "Analyze telomere content and generate statistics."
            ),
        ]

        for key, title, desc in workflow_items:
            # Create a selectable card and wire the click handler.
            card = SelectCard(key, title, desc, theme="green", title_size=15)
            card.mousePressEvent = lambda e, k=key: self._toggle_workflow(k)

            self.workflow_cards[key] = card
            row.add_card(card)

        layout.addWidget(row)

        box.setLayout(layout)
        make_help_button(
            box, "Analysis Steps",
            "<h2 style='color:#1d4ed8'>Analysis steps</h2>"
            "<h3>Basecalling</h3>"
            "<p><b>Input:</b> raw POD5 signals.<br>"
            "<b>Process:</b> Dorado calls bases and separates barcodes.<br>"
            "<b>Output:</b> basecalled BAM, or directly emitted FASTQ when alignment and modifications are disabled.</p>"
            "<h3>NanoTel Analysis</h3>"
            "<p><b>Input:</b> BAM or FASTQ reads. BAM is read directly without a FASTQ copy.<br>"
            "<b>Process:</b> measures telomeres, filters reads, and calculates statistics.<br>"
            "<b>Output:</b> per-barcode results and a combined summary.</p>"
            "<p>For POD5, select Basecalling first, then optionally NanoTel Analysis. "
            "BAM and FASTQ require NanoTel Analysis only; Basecalling is unavailable.</p>"
            "<hr><h2 style='color:#1d4ed8'>Advanced options</h2>"
            "<h3>Basecalling options</h3>"
            "<p><b>Methylation Type:</b> choose whether to detect modified bases.<br>"
            "<b>Chromosome Mapping:</b> align reads to a reference genome.</p>"
            "<h3>NanoTel options</h3>"
            "<p><b>Summary only:</b> automatically save Excel with barcode statistics, "
            "before/after-filter read tables and available KM results, plus a compact dashboard. Skip "
            "detailed NanoTel plots, per-read FASTA and density/motif track exports. "
            "Detection and filters stay unchanged. Separately selected mapping and "
            "methylation still run.<br>"
            "<b>TVR Mode:</b> leave all choices unselected for no TVR patterns; "
            "choose Preset, TSQ1, or Manual to search for TVRs.<br>"
            "<b>Allow 1 mismatch:</b> permit one difference in telomere and TVR "
            "patterns. Preset always uses exact matching.<br>"
            "<b>Run mapping:</b> map NanoTel reads to the genome.</p>"
            "<h3>Numeric thresholds</h3>"
            "<p><b>Minimum total read length (bp):</b> minimum length of the whole read, "
            "not just its telomere. Shorter reads fail the read-length filter.<br>"
            "<b>Latest telomere start (bp):</b> latest permitted start position "
            "of the telomere in the analyzed sequence. Also sets the minimum margin "
            "by which read length must exceed the running median telomere length.<br>"
            "<b>Minimum telomeric repeat density (%):</b> minimum percentage of the "
            "telomeric region matching telomeric repeats; for example, 75 means 75%.<br>"
            "<b>Short telomere cutoff (bp):</b> telomeres shorter than this value "
            "count as short in the report. This threshold does not itself exclude reads.</p>",
            subtitle
        )

        # Initialize selection state: no workflows selected by default
        self.selected_workflows = set()
        self._update_workflow_availability()

        return box

    def _update_workflow_availability(self):
        """Expose valid steps without selecting prerequisites on the user's behalf.

        Changing input or clearing Basecalling removes dependent selections;
        advanced parameter values are retained for subsequent explicit use.
        """
        pod5 = self.selected_input == 'pod5'
        self.workflow_subtitle.setText(
            'Select Basecalling, then optionally NanoTel Analysis' if pod5
            else 'Select NanoTel Analysis for basecalled reads')
        if not pod5:
            self.selected_workflows.discard('basecalling')
        nanotel_available = not pod5 or 'basecalling' in self.selected_workflows
        if not nanotel_available:
            self.selected_workflows.discard('nanotel')
        for key, enabled, hint in (
            ('basecalling', pod5, 'Requires POD5 raw-signal input.'),
            ('nanotel', nanotel_available, 'Select Basecalling first to analyze POD5 signals.')):
            card = self.workflow_cards[key]
            self._set_option_card_enabled(card, enabled)
            card.setToolTip('' if enabled else hint)
            card.set_selected(key in self.selected_workflows)

    def _toggle_workflow(self, key):
        """
        Toggle selection state for a workflow step.

        Args:
            key (str): identifier of the workflow step (e.g. "basecalling", "nanotel").

        Returns:
            None
        """
        if key not in self.workflow_cards:
            raise ValueError(f"Unsupported GUI analysis step: {key}")
        if not self.workflow_cards[key].isEnabled():
            return
        if key in self.selected_workflows:
            self.selected_workflows.remove(key)
        else:
            self.selected_workflows.add(key)
        self._update_workflow_availability()

        if hasattr(self, "_update_advanced_options_state"):
            self._update_advanced_options_state()

    def _build_workflow_flags(self, inputs):
        """
        Derive boolean flags indicating which workflow steps should run.

        Args:
            inputs (dict): mapping of input types to paths (keys: 'pod5','fastq','bam').

        Returns:
            dict: flags for workflow steps, e.g. {'do_basecalling': bool, 'do_nanotel': bool}
        """
        return {
            "do_basecalling":
                "basecalling" in self.selected_workflows
                and bool(inputs.get("pod5", "")),

            "do_nanotel":
                "nanotel" in self.selected_workflows,
        }
