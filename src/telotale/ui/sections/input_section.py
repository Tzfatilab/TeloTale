from telotale.infrastructure.configuration.design import qt_style
from PySide6.QtCore import Qt, QSize
from PySide6.QtWidgets import QVBoxLayout, QHBoxLayout, QLabel, QLineEdit, QPushButton, QFileDialog

from PySide6.QtGui import QIcon
from telotale.ui.ui_styles import make_card, make_help_button
from telotale.ui.widgets.selection_widgets import SelectCard, SelectionGrid
from telotale.ui.constants import BASE_DIR


class InputSection:
    """
    Mixin providing the input-selection card used by the main window.

    Responsibilities:
    - Build the Input Data card (selection cards + input path row)
    - Provide helpers for browsing and creating folder buttons
    - Expose get_selected_inputs() for other components to query UI state
    """

    def _build_inputs(self):
        """Construct the Input Data card containing selection cards and path row.

        Returns:
            QWidget: a styled card widget (from make_card) containing the input UI.

        Inputs:
            None; uses instance state.
        """
        self.selected_input = "pod5"
        self.cards = {}

        self.input_path = QLineEdit()
        self.input_path.setPlaceholderText("Select input directory...")

        box = make_card("Input Data")
        layout = QVBoxLayout(box)
        layout.setSpacing(16)

        subtitle = QLabel("Select your input data type")
        subtitle.setStyleSheet(qt_style('color: #6b7280; font-size: 14px; background-color: white;'))
        layout.addWidget(subtitle)
        make_help_button(
            box, "Input Data",
            "<h2 style='color:#1d4ed8'>Choose your input</h2>"
            "<p>Select the file type you already have, then choose its folder.</p>"
            "<h3>POD5 · raw signals</h3>"
            "<p>Choose <b>Basecalling</b> to convert raw signals to BAM reads. "
            "The workflow then separates reads by barcode for NanoTel.</p>"
            "<h3>BAM · basecalled reads</h3>"
            "<p>Basecalling is skipped. NanoTel reads BAM directly, without a FASTQ copy. "
            "The original BAM retains modification tags for methylation analysis.</p>"
            "<h3>FASTQ · sequence reads</h3>"
            "<p>Barcode folders are used directly. If the reads have not been "
            "split by barcode, Dorado demultiplexes them first using the "
            "configured kit.</p>"
            "<hr><p>Results are saved in the <b>Output Path</b> selected below.</p>",
            subtitle
        )

        row = SelectionGrid(3, spacing=20, minimum_card_width=260)

        for key, label, desc in [
            ("pod5", "POD5 (Raw Signals)", "Start from raw POD5 signals."),
            ("bam", "BAM (Basecalled)", "Analyze basecalled BAM reads."),
            ("fastq", "FASTQ", "Use existing FASTQ files."),
        ]:
            card = SelectCard(key, label, desc, theme="blue")
            card.mousePressEvent = lambda e, k=key: self._select_input(k)
            self.cards[key] = card
            row.add_card(card)

        layout.addWidget(row)

        path_row = QHBoxLayout()
        path_row.setSpacing(8)

        label = QLabel("Input Path")
        label.setFixedWidth(80)
        label.setStyleSheet(qt_style('font-weight: 700; color: #374151;'))
        label.setAlignment(Qt.AlignCenter)

        button = self._create_folder_button(self._browse_input)

        path_row.addWidget(label)
        path_row.addWidget(self.input_path)
        path_row.addWidget(button)

        layout.addLayout(path_row)
        self.input_status = QLabel()
        self.input_status.setWordWrap(True)
        self.input_status.setStyleSheet(qt_style('color: @text_muted@; font-size: 12px;'))
        self.input_status.hide()
        layout.addWidget(self.input_status)
        self._select_input("pod5")
        self.input_path.textChanged.connect(self._on_preparation_input_changed)

        return box

    def _select_input(self, key):
        """Mark the given input card as selected and update visuals.

        Args:
            key (str): one of "pod5", "bam", "fastq".

        Returns:
            None.
        """
        if key not in self.cards:
            raise ValueError(f"Unsupported GUI input type: {key}")
        if key != getattr(self, "selected_input", None):
            self._on_preparation_input_changed()
        self.selected_input = key
        self._update_bam_methylation_state()
        for k, card in self.cards.items():
            card.set_selected(k == key)
        if hasattr(self, "workflow_cards"):
            self._update_workflow_availability()
            if hasattr(self, "nanotel_options_card"):
                self._update_advanced_options_state()


    def _browse_input(self, edit=None):
        """Open a directory picker and place the chosen path into the provided QLineEdit.

        Args:
            edit (QLineEdit|None): widget to fill; if None uses self.input_path.

        Returns:
            None.
        """
        if edit is None:
            edit = self.input_path
        path = QFileDialog.getExistingDirectory(self, "Select input", edit.text())
        if path:
            edit.setText(path)

    def get_selected_inputs(self):
        """Return the selected input paths according to the current UI selection.

        Returns:
            dict: keys: 'pod5', 'fastq', 'bam' with path strings (empty if not selected).

        Inputs:
            None; uses instance state.
        """
        return {
            "pod5": self.input_path.text() if self.selected_input == "pod5" else "",
            "fastq": self.input_path.text() if self.selected_input == "fastq" else "",
            "bam": self.input_path.text() if self.selected_input == "bam" else "",
        }

    def _create_folder_button(self, callback):
        """
        Create a standardized folder-browse QPushButton.

        Args:
            callback (callable): function to call when button is clicked.

        Returns:
            QPushButton: configured button with folder icon and styles.
        """
        btn = QPushButton()

        btn.setIcon(
            QIcon(str(BASE_DIR / "icons" / "folder.png"))
        )

        btn.setFixedSize(40,40)
        btn.setIconSize(QSize(55, 55))
        btn.setStyleSheet(qt_style("""
            QPushButton {
                background-color: white;
                border: 1px solid #D1D5DB;
                border-radius: 6px;
            }

            QPushButton:hover {
                border: 1px solid @primary@;
                background-color: #F9FAFB;
            }

            QPushButton:pressed {
                background-color: #F3F4F6;
                border: 1px solid @primary@;
            }
        """))

        btn.clicked.connect(lambda: callback())
        return btn
