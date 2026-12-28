from telotale.infrastructure.configuration.design import qt_style
from PySide6.QtWidgets import QVBoxLayout, QHBoxLayout, QLabel, QLineEdit, QFileDialog
from PySide6.QtCore import Qt

from telotale.ui.ui_styles import make_card


class OutputSection:
    """Mixin that builds the Output Path card used in the main UI."""

    def _build_output(self):
        """Construct the output path card.

        Returns:
            QWidget: styled card widget containing the output path row.

        Inputs:
            None; uses instance state.
        """
        box = make_card("Output Path")
        box.setStyleSheet(qt_style(box.styleSheet() + '\n            QGroupBox {\n                padding-top: 12px;\n            }\n        '))

        layout = QVBoxLayout()

        # Build and store the output row (layout + QLineEdit)
        self.output_input = self._path_row(
            "Output",
            "Select output path..."
        )

        layout.addLayout(
            self.output_input["layout"]
        )

        box.setLayout(layout)

        return box

    def _path_row(self, label: str, placeholder: str):
        """
        Create a horizontal row with a label, line edit and folder button.

        Args:
            label: text for the left label.
            placeholder: placeholder text for the QLineEdit.

        Returns:
            dict: { "layout": QHBoxLayout, "edit": QLineEdit }
        """
        layout = QHBoxLayout()
        layout.setAlignment(Qt.AlignLeft)
        layout.setSpacing(8)

        lbl = QLabel(label)
        lbl.setFixedWidth(70)
        lbl.setStyleSheet(qt_style('QLabel { font-size: 14px; font-weight: bold; } QLabel:disabled { color: @text_muted@; }'))

        edit = QLineEdit()
        edit.setPlaceholderText(placeholder)
        edit.setStyleSheet(qt_style('QLineEdit:disabled { color: @text_muted@; background: #f1f5f9; border: 1px solid #d9e0e7; }'))

        def browse():
            """Browse.

            Inputs:
                None.

            Returns:
                None.
            """
            path = QFileDialog.getExistingDirectory(self, f"Select {label}", edit.text())
            if path:
                edit.setText(path)

        # Uses _create_folder_button from the InputSection / AppWindow mixin
        btn = self._create_folder_button(browse)

        layout.addWidget(lbl)
        layout.addWidget(edit)
        layout.addWidget(btn)

        return {"layout": layout, "edit": edit, "button": btn, "label": lbl}
