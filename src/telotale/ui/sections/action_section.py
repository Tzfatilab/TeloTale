"""
Action section - run / cancel buttons.

Provides a reusable mixin that builds the action button row used by the main UI.
"""
from telotale.infrastructure.configuration.design import qt_style
from PySide6.QtWidgets import QHBoxLayout, QPushButton


class ActionSection:
    """Mixin that exposes _build_buttons() to create the action button layout."""

    def _build_buttons(self):
        """Build the horizontal layout containing Run and Cancel buttons.

        Returns:
            QHBoxLayout: layout containing configured Run and Cancel QPushButton widgets.

        Inputs:
            None; uses instance state.
        """
        layout = QHBoxLayout()

        self.run_btn = QPushButton("Run Workflow")
        self.run_btn.clicked.connect(self.show_log_dialog)

        self.cancel_btn = QPushButton("Cancel")
        self.cancel_btn.clicked.connect(self._handle_cancel)

        run_style = """
            QPushButton {
                background: @primary@;
                color: white;
                border: 1px solid @primary@;
                border-radius: 10px;
                padding: 10px 16px;
                font-size: 14px;
                font-weight: 600;
            }
            QPushButton:hover {
                background: @primary_hover@;
                border: 1px solid @primary_hover@;
            }
            QPushButton:pressed {
                background: @primary_pressed@;
                border: 1px solid @primary_pressed@;
            }
        """

        cancel_style = """
            QPushButton {
                background: white;
                color: #374151;
                border: none;
                border-radius: 10px;
                padding: 10px 16px;
                font-size: 14px;
                font-weight: 600;
            }
            QPushButton:hover {
                border: 1px solid @primary@;
                color: @primary@;
                background: white;
            }
            QPushButton:pressed {
                background: @selection@;
                border: 1px solid @primary@;
                color: @primary@;
            }
        """

        self.run_btn.setStyleSheet(qt_style(run_style))
        self.cancel_btn.setStyleSheet(qt_style(cancel_style))

        layout.addWidget(self.run_btn, 2)
        layout.addWidget(self.cancel_btn, 1)

        return layout
