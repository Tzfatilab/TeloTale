"""Configuration section for the main UI.

Provides organism selection used by the workflow configuration panel.
"""
from telotale.infrastructure.configuration.design import qt_style

from PySide6.QtWidgets import QLabel, QVBoxLayout, QHBoxLayout, QComboBox
from PySide6.QtCore import Qt

from telotale.ui.ui_styles import make_card
from telotale.infrastructure.configuration.profiles import reference_library


class ConfigSection:
    """Mixin that builds the Configuration card used in the main window."""

    def _selected_organism(self):
        """Return the biological organism independently of a reference label."""
        choice = self.organism.currentData()
        if isinstance(choice, dict):
            return choice['organism']
        return self.organism.currentText().lower().replace(' ', '')

    def _refresh_reference_choices(self, config, default_organism=None):
        """Show the general named-reference catalog in the run selector."""
        previous = self.organism.currentData()
        previous_text = self.organism.currentText()
        empty = self.organism.currentIndex() < 0
        library = reference_library(config['paths'])
        selected = default_organism or (previous.get('organism') if isinstance(previous, dict) else None)
        self.organism.blockSignals(True)
        self.organism.clear()
        for key, item in library.items():
            label = 'Zebra Fish' if key == 'zebrafish' and item['name'] == 'Zebrafish' else item['name']
            self.organism.addItem(label, dict(organism=key, name=item['name'], path=item['path']))
            self.organism.setItemData(self.organism.count()-1, item['path'], Qt.ToolTipRole)
        index = next((i for i in range(self.organism.count()) if self.organism.itemData(i)['organism'] == selected), -1)
        if index < 0 and not empty:
            index = self.organism.findText(previous_text)
        if index < 0 and selected:
            index = 0
        self.organism.setCurrentIndex(index)
        self.organism.blockSignals(False)

    def _build_profile_selector(self):
        """Profile choice anchored at the bottom of the sidebar.

        Inputs:
            None; uses instance state.

        Returns:
            QVBoxLayout instance.
        """
        profile_row = QVBoxLayout()
        profile_row.setContentsMargins(0, 0, 0, 0)
        profile_row.setSpacing(8)
        profile_label = QLabel("Profile")
        profile_label.setStyleSheet(qt_style('font-weight: 700; color: @border@; background: transparent;'))
        self.run_profile = QComboBox()
        self.run_profile.setMinimumWidth(0)
        self.run_profile.setFixedHeight(30)
        self.run_profile.setStyleSheet(qt_style("""
            QComboBox { padding: 3px 10px; background: white; color: @primary@; }
            QComboBox QAbstractItemView {
                background: white; color: @primary@;
                selection-background-color: white; selection-color: @primary@;
            }
            QComboBox QAbstractItemView::item:selected { background: white; color: @primary@; }
        """))
        self.run_profile.setAccessibleName("Run configuration profile")
        self.run_profile.setToolTip("Choose the saved configuration for the next run.")
        self.run_profile.currentTextChanged.connect(self._select_run_profile)
        profile_row.addWidget(profile_label)
        profile_row.addWidget(self.run_profile)
        return profile_row


    def _build_config(self):
        """Construct the configuration UI card.

        Returns:
            QWidget: styled card widget containing organism selection controls.

        Inputs:
            None; uses instance state.
        """
        box = make_card("Configuration")
        self.organism_card = box
        box.setStyleSheet(qt_style(box.styleSheet() + '\n            QGroupBox {\n                padding-top: 12px;\n            }\n        '))
        layout = QVBoxLayout()

        # Organism can still be overridden for this run.
        row = QHBoxLayout()
        row.setAlignment(Qt.AlignLeft)
        row.setSpacing(10)

        label = QLabel("Organism")
        label.setStyleSheet(qt_style('font-weight: 700; color: #374151;'))
        label.setFixedWidth(80)
        label.setAlignment(Qt.AlignVCenter)

        # Combobox containing supported organism presets.
        self.organism = QComboBox()
        self.organism.addItems([
            "Mouse",
            "Human",
            "Zebra Fish"
        ])
        self.organism.setMinimumWidth(260)

        row.addWidget(label)
        row.addWidget(self.organism, 1)

        layout.addLayout(row)

        box.setLayout(layout)

        return box
