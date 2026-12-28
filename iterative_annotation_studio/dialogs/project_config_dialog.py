from __future__ import annotations

from html import escape
from pathlib import Path
from typing import Any, Dict

from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPushButton,
    QSpinBox,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from ..state import normalize_project_config
from ..services.species_catalog import (
    SpeciesRecord,
    default_species_registry_path,
    get_species_catalog,
)


HDF5_SUFFIXES = {'.hdf5', '.h5', '.hdf'}


class PathField(QWidget):
    def __init__(self, text: str = '', *, directory: bool = False, optional: bool = False) -> None:
        super().__init__()
        self.directory = directory
        layout = QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(6)
        self.edit = QLineEdit(text)
        self.edit.setPlaceholderText('Optional' if optional else 'Select a file or directory')
        self.button = QPushButton('Browse…')
        self.button.setProperty('role', 'secondary')
        self.button.clicked.connect(self._browse)
        layout.addWidget(self.edit, 1)
        layout.addWidget(self.button)

    def _browse(self) -> None:
        start = self.edit.text().strip() or str(Path.cwd())
        if self.directory:
            path = QFileDialog.getExistingDirectory(self, 'Select Directory', start)
        else:
            path, _ = QFileDialog.getOpenFileName(self, 'Select File', start, 'All Files (*.*)')
        if path:
            self.edit.setText(path)

    def text(self) -> str:
        return self.edit.text().strip()


class ProjectConfigDialog(QDialog):
    """English, contract-backed project configuration surface."""

    def __init__(self, parent=None, config: Dict[str, Any] | None = None) -> None:
        super().__init__(parent)
        self.setWindowTitle('Project Inputs and Qualification Settings')
        self.resize(940, 680)
        self._config = normalize_project_config(config)
        self.path_fields: Dict[str, PathField] = {}

        root = QVBoxLayout(self)
        intro = QLabel(
            'Configure the files used by the iterative qualification backend. Algorithm defaults are read '
            'from the packaged backend contract; only values explicitly shown here are overridden.'
        )
        intro.setObjectName('InfoBody')
        intro.setWordWrap(True)
        root.addWidget(intro)

        tabs = QTabWidget()
        self.tabs = tabs
        tabs.addTab(self._build_input_tab(), 'Input Files')
        tabs.addTab(self._build_network_tab(), 'Build Network')
        tabs.addTab(self._build_settings_tab(), 'Qualification')
        root.addWidget(tabs, 1)

        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self._validate_and_accept)
        buttons.rejected.connect(self.reject)
        root.addWidget(buttons)
        self._sync_flash_visibility()
        self._sync_abundance_controls()

    def _path_row(
        self,
        form: QFormLayout,
        key: str,
        label: str,
        *,
        directory: bool = False,
        optional: bool = False,
    ) -> PathField:
        field = PathField(str(self._config.get(key, '') or ''), directory=directory, optional=optional)
        self.path_fields[key] = field
        form.addRow(label, field)
        return field

    def _build_input_tab(self) -> QWidget:
        page = QWidget()
        layout = QVBoxLayout(page)
        layout.setContentsMargins(10, 10, 10, 10)
        layout.setSpacing(10)

        core_group = QGroupBox('Core Inputs')
        core_form = QFormLayout(core_group)
        core_form.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
        self._path_row(core_form, 'MGF_PATH', 'Measured spectra (MGF)')
        self._path_row(core_form, 'SEED_PATH', 'Seed annotations')
        self._path_row(core_form, 'PATHWAY_PATH', 'Pathway / reaction pairs')
        self._path_row(core_form, 'MSP_PATH', 'Predicted library (MSP / HDF5)')
        self._path_row(core_form, 'NETWORK_PATH', 'Existing molecular network', optional=True)
        self._path_row(core_form, 'PUBCHEM_MAP_PATH', 'PubChem mapping', optional=True)
        layout.addWidget(core_group)

        pmd_group = QGroupBox('PRPN Database')
        pmd_form = QFormLayout(pmd_group)
        self._path_row(pmd_form, 'PMD_DB_DIR', 'PRPN release directory', directory=True, optional=True)
        self._path_row(pmd_form, 'PMD_COMPOUND_ID_MAP_PATH', 'Compound identifier map', optional=True)
        self.use_release_reaction_edge = QCheckBox('Use reaction_edge.tsv from the selected PRPN release')
        self.use_release_reaction_edge.setChecked(bool(self._config.get('PMD_AUTO_USE_RELEASE_REACTION_EDGE', False)))
        pmd_form.addRow('', self.use_release_reaction_edge)
        layout.addWidget(pmd_group)

        self.use_flash = QCheckBox('Enable the Flash HDF5 reference library')
        self.use_flash.setChecked(bool(self._config.get('USE_FLASH_HDF5_LIBRARY', False)))
        self.use_flash.toggled.connect(self._sync_flash_visibility)
        layout.addWidget(self.use_flash)

        self.flash_group = QGroupBox('Flash Reference Library')
        flash_form = QFormLayout(self.flash_group)
        self._path_row(flash_form, 'FLASH_INDEX_PATH', 'Flash index')
        metadata_default = str(self._config.get('FLASH_METADATA_HDF5_PATH', '') or '')
        if not metadata_default and Path(str(self._config.get('MSP_PATH', '') or '')).suffix.lower() in HDF5_SUFFIXES:
            metadata_default = str(self._config.get('MSP_PATH', '') or '')
        metadata_field = PathField(metadata_default)
        self.path_fields['FLASH_METADATA_HDF5_PATH'] = metadata_field
        flash_form.addRow('HDF5 metadata library', metadata_field)
        self._path_row(flash_form, 'FLASH_GROUP_INDEX_PATH', 'HDF5 group index', optional=True)
        flash_hint = QLabel('The group-index TSV may be empty; the backend will generate or reuse it automatically.')
        flash_hint.setObjectName('MutedLabel')
        flash_hint.setWordWrap(True)
        flash_form.addRow('', flash_hint)
        layout.addWidget(self.flash_group)
        layout.addStretch(1)
        return page

    def _build_network_tab(self) -> QWidget:
        page = QWidget()
        layout = QVBoxLayout(page)
        layout.setContentsMargins(10, 10, 10, 10)
        layout.setSpacing(10)

        overview = QLabel(
            'The standard Build Network step always constructs the MS/MS similarity network. '
            'Optionally, the relational workflow can train a local random-forest model from '
            'abundance profiles and merge the retained edges with the MS/MS network.'
        )
        overview.setObjectName('InfoBody')
        overview.setWordWrap(True)
        layout.addWidget(overview)

        self.use_abundance_network = QCheckBox(
            'Add an ML-filtered abundance network (PRPN-R + PRPN-C)'
        )
        self.use_abundance_network.setObjectName('EnableAbundanceNetwork')
        self.use_abundance_network.setChecked(
            bool(self._config.get('ABUNDANCE_NETWORK_ENABLED', False))
        )
        self.use_abundance_network.toggled.connect(self._sync_abundance_controls)
        layout.addWidget(self.use_abundance_network)

        self.abundance_group = QGroupBox('Abundance Network Inputs')
        self.abundance_group.setObjectName('AbundanceNetworkInputs')
        form = QFormLayout(self.abundance_group)
        form.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
        self._path_row(
            form,
            'ABUNDANCE_MATRIX_PATH',
            'Abundance matrix',
            optional=True,
        )

        self.abundance_sheet = QLineEdit(
            str(self._config.get('ABUNDANCE_MATRIX_SHEET', '1') or '1')
        )
        self.abundance_sheet.setPlaceholderText('1 or worksheet name')
        form.addRow('Worksheet', self.abundance_sheet)

        self.abundance_feature_id_column = QLineEdit(
            str(self._config.get('ABUNDANCE_FEATURE_ID_COLUMN', 'Alignment ID') or 'Alignment ID')
        )
        self.abundance_feature_id_column.setPlaceholderText('Alignment ID')
        form.addRow('Feature ID column', self.abundance_feature_id_column)

        self.abundance_include_regex = QLineEdit(
            str(self._config.get('ABUNDANCE_SAMPLE_INCLUDE_REGEX', '') or '')
        )
        self.abundance_include_regex.setPlaceholderText('Optional regular expression')
        form.addRow('Include sample columns', self.abundance_include_regex)

        self.abundance_exclude_regex = QLineEdit(
            str(self._config.get('ABUNDANCE_SAMPLE_EXCLUDE_REGEX', '') or '')
        )
        self.abundance_exclude_regex.setPlaceholderText('Optional regular expression')
        form.addRow('Exclude sample columns', self.abundance_exclude_regex)

        self.abundance_exclude_columns = QLineEdit(
            str(self._config.get('ABUNDANCE_SAMPLE_EXCLUDE_COLUMNS', '') or '')
        )
        self.abundance_exclude_columns.setPlaceholderText(
            'Comma-separated metadata columns'
        )
        form.addRow('Exclude metadata columns', self.abundance_exclude_columns)
        layout.addWidget(self.abundance_group)

        layout.addStretch(1)
        return page

    def _build_settings_tab(self) -> QWidget:
        page = QWidget()
        layout = QVBoxLayout(page)
        layout.setContentsMargins(10, 10, 10, 10)
        layout.setSpacing(10)

        self.species_prior_group = self._build_species_prior_group()
        layout.addWidget(self.species_prior_group)

        runtime_group = QGroupBox('Runtime')
        self.runtime_group = runtime_group
        runtime_group.setObjectName('RuntimeSettingsGroup')
        runtime_layout = QVBoxLayout(runtime_group)
        runtime_layout.setSpacing(8)

        output_label = QLabel('Backend output directory')
        output_label.setObjectName('MutedLabel')
        runtime_layout.addWidget(output_label)
        output_layout = QHBoxLayout()
        output_layout.setSpacing(8)
        self.output_dir = QLineEdit(str(self._config.get('OUTPUT_DIR', 'results_gui_run') or 'results_gui_run'))
        self.output_dir.setMinimumHeight(30)
        output_button = QPushButton('Browse…')
        output_button.setMinimumHeight(30)
        output_button.setMinimumWidth(96)
        output_button.setProperty('role', 'secondary')
        output_button.clicked.connect(self._browse_output)
        output_layout.addWidget(self.output_dir, 1)
        output_layout.addWidget(output_button)
        runtime_layout.addLayout(output_layout)

        runtime_options = QHBoxLayout()
        runtime_options.setSpacing(10)

        self.max_iterations = QSpinBox()
        self.max_iterations.setMinimumHeight(30)
        self.max_iterations.setRange(1, 50)
        self.max_iterations.setValue(int(self._config.get('MAX_ITERATIONS', 10) or 10))

        self.num_processes = QSpinBox()
        self.num_processes.setMinimumHeight(30)
        self.num_processes.setRange(1, 64)
        self.num_processes.setValue(int(self._config.get('NUM_PROCESSES', 4) or 4))

        self.pathway_depth = QSpinBox()
        self.pathway_depth.setMinimumHeight(30)
        self.pathway_depth.setRange(1, 10)
        self.pathway_depth.setValue(int(self._config.get('PATHWAY_MAX_DISTANCE', 1) or 1))

        for label_text, control in (
            ('Maximum iterations', self.max_iterations),
            ('Parallel processes', self.num_processes),
            ('Pathway search depth', self.pathway_depth),
        ):
            field = QWidget()
            field_layout = QVBoxLayout(field)
            field_layout.setContentsMargins(0, 0, 0, 0)
            field_layout.setSpacing(4)
            label = QLabel(label_text)
            label.setObjectName('MutedLabel')
            field_layout.addWidget(label)
            field_layout.addWidget(control)
            runtime_options.addWidget(field, 1)
        runtime_layout.addLayout(runtime_options)
        layout.addWidget(runtime_group)

        settings_row = QHBoxLayout()
        settings_row.setSpacing(10)
        left_column = QVBoxLayout()
        left_column.setSpacing(10)
        right_column = QVBoxLayout()
        right_column.setSpacing(10)

        decision_group = QGroupBox('Decision Gates')
        decision_form = QFormLayout(decision_group)
        self.auto_threshold = QDoubleSpinBox()
        self.auto_threshold.setRange(0.0, 1.0)
        self.auto_threshold.setDecimals(3)
        self.auto_threshold.setSingleStep(0.02)
        self.auto_threshold.setValue(float(self._config.get('AUTO_ACCEPT_SCORE_THRESHOLD', 0.0) or 0.0))
        decision_form.addRow('Auto-accept score threshold', self.auto_threshold)

        self.min_ms2_score = QDoubleSpinBox()
        self.min_ms2_score.setRange(0.0, 1.0)
        self.min_ms2_score.setDecimals(3)
        self.min_ms2_score.setSingleStep(0.02)
        self.min_ms2_score.setValue(float(self._config.get('AUTO_ACCEPT_MIN_MS2_SCORE', 0.20) or 0.0))
        decision_form.addRow('Minimum MS2 score for auto-accept', self.min_ms2_score)

        self.evidence_policy = QComboBox()
        for label, value in (
            ('Direct or PRPN-supported', 'direct_or_prpn_supported'),
            ('Direct evidence only', 'direct_only'),
            ('No frontier-only evidence', 'no_frontier'),
            ('Any evidence', 'any'),
        ):
            self.evidence_policy.addItem(label, value)
        policy_index = self.evidence_policy.findData(str(self._config.get('AUTO_ACCEPT_EVIDENCE_POLICY', 'direct_or_prpn_supported')))
        self.evidence_policy.setCurrentIndex(max(0, policy_index))
        decision_form.addRow('Auto-accept evidence policy', self.evidence_policy)

        self.nam_mode = QComboBox()
        for label, value in (
            ('Aggressive tie-break', 'aggressive_tie_break'),
            ('Tie-break only', 'tie_break_only'),
            ('Disabled', 'disabled'),
        ):
            self.nam_mode.addItem(label, value)
        nam_index = self.nam_mode.findData(str(self._config.get('NAM_APPLY_MODE', 'aggressive_tie_break')))
        self.nam_mode.setCurrentIndex(max(0, nam_index))
        decision_form.addRow('NAM application mode', self.nam_mode)
        right_column.addWidget(decision_group)

        scoring_group = QGroupBox('Scoring')
        scoring_form = QFormLayout(scoring_group)
        self.min_score = QDoubleSpinBox()
        self.min_score.setRange(0.0, 1.0)
        self.min_score.setDecimals(3)
        self.min_score.setSingleStep(0.01)
        self.min_score.setValue(float(self._config.get('MIN_SCORE_THRESHOLD', 0.05) or 0.0))
        scoring_form.addRow('Minimum candidate score', self.min_score)

        self.ms2_score_mode = QComboBox()
        for label, value in (
            ('MS-DIAL-like MS2', 'msdial-like'),
            ('Weighted dot product', 'weighted_dot_product'),
            ('ASFAM MS2 without RT', 'asfam_ms2_no_rt'),
            ('Backend current mode', 'current'),
        ):
            self.ms2_score_mode.addItem(label, value)
        mode = str(self._config.get('MS2_SCORE_MODE', 'msdial-like') or 'msdial-like').lower().replace('_', '-')
        if mode in {'msdial-like', 'msdial', 'ms-dial'}:
            mode = 'msdial-like'
        mode_index = self.ms2_score_mode.findData(mode)
        self.ms2_score_mode.setCurrentIndex(max(0, mode_index))
        scoring_form.addRow('MS2 scoring mode', self.ms2_score_mode)
        left_column.addWidget(scoring_group)
        left_column.addStretch(1)
        right_column.addStretch(1)
        settings_row.addLayout(left_column, 1)
        settings_row.addLayout(right_column, 1)
        layout.addLayout(settings_row)
        layout.addStretch(1)
        return page

    def _build_species_prior_group(self) -> QGroupBox:
        group = QGroupBox('Species Prior')
        form = QFormLayout(group)
        form.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)

        self.species_strategy = QComboBox()
        for label, value in (
            ('Plant-wide soft prior', 'plant_wide_soft'),
            ('Plant + target species (soft)', 'plant_target_soft'),
            ('Off', 'off'),
        ):
            self.species_strategy.addItem(label, value)
        strategy = str(self._config.get('SPECIES_PRIOR_STRATEGY', 'plant_wide_soft') or 'plant_wide_soft')
        strategy_index = self.species_strategy.findData(strategy)
        self.species_strategy.setCurrentIndex(max(0, strategy_index))
        form.addRow('Prior strategy', self.species_strategy)

        registry_path = str(self._config.get('SPECIES_PRIOR_REGISTRY_PATH', '') or '')
        # Saved projects may move between workstations.  If their original
        # registry path is no longer available, honor the launcher/environment
        # fallback instead of leaving an otherwise portable project unusable.
        if registry_path and not Path(registry_path).is_file():
            fallback_registry = default_species_registry_path()
            if fallback_registry.is_file():
                registry_path = str(fallback_registry)
        self.species_catalog = get_species_catalog(registry_path or None)
        self.species_search = QComboBox()
        self.species_search.setEditable(True)
        # QComboBox's built-in completer and an eagerly opened popup both take
        # keyboard focus from the editor on Windows.  Results are populated in
        # the dropdown, but the user stays in the line edit until they press
        # Down or click the arrow.
        self.species_search.setCompleter(None)
        self.species_search.setInsertPolicy(QComboBox.NoInsert)
        self.species_search.setMaxVisibleItems(10)
        self.species_search.setMinimumContentsLength(34)
        self.species_search.lineEdit().setClearButtonEnabled(True)
        self.species_search.lineEdit().setPlaceholderText(
            'Type at least 2 letters of a scientific name or curated alias…'
        )
        self.species_search.setToolTip(
            'Keep typing, then press Down or click the arrow and select a resolved species.'
        )
        form.addRow('Target species', self.species_search)

        resolved = self.species_catalog.resolve(
            taxon_id=str(self._config.get('SPECIES_PRIOR_TARGET_TAXON_ID', '') or ''),
            scientific_name=str(self._config.get('SPECIES_PRIOR_TARGET_NAME', '') or ''),
        )
        self._selected_species = resolved or SpeciesRecord.from_config(self._config)
        if self._selected_species is not None:
            self.species_search.addItem(self._selected_species.display_text, self._selected_species)
            self.species_search.setCurrentIndex(0)
            self.species_search.setEditText(self._selected_species.scientific_name)
        else:
            self.species_search.setCurrentIndex(-1)

        self.species_summary = QLabel()
        self.species_summary.setWordWrap(True)
        self.species_summary.setObjectName('InfoBody')
        form.addRow('', self.species_summary)

        helper = QLabel('Soft priors adjust candidate ranking only; they never exclude a candidate.')
        helper.setWordWrap(True)
        helper.setObjectName('MutedLabel')
        form.addRow('', helper)

        self.species_source_status = QLabel(self.species_catalog.status_text)
        self.species_source_status.setWordWrap(True)
        self.species_source_status.setObjectName('MutedLabel')
        self.species_source_status.setToolTip(str(self.species_catalog.registry_path))
        form.addRow('Source', self.species_source_status)

        self.species_search.lineEdit().textEdited.connect(self._on_species_query_changed)
        self.species_search.currentIndexChanged.connect(self._on_species_index_changed)
        self.species_strategy.currentIndexChanged.connect(self._sync_species_prior_controls)
        self._update_species_summary()
        self._sync_species_prior_controls()
        return group

    def _on_species_query_changed(self, query: str) -> None:
        search_query = query.strip()
        editor = self.species_search.lineEdit()
        had_focus = editor.hasFocus()
        cursor_position = editor.cursorPosition()
        if self._selected_species is not None and search_query.casefold() != self._selected_species.scientific_name.casefold():
            self._selected_species = None
            self._update_species_summary()
        compact_query = ''.join(character for character in search_query if character.isalnum())
        results = self.species_catalog.search(search_query, limit=10) if len(compact_query) >= 2 else []
        self.species_search.blockSignals(True)
        try:
            self.species_search.clear()
            for record in results:
                self.species_search.addItem(record.display_text, record)
            self.species_search.setCurrentIndex(-1)
            self.species_search.setEditText(query)
            editor.setCursorPosition(min(cursor_position, len(query)))
        finally:
            self.species_search.blockSignals(False)
        if had_focus:
            editor.setFocus()

    def _on_species_index_changed(self, index: int) -> None:
        if index < 0:
            return
        record = self.species_search.itemData(index)
        if isinstance(record, SpeciesRecord):
            self._select_species(record, index=index)

    def _select_species(self, record: SpeciesRecord, *, index: int = -1) -> None:
        self._selected_species = record
        self.species_search.blockSignals(True)
        try:
            if index < 0:
                for candidate_index in range(self.species_search.count()):
                    if self.species_search.itemData(candidate_index) == record:
                        index = candidate_index
                        break
            if index < 0:
                self.species_search.insertItem(0, record.display_text, record)
                index = 0
            self.species_search.setCurrentIndex(index)
            self.species_search.setEditText(record.scientific_name)
        finally:
            self.species_search.blockSignals(False)
        self._update_species_summary()

    def _update_species_summary(self) -> None:
        record = self._selected_species
        if record is None:
            self.species_summary.setText(
                'No target species selected. Plant-wide evidence remains available as the safe default.'
            )
            self.species_summary.setToolTip('')
            return
        lineage = ' / '.join(part for part in (record.order, record.family, record.genus) if part)
        lineage_text = escape(lineage or 'Taxonomy resolved')
        self.species_summary.setText(
            f'<b><i>{escape(record.scientific_name)}</i></b> &nbsp;·&nbsp; {lineage_text}<br>'
            f'{record.unique_compounds:,} reported compounds &nbsp;·&nbsp; '
            f'{record.occurrence_rows:,} occurrence records &nbsp;·&nbsp; '
            f'{len(record.source_databases)} evidence sources'
        )
        tooltip_parts = [record.taxon_id, record.taxon_source, record.source_database_text]
        self.species_summary.setToolTip('\n'.join(part for part in tooltip_parts if part))

    def _sync_species_prior_controls(self) -> None:
        target_enabled = self.species_strategy.currentData() == 'plant_target_soft'
        self.species_search.setEnabled(target_enabled and self.species_catalog.available)
        self.species_summary.setEnabled(target_enabled)

    def _browse_output(self) -> None:
        path = QFileDialog.getExistingDirectory(
            self,
            'Select Backend Output Directory',
            self.output_dir.text().strip() or str(Path.cwd()),
        )
        if path:
            self.output_dir.setText(path)

    def _sync_flash_visibility(self) -> None:
        if hasattr(self, 'flash_group'):
            self.flash_group.setVisible(bool(self.use_flash.isChecked()))

    def _sync_abundance_controls(self) -> None:
        enabled = bool(
            hasattr(self, 'use_abundance_network')
            and self.use_abundance_network.isChecked()
        )
        if hasattr(self, 'abundance_group'):
            self.abundance_group.setEnabled(enabled)
    def _validate_and_accept(self) -> None:
        if self.species_strategy.currentData() == 'plant_target_soft':
            if not self.species_catalog.available:
                QMessageBox.warning(
                    self,
                    'Species Registry Unavailable',
                    'The curated occurrence registry could not be opened. Choose the plant-wide prior or restore the registry.',
                )
                return
            if self._selected_species is None:
                QMessageBox.warning(
                    self,
                    'Select a Target Species',
                    'Choose a resolved species from the search results before using the target-species prior.',
                )
                return
        required = {
            'MGF_PATH': 'Measured spectra (MGF)',
            'SEED_PATH': 'Seed annotations',
            'PATHWAY_PATH': 'Pathway / reaction pairs',
            'MSP_PATH': 'Predicted library',
        }
        missing = [label for key, label in required.items() if not self.path_fields[key].text()]
        if missing:
            QMessageBox.warning(self, 'Incomplete Configuration', 'Required inputs are missing:\n• ' + '\n• '.join(missing))
            return
        if self.use_flash.isChecked():
            if not self.path_fields['FLASH_INDEX_PATH'].text():
                QMessageBox.warning(self, 'Incomplete Configuration', 'FLASH_INDEX_PATH is required when the Flash library is enabled.')
                return
            metadata = self.path_fields['FLASH_METADATA_HDF5_PATH'].text()
            library = self.path_fields['MSP_PATH'].text()
            if not metadata and Path(library).suffix.lower() not in HDF5_SUFFIXES:
                QMessageBox.warning(self, 'Incomplete Configuration', 'Select an HDF5 metadata library for the Flash index.')
                return
        if self.use_abundance_network.isChecked():
            if not self.path_fields['ABUNDANCE_MATRIX_PATH'].text():
                QMessageBox.warning(
                    self,
                    'Incomplete Configuration',
                    'Select an abundance matrix when the ML-filtered abundance network is enabled.',
                )
                return
            if not self.path_fields['PMD_DB_DIR'].text():
                QMessageBox.warning(
                    self,
                    'Incomplete Configuration',
                    'Select a PRPN release directory. The abundance model requires its PRPN-R and PRPN-C layers.',
                )
                return
            if not self.abundance_feature_id_column.text().strip():
                QMessageBox.warning(
                    self,
                    'Incomplete Configuration',
                    'Enter the abundance Feature ID column.',
                )
                return
        self.accept()

    def values(self) -> Dict[str, Any]:
        values = normalize_project_config(self._config)
        for key, field in self.path_fields.items():
            values[key] = field.text()
        values['OUTPUT_DIR'] = self.output_dir.text().strip() or 'results_gui_run'
        values['PMD_AUTO_USE_RELEASE_REACTION_EDGE'] = bool(self.use_release_reaction_edge.isChecked())
        values['USE_FLASH_HDF5_LIBRARY'] = bool(self.use_flash.isChecked())
        values['ABUNDANCE_NETWORK_ENABLED'] = bool(
            self.use_abundance_network.isChecked()
        )
        values['ABUNDANCE_MATRIX_SHEET'] = (
            self.abundance_sheet.text().strip() or '1'
        )
        values['ABUNDANCE_FEATURE_ID_COLUMN'] = (
            self.abundance_feature_id_column.text().strip() or 'Alignment ID'
        )
        values['ABUNDANCE_SAMPLE_INCLUDE_REGEX'] = (
            self.abundance_include_regex.text().strip()
        )
        values['ABUNDANCE_SAMPLE_EXCLUDE_REGEX'] = (
            self.abundance_exclude_regex.text().strip()
        )
        values['ABUNDANCE_SAMPLE_EXCLUDE_COLUMNS'] = (
            self.abundance_exclude_columns.text().strip()
        )
        if not values['USE_FLASH_HDF5_LIBRARY']:
            values['FLASH_INDEX_PATH'] = ''
            values['FLASH_METADATA_HDF5_PATH'] = ''
            values['FLASH_GROUP_INDEX_PATH'] = ''
        elif not values['FLASH_METADATA_HDF5_PATH'] and Path(values['MSP_PATH']).suffix.lower() in HDF5_SUFFIXES:
            values['FLASH_METADATA_HDF5_PATH'] = values['MSP_PATH']
        values['PATHWAY_MAX_DISTANCE'] = int(self.pathway_depth.value())
        values['MAX_ITERATIONS'] = int(self.max_iterations.value())
        values['NUM_PROCESSES'] = int(self.num_processes.value())
        values['AUTO_ACCEPT_SCORE_THRESHOLD'] = float(self.auto_threshold.value())
        values['AUTO_ACCEPT_MIN_MS2_SCORE'] = float(self.min_ms2_score.value())
        values['AUTO_ACCEPT_EVIDENCE_POLICY'] = str(self.evidence_policy.currentData())
        values['NAM_APPLY_MODE'] = str(self.nam_mode.currentData())
        values['MIN_SCORE_THRESHOLD'] = float(self.min_score.value())
        values['MS2_SCORE_MODE'] = str(self.ms2_score_mode.currentData())
        values['SPECIES_PRIOR_STRATEGY'] = str(self.species_strategy.currentData())
        values['SPECIES_PRIOR_REGISTRY_PATH'] = str(self.species_catalog.registry_path)
        if self._selected_species is not None:
            values.update(self._selected_species.config_values())
        else:
            for key in (
                'SPECIES_PRIOR_TARGET_NAME',
                'SPECIES_PRIOR_TARGET_TAXON_ID',
                'SPECIES_PRIOR_TARGET_GENUS',
                'SPECIES_PRIOR_TARGET_FAMILY',
                'SPECIES_PRIOR_TARGET_ORDER',
                'SPECIES_PRIOR_TARGET_SOURCE',
                'SPECIES_PRIOR_TARGET_SOURCE_DBS',
            ):
                values[key] = ''
            values['SPECIES_PRIOR_TARGET_UNIQUE_COMPOUNDS'] = 0
            values['SPECIES_PRIOR_TARGET_OCCURRENCE_ROWS'] = 0
        return normalize_project_config(values)
