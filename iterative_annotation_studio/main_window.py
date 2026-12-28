from __future__ import annotations

import csv
import json
import locale
import os
import sys
from pathlib import Path
from typing import Any, Callable, Dict, Optional

from PySide6.QtCore import QObject, QProcess, QProcessEnvironment, QSize, Qt, QThread, QTimer, QUrl, Signal
from PySide6.QtGui import QAction, QDesktopServices
from PySide6.QtWidgets import (
    QApplication,
    QFileDialog,
    QFrame,
    QHBoxLayout,
    QLabel,
    QMainWindow,
    QMenu,
    QMessageBox,
    QProgressBar,
    QProgressDialog,
    QSizePolicy,
    QSplitter,
    QStatusBar,
    QToolBar,
    QToolButton,
    QWidget,
)

from . import APP_NAME, APP_ORG, APP_VERSION
from .backend_contract import BACKEND_CONTRACT_VERSION
from .dialogs.project_config_dialog import ProjectConfigDialog
from .models.network_models import EdgeData, NodeData
from .resources.icons import brand_icon, icon
from .resources.theme import apply_release_theme
from .services.pipeline_runner import PipelineRunner
from .services.species_catalog import preload_species_catalog_async
from .services.project_archive import PROJECT_EXTENSION, default_project_filename, load_project_archive, save_project_archive
from .state import DEFAULT_LAYOUT_NAME, AppState, normalize_layout_name, normalize_project_config
from .widgets.network_view import NetworkScene, NetworkView
from .widgets.workbench import AnalysisWorkspace, EvidencePanel, FeatureListPanel


class ProjectLoadWorker(QObject):
    loaded = Signal(object, object)
    failed = Signal(str)

    def __init__(self, project_path: Path, extract_root: Path) -> None:
        super().__init__()
        self.project_path = Path(project_path)
        self.extract_root = Path(extract_root)

    def run(self) -> None:
        try:
            state, meta = load_project_archive(self.project_path, self.extract_root, recompute_layout=False)
        except Exception as exc:
            self.failed.emit(str(exc))
            return
        self.loaded.emit(state, meta)


class ProjectSaveWorker(QObject):
    saved = Signal(object)
    failed = Signal(str)

    def __init__(self, project_path: Path, state: AppState) -> None:
        super().__init__()
        self.project_path = Path(project_path)
        self.state = state

    def run(self) -> None:
        try:
            info = save_project_archive(self.project_path, self.state)
        except Exception as exc:
            self.failed.emit(str(exc))
            return
        self.saved.emit(info)


class LayoutWorker(QObject):
    computed = Signal(object, str)
    failed = Signal(str)

    def __init__(self, state: AppState, layout_name: str) -> None:
        super().__init__()
        self.state = state
        self.layout_name = layout_name

    def run(self) -> None:
        try:
            working = self.state.copy_for_layout()
            working.apply_layout(self.layout_name)
            positions = {node_id: (node.x, node.y) for node_id, node in working.nodes.items()}
        except Exception as exc:
            self.failed.emit(str(exc))
            return
        self.computed.emit(positions, self.layout_name)


class MainWindow(QMainWindow):
    """Functional desktop workbench for iterative metabolite qualification."""

    def __init__(self) -> None:
        super().__init__()
        self.setWindowTitle(APP_NAME)
        self.setObjectName('AppMainWindow')
        self.resize(1600, 980)
        self.setMinimumSize(1280, 780)
        self.setWindowIcon(brand_icon())

        # Production startup is intentionally empty. Demo fixtures are used only
        # by tests and never masquerade as imported analytical data.
        self.state = AppState(with_demo_graph=False)
        self.pipeline_runner = PipelineRunner()
        self.state.project_config = normalize_project_config(
            {**self.pipeline_runner.default_config(), **self.state.project_config}
        )
        self.current_project: Optional[Path] = None
        self.pipeline_process: Optional[QProcess] = None
        self.pending_action: Optional[str] = None
        self.pending_result_json: Optional[Path] = None
        self.package_root = Path(__file__).resolve().parents[1]
        runtime_override = str(os.environ.get('IAS_RUNTIME_DIR', '') or '').strip()
        self.runtime_dir = Path(runtime_override).expanduser() if runtime_override else self.package_root / '.ias_runtime'
        self.runtime_dir.mkdir(parents=True, exist_ok=True)
        self._backend_busy = False
        self._selected_candidate_profile: Optional[Dict[str, Any]] = None
        self._dirty = False
        self._pending_after_save: Optional[Callable[[], None]] = None
        self.project_load_thread: Optional[QThread] = None
        self.project_load_worker: Optional[ProjectLoadWorker] = None
        self.project_load_dialog: Optional[QProgressDialog] = None
        self.project_save_thread: Optional[QThread] = None
        self.project_save_worker: Optional[ProjectSaveWorker] = None
        self.pending_save_path: Optional[Path] = None
        self.layout_thread: Optional[QThread] = None
        self.layout_worker: Optional[LayoutWorker] = None

        self._similarity_refresh_timer = QTimer(self)
        self._similarity_refresh_timer.setSingleShot(True)
        self._similarity_refresh_timer.timeout.connect(self._refresh_network)
        self._layout_refresh_timer = QTimer(self)
        self._layout_refresh_timer.setSingleShot(True)
        self._layout_refresh_timer.timeout.connect(self._apply_layout_refresh)

        self.scene = NetworkScene(self.state)
        self.network_view = NetworkView(self.scene)
        self.feature_panel = FeatureListPanel()
        self.workspace = AnalysisWorkspace(self.network_view)
        self.evidence_panel = EvidencePanel()
        self.workflow_actions: Dict[str, QAction] = {}
        self.workflow_buttons: Dict[str, QToolButton] = {}
        self.file_actions: Dict[str, QAction] = {}
        self.workflow_menu_actions: Dict[str, QAction] = {}

        self._connect_signals()
        self._build_ui()
        self._build_menu()
        self._refresh_all()

    # ------------------------------------------------------------------
    # UI construction
    # ------------------------------------------------------------------
    def _connect_signals(self) -> None:
        self.scene.nodeActivated.connect(self.on_node_activated)
        self.scene.edgeActivated.connect(self.on_edge_activated)
        self.scene.nodeContextRequested.connect(self.show_node_context)
        self.scene.edgeContextRequested.connect(self.show_edge_context)
        self.scene.batchContextRequested.connect(self.show_batch_context)
        self.scene.selectionFinished.connect(self.on_selection_finished)
        self.scene.hoverMessage.connect(self._show_status_message)
        self.network_view.zoomChanged.connect(self.on_zoom_changed)

        self.feature_panel.featureActivated.connect(self.on_node_activated)
        self.workspace.layoutChanged.connect(self.on_layout_changed)
        self.workspace.similarityChanged.connect(self.on_similarity_changed)
        self.workspace.topKChanged.connect(self.on_topk_changed)
        self.workspace.labelsToggled.connect(self.on_labels_toggled)
        self.workspace.resetRequested.connect(self.reset_view)
        self.workspace.fullNetworkRequested.connect(self.clear_subnetwork)
        self.workspace.candidateSelected.connect(self.on_candidate_selected)
        self.evidence_panel.acceptRequested.connect(self.accept_active_candidate)
        self.evidence_panel.rejectRequested.connect(self.reject_active_annotation)

    def _build_ui(self) -> None:
        status = QStatusBar()
        status.setSizeGripEnabled(False)
        self.setStatusBar(status)

        toolbar = QToolBar('Qualification Workflow')
        toolbar.setObjectName('WorkflowToolbar')
        toolbar.setMovable(False)
        toolbar.setFloatable(False)
        toolbar.setIconSize(QSize(24, 24))
        toolbar.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self.addToolBar(toolbar)

        steps = (
            ('configure', '1  Import Data', 'import', self.import_data, 'Select and validate the backend input files.'),
            ('build', '2  Build Network', 'network', self.build_network, 'Load or build the molecular network.'),
            ('run', '3  Run Qualification', 'run', self.run_qualification, 'Execute the iterative qualitative workflow.'),
            ('export', '4  Export Results', 'export', self.export_results, 'Export the curated feature result table.'),
        )
        for key, text, icon_name, slot, tooltip in steps:
            action = QAction(icon(icon_name, self, '#1A5F9E'), text, self)
            action.setObjectName(f'workflow_{key}')
            action.setToolTip(tooltip)
            action.triggered.connect(slot)
            toolbar.addAction(action)
            self.workflow_actions[key] = action
            button = toolbar.widgetForAction(action)
            if isinstance(button, QToolButton):
                button.setObjectName('WorkflowStepButton')
                button.setProperty('stepState', 'idle')
                button.setAccessibleName(text.replace('  ', ' '))
                self.workflow_buttons[key] = button
            if key != 'export':
                toolbar.addSeparator()

        spacer = QWidget()
        spacer.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Preferred)
        toolbar.addWidget(spacer)

        splitter = QSplitter(Qt.Horizontal)
        splitter.setObjectName('MainWorkbenchSplitter')
        splitter.setChildrenCollapsible(False)
        splitter.addWidget(self.feature_panel)
        splitter.addWidget(self.workspace)
        splitter.addWidget(self.evidence_panel)
        splitter.setSizes([305, 935, 360])
        self.setCentralWidget(splitter)

        self.status_activity = QLabel('Ready')
        self.status_activity.setObjectName('StatusActivity')
        self.status_summary = QLabel('No data loaded')
        self.status_summary.setObjectName('StatusSummary')
        self.status_progress = QProgressBar()
        self.status_progress.setFixedWidth(150)
        self.status_progress.setRange(0, 0)
        self.status_progress.setTextVisible(False)
        self.status_progress.hide()
        status.addWidget(self.status_activity, 1)
        status.addPermanentWidget(self.status_summary)
        status.addPermanentWidget(self.status_progress)

    def _build_menu(self) -> None:
        file_menu = self.menuBar().addMenu('File')
        self.file_menu = file_menu
        self.file_actions['new'] = self._add_action(file_menu, 'New Project', self.new_project, 'new', 'Ctrl+N')
        self.file_actions['open'] = self._add_action(file_menu, 'Open Project…', self.open_project, 'open', 'Ctrl+O')
        self.file_actions['save'] = self._add_action(file_menu, 'Save Project', self.save_project, 'save', 'Ctrl+S')
        self.file_actions['save_as'] = self._add_action(file_menu, 'Save Project As…', self.save_project_as, 'save', 'Ctrl+Shift+S')
        file_menu.addSeparator()
        self.file_actions['configure'] = self._add_action(file_menu, 'Configure Input Files…', self.import_data, 'import')
        self.file_actions['export'] = self._add_action(file_menu, 'Export Results…', self.export_results, 'export', 'Ctrl+E')
        self.file_actions['open_output'] = self._add_action(file_menu, 'Open Backend Output Folder', self.open_last_output_dir, 'results')
        file_menu.addSeparator()
        self.file_actions['exit'] = self._add_action(file_menu, 'Exit', self.close)

        workflow_menu = self.menuBar().addMenu('Workflow')
        self.workflow_menu = workflow_menu
        self.workflow_menu_actions['build'] = self._add_action(
            workflow_menu, 'Build Molecular Network', self.build_network, 'network'
        )
        self.workflow_menu_actions['run'] = self._add_action(
            workflow_menu, 'Run Iterative Qualification', self.run_qualification, 'run'
        )

        view_menu = self.menuBar().addMenu('View')
        self.view_menu = view_menu
        self.fit_network_menu_action = self._add_action(view_menu, 'Fit Network to View', self.reset_view, 'restore')
        self.full_network_menu_action = self._add_action(
            view_menu,
            'Show Full Network',
            self.clear_subnetwork,
            'home',
        )
        labels_action = QAction('Show Feature Labels', self, checkable=True)
        labels_action.setChecked(self.state.show_labels)
        labels_action.toggled.connect(self.on_labels_toggled)
        view_menu.addAction(labels_action)
        self.labels_menu_action = labels_action

        help_menu = self.menuBar().addMenu('Help')
        self.help_menu = help_menu
        self._add_action(
            help_menu,
            'About PATINA',
            lambda: QMessageBox.information(
                self,
                APP_NAME,
                f'{APP_NAME}\n\nDesktop workbench for contract-validated iterative metabolite qualification.\nBackend contract: {BACKEND_CONTRACT_VERSION}',
            ),
            'help',
        )

        header_actions = QFrame()
        header_actions.setObjectName('HeaderActions')
        self.header_actions = header_actions
        header_layout = QHBoxLayout(header_actions)
        header_layout.setContentsMargins(8, 2, 10, 2)
        header_layout.setSpacing(8)

        self.project_label = QLabel('Project: Unsaved project')
        self.project_label.setObjectName('HeaderProjectLabel')
        self.project_label.setMaximumWidth(260)
        header_layout.addWidget(self.project_label)

        self.header_status = QToolButton()
        self.header_status.setObjectName('HeaderStatus')
        self.header_status.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self.header_status.setIconSize(QSize(16, 16))
        self.header_status.setFocusPolicy(Qt.StrongFocus)
        self.header_status.setCursor(Qt.PointingHandCursor)
        self.header_status.setToolTip('Open workflow status and backend-contract details')
        self.header_status.setAccessibleName('Open workflow status')
        self.header_status.clicked.connect(self.show_workflow_status)
        header_layout.addWidget(self.header_status)

        self.header_save_btn = QToolButton()
        self.header_save_btn.setObjectName('HeaderActionButton')
        self.header_save_btn.setText('Save Project')
        self.header_save_btn.setIcon(icon('save', self.header_save_btn, '#F4F8FC'))
        self.header_save_btn.setIconSize(QSize(17, 17))
        self.header_save_btn.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self.header_save_btn.clicked.connect(self.save_project)
        header_layout.addWidget(self.header_save_btn)

        self.header_export_btn = QToolButton()
        self.header_export_btn.setObjectName('HeaderActionButton')
        self.header_export_btn.setText('Export Results')
        self.header_export_btn.setIcon(icon('export', self.header_export_btn, '#F4F8FC'))
        self.header_export_btn.setIconSize(QSize(17, 17))
        self.header_export_btn.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self.header_export_btn.setPopupMode(QToolButton.MenuButtonPopup)
        self.header_export_btn.clicked.connect(self.export_results)
        export_menu = QMenu(self.header_export_btn)
        self.header_export_menu = export_menu
        self._add_action(export_menu, 'Export Results as CSV…', self.export_results_csv, 'table')
        self._add_action(export_menu, 'Export Results as JSON…', self.export_results_json, 'export')
        export_menu.addSeparator()
        self.header_output_action = self._add_action(
            export_menu, 'Open Backend Output Folder', self.open_last_output_dir, 'results'
        )
        self.header_export_btn.setMenu(export_menu)
        header_layout.addWidget(self.header_export_btn)

        self.menuBar().setCornerWidget(header_actions, Qt.TopRightCorner)

    def _add_action(self, menu: QMenu, text: str, slot, icon_name: str = '', shortcut: str = '') -> QAction:
        action = QAction(icon(icon_name, self), text, self) if icon_name else QAction(text, self)
        if shortcut:
            action.setShortcut(shortcut)
        action.triggered.connect(slot)
        menu.addAction(action)
        return action

    # ------------------------------------------------------------------
    # Refresh and view state
    # ------------------------------------------------------------------
    def _candidate_id(self, profile: Optional[Dict[str, Any]]) -> str:
        if not profile:
            return ''
        return str(profile.get('candidate_id') or profile.get('cid') or '')

    def _refresh_all(self, *, fit_network: bool = False) -> None:
        self.feature_panel.sync_from_state(self.state)
        graph_snapshot = self.state.visible_graph_snapshot(['propagation', 'highlight'])
        self.scene.refresh(graph_snapshot)
        preferred = self._candidate_id(self._selected_candidate_profile)
        profile = self.workspace.sync_from_state(self.state, preferred, graph_snapshot=graph_snapshot)
        self._selected_candidate_profile = profile
        self.evidence_panel.sync_from_state(self.state, profile)
        self._refresh_status_chrome()
        if fit_network:
            QTimer.singleShot(0, self.network_view.fit_graph)

    def _refresh_network(self) -> None:
        self.state.sync_subnetwork_view_state(['propagation', 'highlight'])
        graph_snapshot = self.state.visible_graph_snapshot(['propagation', 'highlight'])
        self.scene.refresh(graph_snapshot)
        self.workspace.sync_from_state(
            self.state,
            self._candidate_id(self._selected_candidate_profile),
            graph_snapshot=graph_snapshot,
        )
        self._refresh_status_chrome()
        if (
            self.state.nodes
            and normalize_layout_name(self.state.layout_name) == DEFAULT_LAYOUT_NAME
            and not self._backend_busy
            and self.layout_thread is None
        ):
            self._layout_refresh_timer.start(80)

    def _refresh_status_chrome(self) -> None:
        project_name = self.current_project.name if self.current_project else 'Unsaved project'
        dirty_marker = ' *' if self._dirty else ''
        self.project_label.setText(f'Project: {project_name}{dirty_marker}')
        self.project_label.setToolTip(str(self.current_project or 'The project has not been saved yet.'))
        self.setWindowTitle(f'{project_name}{dirty_marker} - {APP_NAME}')
        self.labels_menu_action.setChecked(bool(self.state.show_labels))

        accepted = sum(1 for node in self.state.nodes.values() if node.status == 'confirmed')
        provisional = sum(1 for node in self.state.nodes.values() if node.status == 'preliminary')
        rejected = sum(1 for node in self.state.nodes.values() if node.status == 'conflict')
        total = len(self.state.nodes)
        if total:
            self.status_summary.setText(
                f'{total:,} features  |  {accepted:,} accepted  |  {provisional:,} provisional  |  {rejected:,} rejected'
            )
        else:
            self.status_summary.setText('No data loaded')

        required_inputs = ('MGF_PATH', 'SEED_PATH', 'PATHWAY_PATH', 'MSP_PATH')
        inputs_ready = all(str(self.state.project_config.get(key, '') or '').strip() for key in required_inputs)
        qualification_ready = bool(self.state.last_output_dir or self.state.candidate_profiles_by_signal)
        if self._backend_busy:
            header_text = {
                'build_network': 'Building network…',
                'run_iteration': 'Running qualification…',
                'open_project': 'Opening project…',
                'save_project': 'Saving project…',
                'layout': 'Computing layout…',
            }.get(self.pending_action or '', 'Working…')
            header_state = 'busy'
            header_icon = 'busy'
            header_icon_color = '#FFD27A'
        elif qualification_ready:
            header_text = 'All steps completed'
            header_state = 'complete'
            header_icon = 'complete'
            header_icon_color = '#73D6A0'
        elif total:
            header_text = 'Network ready'
            header_state = 'ready'
            header_icon = 'complete'
            header_icon_color = '#8BC8FF'
        elif inputs_ready:
            header_text = 'Inputs configured'
            header_state = 'ready'
            header_icon = 'complete'
            header_icon_color = '#8BC8FF'
        else:
            header_text = 'Ready to start'
            header_state = 'idle'
            header_icon = 'info'
            header_icon_color = '#AFC4D8'
        self.header_status.setText(header_text)
        self.header_status.setIcon(icon(header_icon, self.header_status, header_icon_color))
        if self.header_status.property('state') != header_state:
            self.header_status.setProperty('state', header_state)
            self.header_status.style().unpolish(self.header_status)
            self.header_status.style().polish(self.header_status)

        step_complete = {
            'configure': inputs_ready or bool(total) or qualification_ready,
            'build': bool(total) or qualification_ready,
            'run': qualification_ready,
            'export': False,
        }
        active_step = 'export' if qualification_ready else ('run' if total else ('build' if inputs_ready else 'configure'))
        for key, button in self.workflow_buttons.items():
            step_state = 'complete' if step_complete.get(key, False) else ('active' if key == active_step else 'idle')
            if button.property('stepState') != step_state:
                button.setProperty('stepState', step_state)
                button.style().unpolish(button)
                button.style().polish(button)

        self._sync_context_controls()

        if self._backend_busy:
            action_label = {
                'build_network': 'Building molecular network',
                'run_iteration': 'Running iterative qualification',
                'open_project': 'Opening project',
                'save_project': 'Saving project',
                'layout': 'Computing network layout',
            }.get(self.pending_action or '', 'Running backend task')
            self.status_activity.setText(action_label)
        elif self.state.last_output_dir:
            self.status_activity.setText(f'Ready — results: {Path(self.state.last_output_dir).name}')
        else:
            self.status_activity.setText('Ready')

    def _sync_context_controls(self) -> None:
        """Keep every visible action aligned with its real execution context."""
        idle = not self._has_active_task()
        has_nodes = bool(self.state.nodes)
        has_subnetwork = self.state.subnetwork_node_ids is not None
        has_active_node = self.state.active_node() is not None
        has_candidate = bool(self._selected_candidate_profile)
        output_text = str(self.state.last_output_dir or '').strip()
        has_output_dir = bool(output_text and Path(output_text).is_dir())

        for key in ('configure', 'build', 'run'):
            self.workflow_actions[key].setEnabled(idle)
        self.workflow_actions['export'].setEnabled(idle and has_nodes)
        for action in self.workflow_menu_actions.values():
            action.setEnabled(idle)

        for key in ('new', 'open', 'save', 'save_as', 'configure'):
            self.file_actions[key].setEnabled(idle)
        self.file_actions['export'].setEnabled(idle and has_nodes)
        self.file_actions['open_output'].setEnabled(idle and has_output_dir)

        self.header_save_btn.setEnabled(idle)
        self.header_export_btn.setEnabled(idle and has_nodes)
        self.header_output_action.setEnabled(idle and has_output_dir)

        network_controls_enabled = idle and has_nodes
        self.workspace.similarity_spin.setEnabled(network_controls_enabled)
        self.workspace.topk_spin.setEnabled(network_controls_enabled)
        self.workspace.layout_combo.setEnabled(network_controls_enabled and self.layout_thread is None)
        self.workspace.labels_checkbox.setEnabled(network_controls_enabled)
        self.workspace.fit_btn.setEnabled(network_controls_enabled)
        self.fit_network_menu_action.setEnabled(network_controls_enabled)
        self.labels_menu_action.setEnabled(network_controls_enabled)
        self.workspace.full_network_btn.setEnabled(idle and has_subnetwork)
        self.full_network_menu_action.setEnabled(idle and has_subnetwork)

        self.evidence_panel.confirm_btn.setEnabled(idle and has_active_node and has_candidate)
        self.evidence_panel.reject_btn.setEnabled(idle and has_active_node)

    def _set_dirty(self, dirty: bool = True) -> None:
        dirty = bool(dirty)
        if self._dirty == dirty:
            return
        self._dirty = dirty
        self._refresh_status_chrome()

    def _continue_after_unsaved_check(self, action_label: str, continuation: Callable[[], None]) -> None:
        if not self._dirty:
            continuation()
            return
        reply = QMessageBox.warning(
            self,
            APP_NAME,
            f'The current project has unsaved changes. Save them before {action_label}?',
            QMessageBox.Save | QMessageBox.Discard | QMessageBox.Cancel,
            QMessageBox.Save,
        )
        if reply == QMessageBox.Cancel:
            return
        if reply == QMessageBox.Discard:
            continuation()
            return
        self._pending_after_save = continuation
        self.save_project()

    def show_workflow_status(self) -> None:
        """Show a real, current summary when the header status pill is clicked."""
        total = len(self.state.nodes)
        accepted = sum(1 for node in self.state.nodes.values() if node.status == 'confirmed')
        provisional = sum(1 for node in self.state.nodes.values() if node.status == 'preliminary')
        rejected = sum(1 for node in self.state.nodes.values() if node.status == 'conflict')
        candidate_rows = sum(len(rows) for rows in self.state.candidate_profiles_by_signal.values())
        output_dir = self.state.last_output_dir or 'Not available yet'
        project_name = self.current_project.name if self.current_project else 'Unsaved project'
        QMessageBox.information(
            self,
            'Workflow Status',
            '\n'.join(
                [
                    f'Status: {self.header_status.text()}',
                    f'Project: {project_name}',
                    f'Backend contract: {BACKEND_CONTRACT_VERSION}',
                    '',
                    f'Features: {total:,}',
                    f'Accepted: {accepted:,}',
                    f'Provisional: {provisional:,}',
                    f'Rejected: {rejected:,}',
                    f'Ranked candidate rows: {candidate_rows:,}',
                    '',
                    f'Backend output: {output_dir}',
                ]
            ),
        )

    def _show_status_message(self, message: str, timeout_ms: int = 3000) -> None:
        self.statusBar().showMessage(message, timeout_ms)

    def reset_view(self) -> None:
        if self._backend_busy:
            self._show_status_message('Wait for the current task before fitting the network view.')
            return
        if not self.state.nodes:
            self._show_status_message('Load or build a molecular network before fitting the view.')
            return
        self.network_view.resetTransform()
        QTimer.singleShot(0, self.network_view.fit_graph)
        self._show_status_message('Network view fitted to visible features.')

    def clear_subnetwork(self) -> None:
        if self._backend_busy:
            self._show_status_message('Wait for the current task before changing the focused network.')
            return
        if self.state.subnetwork_node_ids is None:
            self._show_status_message('The full molecular network is already displayed.')
            return
        self.state.clear_subnetwork()
        self._refresh_all(fit_network=True)

    def on_similarity_changed(self, value: float) -> None:
        if self._backend_busy:
            return
        self.state.similarity_threshold = float(value)
        self._set_dirty(True)
        self._similarity_refresh_timer.start(120)

    def on_topk_changed(self, value: int) -> None:
        if self._backend_busy or not self.state.nodes:
            return
        top_k = max(0, int(value))
        if int(self.state.edge_top_k_per_node) == top_k:
            return
        self.state.edge_top_k_per_node = top_k
        self.state.project_config['NETWORK_DISPLAY_TOPK_PER_NODE'] = top_k
        self._set_dirty(True)
        self._similarity_refresh_timer.start(80)

    def on_layout_changed(self, value: str) -> None:
        if self._backend_busy or not self.state.nodes:
            return
        self.state.layout_name = normalize_layout_name(value)
        self._set_dirty(True)
        self._layout_refresh_timer.start(80)

    def _apply_layout_refresh(self) -> None:
        if self._backend_busy or self.layout_thread is not None or not self.state.nodes:
            return
        layout_name = normalize_layout_name(self.state.layout_name)
        thread = QThread(self)
        worker = LayoutWorker(self.state, layout_name)
        worker.moveToThread(thread)
        thread.started.connect(worker.run)
        worker.computed.connect(self._on_layout_computed)
        worker.failed.connect(self._on_layout_failed)
        worker.computed.connect(thread.quit)
        worker.failed.connect(thread.quit)
        worker.computed.connect(worker.deleteLater)
        worker.failed.connect(worker.deleteLater)
        thread.finished.connect(self._cleanup_layout_worker)
        thread.finished.connect(thread.deleteLater)
        self.layout_thread = thread
        self.layout_worker = worker
        self.workspace.layout_combo.setEnabled(False)
        self._set_backend_busy(True, 'layout')
        thread.start()

    def _on_layout_computed(self, positions: Dict[str, Any], layout_name: str) -> None:
        for node_id, position in positions.items():
            node = self.state.nodes.get(node_id)
            if node is None:
                continue
            try:
                node.x, node.y = float(position[0]), float(position[1])
            except (TypeError, ValueError, IndexError):
                continue
        self.state.layout_name = normalize_layout_name(layout_name)
        self._set_backend_busy(False)
        graph_snapshot = self.state.visible_graph_snapshot(['propagation', 'highlight'])
        self.scene.refresh(graph_snapshot)
        self.workspace.sync_from_state(
            self.state,
            self._candidate_id(self._selected_candidate_profile),
            graph_snapshot=graph_snapshot,
        )
        QTimer.singleShot(0, self.network_view.fit_graph)

    def _on_layout_failed(self, message: str) -> None:
        self._set_backend_busy(False)
        QMessageBox.warning(self, APP_NAME, f'Unable to compute the requested network layout.\n\n{message}')

    def _cleanup_layout_worker(self) -> None:
        self.layout_thread = None
        self.layout_worker = None
        self._sync_context_controls()

    def on_labels_toggled(self, checked: bool) -> None:
        if self._backend_busy or not self.state.nodes:
            return
        if bool(self.state.show_labels) == bool(checked):
            return
        self.state.show_labels = bool(checked)
        self._set_dirty(True)
        self.scene.refresh()
        self.workspace.labels_checkbox.blockSignals(True)
        self.workspace.labels_checkbox.setChecked(bool(checked))
        self.workspace.labels_checkbox.blockSignals(False)

    # ------------------------------------------------------------------
    # Feature, candidate, and review interactions
    # ------------------------------------------------------------------
    def on_node_activated(self, node_id: str, *, preserve_selection: bool = False) -> None:
        resolved = self.state.resolve_signal_id(node_id)
        if resolved not in self.state.nodes:
            return
        previous_active = self.state.active_node_id
        preferred_candidate_id = (
            self._candidate_id(self._selected_candidate_profile)
            if resolved == previous_active
            else ''
        )
        previous_selected = set(self.state.selected_nodes)
        self.state.active_node_id = resolved
        self.state.active_edge_id = None
        if preserve_selection:
            self.state.selected_nodes.add(resolved)
        else:
            self.state.selected_nodes = {resolved}
            self.state.selected_edges.clear()
        self._selected_candidate_profile = None
        self.feature_panel.select_feature(resolved)
        changed_isolates = self.scene.sync_selected_isolated_nodes()
        self.scene.update_node_styles(
            previous_selected
            | set(self.state.selected_nodes)
            | {resolved}
            | ({previous_active} if previous_active else set())
        )
        if changed_isolates:
            selected_item = self.scene.node_items.get(resolved)
            if selected_item is not None:
                self.network_view.centerOn(selected_item)
        profile = self.workspace.sync_active_feature(self.state, preferred_candidate_id)
        self._selected_candidate_profile = profile
        self.evidence_panel.sync_from_state(self.state, profile)
        self._sync_context_controls()

    def _edge_by_id(self, edge_id: str) -> Optional[EdgeData]:
        edge = self.state.edges.get(edge_id) or self.state.result_edges.get(edge_id)
        if edge is not None:
            return edge
        return next(
            (
                layer_edges[edge_id]
                for layer_edges in self.state.edge_layers.values()
                if edge_id in layer_edges
            ),
            None,
        )

    def on_edge_activated(self, edge_id: str) -> None:
        edge = self._edge_by_id(edge_id)
        if edge is not None:
            self.on_node_activated(edge.target)

    def on_selection_finished(self, node_ids: list[str], edge_ids: list[str]) -> None:
        previous_selected = set(self.state.selected_nodes)
        valid_nodes = [node_id for node_id in node_ids if node_id in self.state.nodes]
        valid_edges = [edge_id for edge_id in edge_ids if self._edge_by_id(edge_id) is not None]
        self.state.selected_nodes = set(valid_nodes)
        self.state.selected_edges = set(valid_edges)
        if valid_nodes:
            self.on_node_activated(valid_nodes[0], preserve_selection=True)
            self.scene.update_node_styles(previous_selected | set(valid_nodes))
        else:
            self.scene.sync_selected_isolated_nodes()
            self.scene.update_node_styles(previous_selected)
            self._sync_context_controls()

    def on_candidate_selected(self, profile: Dict[str, Any]) -> None:
        self._selected_candidate_profile = dict(profile)
        self.evidence_panel.sync_from_state(self.state, self._selected_candidate_profile)
        self._sync_context_controls()
        candidate_name = profile.get('display_name') or profile.get('title') or profile.get('name') or profile.get('candidate_id')
        self._show_status_message(f'Selected candidate: {candidate_name}')

    def accept_active_candidate(self) -> None:
        if self._backend_busy:
            self._show_status_message('Wait for the current task before changing review decisions.')
            return
        node = self.state.active_node()
        profile = self._selected_candidate_profile or self.workspace.current_profile()
        if node is None or not profile:
            return
        node.annotation = str(
            profile.get('display_name')
            or profile.get('title')
            or profile.get('name')
            or profile.get('candidate_id')
            or profile.get('cid')
            or node.annotation
        )
        if profile.get('formula'):
            node.formula = str(profile.get('formula'))
        try:
            node.score = float(profile.get('final_score', node.score) or node.score)
        except (TypeError, ValueError):
            pass
        self.state.confirm_node(node.node_id)
        self.state.log(
            f"[REVIEW] Accepted candidate {self._candidate_id(profile) or node.annotation} for feature {node.node_id}."
        )
        self._set_dirty(True)
        self.feature_panel.update_feature(node.node_id)
        self.scene.update_node_styles({node.node_id})
        self.evidence_panel.sync_from_state(self.state, profile)
        self._refresh_status_chrome()

    def reject_active_annotation(self) -> None:
        if self._backend_busy:
            self._show_status_message('Wait for the current task before changing review decisions.')
            return
        node = self.state.active_node()
        if node is None:
            return
        self.state.reject_node(node.node_id)
        self.state.log(f'[REVIEW] Rejected the current annotation for feature {node.node_id}.')
        self._set_dirty(True)
        self.feature_panel.update_feature(node.node_id)
        self.scene.update_node_styles({node.node_id})
        self.evidence_panel.sync_from_state(self.state, self._selected_candidate_profile)
        self._refresh_status_chrome()

    def _build_node_context_menu(self, node_id: str) -> QMenu:
        # A context action must always operate on the node that opened the menu,
        # not on a previously selected feature.
        resolved = self.state.resolve_signal_id(node_id)
        if resolved != self.state.active_node_id:
            self.on_node_activated(node_id)
        menu = QMenu(self)
        focus_action = menu.addAction('Focus Feature Neighborhood', lambda: self._focus_neighborhood(node_id))
        focus_action.setEnabled(not self._backend_busy)
        menu.addSeparator()
        accept_action = menu.addAction('Accept Selected Candidate', self.accept_active_candidate)
        accept_action.setEnabled(not self._backend_busy and bool(self._selected_candidate_profile))
        reject_action = menu.addAction('Reject Current Annotation', self.reject_active_annotation)
        reject_action.setEnabled(not self._backend_busy and self.state.active_node() is not None)
        return menu

    def show_node_context(self, node_id: str, global_pos) -> None:
        menu = self._build_node_context_menu(node_id)
        menu.exec(global_pos)

    def _focus_neighborhood(self, node_id: str) -> None:
        if self._backend_busy:
            self._show_status_message('Wait for the current task before changing the focused network.')
            return
        self.state.extract_subnetwork({node_id})
        self._refresh_all(fit_network=True)

    def show_batch_context(self, global_pos) -> None:
        menu = QMenu(self)
        focus_action = menu.addAction('Focus Selected Features', self._focus_selected_features)
        focus_action.setEnabled(not self._backend_busy and bool(self.state.selected_nodes))
        menu.exec(global_pos)

    def _focus_selected_features(self) -> None:
        if self._backend_busy:
            self._show_status_message('Wait for the current task before changing the focused network.')
            return
        selected = set(self.state.selected_nodes)
        if not selected:
            self._show_status_message('Select one or more features before focusing a subnetwork.')
            return
        self.state.extract_subnetwork(selected)
        self._refresh_all(fit_network=True)

    def show_edge_context(self, edge_id: str, global_pos) -> None:
        edge = self._edge_by_id(edge_id)
        if edge is None:
            self._show_status_message(f'Edge {edge_id} is no longer available.')
            return
        menu = QMenu(self)
        focus_action = menu.addAction('Focus Connected Features', lambda: self._focus_edge(edge))
        focus_action.setEnabled(not self._backend_busy)
        menu.exec(global_pos)

    def _focus_edge(self, edge: EdgeData) -> None:
        if self._backend_busy:
            self._show_status_message('Wait for the current task before changing the focused network.')
            return
        self.state.extract_subnetwork({edge.source, edge.target})
        self._refresh_all(fit_network=True)

    def on_zoom_changed(self, value: float) -> None:
        self._show_status_message(f'Network zoom: {value:.2f}', 1200)

    # ------------------------------------------------------------------
    # Backend contract and process orchestration
    # ------------------------------------------------------------------
    def _require_config(self, action: str) -> bool:
        required_by_action = {
            'build_network': ['MGF_PATH', 'SEED_PATH', 'PATHWAY_PATH', 'MSP_PATH'],
            'run_iteration': ['MGF_PATH', 'SEED_PATH', 'PATHWAY_PATH', 'MSP_PATH'],
        }
        required = required_by_action.get(action, required_by_action['run_iteration'])
        missing = [key for key in required if not str(self.state.project_config.get(key, '') or '').strip()]
        if missing:
            QMessageBox.information(
                self,
                APP_NAME,
                'Configure the required backend inputs before starting this step.\n\nMissing: ' + ', '.join(missing),
            )
            return False
        return True

    def _project_context_dir(self) -> Path:
        return self.current_project.parent if self.current_project is not None else self.package_root

    def _set_backend_busy(self, busy: bool, action_name: Optional[str] = None) -> None:
        self._backend_busy = bool(busy)
        self.pending_action = action_name if busy else None
        self.status_progress.setVisible(bool(busy))
        self._refresh_status_chrome()

    def _decode_process_bytes(self, raw: bytes) -> str:
        if not raw:
            return ''
        for encoding in ('utf-8', locale.getpreferredencoding(False) or 'utf-8', 'gb18030', 'cp936'):
            try:
                return raw.decode(encoding)
            except Exception:
                continue
        return raw.decode('utf-8', errors='replace')

    def _start_backend_process(self, action: str) -> None:
        if self.pipeline_process is not None and self.pipeline_process.state() != QProcess.NotRunning:
            QMessageBox.information(self, APP_NAME, 'A backend task is already running. Wait for it to finish before starting another task.')
            return

        backend_python = str(
            self.state.project_config.get('BACKEND_PYTHON')
            or self.pipeline_runner.backend_python(self.state.project_config)
        )
        config_path = self.runtime_dir / f'{action}_config.json'
        result_path = self.runtime_dir / f'{action}_result.json'
        config_payload = normalize_project_config(self.state.project_config)
        self.state.project_config = dict(config_payload)
        config_path.write_text(json.dumps(config_payload, ensure_ascii=False, indent=2), encoding='utf-8')
        if result_path.exists():
            result_path.unlink()

        process = QProcess(self)
        process.setWorkingDirectory(str(self.package_root))
        environment = QProcessEnvironment.systemEnvironment()
        environment.insert('PYTHONIOENCODING', 'utf-8')
        environment.insert('PYTHONUTF8', '1')
        environment.insert('TQDM_DISABLE', '1')
        process.setProcessEnvironment(environment)
        process.setProgram(backend_python)
        process.setArguments(
            [
                '-m',
                'iterative_annotation_studio.services.pipeline_cli',
                '--action',
                action,
                '--config-json',
                str(config_path),
                '--result-json',
                str(result_path),
                '--project-dir',
                str(self._project_context_dir()),
            ]
        )
        process.readyReadStandardOutput.connect(self._on_process_stdout)
        process.readyReadStandardError.connect(self._on_process_stderr)
        process.errorOccurred.connect(self._on_process_error)
        process.finished.connect(self._on_process_finished)
        self.pipeline_process = process
        self.pending_result_json = result_path
        self._set_backend_busy(True, action)
        self.state.log(f'[GUI] Started backend action: {action}')
        process.start()

    def _on_process_stdout(self) -> None:
        if self.pipeline_process is None:
            return
        text = self._decode_process_bytes(bytes(self.pipeline_process.readAllStandardOutput()))
        for line in text.splitlines():
            if line.strip():
                self.state.log(f'[BACKEND] {line.strip()}')

    def _on_process_stderr(self) -> None:
        if self.pipeline_process is None:
            return
        text = self._decode_process_bytes(bytes(self.pipeline_process.readAllStandardError()))
        for line in text.splitlines():
            if line.strip():
                self.state.log(f'[BACKEND-ERR] {line.strip()}')

    def _on_process_error(self, error) -> None:
        process = self.pipeline_process
        if process is None:
            return
        if error != QProcess.FailedToStart:
            self.state.log(f'[BACKEND-ERR] {process.errorString()}')
            return
        action = self.pending_action or 'backend task'
        message = f'Unable to start {action.replace("_", " ")}.\n\n{process.errorString()}'
        try:
            process.finished.disconnect(self._on_process_finished)
        except (RuntimeError, TypeError):
            pass
        self.state.log(f'[GUI] {message}')
        self._set_backend_busy(False)
        self.pending_result_json = None
        self.pipeline_process = None
        process.deleteLater()
        QMessageBox.critical(self, APP_NAME, message)

    def _on_process_finished(self, exit_code: int, _exit_status) -> None:
        action = self.pending_action or ''
        result_payload: Dict[str, Any] = {}
        if self.pending_result_json and self.pending_result_json.is_file():
            try:
                result_payload = json.loads(self.pending_result_json.read_text(encoding='utf-8'))
            except Exception as exc:
                result_payload = {'ok': False, 'message': f'Unable to read the backend result file: {exc}'}
        elif exit_code != 0:
            result_payload = {'ok': False, 'message': f'Backend task failed with exit code {exit_code}.'}

        self._set_backend_busy(False)
        try:
            if not result_payload.get('ok', False):
                message = str(result_payload.get('message') or f'{action} failed.')
                self.state.log(f'[GUI] {message}')
                QMessageBox.critical(self, APP_NAME, message)
                return

            resolved_config = result_payload.get('resolved_config') or {}
            if isinstance(resolved_config, dict):
                self.state.project_config = normalize_project_config({**self.state.project_config, **resolved_config})

            if action == 'build_network':
                nodes = [NodeData(**row) for row in result_payload.get('nodes', [])]
                edges = [EdgeData(**row) for row in result_payload.get('edges', [])]
                self.state.replace_graph(
                    nodes,
                    edges,
                    result_payload.get('spectrum_library') or None,
                    defer_layout=True,
                )
                self.state.log('[GUI] Molecular network built and loaded into the workbench.')
                self._selected_candidate_profile = None
                self._refresh_all(fit_network=False)
                self._set_dirty(True)
                self._layout_refresh_timer.start(0)
                self._show_status_message('Molecular network is ready. Arranging molecular families…', 5000)
            elif action == 'run_iteration':
                self.pipeline_runner.apply_results_to_state(self.state, result_payload, hydrate_runtime=False)
                self._selected_candidate_profile = None
                relayout_families = (
                    bool(self.state.nodes)
                    and normalize_layout_name(self.state.layout_name) == DEFAULT_LAYOUT_NAME
                )
                self._refresh_all(fit_network=not relayout_families)
                self._set_dirty(True)
                if relayout_families:
                    self._layout_refresh_timer.start(0)
                contract = result_payload.get('contract') or {}
                artifact_count = sum(1 for item in (contract.get('artifacts') or {}).values() if item.get('path'))
                suffix = ' Arranging updated molecular families…' if relayout_families else ''
                self._show_status_message(
                    f'Qualification completed. {artifact_count} fresh result artifacts passed the contract.{suffix}',
                    7000,
                )
        finally:
            self.pending_result_json = None
            self.pipeline_process = None

    def build_network(self) -> None:
        if self._require_config('build_network'):
            self._start_backend_process('build_network')

    def run_qualification(self) -> None:
        if self._require_config('run_iteration'):
            self._start_backend_process('run_iteration')

    # ------------------------------------------------------------------
    # Project and result I/O
    # ------------------------------------------------------------------
    def _project_default_path(self) -> Path:
        base_dir = self.current_project.parent if self.current_project else Path.cwd()
        return base_dir / default_project_filename('PATINA')

    def new_project(self) -> None:
        if self._backend_busy or any(
            thread is not None
            for thread in (self.project_load_thread, self.project_save_thread, self.layout_thread)
        ):
            QMessageBox.information(self, APP_NAME, 'Wait for the current task to finish before creating a new project.')
            return
        self._continue_after_unsaved_check('creating a new project', self._new_project_now)

    def _new_project_now(self) -> None:
        self.state = AppState(with_demo_graph=False)
        self.state.project_config = self.pipeline_runner.default_config()
        self.scene.state = self.state
        self.current_project = None
        self._selected_candidate_profile = None
        self._dirty = False
        self._refresh_all()

    def open_project(self) -> None:
        if self._backend_busy or self.project_load_thread is not None:
            QMessageBox.information(self, APP_NAME, 'Wait for the current backend task to finish before opening a project.')
            return
        self._continue_after_unsaved_check('opening another project', self._choose_project_to_open)

    def _choose_project_to_open(self) -> None:
        filename, _ = QFileDialog.getOpenFileName(
            self,
            'Open PATINA Project',
            str(self.current_project.parent if self.current_project else Path.cwd()),
            'PATINA Project (*.mnqproj)',
        )
        if filename:
            self._start_project_load(Path(filename))

    def save_project(self) -> None:
        if self._backend_busy or self.project_save_thread is not None:
            QMessageBox.information(self, APP_NAME, 'Wait for the current task to finish before saving the project.')
            return
        if self.current_project is None:
            self.save_project_as()
            return
        self._start_project_save(self.current_project)

    def save_project_as(self) -> None:
        if self._backend_busy or self.project_save_thread is not None:
            QMessageBox.information(self, APP_NAME, 'Wait for the current task to finish before saving the project.')
            return
        suggested = self.current_project or self._project_default_path()
        filename, _ = QFileDialog.getSaveFileName(
            self,
            'Save PATINA Project',
            str(suggested),
            'PATINA Project (*.mnqproj)',
        )
        if not filename:
            self._pending_after_save = None
            return
        path = Path(filename)
        if path.suffix.lower() != PROJECT_EXTENSION:
            path = path.with_suffix(PROJECT_EXTENSION)
        self._start_project_save(path)

    def _start_project_save(self, path: Path) -> None:
        thread = QThread(self)
        worker = ProjectSaveWorker(path, self.state)
        worker.moveToThread(thread)
        thread.started.connect(worker.run)
        worker.saved.connect(self._on_project_saved)
        worker.failed.connect(self._on_project_save_failed)
        worker.saved.connect(thread.quit)
        worker.failed.connect(thread.quit)
        worker.saved.connect(worker.deleteLater)
        worker.failed.connect(worker.deleteLater)
        thread.finished.connect(self._cleanup_project_saver)
        thread.finished.connect(thread.deleteLater)
        self.project_save_thread = thread
        self.project_save_worker = worker
        self.pending_save_path = Path(path)
        self._set_backend_busy(True, 'save_project')
        thread.start()

    def _on_project_saved(self, info: Dict[str, Any]) -> None:
        path = self.pending_save_path
        self._set_backend_busy(False)
        if path is None:
            return
        self.current_project = path
        self._dirty = False
        bundled = int(info.get('bundled_output_files', 0))
        self.state.log(f'[PROJECT] Saved {path.name} with {bundled} bundled result files.')
        self._refresh_status_chrome()
        self._show_status_message(f'Project saved: {path}', 5000)

    def _on_project_save_failed(self, message: str) -> None:
        self._set_backend_busy(False)
        self._pending_after_save = None
        QMessageBox.critical(self, APP_NAME, f'Unable to save the project.\n\n{message}')

    def _cleanup_project_saver(self) -> None:
        self.project_save_thread = None
        self.project_save_worker = None
        self.pending_save_path = None
        self._sync_context_controls()
        continuation = self._pending_after_save
        self._pending_after_save = None
        if continuation is not None:
            QTimer.singleShot(0, continuation)

    def import_data(self) -> None:
        if self._backend_busy:
            QMessageBox.information(self, APP_NAME, 'Input configuration cannot be changed while a backend task is running.')
            return
        old_config = dict(self.state.project_config)
        dialog = ProjectConfigDialog(self, self.state.project_config)
        if not dialog.exec():
            return
        new_values = dialog.values()
        changed = [key for key in sorted(new_values) if old_config.get(key) != new_values.get(key)]
        network_build_inputs = {
            'MGF_PATH',
            'NETWORK_PATH',
            'SEED_PATH',
            'PMD_DB_DIR',
            'OUTPUT_DIR',
            'BACKEND_PYTHON',
            'NETWORK_BUILDER_SCRIPT',
            'NETWORK_BUILDER_MIN_DP',
            'NETWORK_BUILDER_MIN_MATCHED_PEAKS',
            'NETWORK_BUILDER_FRAG_TOL',
            'NETWORK_BUILDER_TOPK_PER_SPECTRUM',
            'ABUNDANCE_NETWORK_ENABLED',
            'ABUNDANCE_MATRIX_PATH',
            'ABUNDANCE_MATRIX_SHEET',
            'ABUNDANCE_FEATURE_ID_COLUMN',
            'ABUNDANCE_SAMPLE_INCLUDE_REGEX',
            'ABUNDANCE_SAMPLE_EXCLUDE_REGEX',
            'ABUNDANCE_SAMPLE_EXCLUDE_COLUMNS',
            'ABUNDANCE_MAX_FEATURE_MISSING',
            'ABUNDANCE_MAX_SAMPLE_MISSING',
            'ABUNDANCE_CORRELATION_MIN_ABS_R',
            'ABUNDANCE_CORRELATION_SHRINKAGE',
            'ABUNDANCE_CORRELATION_FDR',
            'ABUNDANCE_CANDIDATE_TOPK_PER_FEATURE',
            'ABUNDANCE_POST_MODEL_TOPK_PER_FEATURE',
            'ABUNDANCE_RF_NEGATIVE_RATIO',
            'ABUNDANCE_RF_TOP_FEATURES',
            'ABUNDANCE_RF_TREES',
            'ABUNDANCE_RF_FINAL_TREES',
            'ABUNDANCE_RF_CV_FOLDS',
            'ABUNDANCE_RF_CV_REPEATS',
            'ABUNDANCE_RF_CV_STRATEGY',
            'ABUNDANCE_RF_THRESHOLD_RULE',
            'ABUNDANCE_RF_RANDOM_SEED',
            'RELATIONAL_PROFILE_ID',
        }
        if network_build_inputs.intersection(changed):
            for artifact_key in (
                'GENERATED_NETWORK_PATH',
                'GENERATED_ABUNDANCE_NETWORK_PATH',
                'RESOLVED_NETWORK_PATH',
                'RELATIONAL_RUN_MANIFEST_PATH',
                'NETWORK_BUILD_MANIFEST_PATH',
                'NETWORK_BUILD_INPUT_SIGNATURE',
            ):
                new_values[artifact_key] = ''
            changed = [
                key
                for key in sorted(new_values)
                if old_config.get(key) != new_values.get(key)
            ]
        self.state.project_config = normalize_project_config({**self.state.project_config, **new_values})
        self.state.log(f"[PROJECT] Updated input configuration ({len(changed)} changed fields).")
        if changed:
            self._set_dirty(True)
        self._refresh_status_chrome()
        self._show_status_message(f'Input configuration saved ({len(changed)} changed fields).', 5000)

    def export_results(self) -> None:
        self._export_results('')

    def export_results_csv(self) -> None:
        self._export_results('.csv')

    def export_results_json(self) -> None:
        self._export_results('.json')

    def _export_results(self, preferred_suffix: str) -> None:
        if self._backend_busy:
            QMessageBox.information(self, APP_NAME, 'Wait for the current task to finish before exporting results.')
            return
        if not self.state.nodes:
            QMessageBox.information(self, APP_NAME, 'There are no feature results to export.')
            return
        suffix = preferred_suffix if preferred_suffix in {'.csv', '.json'} else '.csv'
        default_path = Path.cwd() / f'PATINA_results{suffix}'
        file_filter = 'CSV Table (*.csv)' if suffix == '.csv' and preferred_suffix else ('JSON Document (*.json)' if suffix == '.json' else 'CSV Table (*.csv);;JSON Document (*.json)')
        filename, selected_filter = QFileDialog.getSaveFileName(
            self,
            'Export Qualification Results',
            str(default_path),
            file_filter,
        )
        if not filename:
            return
        path = Path(filename)
        if preferred_suffix and path.suffix.lower() != preferred_suffix:
            path = path.with_suffix(preferred_suffix)
        elif not preferred_suffix and path.suffix.lower() not in {'.csv', '.json'}:
            selected_suffix = '.json' if 'JSON' in selected_filter.upper() else '.csv'
            path = path.with_suffix(selected_suffix)
        try:
            self.state.validate_feature_id_contract()
            if path.suffix.lower() == '.json':
                payload = {
                    'backend_contract_version': BACKEND_CONTRACT_VERSION,
                    'project': self.current_project.name if self.current_project else '',
                    'features': [self._result_record(node) for node in self.state.nodes.values()],
                    'last_output_dir': self.state.last_output_dir,
                }
                path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding='utf-8')
            else:
                if path.suffix.lower() != '.csv':
                    path = path.with_suffix('.csv')
                rows = [self._result_record(node) for node in self.state.nodes.values()]
                fieldnames = list(rows[0])
                with path.open('w', encoding='utf-8-sig', newline='') as handle:
                    writer = csv.DictWriter(handle, fieldnames=fieldnames)
                    writer.writeheader()
                    writer.writerows(rows)
        except Exception as exc:
            QMessageBox.critical(self, APP_NAME, f'Unable to export the qualification results.\n\n{exc}')
            return
        self.state.log(f'[EXPORT] Exported curated qualification results to {path}.')
        self._show_status_message(f'Results exported: {path}', 5000)

    def _result_record(self, node: NodeData) -> Dict[str, Any]:
        profiles = self.state.candidate_profiles_by_signal.get(node.node_id, [])
        best = profiles[0] if profiles else {}
        return {
            'feature_id': node.node_id,
            'annotation': node.annotation,
            'formula': node.formula,
            'mz': node.mz,
            'rt_min': node.rt,
            'review_status': node.status,
            'final_score': node.score,
            'top_candidate_id': best.get('candidate_id') or best.get('cid') or '',
            'top_candidate_name': best.get('display_name') or best.get('title') or best.get('name') or '',
            'ms1_score': best.get('ms1', ''),
            'ms2_score': best.get('ms2', ''),
            'rt_score': best.get('rt', ''),
            'network_score': best.get('neighbor', ''),
            'final_score_margin': best.get('final_score_margin', ''),
            'nam_gate_passed': best.get('nam_gate_passed', ''),
            'auto_accept_path': best.get('auto_accept_path', ''),
            'auto_accept_reason': best.get('auto_accept_reason', ''),
        }

    def open_last_output_dir(self) -> None:
        if self._backend_busy:
            QMessageBox.information(self, APP_NAME, 'Wait for the current task to finish before opening its output folder.')
            return
        if not self.state.last_output_dir:
            QMessageBox.information(self, APP_NAME, 'No backend output directory is available for the current project.')
            return
        path = Path(self.state.last_output_dir)
        if not path.is_dir():
            QMessageBox.warning(self, APP_NAME, f'The backend output directory does not exist:\n{path}')
            return
        opened = QDesktopServices.openUrl(QUrl.fromLocalFile(str(path.resolve())))
        if not opened:
            QMessageBox.warning(
                self,
                APP_NAME,
                f'The operating system could not open the backend output directory:\n{path}',
            )

    def _start_project_load(self, project_path: Path) -> None:
        project_cache_root = self.runtime_dir / 'opened_projects'
        thread = QThread(self)
        worker = ProjectLoadWorker(project_path, project_cache_root)
        worker.moveToThread(thread)
        thread.started.connect(worker.run)
        worker.loaded.connect(lambda state, meta, path=project_path: self._on_project_loaded(path, state, meta))
        worker.failed.connect(self._on_project_load_failed)
        worker.loaded.connect(thread.quit)
        worker.failed.connect(thread.quit)
        worker.loaded.connect(worker.deleteLater)
        worker.failed.connect(worker.deleteLater)
        thread.finished.connect(self._cleanup_project_loader)
        thread.finished.connect(thread.deleteLater)
        self.project_load_thread = thread
        self.project_load_worker = worker
        self._set_project_load_busy(True, project_path.name)
        thread.start()

    def _set_project_load_busy(self, busy: bool, project_name: str = '') -> None:
        self._set_backend_busy(busy, 'open_project' if busy else None)
        if busy:
            if self.project_load_dialog is None:
                dialog = QProgressDialog('Opening project…', '', 0, 0, self)
                dialog.setWindowTitle(APP_NAME)
                dialog.setWindowModality(Qt.NonModal)
                dialog.setCancelButton(None)
                dialog.setMinimumDuration(0)
                dialog.setAutoClose(False)
                dialog.setAutoReset(False)
                self.project_load_dialog = dialog
            self.project_load_dialog.setLabelText(f'Opening project: {project_name}')
            self.project_load_dialog.show()
            return
        if self.project_load_dialog is not None:
            self.project_load_dialog.hide()

    def _on_project_loaded(self, project_path: Path, state: AppState, _meta: dict) -> None:
        self._set_project_load_busy(False)
        self.state = state
        self.state.layout_name = normalize_layout_name(self.state.layout_name)
        self.scene.state = self.state
        self.current_project = project_path
        self._selected_candidate_profile = None
        self._dirty = False
        self._refresh_all(fit_network=True)
        self._show_status_message(f'Project opened: {project_path.name}', 5000)

    def _on_project_load_failed(self, message: str) -> None:
        self._set_project_load_busy(False)
        QMessageBox.critical(self, APP_NAME, f'Unable to open the project.\n\n{message}')

    def _cleanup_project_loader(self) -> None:
        self.project_load_worker = None
        self.project_load_thread = None
        self._sync_context_controls()

    def _has_active_task(self) -> bool:
        if self._backend_busy:
            return True
        if self.pipeline_process is not None and self.pipeline_process.state() != QProcess.NotRunning:
            return True
        return any(
            thread is not None and thread.isRunning()
            for thread in (self.project_load_thread, self.project_save_thread, self.layout_thread)
        )

    def closeEvent(self, event) -> None:
        if self._has_active_task():
            event.ignore()
            QMessageBox.information(
                self,
                APP_NAME,
                'A task is still running. Wait for it to finish before closing PATINA.',
            )
            return
        if self._dirty:
            event.ignore()
            self._continue_after_unsaved_check('closing PATINA', self._close_after_unsaved_resolution)
            return
        super().closeEvent(event)

    def _close_after_unsaved_resolution(self) -> None:
        self._dirty = False
        self.close()


def main() -> None:
    app = QApplication(sys.argv)
    app.setApplicationName(APP_NAME)
    app.setOrganizationName(APP_ORG)
    app.setApplicationVersion(APP_VERSION)
    app.setWindowIcon(brand_icon())
    apply_release_theme(app)
    preload_species_catalog_async()
    window = MainWindow()
    window.show()
    sys.exit(app.exec())
