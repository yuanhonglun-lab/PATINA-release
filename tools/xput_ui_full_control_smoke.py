from __future__ import annotations

"""Deterministic, full-control UI sweep over a completed XP-UT real-data run.

This tool is intentionally a *consumer* of an already completed backend run.
It exercises the real Qt widgets and project/result adapters, but records calls
at the backend-process boundary instead of starting another expensive job.
File choosers and operating-system folder opening are redirected to one fresh
child below ``--run-dir/ui_full_control_smoke_runs``.  All other run artifacts
are treated as immutable and verified before/after.
"""

import argparse
import copy
import csv
import hashlib
import json
import os
import re
import sys
import time
from datetime import datetime, timezone
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Callable, Iterable
from unittest import mock


PACKAGE_ROOT = Path(__file__).resolve().parents[1]
if str(PACKAGE_ROOT) not in sys.path:
    sys.path.insert(0, str(PACKAGE_ROOT))

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

from iterative_annotation_studio.native_runtime import prepare_native_runtime

prepare_native_runtime(preload_rdkit='PySide6' not in sys.modules)

from PySide6.QtCore import QObject, QPoint, QPointF, QTimer, Qt
from PySide6.QtGui import QAction, QDesktopServices, QWheelEvent
from PySide6.QtTest import QTest
from PySide6.QtWidgets import (
    QAbstractButton,
    QAbstractItemView,
    QAbstractSlider,
    QAbstractSpinBox,
    QApplication,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QGraphicsView,
    QLineEdit,
    QMenu,
    QMessageBox,
    QPushButton,
    QScrollBar,
    QSplitter,
    QSplitterHandle,
    QTabBar,
    QToolBar,
    QToolButton,
    QWidget,
    QWidgetAction,
)

from iterative_annotation_studio.dialogs.project_config_dialog import ProjectConfigDialog
from iterative_annotation_studio.main_window import MainWindow
from iterative_annotation_studio.resources.theme import apply_release_theme
from iterative_annotation_studio.services.project_archive import load_project_archive
from iterative_annotation_studio.state import DEFAULT_LAYOUT_NAME, LAYOUT_NAMES
from tools.xput_ui_stability_smoke import (
    RunNotReady,
    _build_real_state,
    _graph_metrics,
    _write_report,
    load_completed_run,
)


REPORT_SCHEMA = 'xput-ui-full-control-smoke/v1'
TERMINAL_DISPOSITIONS = {'covered', 'skipped', 'not_applicable'}
SMOKE_RUNS_DIRNAME = 'ui_full_control_smoke_runs'
NATURAL_SORT_TOKEN_PATTERN = re.compile(r'(\d+)')


@dataclass
class ControlEntry:
    control_id: str
    surface: str
    kind: str
    label: str
    required: bool = True
    disposition: str = 'pending'
    reason: str = ''
    observations: dict[str, Any] = field(default_factory=dict)


class ControlInventory:
    """Unique, explicit inventory with a reason for every disposition."""

    def __init__(self) -> None:
        self._entries: dict[str, ControlEntry] = {}

    def add(
        self,
        control_id: str,
        surface: str,
        kind: str,
        label: str,
        *,
        required: bool = True,
    ) -> None:
        if control_id in self._entries:
            raise ValueError(f'Duplicate control id: {control_id}')
        self._entries[control_id] = ControlEntry(
            control_id=control_id,
            surface=surface,
            kind=kind,
            label=label,
            required=required,
        )

    def account(
        self,
        control_id: str,
        disposition: str,
        reason: str,
        **observations: Any,
    ) -> None:
        if disposition not in TERMINAL_DISPOSITIONS:
            raise ValueError(f'Invalid disposition: {disposition}')
        if not str(reason or '').strip():
            raise ValueError(f'A reason is required for {control_id}')
        entry = self._entries[control_id]
        entry.disposition = disposition
        entry.reason = str(reason)
        entry.observations.update(observations)

    def covered(self, control_id: str, reason: str, **observations: Any) -> None:
        self.account(control_id, 'covered', reason, **observations)

    def skipped(self, control_id: str, reason: str, **observations: Any) -> None:
        self.account(control_id, 'skipped', reason, **observations)

    def not_applicable(self, control_id: str, reason: str, **observations: Any) -> None:
        self.account(control_id, 'not_applicable', reason, **observations)

    def finalize_pending(self, reason: str) -> None:
        for entry in self._entries.values():
            if entry.disposition == 'pending':
                self.skipped(entry.control_id, reason)

    def report(self) -> dict[str, Any]:
        items = [asdict(self._entries[key]) for key in sorted(self._entries)]
        counts = {
            disposition: sum(item['disposition'] == disposition for item in items)
            for disposition in ('covered', 'skipped', 'not_applicable', 'pending')
        }
        required_not_covered = [
            item['control_id']
            for item in items
            if item['required'] and item['disposition'] != 'covered'
        ]
        ids = [item['control_id'] for item in items]
        return {
            'unique_control_count': len(items),
            'unique_ids': len(ids) == len(set(ids)),
            'counts': counts,
            'required_not_covered': required_not_covered,
            'items': items,
        }


@dataclass(frozen=True)
class PreparedRun:
    run_dir: Path
    config_path: Path
    config: dict[str, Any]
    output_dir: Path
    contract: dict[str, Any]
    artifact_dir: Path
    report_path: Path


class BackendBoundaryRecorder:
    """Callable replacement for the one authorized backend launch boundary."""

    ALLOWED_ACTIONS = {'build_network', 'run_iteration'}

    def __init__(self) -> None:
        self.calls: list[str] = []

    def __call__(self, action: str) -> None:
        normalized = str(action)
        if normalized not in self.ALLOWED_ACTIONS:
            raise RuntimeError(f'Unexpected backend action reached the recorder: {normalized}')
        self.calls.append(normalized)


@dataclass
class RuntimeControlRecord:
    runtime_id: str
    surface: str
    object_type: str
    label: str
    disposition: str
    control_ids: list[str] = field(default_factory=list)
    reason: str = ''
    observed_enabled: bool = False
    observed_disabled: bool = False


class RuntimeControlReconciler:
    """Recursively accounts for every visible Qt interaction object, enabled or disabled."""

    INTERACTIVE_TYPES = (
        QAbstractButton,
        QAbstractItemView,
        QAbstractSlider,
        QAbstractSpinBox,
        QComboBox,
        QGraphicsView,
        QLineEdit,
        QSplitter,
        QSplitterHandle,
        QTabBar,
    )

    def __init__(self) -> None:
        self._records: dict[int, RuntimeControlRecord] = {}
        # Strong Python references prevent QObject-wrapper id reuse between
        # short-lived context menus observed at different points in the sweep.
        self._object_refs: list[QObject] = []

    @staticmethod
    def _label(obj: QObject) -> str:
        for getter_name in ('text', 'title', 'accessibleName', 'objectName'):
            getter = getattr(obj, getter_name, None)
            if callable(getter):
                try:
                    value = str(getter() or '').strip()
                except Exception:
                    value = ''
                if value:
                    return value
        placeholder = getattr(obj, 'placeholderText', None)
        if callable(placeholder):
            try:
                value = str(placeholder() or '').strip()
            except Exception:
                value = ''
            if value:
                return value
        return obj.__class__.__name__

    @classmethod
    def _segment_label(cls, obj: QObject) -> str:
        """Return the exact normalized label written into a runtime-id segment."""
        return cls._label(obj).replace('/', '_').replace('\\', '_')[:72]

    @classmethod
    def _runtime_id(cls, obj: QObject, surface: str) -> str:
        segments: list[str] = []
        current: QObject | None = obj
        depth = 0
        while current is not None and depth < 8:
            label = cls._segment_label(current)
            parent = current.parent()
            ordinal = 0
            if parent is not None:
                peers = [
                    child
                    for child in parent.children()
                    if child.__class__ is current.__class__ and cls._segment_label(child) == label
                ]
                try:
                    ordinal = peers.index(current)
                except ValueError:
                    ordinal = 0
            segments.append(f'{current.__class__.__name__}[{label}]#{ordinal}')
            current = parent
            depth += 1
        return f'{surface}/' + '/'.join(reversed(segments))

    @staticmethod
    def _is_known_implementation_relation(obj: QObject, parent: QObject) -> bool:
        """Return whether ``obj`` is a known Qt implementation child of ``parent``."""
        return bool(
            (isinstance(obj, QAction) and isinstance(parent, QLineEdit))
            or (isinstance(obj, QLineEdit) and isinstance(parent, (QComboBox, QAbstractSpinBox)))
            or (isinstance(obj, QSplitterHandle) and isinstance(parent, QSplitter))
            or (obj.__class__.__name__ == 'QHeaderView' and isinstance(parent, QAbstractItemView))
            or (
                isinstance(obj, QAbstractButton)
                and isinstance(parent, (QLineEdit, QComboBox, QAbstractSpinBox, QAbstractItemView))
                and (
                    obj.__class__.__name__ == 'QToolButton'
                    or str(obj.objectName() or '').startswith('qt_')
                )
            )
        )

    @classmethod
    def _implementation_parent_mapping(
        cls,
        obj: QObject,
        mappings: dict[QObject, list[str]],
    ) -> list[str]:
        """Resolve a short chain of known Qt implementation children to a mapped control."""
        current = obj
        for _depth in range(4):
            parent = current.parent()
            if parent is None or not cls._is_known_implementation_relation(current, parent):
                return []
            if parent in mappings:
                return list(mappings[parent])
            current = parent
        return []

    @staticmethod
    def _standard_exemption(obj: QObject) -> str:
        parent = obj.parent()
        if isinstance(obj, QAction) and isinstance(obj.parent(), QMenu):
            parent_menu = obj.parent()
            if parent_menu.menuAction() is obj:
                return 'Qt menu-container QAction; every user-selectable child action is mapped separately.'
        if isinstance(obj, QAction) and isinstance(parent, QToolBar) and parent.toggleViewAction() is obj:
            return 'Qt toolbar visibility action; the visible toolbar controls are inventoried separately.'
        if isinstance(obj, QWidgetAction) and isinstance(parent, QToolBar):
            return 'Qt toolbar widget-container action; its embedded visible widgets are inventoried recursively.'
        if (
            isinstance(obj, QToolButton)
            and isinstance(parent, QToolBar)
            and str(obj.objectName() or '') == 'qt_toolbar_ext_button'
        ):
            return 'Qt toolbar overflow button; every product action exposed through it is inventoried separately.'
        if (
            isinstance(obj, QAction)
            and isinstance(parent, QLineEdit)
            and str(obj.objectName() or '').startswith('_q_')
        ):
            return 'Qt private line-edit implementation action; the owning line edit is inventoried separately.'
        if isinstance(obj, QToolButton) and isinstance(parent, QLineEdit):
            default_action = obj.defaultAction()
            if default_action is not None and str(default_action.objectName() or '').startswith('_q_'):
                return 'Qt private line-edit clear button; the owning line edit is inventoried separately.'
        if isinstance(obj, QScrollBar):
            return 'Actual Qt scrollbar used only to navigate content; it has no product command semantics.'
        return ''

    def observe(
        self,
        root: QObject,
        mappings: dict[QObject, list[str] | str],
        *,
        surface: str,
        explicit_exemptions: dict[QObject, str] | None = None,
    ) -> None:
        normalized_mappings = {
            obj: ([ids] if isinstance(ids, str) else list(ids))
            for obj, ids in mappings.items()
        }
        exemptions = explicit_exemptions or {}
        objects: list[QObject] = [root]
        objects.extend(root.findChildren(QObject))
        for obj in objects:
            is_action = isinstance(obj, QAction) and not obj.isSeparator()
            is_widget = isinstance(obj, self.INTERACTIVE_TYPES) or obj.__class__.__name__ == 'NativeSpectrumWidget'
            if not (is_action or is_widget):
                continue
            if is_action:
                if not obj.isVisible():
                    continue
                enabled = bool(obj.isEnabled())
            else:
                assert isinstance(obj, QWidget)
                if not obj.isVisible():
                    continue
                enabled = bool(obj.isEnabled())
            mapped = normalized_mappings.get(obj, [])
            reason = ''
            disposition = 'tested_control' if mapped else ''
            if not mapped:
                ancestor_ids = self._implementation_parent_mapping(obj, normalized_mappings)
                if ancestor_ids:
                    disposition = 'exempt_implementation_child'
                    reason = 'Known Qt implementation-child chain of mapped control(s): ' + ', '.join(ancestor_ids)
                elif obj in exemptions:
                    reason = str(exemptions[obj] or '').strip()
                    if reason:
                        disposition = 'exempt_explicit'
                    else:
                        disposition = 'unreconciled'
                        reason = 'Explicit exemption was supplied without the required reason.'
                else:
                    standard_reason = self._standard_exemption(obj)
                    if standard_reason:
                        disposition = 'exempt_standard_qt'
                        reason = standard_reason
                    else:
                        disposition = 'unreconciled'
                        reason = 'Visible interactive object has no tested-control mapping or explicit exemption.'
            object_key = id(obj)
            record = RuntimeControlRecord(
                runtime_id=self._runtime_id(obj, surface),
                surface=surface,
                object_type=obj.__class__.__name__,
                label=self._label(obj),
                disposition=disposition,
                control_ids=mapped,
                reason=reason or (
                    'Mapped to the explicit control matrix; disabled context is recorded and the control must be covered when enabled.'
                    if not enabled
                    else 'Mapped to the explicit control matrix.'
                ),
                observed_enabled=enabled,
                observed_disabled=not enabled,
            )
            previous = self._records.get(object_key)
            if previous is None:
                self._records[object_key] = record
                self._object_refs.append(obj)
            else:
                record.observed_enabled = previous.observed_enabled or record.observed_enabled
                record.observed_disabled = previous.observed_disabled or record.observed_disabled
                if previous.disposition == 'unreconciled' or (
                    record.disposition == 'tested_control' and previous.disposition != 'tested_control'
                ):
                    self._records[object_key] = record
                else:
                    previous.observed_enabled = record.observed_enabled
                    previous.observed_disabled = record.observed_disabled

    def report(self, inventory_report: dict[str, Any]) -> dict[str, Any]:
        covered = {
            item['control_id']
            for item in inventory_report.get('items', [])
            if item.get('disposition') == 'covered'
        }
        items: list[dict[str, Any]] = []
        for record in sorted(self._records.values(), key=lambda item: (item.surface, item.runtime_id)):
            row = asdict(record)
            if record.disposition == 'tested_control':
                missing = [control_id for control_id in record.control_ids if control_id not in covered]
                row['verified_covered'] = not missing
                row['missing_coverage'] = missing
            items.append(row)
        unreconciled = [row['runtime_id'] for row in items if row['disposition'] == 'unreconciled']
        mapped_not_covered = [
            row['runtime_id']
            for row in items
            if row['disposition'] == 'tested_control' and not row.get('verified_covered', False)
        ]
        runtime_ids = [row['runtime_id'] for row in items]
        duplicate_runtime_ids = sorted(
            runtime_id for runtime_id in set(runtime_ids) if runtime_ids.count(runtime_id) > 1
        )
        disabled_without_reason = [
            row['runtime_id']
            for row in items
            if row.get('observed_disabled') and not str(row.get('reason') or '').strip()
        ]
        disabled_controls = [
            row['runtime_id']
            for row in items
            if row.get('observed_disabled')
        ]
        return {
            'runtime_object_count': len(items),
            'unique_runtime_ids': not duplicate_runtime_ids,
            'duplicate_runtime_ids': duplicate_runtime_ids,
            'unreconciled': unreconciled,
            'mapped_not_covered': mapped_not_covered,
            'disabled_controls': disabled_controls,
            'disabled_without_reason': disabled_without_reason,
            'fully_reconciled': (
                not duplicate_runtime_ids
                and not unreconciled
                and not mapped_not_covered
                and not disabled_without_reason
            ),
            'items': items,
        }


def _strict_child(path: Path, parent: Path) -> bool:
    try:
        relative = path.resolve().relative_to(parent.resolve())
    except ValueError:
        return False
    return bool(relative.parts)


def _path_inside(path: Path, parent: Path) -> bool:
    try:
        path.resolve().relative_to(parent.resolve())
        return True
    except ValueError:
        return False


def create_fresh_artifact_dir(
    run_dir: Path,
    requested: str | Path = '',
    *,
    config_path: Path | None = None,
    output_dir: Path | None = None,
    token: str = '',
) -> Path:
    """Atomically create one direct child of the run-owned smoke directory."""
    run_root = Path(run_dir).resolve()
    if not run_root.is_dir():
        raise ValueError(f'Run directory does not exist: {run_root}')
    smoke_root = (run_root / SMOKE_RUNS_DIRNAME).resolve()
    smoke_root.mkdir(parents=False, exist_ok=True)

    requested_text = str(requested or '').strip()
    if requested_text:
        raw = Path(requested_text).expanduser()
        candidate = (smoke_root / raw).resolve() if len(raw.parts) == 1 else raw.resolve()
        if candidate.parent != smoke_root:
            raise ValueError(
                f'--artifact must be a fresh direct child of {smoke_root}; got {candidate}'
            )
        candidates = [candidate]
    else:
        stamp = token or datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
        safe_stamp = re.sub(r'[^A-Za-z0-9_.-]+', '_', stamp).strip('._') or 'run'
        base = f'run_{safe_stamp}_{os.getpid()}'
        candidates = [smoke_root / base]
        candidates.extend(smoke_root / f'{base}_{index:03d}' for index in range(2, 1000))

    forbidden_files = [Path(config_path).resolve()] if config_path is not None else []
    forbidden_dirs = [Path(output_dir).resolve()] if output_dir is not None else []
    for candidate in candidates:
        resolved = candidate.resolve()
        if not _strict_child(resolved, smoke_root) or resolved.parent != smoke_root:
            raise ValueError(f'Unsafe artifact directory: {resolved}')
        if resolved == run_root or any(
            resolved == path or _path_inside(path, resolved) or _path_inside(resolved, path)
            for path in forbidden_files
        ):
            raise ValueError(f'Artifact directory overlaps a protected run/config path: {resolved}')
        if any(_path_inside(resolved, directory) or _path_inside(directory, resolved) for directory in forbidden_dirs):
            raise ValueError(f'Artifact directory overlaps the backend output directory: {resolved}')
        try:
            resolved.mkdir(parents=False, exist_ok=False)
        except FileExistsError:
            if requested_text:
                raise ValueError(f'--artifact must not already exist: {resolved}')
            continue
        return resolved
    raise RuntimeError(f'Unable to allocate a unique artifact directory below {smoke_root}')


def resolve_report_path(artifact_dir: Path, requested: str | Path = '') -> Path:
    artifact_root = Path(artifact_dir).resolve()
    raw_text = str(requested or '').strip()
    if not raw_text:
        path = artifact_root / 'XP_UT_UI_Full_Control_Report.json'
    else:
        raw = Path(raw_text).expanduser()
        path = (artifact_root / raw).resolve() if not raw.is_absolute() else raw.resolve()
    if not _strict_child(path, artifact_root) or path == artifact_root:
        raise ValueError(f'--report must be a file inside the fresh artifact directory: {artifact_root}')
    return path


def prepare_run(args: argparse.Namespace) -> PreparedRun:
    run_dir = Path(args.run_dir).resolve()
    config_path, config, output_dir, contract = load_completed_run(
        run_dir,
        Path(args.config_path).resolve() if args.config_path else None,
        Path(args.output_dir).resolve() if args.output_dir else None,
    )
    artifact_dir = create_fresh_artifact_dir(
        run_dir,
        args.artifact_dir,
        config_path=config_path,
        output_dir=output_dir,
    )
    report_path = resolve_report_path(artifact_dir, args.report)
    return PreparedRun(
        run_dir=run_dir,
        config_path=config_path,
        config=config,
        output_dir=output_dir,
        contract=contract,
        artifact_dir=artifact_dir,
        report_path=report_path,
    )


def _add_main_inventory(inventory: ControlInventory) -> None:
    specs = (
        ('main.workflow.import', 'workflow_toolbar', 'tool_button', '1 Import Data'),
        ('main.workflow.build', 'workflow_toolbar', 'tool_button', '2 Build Network'),
        ('main.workflow.run', 'workflow_toolbar', 'tool_button', '3 Run Qualification'),
        ('main.workflow.export', 'workflow_toolbar', 'tool_button', '4 Export Results'),
        ('main.header.status', 'header', 'tool_button', 'Workflow Status'),
        ('main.header.save', 'header', 'tool_button', 'Save Project'),
        ('main.header.export', 'header', 'tool_button', 'Export Results'),
        ('main.header.export_csv', 'header_export_menu', 'action', 'Export Results as CSV'),
        ('main.header.export_json', 'header_export_menu', 'action', 'Export Results as JSON'),
        ('main.header.open_output', 'header_export_menu', 'action', 'Open Backend Output Folder'),
        ('main.feature.search', 'feature_list', 'line_edit', 'Search features'),
        ('main.feature.search_clear', 'feature_list', 'line_edit_action', 'Clear feature search'),
        ('main.feature.status', 'feature_list', 'combo_box', 'Review status'),
        ('main.feature.table', 'feature_list', 'table', 'Feature table selection'),
        ('main.workspace.similarity', 'network_toolbar', 'double_spin_box', 'Minimum similarity'),
        ('main.workspace.layout', 'network_toolbar', 'combo_box', 'Network layout'),
        ('main.workspace.topk', 'network_toolbar', 'spin_box', 'Top K per feature'),
        ('main.workspace.labels', 'network_toolbar', 'check_box', 'Feature labels'),
        ('main.workspace.fit', 'network_toolbar', 'button', 'Fit network'),
        ('main.workspace.full_network', 'network_toolbar', 'button', 'Full Network'),
        ('main.workspace.network_canvas', 'network', 'graphics_view', 'Network canvas gestures'),
        ('main.workspace.candidate_table', 'candidate_panel', 'table', 'Ranked candidate selection'),
        ('main.workspace.spectrum_canvas', 'spectrum', 'widget', 'Spectrum zoom gestures'),
        ('main.evidence.accept', 'evidence_panel', 'button', 'Accept Candidate'),
        ('main.evidence.reject', 'evidence_panel', 'button', 'Reject Annotation'),
        ('main.splitter.primary', 'workbench', 'splitter', 'Feature/network/evidence splitter'),
        ('main.splitter.network_vertical', 'workbench', 'splitter', 'Network/details splitter'),
        ('main.splitter.details_horizontal', 'workbench', 'splitter', 'Spectrum/candidates splitter'),
        ('menu.file.new', 'file_menu', 'action', 'New Project'),
        ('menu.file.open', 'file_menu', 'action', 'Open Project'),
        ('menu.file.save', 'file_menu', 'action', 'Save Project'),
        ('menu.file.save_as', 'file_menu', 'action', 'Save Project As'),
        ('menu.file.configure', 'file_menu', 'action', 'Configure Input Files'),
        ('menu.file.export', 'file_menu', 'action', 'Export Results'),
        ('menu.file.open_output', 'file_menu', 'action', 'Open Backend Output Folder'),
        ('menu.file.exit', 'file_menu', 'action', 'Exit'),
        ('menu.workflow.build', 'workflow_menu', 'action', 'Build Molecular Network'),
        ('menu.workflow.run', 'workflow_menu', 'action', 'Run Iterative Qualification'),
        ('menu.view.fit', 'view_menu', 'action', 'Fit Network to View'),
        ('menu.view.full_network', 'view_menu', 'action', 'Show Full Network'),
        ('menu.view.labels', 'view_menu', 'checkable_action', 'Show Feature Labels'),
        ('menu.help.about', 'help_menu', 'action', 'About PATINA'),
        ('context.node.focus', 'network_context', 'action', 'Focus Feature Neighborhood'),
        ('context.node.accept', 'network_context', 'action', 'Accept Selected Candidate'),
        ('context.node.reject', 'network_context', 'action', 'Reject Current Annotation'),
        ('context.batch.focus', 'network_context', 'action', 'Focus Selected Features'),
        ('context.edge.focus', 'network_context', 'action', 'Focus Connected Features'),
        ('context.spectrum.reset', 'spectrum_context', 'action', 'Reset spectrum zoom'),
        ('context.spectrum.export_png', 'spectrum_context', 'action', 'Export spectrum image'),
        ('context.spectrum.export_csv', 'spectrum_context', 'action', 'Export displayed peaks'),
    )
    for spec in specs:
        inventory.add(*spec)


def _add_config_inventory(inventory: ControlInventory, path_keys: Iterable[str]) -> None:
    base_specs = (
        ('config.tab.inputs', 'config_dialog', 'tab', 'Input Files'),
        ('config.tab.qualification', 'config_dialog', 'tab', 'Qualification'),
        ('config.flash.enabled', 'config_dialog', 'check_box', 'Enable Flash HDF5 library'),
        ('config.pmd.release_reaction', 'config_dialog', 'check_box', 'Use PMD release reaction edges'),
        ('config.output.edit', 'config_dialog', 'line_edit', 'Backend output directory'),
        ('config.output.browse', 'config_dialog', 'button', 'Browse output directory'),
        ('config.runtime.max_iterations', 'config_dialog', 'spin_box', 'Maximum iterations'),
        ('config.runtime.num_processes', 'config_dialog', 'spin_box', 'Parallel processes'),
        ('config.runtime.pathway_depth', 'config_dialog', 'spin_box', 'Pathway search depth'),
        ('config.decision.auto_threshold', 'config_dialog', 'double_spin_box', 'Auto-accept score threshold'),
        ('config.decision.min_ms2', 'config_dialog', 'double_spin_box', 'Minimum MS2 score'),
        ('config.decision.evidence_policy', 'config_dialog', 'combo_box', 'Evidence policy'),
        ('config.decision.nam_mode', 'config_dialog', 'combo_box', 'NAM mode'),
        ('config.scoring.min_score', 'config_dialog', 'double_spin_box', 'Minimum candidate score'),
        ('config.scoring.ms2_mode', 'config_dialog', 'combo_box', 'MS2 scoring mode'),
        ('config.species.strategy', 'config_dialog', 'combo_box', 'Species prior strategy'),
        ('config.species.fuzzy_typo', 'config_dialog', 'editable_combo', 'Fuzzy query: Orysa satifa'),
        ('config.species.fuzzy_exact', 'config_dialog', 'editable_combo', 'Exact query: Oryza sativa'),
        ('config.species.select', 'config_dialog', 'combo_selection', 'Resolved Oryza sativa'),
        ('config.validation.ok', 'config_dialog', 'dialog_button', 'Validate and apply'),
        ('config.validation.cancel', 'config_dialog', 'dialog_button', 'Cancel without applying'),
    )
    for spec in base_specs:
        inventory.add(*spec)
    for key in sorted(path_keys):
        inventory.add(
            f'config.path.{key}.edit',
            'config_dialog',
            'line_edit',
            f'{key} path value',
        )
        inventory.add(
            f'config.path.{key}.browse',
            'config_dialog',
            'button',
            f'{key} Browse',
        )


def _is_relative_to(path: Path, parent: Path) -> bool:
    try:
        path.resolve().relative_to(parent.resolve())
        return True
    except ValueError:
        return False


def snapshot_run_artifacts(
    run_dir: Path,
    *,
    excluded_roots: Iterable[Path] = (),
    content_hash_limit: int = 4 * 1024 * 1024,
) -> dict[str, dict[str, Any]]:
    """Capture a fast immutable signature while excluding smoke-owned output."""
    root = Path(run_dir).resolve()
    excluded = [Path(path).resolve() for path in excluded_roots]
    snapshot: dict[str, dict[str, Any]] = {}
    if not root.is_dir():
        return snapshot
    for path in sorted(root.rglob('*'), key=lambda item: str(item).casefold()):
        resolved = path.resolve()
        if any(_is_relative_to(resolved, excluded_root) for excluded_root in excluded):
            continue
        if not path.is_file():
            continue
        stat = path.stat()
        entry: dict[str, Any] = {
            'size': int(stat.st_size),
            'mtime_ns': int(stat.st_mtime_ns),
        }
        if stat.st_size <= int(content_hash_limit):
            entry['sha256'] = hashlib.sha256(path.read_bytes()).hexdigest().upper()
        snapshot[path.relative_to(root).as_posix()] = entry
    return snapshot


def compare_run_artifacts(
    before: dict[str, dict[str, Any]],
    after: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    before_keys = set(before)
    after_keys = set(after)
    modified = sorted(key for key in before_keys & after_keys if before[key] != after[key])
    return {
        'unchanged': before == after,
        'added': sorted(after_keys - before_keys),
        'removed': sorted(before_keys - after_keys),
        'modified': modified,
        'file_count_before': len(before),
        'file_count_after': len(after),
    }


def feature_ids_opaque_unique(values: Iterable[Any]) -> bool:
    """Validate exact, non-empty, unique opaque Feature IDs."""
    texts: list[str] = []
    for value in values:
        if value is None:
            return False
        text = str(value)
        if not text or not text.strip():
            return False
        texts.append(text)
    return bool(texts) and len(texts) == len(set(texts))


def feature_id_natural_sort_key(value: Any) -> tuple[Any, ...]:
    """Return a deterministic, case-insensitive natural-sort key."""
    text = str(value)
    tokens: list[tuple[Any, ...]] = []
    for token in NATURAL_SORT_TOKEN_PATTERN.split(text):
        if not token:
            continue
        if token.isdigit():
            tokens.append((0, int(token), len(token)))
        else:
            tokens.append((1, token.casefold(), token))
    return (*tokens, (2, text))


def ordered_feature_search_candidates(values: Iterable[Any]) -> list[str]:
    """Return unique non-empty opaque IDs in natural-search order."""
    unique = {
        str(value)
        for value in values
        if value is not None and str(value) and str(value).strip()
    }
    return sorted(unique, key=feature_id_natural_sort_key)


def ranges_materially_differ(
    before: tuple[float, float] | None,
    after: tuple[float, float] | None,
    *,
    tolerance: float = 1e-9,
) -> bool:
    if before is None or after is None:
        return before != after
    return (
        abs(float(before[0]) - float(after[0])) > tolerance
        or abs(float(before[1]) - float(after[1])) > tolerance
    )


def proper_focused_scope(scope: Iterable[Any] | None, total_features: int, required_id: Any = '') -> bool:
    values = {str(value) for value in (scope or [])}
    required = str(required_id or '')
    return 1 < len(values) < int(total_features) and (not required or required in values)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest().upper()


def _visible_edge_ids(state: Any) -> set[str]:
    _nodes, raw_edges, result_edges = state.visible_graph_snapshot(['propagation', 'highlight'])
    return {str(edge.edge_id) for edge in list(raw_edges) + list(result_edges)}


def _position_snapshot(state: Any) -> dict[str, tuple[float, float]]:
    visible_nodes, _raw_edges, _result_edges = state.visible_graph_snapshot(['propagation', 'highlight'])
    return {
        str(node_id): (float(node.x), float(node.y))
        for node_id, node in visible_nodes.items()
    }


def _positions_finite(positions: dict[str, tuple[float, float]]) -> bool:
    return bool(positions) and all(
        value == value and abs(value) != float('inf')
        for position in positions.values()
        for value in position
    )


def _positions_changed(
    before: dict[str, tuple[float, float]],
    after: dict[str, tuple[float, float]],
    *,
    tolerance: float = 1e-6,
) -> bool:
    shared = set(before) & set(after)
    if len(shared) < 2:
        return True
    return any(
        abs(before[node_id][0] - after[node_id][0]) > tolerance
        or abs(before[node_id][1] - after[node_id][1]) > tolerance
        for node_id in shared
    )


def _wait_while(
    app: QApplication,
    pending: Callable[[], bool],
    *,
    timeout: float,
    label: str,
) -> float:
    started = time.perf_counter()
    while pending():
        app.processEvents()
        if time.perf_counter() - started > timeout:
            raise TimeoutError(f'{label} did not finish within {timeout:.1f} seconds')
        time.sleep(0.003)
    app.processEvents()
    return time.perf_counter() - started


def _wait_window_idle(app: QApplication, window: MainWindow, timeout: float, label: str) -> float:
    return _wait_while(
        app,
        lambda: (
            window._similarity_refresh_timer.isActive()
            or window._layout_refresh_timer.isActive()
            or window.layout_thread is not None
            or window.project_save_thread is not None
            or window.project_load_thread is not None
            or window._backend_busy
        ),
        timeout=timeout,
        label=label,
    )


def _visible_feature_rows(window: MainWindow) -> int:
    table = window.feature_panel.table
    return sum(not table.isRowHidden(row) for row in range(table.rowCount()))


def _select_action(menu: QMenu, text_fragment: str) -> Any:
    wanted = text_fragment.casefold()
    return next(
        (action for action in menu.actions() if wanted in action.text().replace('&', '').casefold()),
        None,
    )


def _top_menu(window: MainWindow, title: str) -> QMenu:
    wanted = title.casefold()
    for attribute in ('file_menu', 'workflow_menu', 'view_menu', 'help_menu'):
        menu = getattr(window, attribute, None)
        if isinstance(menu, QMenu) and menu.title().replace('&', '').casefold() == wanted:
            return menu
    raise LookupError(f'Menu not found: {title}')


def _main_runtime_mappings(window: MainWindow) -> dict[QObject, list[str] | str]:
    mappings: dict[QObject, list[str] | str] = {}
    workflow_ids = {
        'configure': 'main.workflow.import',
        'build': 'main.workflow.build',
        'run': 'main.workflow.run',
        'export': 'main.workflow.export',
    }
    for key, control_id in workflow_ids.items():
        mappings[window.workflow_buttons[key]] = control_id
        mappings[window.workflow_actions[key]] = control_id
    mappings.update(
        {
            window.header_status: 'main.header.status',
            window.header_save_btn: 'main.header.save',
            window.header_export_btn: 'main.header.export',
            window.feature_panel.search: 'main.feature.search',
            window.feature_panel.status_filter: 'main.feature.status',
            window.feature_panel.table: 'main.feature.table',
            window.workspace.similarity_spin: 'main.workspace.similarity',
            window.workspace.layout_combo: 'main.workspace.layout',
            window.workspace.topk_spin: 'main.workspace.topk',
            window.workspace.labels_checkbox: 'main.workspace.labels',
            window.workspace.fit_btn: 'main.workspace.fit',
            window.workspace.full_network_btn: 'main.workspace.full_network',
            window.network_view: 'main.workspace.network_canvas',
            window.workspace.candidate_panel.table: 'main.workspace.candidate_table',
            window.workspace.spectrum: 'main.workspace.spectrum_canvas',
            window.evidence_panel.confirm_btn: 'main.evidence.accept',
            window.evidence_panel.reject_btn: 'main.evidence.reject',
        }
    )
    clear_buttons = window.feature_panel.search.findChildren(QToolButton)
    for button in clear_buttons:
        mappings[button] = 'main.feature.search_clear'
    splitters = window.findChildren(QSplitter)
    primary = next((item for item in splitters if item.objectName() == 'MainWorkbenchSplitter'), None)
    if primary is not None:
        mappings[primary] = 'main.splitter.primary'
    for splitter in splitters:
        if splitter is primary:
            continue
        if splitter.orientation() == Qt.Vertical:
            mappings[splitter] = 'main.splitter.network_vertical'
        elif splitter.orientation() == Qt.Horizontal:
            mappings[splitter] = 'main.splitter.details_horizontal'

    for key, action in window.file_actions.items():
        mappings[action] = f'menu.file.{key}'
    for key, action in window.workflow_menu_actions.items():
        mappings[action] = f'menu.workflow.{key}'
    mappings[window.fit_network_menu_action] = 'menu.view.fit'
    mappings[window.full_network_menu_action] = 'menu.view.full_network'
    mappings[window.labels_menu_action] = 'menu.view.labels'
    help_action = next((action for action in _top_menu(window, 'Help').actions() if 'About' in action.text()), None)
    if help_action is not None:
        mappings[help_action] = 'menu.help.about'
    header_menu = window.header_export_menu
    if header_menu is not None:
        for action in header_menu.actions():
            text = action.text().casefold()
            if action.isSeparator():
                continue
            if 'csv' in text:
                mappings[action] = 'main.header.export_csv'
            elif 'json' in text:
                mappings[action] = 'main.header.export_json'
            elif 'output folder' in text:
                mappings[action] = 'main.header.open_output'
    return mappings


def _main_runtime_exemptions(window: MainWindow) -> dict[QObject, str]:
    exemptions: dict[QObject, str] = {}
    for menu in (window.file_menu, window.workflow_menu, window.view_menu, window.help_menu):
        exemptions[menu.menuAction()] = (
            'Top-level menu opener; every enabled child QAction is independently mapped and exercised.'
        )
    return exemptions


def _config_runtime_mappings(dialog: ProjectConfigDialog) -> dict[QObject, list[str] | str]:
    mappings: dict[QObject, list[str] | str] = {}
    tab_bar = dialog.tabs.findChild(QTabBar)
    if tab_bar is not None:
        mappings[tab_bar] = ['config.tab.inputs', 'config.tab.qualification']
    for key, path_field in dialog.path_fields.items():
        mappings[path_field.edit] = f'config.path.{key}.edit'
        mappings[path_field.button] = f'config.path.{key}.browse'
    mappings.update(
        {
            dialog.use_flash: 'config.flash.enabled',
            dialog.use_release_reaction_edge: 'config.pmd.release_reaction',
            dialog.output_dir: 'config.output.edit',
            dialog.max_iterations: 'config.runtime.max_iterations',
            dialog.num_processes: 'config.runtime.num_processes',
            dialog.pathway_depth: 'config.runtime.pathway_depth',
            dialog.auto_threshold: 'config.decision.auto_threshold',
            dialog.min_ms2_score: 'config.decision.min_ms2',
            dialog.evidence_policy: 'config.decision.evidence_policy',
            dialog.nam_mode: 'config.decision.nam_mode',
            dialog.min_score: 'config.scoring.min_score',
            dialog.ms2_score_mode: 'config.scoring.ms2_mode',
            dialog.species_strategy: 'config.species.strategy',
            dialog.species_search: [
                'config.species.fuzzy_typo',
                'config.species.fuzzy_exact',
                'config.species.select',
            ],
        }
    )
    path_buttons = {field.button for field in dialog.path_fields.values()}
    output_button = next(
        (
            button
            for button in dialog.findChildren(QPushButton)
            if button not in path_buttons and 'Browse' in button.text()
        ),
        None,
    )
    if output_button is not None:
        mappings[output_button] = 'config.output.browse'
    button_box = dialog.findChild(QDialogButtonBox)
    if button_box is not None:
        ok_button = button_box.button(QDialogButtonBox.Ok)
        cancel_button = button_box.button(QDialogButtonBox.Cancel)
        if ok_button is not None:
            mappings[ok_button] = 'config.validation.ok'
        if cancel_button is not None:
            mappings[cancel_button] = 'config.validation.cancel'
    return mappings


def _close_next_message_box(app: QApplication, trigger: Callable[[], None]) -> str:
    captured: list[str] = []

    def close_box() -> None:
        widget = app.activeModalWidget()
        if isinstance(widget, QMessageBox):
            captured.append(widget.text())
            widget.accept()
            return
        for top_level in app.topLevelWidgets():
            if isinstance(top_level, QMessageBox) and top_level.isVisible():
                captured.append(top_level.text())
                top_level.accept()
                return

    QTimer.singleShot(0, close_box)
    trigger()
    app.processEvents()
    return captured[0] if captured else ''


def _popup_action(
    app: QApplication,
    opener: Callable[[], None],
    text_fragment: str,
    *,
    reconciler: RuntimeControlReconciler | None = None,
    surface: str = 'context_menu',
    action_control_map: dict[str, str] | None = None,
) -> None:
    errors: list[str] = []

    def choose() -> None:
        popup = app.activePopupWidget()
        if not isinstance(popup, QMenu):
            errors.append(f'No active context menu for {text_fragment!r}')
            return
        if reconciler is not None:
            mappings: dict[QObject, list[str] | str] = {}
            for candidate_action in popup.actions():
                if candidate_action.isSeparator():
                    continue
                for fragment, control_id in (action_control_map or {}).items():
                    if fragment.casefold() in candidate_action.text().casefold():
                        mappings[candidate_action] = control_id
                        break
            reconciler.observe(popup, mappings, surface=surface)
        action = _select_action(popup, text_fragment)
        if action is None:
            errors.append(f'Context action not found: {text_fragment}')
            popup.close()
            return
        if not action.isEnabled():
            errors.append(f'Context action is disabled: {text_fragment}')
            popup.close()
            return
        action.trigger()
        popup.close()

    QTimer.singleShot(0, choose)
    opener()
    app.processEvents()
    if errors:
        raise RuntimeError('; '.join(errors))


class DialogBoundaryRouter:
    """Deterministic file-dialog boundary; every destination is smoke-owned."""

    def __init__(self, artifact_dir: Path) -> None:
        self.artifact_dir = Path(artifact_dir).resolve()
        self.project_to_open: Path | None = None
        self.calls: list[dict[str, str]] = []
        self._counter = 0

    def _next(self, stem: str, suffix: str) -> Path:
        self._counter += 1
        return self.artifact_dir / f'{self._counter:02d}_{stem}{suffix}'

    def save(self, _parent: Any, title: str, directory: str, file_filter: str, *_args: Any, **_kwargs: Any):
        title_text = str(title)
        filter_text = str(file_filter)
        if 'PATINA Project' in title_text:
            path = self._next('XP_UT_Full_Control', '.mnqproj')
        elif 'Spectrum Image' in title_text:
            path = self._next('XP_UT_Spectrum', '.png')
        elif 'Spectrum Peaks' in title_text:
            path = self._next('XP_UT_Spectrum_Peaks', '.csv')
        elif 'JSON' in filter_text.upper() and 'CSV' not in filter_text.upper():
            path = self._next('XP_UT_Qualification', '.json')
        else:
            path = self._next('XP_UT_Qualification', '.csv')
        self.calls.append({'kind': 'save', 'title': title_text, 'path': str(path)})
        selected = 'JSON Document (*.json)' if path.suffix == '.json' else filter_text.split(';;')[0]
        return str(path), selected

    def open(self, _parent: Any, title: str, directory: str, file_filter: str, *_args: Any, **_kwargs: Any):
        if 'PATINA Project' in str(title) and self.project_to_open is not None:
            path = self.project_to_open
        else:
            candidate = Path(str(directory or '')).expanduser()
            path = candidate if candidate.is_file() else Path()
        value = str(path) if path and path.is_file() else ''
        self.calls.append({'kind': 'open', 'title': str(title), 'path': value})
        return value, str(file_filter)

    def directory(self, _parent: Any, title: str, directory: str, *_args: Any, **_kwargs: Any) -> str:
        candidate = Path(str(directory or '')).expanduser()
        value = str(candidate.resolve()) if candidate.is_dir() else ''
        self.calls.append({'kind': 'directory', 'title': str(title), 'path': value})
        return value


def alternate_numeric_value(widget: Any) -> Any:
    """Return one representable in-range value different from the current value."""
    original = widget.value()
    candidates = (
        original + widget.singleStep(),
        original - widget.singleStep(),
        widget.maximum(),
        widget.minimum(),
    )
    for candidate in candidates:
        if widget.minimum() <= candidate <= widget.maximum() and candidate != original:
            return candidate
    raise ValueError('Numeric configuration control has no alternate in-range value')


def alternate_combo_index(combo: QComboBox) -> int:
    """Return a valid combo index different from the current index."""
    original = combo.currentIndex()
    for candidate in range(combo.count()):
        if candidate != original:
            return candidate
    raise ValueError('Configuration combo has no alternate selection')


def config_values_equal(left: Any, right: Any, *, tolerance: float = 1e-9) -> bool:
    if (
        isinstance(left, (int, float))
        and not isinstance(left, bool)
        and isinstance(right, (int, float))
        and not isinstance(right, bool)
    ):
        return abs(float(left) - float(right)) <= tolerance
    return left == right


def _exercise_value_widget(widget: Any) -> tuple[Any, Any]:
    original = widget.value()
    candidate = alternate_numeric_value(widget)
    widget.setValue(candidate)
    changed = widget.value()
    widget.setValue(original)
    return original, changed


def _exercise_combo(combo: QComboBox) -> tuple[int, int]:
    original = combo.currentIndex()
    if combo.count() <= 1:
        return original, original
    candidate = alternate_combo_index(combo)
    combo.setCurrentIndex(candidate)
    combo.setCurrentIndex(original)
    return original, candidate


def _find_oryza_index(dialog: ProjectConfigDialog) -> int:
    for index in range(dialog.species_search.count()):
        record = dialog.species_search.itemData(index)
        if str(getattr(record, 'scientific_name', '')).casefold() == 'oryza sativa':
            return index
    return -1


def _edit_species_query(dialog: ProjectConfigDialog, query: str) -> int:
    editor = dialog.species_search.lineEdit()
    editor.setFocus()
    QTest.keyClick(editor, Qt.Key_A, Qt.ControlModifier)
    QTest.keyClicks(editor, query)
    QApplication.processEvents()
    return _find_oryza_index(dialog)


def _drive_config_dialog(
    app: QApplication,
    inventory: ControlInventory,
    runtime_reconciler: RuntimeControlReconciler,
    *,
    accept: bool,
    exercise_all: bool,
) -> dict[str, Any]:
    dialog = next(
        (
            widget
            for widget in app.topLevelWidgets()
            if isinstance(widget, ProjectConfigDialog) and widget.isVisible()
        ),
        None,
    )
    if dialog is None:
        raise RuntimeError('ProjectConfigDialog did not become visible')

    observations: dict[str, Any] = {}
    value_widgets: tuple[tuple[str, str, Any], ...] = ()
    combo_widgets: tuple[tuple[str, str, QComboBox], ...] = ()
    if exercise_all:
        runtime_mappings = _config_runtime_mappings(dialog)
        dialog.tabs.setCurrentIndex(0)
        app.processEvents()
        runtime_reconciler.observe(
            dialog,
            runtime_mappings,
            surface='project_config_input_tab',
        )
        dialog.tabs.setCurrentIndex(1)
        if dialog.tabs.currentIndex() != 1:
            raise RuntimeError('Build Network tab did not become current')
        inventory.covered(
            'config.tab.build_network',
            'Selected the Build Network tab through the real tab widget.',
        )
        app.processEvents()
        runtime_reconciler.observe(
            dialog,
            runtime_mappings,
            surface='project_config_build_network_tab',
        )
        dialog.tabs.setCurrentIndex(2)
        if dialog.tabs.currentIndex() != 2:
            raise RuntimeError('Qualification tab did not become current')
        inventory.covered('config.tab.qualification', 'Selected the Qualification tab through the real tab widget.')
        app.processEvents()
        runtime_reconciler.observe(
            dialog,
            runtime_mappings,
            surface='project_config_qualification_tab',
        )
        dialog.tabs.setCurrentIndex(0)
        if dialog.tabs.currentIndex() != 0:
            raise RuntimeError('Input Files tab did not become current')
        inventory.covered('config.tab.inputs', 'Selected the Input Files tab through the real tab widget.')

        flash_original = dialog.use_flash.isChecked()
        if flash_original:
            dialog.use_flash.click()
            app.processEvents()
            if dialog.flash_group.isVisible():
                raise RuntimeError('Flash group remained visible after disabling its checkbox')
        if not dialog.use_flash.isChecked():
            dialog.use_flash.click()
        app.processEvents()
        flash_group_became_visible = dialog.flash_group.isVisible()
        if not flash_group_became_visible:
            raise RuntimeError('Flash group did not become visible after enabling its checkbox')
        runtime_reconciler.observe(
            dialog,
            runtime_mappings,
            surface='project_config_flash_expanded',
        )

        for key, field in sorted(dialog.path_fields.items()):
            original = field.edit.text()
            field.edit.setFocus()
            QTest.keyClicks(field.edit, ' ')
            QTest.keyClick(field.edit, Qt.Key_Backspace)
            if field.edit.text() != original:
                field.edit.setText(original)
            if field.edit.text() != original:
                raise RuntimeError(f'{key} path edit could not be restored')
            inventory.covered(
                f'config.path.{key}.edit',
                'Edited and restored the actual path line edit.',
                populated=bool(original.strip()),
            )
            field.button.click()
            if field.edit.text() != original:
                raise RuntimeError(f'{key} Browse changed the protected completed-run path')
            inventory.covered(
                f'config.path.{key}.browse',
                'Clicked the real Browse button; the file-dialog boundary returned the same path or a safe cancellation.',
                retained=field.edit.text() == original,
            )

        release_original = dialog.use_release_reaction_edge.isChecked()
        dialog.use_release_reaction_edge.click()
        dialog.use_release_reaction_edge.click()
        if dialog.use_release_reaction_edge.isChecked() != release_original:
            raise RuntimeError('PMD release reaction-edge checkbox was not restored')
        inventory.covered(
            'config.pmd.release_reaction',
            'Toggled and restored the PMD release-edge checkbox.',
            restored=dialog.use_release_reaction_edge.isChecked() == release_original,
        )

        if not flash_original:
            dialog.use_flash.click()
        if not flash_group_became_visible or dialog.use_flash.isChecked() != flash_original:
            raise RuntimeError('Flash toggle did not expose its real group or restore its original value')
        inventory.covered(
            'config.flash.enabled',
            'Toggled the Flash checkbox, observed its real field group, and restored it.',
            flash_group_visible=flash_group_became_visible,
            restored=dialog.use_flash.isChecked() == flash_original,
        )

        dialog.tabs.setCurrentIndex(2)
        original_output = dialog.output_dir.text()
        QTest.keyClicks(dialog.output_dir, ' ')
        QTest.keyClick(dialog.output_dir, Qt.Key_Backspace)
        if dialog.output_dir.text() != original_output:
            dialog.output_dir.setText(original_output)
        if dialog.output_dir.text() != original_output:
            raise RuntimeError('Backend output line edit could not be restored')
        inventory.covered('config.output.edit', 'Edited and restored the backend output line edit.')
        path_buttons = {field.button for field in dialog.path_fields.values()}
        output_button = next(
            (
                button
                for button in dialog.findChildren(QPushButton)
                if button not in path_buttons and 'Browse' in button.text()
            ),
            None,
        )
        if output_button is None:
            raise RuntimeError('Output-directory Browse button was not found')
        output_button.click()
        if dialog.output_dir.text() != original_output:
            raise RuntimeError('Output Browse changed the protected backend output directory')
        inventory.covered(
            'config.output.browse',
            'Clicked the real output Browse button; the directory boundary retained the existing directory.',
            retained=dialog.output_dir.text() == original_output,
        )

        value_widgets = (
            ('config.runtime.max_iterations', 'MAX_ITERATIONS', dialog.max_iterations),
            ('config.runtime.num_processes', 'NUM_PROCESSES', dialog.num_processes),
            ('config.runtime.pathway_depth', 'PATHWAY_MAX_DISTANCE', dialog.pathway_depth),
            ('config.decision.auto_threshold', 'AUTO_ACCEPT_SCORE_THRESHOLD', dialog.auto_threshold),
            ('config.decision.min_ms2', 'AUTO_ACCEPT_MIN_MS2_SCORE', dialog.min_ms2_score),
            ('config.scoring.min_score', 'MIN_SCORE_THRESHOLD', dialog.min_score),
        )
        for control_id, _config_key, widget in value_widgets:
            original, changed = _exercise_value_widget(widget)
            if changed == original or widget.value() != original:
                raise RuntimeError(f'Numeric control did not change and restore: {control_id}')
            inventory.covered(
                control_id,
                'Changed the real numeric control by one step and restored its value.',
                original=original,
                exercised_value=changed,
            )
        combo_widgets = (
            ('config.decision.evidence_policy', 'AUTO_ACCEPT_EVIDENCE_POLICY', dialog.evidence_policy),
            ('config.decision.nam_mode', 'NAM_APPLY_MODE', dialog.nam_mode),
            ('config.scoring.ms2_mode', 'MS2_SCORE_MODE', dialog.ms2_score_mode),
        )
        for control_id, _config_key, combo in combo_widgets:
            original, changed = _exercise_combo(combo)
            if combo.count() > 1 and (changed == original or combo.currentIndex() != original):
                raise RuntimeError(f'Combo control did not change and restore: {control_id}')
            inventory.covered(
                control_id,
                'Changed the real combo-box selection and restored it.',
                original_index=original,
                exercised_index=changed,
            )

        target_index = dialog.species_strategy.findData('plant_target_soft')
        if target_index < 0:
            raise RuntimeError('plant_target_soft is not exposed in the species-prior strategy control')
        dialog.species_strategy.setCurrentIndex(target_index)
        if dialog.species_strategy.currentData() != 'plant_target_soft' or not dialog.species_search.isEnabled():
            raise RuntimeError('Target-species soft prior did not enable the species-search control')
        inventory.covered(
            'config.species.strategy',
            'Selected the target-species soft-prior strategy.',
            value=str(dialog.species_strategy.currentData()),
        )
        typo_index = _edit_species_query(dialog, 'Orysa satifa')
        if typo_index < 0:
            raise RuntimeError('Fuzzy species query "Orysa satifa" did not return Oryza sativa')
        inventory.covered(
            'config.species.fuzzy_typo',
            'Typed the misspelled name into the real fuzzy-search editor and verified Oryza sativa was returned.',
            resolved_oryza_index=typo_index,
        )
        exact_index = _edit_species_query(dialog, 'Oryza sativa')
        if exact_index < 0:
            raise RuntimeError('Species query "Oryza sativa" did not return a resolved record')
        inventory.covered(
            'config.species.fuzzy_exact',
            'Typed the exact scientific name and verified a resolved Oryza sativa record was returned.',
            resolved_oryza_index=exact_index,
        )
        dialog.species_search.setCurrentIndex(exact_index)
        selected_name = str(getattr(dialog._selected_species, 'scientific_name', ''))
        if selected_name.casefold() != 'oryza sativa':
            raise RuntimeError(f'Unexpected selected species: {selected_name!r}')
        inventory.covered(
            'config.species.select',
            'Selected the resolved catalog record and verified Oryza sativa became the dialog selection.',
            scientific_name=selected_name,
        )
        observations['species'] = selected_name

        if accept:
            original_values: dict[str, Any] = {}
            accepted_control_values: dict[str, Any] = {}
            for control_id, config_key, widget in value_widgets:
                original = widget.value()
                widget.setValue(alternate_numeric_value(widget))
                changed = widget.value()
                if config_values_equal(original, changed):
                    raise RuntimeError(f'Numeric control did not retain an alternate accepted value: {control_id}')
                original_values[config_key] = original
                accepted_control_values[control_id] = changed
            for control_id, config_key, combo in combo_widgets:
                original_index = combo.currentIndex()
                original_value = combo.currentData()
                combo.setCurrentIndex(alternate_combo_index(combo))
                changed_value = combo.currentData()
                if combo.currentIndex() == original_index or config_values_equal(original_value, changed_value):
                    raise RuntimeError(f'Combo did not retain an alternate accepted value: {control_id}')
                original_values[config_key] = original_value
                accepted_control_values[control_id] = changed_value

            dialog_values = dialog.values()
            accepted_keys = [config_key for _control_id, config_key, _widget in value_widgets]
            accepted_keys.extend(config_key for _control_id, config_key, _combo in combo_widgets)
            accepted_values = {config_key: dialog_values[config_key] for config_key in accepted_keys}
            for config_key, accepted_value in accepted_values.items():
                if config_values_equal(original_values[config_key], accepted_value):
                    raise RuntimeError(f'Configuration value was not changed before acceptance: {config_key}')
            for control_id, config_key, _widget in (*value_widgets, *combo_widgets):
                inventory.covered(
                    control_id,
                    'Changed and restored the real control, then retained a different value for validated acceptance.',
                    accepted_value=accepted_control_values[control_id],
                    persisted_config_key=config_key,
                )
            observations['accepted_config_values'] = accepted_values
            observations['accepted_original_values'] = original_values

    button_box = dialog.findChild(QDialogButtonBox)
    if button_box is None:
        raise RuntimeError('Configuration dialog button box was not found')
    if accept:
        # A watchdog prevents a validation warning from leaving a headless run
        # blocked.  It does not replace the dialog or validation path.
        validation_warning: list[str] = []

        def close_validation_warning() -> None:
            modal = app.activeModalWidget()
            if isinstance(modal, QMessageBox):
                validation_warning.append(modal.text())
                modal.accept()
                dialog.reject()

        QTimer.singleShot(250, close_validation_warning)
        button_box.button(QDialogButtonBox.Ok).click()
        if validation_warning:
            raise RuntimeError('Configuration validation warning: ' + '; '.join(validation_warning))
        if dialog.result() != QDialog.Accepted:
            raise RuntimeError('Configuration dialog did not enter the Accepted state')
        inventory.covered(
            'config.validation.ok',
            'Clicked OK, ran real validation, and verified the dialog entered Accepted state without warnings.',
            warning='',
        )
    else:
        button_box.button(QDialogButtonBox.Cancel).click()
        if dialog.result() != QDialog.Rejected:
            raise RuntimeError('Configuration Cancel did not leave the dialog Rejected')
        inventory.covered(
            'config.validation.cancel',
            'Clicked Cancel through the real dialog button box; no values were applied.',
        )
    return observations


def _schedule_config_driver(
    app: QApplication,
    inventory: ControlInventory,
    runtime_reconciler: RuntimeControlReconciler,
    errors: list[str],
    *,
    accept: bool,
    exercise_all: bool,
    results: list[dict[str, Any]] | None = None,
) -> None:
    def drive() -> None:
        try:
            observations = _drive_config_dialog(
                app,
                inventory,
                runtime_reconciler,
                accept=accept,
                exercise_all=exercise_all,
            )
            if results is not None:
                results.append(observations)
        except Exception as exc:
            errors.append(f'{type(exc).__name__}: {exc}')
            for widget in app.topLevelWidgets():
                if isinstance(widget, ProjectConfigDialog) and widget.isVisible():
                    widget.reject()

    QTimer.singleShot(0, drive)


def _restore_review_snapshot(window: MainWindow, node_id: str, node_snapshot: Any, logs: list[str], dirty: bool) -> None:
    window.state.nodes[node_id] = copy.deepcopy(node_snapshot)
    window.state.logs[:] = logs
    window._dirty = dirty
    window.feature_panel.update_feature(node_id)
    window.scene.update_node_styles({node_id})
    window.evidence_panel.sync_from_state(window.state, window._selected_candidate_profile)
    window._refresh_status_chrome()


def _exercise_review_button(
    window: MainWindow,
    inventory: ControlInventory,
    control_id: str,
    button: QPushButton,
    expected_status: str,
) -> None:
    node = window.state.active_node()
    if node is None:
        raise RuntimeError(f'No active node for {control_id}')
    snapshot = copy.deepcopy(node)
    logs = list(window.state.logs)
    dirty = window._dirty
    button.click()
    QApplication.processEvents()
    observed = window.state.nodes[node.node_id].status
    if observed != expected_status:
        raise RuntimeError(f'{control_id} produced status {observed!r}, expected {expected_status!r}')
    _restore_review_snapshot(window, node.node_id, snapshot, logs, dirty)
    if window.state.nodes[node.node_id] != snapshot or window.state.logs != logs or window._dirty != dirty:
        raise RuntimeError(f'{control_id} snapshot restoration was incomplete')
    inventory.covered(
        control_id,
        'Clicked the real review button, verified the state transition, then restored the in-memory snapshot.',
        observed_status=observed,
        restored_status=window.state.nodes[node.node_id].status,
    )


def exercise_splitter_allocation(splitter: QSplitter) -> dict[str, Any]:
    """Move one real splitter handle within its legal range, then restore it.

    ``QSplitter.setSizes`` treats requested sizes as advisory and silently
    clamps them to child minimum sizes.  A pane can therefore have a sizeable
    current allocation while already sitting at its minimum; always trying to
    shrink that pane produces a false "did not change" smoke failure.  Querying
    the handle's legal range lets the harness choose whichever direction is
    actually available without changing product layout policy.
    """

    if splitter.count() < 2:
        raise RuntimeError('Splitter must contain at least two panes')

    original = splitter.sizes()
    handle_index = 1
    handle = splitter.handle(handle_index)
    handle_position = handle.pos().x() if splitter.orientation() == Qt.Horizontal else handle.pos().y()
    minimum_position, maximum_position = splitter.getRange(handle_index)
    delta = max(6, int(sum(original) * 0.015))

    available_targets = []
    if handle_position < maximum_position:
        available_targets.append(min(maximum_position, handle_position + delta))
    if handle_position > minimum_position:
        available_targets.append(max(minimum_position, handle_position - delta))

    observed: list[int] | None = None
    attempted: list[dict[str, Any]] = []
    for target in dict.fromkeys(available_targets):
        splitter.moveSplitter(target, handle_index)
        QApplication.processEvents()
        candidate = splitter.sizes()
        attempted.append({'target_position': target, 'observed_sizes': candidate})
        if candidate != original:
            observed = candidate
            break

    if observed is None:
        splitter.setSizes(original)
        QApplication.processEvents()
        raise RuntimeError(
            'Splitter allocation did not change within its legal handle range: '
            f'original={original}, handle_position={handle_position}, '
            f'legal_range=({minimum_position}, {maximum_position}), attempts={attempted}'
        )

    splitter.setSizes(original)
    QApplication.processEvents()
    restored = splitter.sizes()
    if restored != original:
        splitter.moveSplitter(handle_position, handle_index)
        QApplication.processEvents()
        restored = splitter.sizes()
    if restored != original:
        raise RuntimeError(
            'Splitter allocation did not restore: '
            f'original={original}, observed={observed}, restored={restored}'
        )

    return {
        'original': original,
        'exercised': observed,
        'restored': restored,
        'handle_position': handle_position,
        'legal_range': [minimum_position, maximum_position],
        'attempts': attempted,
    }


def _exercise_splitters(window: MainWindow, inventory: ControlInventory) -> None:
    splitters = window.findChildren(QSplitter)
    primary = next((item for item in splitters if item.objectName() == 'MainWorkbenchSplitter'), None)
    nested = [item for item in splitters if item is not primary]
    ordered: list[tuple[str, QSplitter | None]] = [
        ('main.splitter.primary', primary),
        ('main.splitter.network_vertical', next((item for item in nested if item.orientation() == Qt.Vertical), None)),
        ('main.splitter.details_horizontal', next((item for item in nested if item.orientation() == Qt.Horizontal), None)),
    ]
    for control_id, splitter in ordered:
        if splitter is None or splitter.count() < 2:
            raise RuntimeError(f'Splitter not found: {control_id}')
        allocation = exercise_splitter_allocation(splitter)
        inventory.covered(
            control_id,
            'Moved the real splitter handle allocation and restored the original pane sizes.',
            **allocation,
        )


def force_stop_uncooperative_threads(
    threads: Iterable[Any],
    *,
    soft_wait_ms: int = 500,
    hard_wait_ms: int = 5000,
) -> list[dict[str, Any]]:
    """Stop every supplied live thread and never return with one still running.

    The caller must already have exhausted its normal bounded drain.  A final
    untimed wait is deliberately reserved for the post-terminate failsafe: it
    prevents Python from destroying a live QThread during interpreter teardown.
    """
    outcomes: list[dict[str, Any]] = []
    for thread in threads:
        if thread is None or not thread.isRunning():
            continue
        name = str(thread.objectName() or thread.__class__.__name__)
        thread.requestInterruption()
        thread.quit()
        soft_stopped = bool(thread.wait(max(0, int(soft_wait_ms))))
        forced = False
        hard_stopped = soft_stopped or not thread.isRunning()
        final_blocking_wait = False
        if not hard_stopped:
            forced = True
            thread.terminate()
            hard_stopped = bool(thread.wait(max(1, int(hard_wait_ms)))) or not thread.isRunning()
        if not hard_stopped:
            final_blocking_wait = True
            thread.terminate()
            thread.wait()
            hard_stopped = not thread.isRunning()
        outcomes.append(
            {
                'thread': name,
                'soft_stopped': soft_stopped,
                'forced_termination': forced,
                'final_blocking_wait': final_blocking_wait,
                'stopped': hard_stopped and not thread.isRunning(),
            }
        )
    return outcomes


def _shutdown_window(app: QApplication, window: MainWindow, timeout: float) -> list[str]:
    """Drain real workers, fail after the deadline, and close only once stopped."""
    issues: list[str] = []
    window._similarity_refresh_timer.stop()
    window._layout_refresh_timer.stop()
    deadline = time.perf_counter() + max(1.0, float(timeout))
    while time.perf_counter() < deadline:
        active_threads = [
            thread
            for thread in (window.layout_thread, window.project_save_thread, window.project_load_thread)
            if thread is not None and thread.isRunning()
        ]
        if not active_threads and not window._backend_busy:
            break
        app.processEvents()
        time.sleep(0.005)
    active_threads = [
        thread
        for thread in (window.layout_thread, window.project_save_thread, window.project_load_thread)
        if thread is not None and thread.isRunning()
    ]
    if active_threads:
        outcomes = force_stop_uncooperative_threads(active_threads)
        issues.append(
            'Qt worker threads exceeded the bounded clean-shutdown deadline; '
            'the smoke must fail even though terminal cleanup stopped them: '
            + json.dumps(outcomes, ensure_ascii=False, sort_keys=True)
        )
        still_active = [thread for thread in active_threads if thread.isRunning()]
        if still_active:
            # This path should only be reachable for a broken QThread wrapper.
            # Do not allow the function to report a clean pass with live workers.
            issues.append(
                'Qt worker threads are still active after terminal cleanup: '
                + ', '.join(thread.objectName() or thread.__class__.__name__ for thread in still_active)
            )
    if window._backend_busy:
        issues.append('Backend busy state exceeded the bounded clean-shutdown deadline.')
    window._set_backend_busy(False)
    window._dirty = False
    window.close()
    app.processEvents()
    if window.isVisible():
        issues.append('Main window remained visible after bounded clean shutdown.')
    else:
        window.deleteLater()
        app.processEvents()
    return issues


def _send_wheel(widget: Any, position: QPoint, delta: int) -> None:
    global_position = widget.mapToGlobal(position)
    event = QWheelEvent(
        QPointF(position),
        QPointF(global_position),
        QPoint(0, 0),
        QPoint(0, int(delta)),
        Qt.NoButton,
        Qt.NoModifier,
        Qt.ScrollUpdate,
        False,
    )
    QApplication.sendEvent(widget, event)


def _exercise_network_gestures(
    window: MainWindow,
    inventory: ControlInventory,
    preferred_node_id: str = '',
) -> str:
    gesture_scope = set(window.state.subnetwork_node_ids or set())
    if not proper_focused_scope(gesture_scope, len(window.state.nodes), preferred_node_id):
        raise RuntimeError(
            'Network pointer gestures require a proper focused real-data subnetwork; '
            f'observed {len(gesture_scope)} of {len(window.state.nodes)} features'
        )
    if not window.scene.node_items:
        raise RuntimeError('No displayed network nodes are available')
    node_id = (
        preferred_node_id
        if preferred_node_id in window.scene.node_items
        else sorted(window.scene.node_items)[0]
    )
    node_item = window.scene.node_items[node_id]
    viewport = window.network_view.viewport()
    node_pos = window.network_view.mapFromScene(node_item.scenePos())
    QTest.mouseClick(viewport, Qt.LeftButton, pos=node_pos)
    QApplication.processEvents()
    click_selected = window.state.active_node_id == node_id

    edge_clicked = False
    edge_id = ''
    if window.scene.edge_items:
        edge_item = window.scene.edge_items[sorted(window.scene.edge_items)[0]]
        edge_id = edge_item.edge_id
        edge_center = edge_item.mapToScene(edge_item.line().pointAt(0.5))
        edge_position = window.network_view.mapFromScene(edge_center)
        QTest.mouseClick(viewport, Qt.LeftButton, pos=edge_position)
        QApplication.processEvents()
        edge_clicked = window.state.active_node_id == edge_item.target

    before_zoom = float(window.network_view.transform().m11())
    center = viewport.rect().center()
    _send_wheel(viewport, center, 120)
    after_zoom = float(window.network_view.transform().m11())

    blank = QPoint(max(2, viewport.width() - 8), max(2, viewport.height() - 8))
    before_pan = (
        float(window.network_view.transform().dx()),
        float(window.network_view.transform().dy()),
    )
    QTest.mousePress(viewport, Qt.MiddleButton, pos=blank)
    QTest.mouseMove(viewport, blank - QPoint(24, 18))
    QTest.mouseRelease(viewport, Qt.MiddleButton, pos=blank - QPoint(24, 18))
    after_pan = (
        float(window.network_view.transform().dx()),
        float(window.network_view.transform().dy()),
    )

    # Exercise the Shift-drag batch-selection gesture around the preferred
    # node.  Recompute its viewport position after pan/zoom.
    node_pos = window.network_view.mapFromScene(node_item.scenePos())
    drag_start = node_pos - QPoint(18, 18)
    drag_finish = node_pos + QPoint(18, 18)
    QTest.keyPress(viewport, Qt.Key_Shift)
    QTest.mousePress(viewport, Qt.LeftButton, Qt.ShiftModifier, drag_start)
    QTest.mouseMove(viewport, drag_finish)
    QTest.mouseRelease(viewport, Qt.LeftButton, Qt.ShiftModifier, drag_finish)
    QTest.keyRelease(viewport, Qt.Key_Shift)
    QApplication.processEvents()
    batch_selected = node_id in window.state.selected_nodes
    if (
        not click_selected
        or not edge_clicked
        or after_zoom == before_zoom
        or after_pan == before_pan
        or not batch_selected
    ):
        raise RuntimeError('One or more network selection/zoom/pan gestures did not update the real view state')
    inventory.covered(
        'main.workspace.network_canvas',
        'Used real node/edge clicks, wheel zoom, middle-button pan, and Shift-drag batch selection on the network viewport.',
        node_click_selected=click_selected,
        edge_id=edge_id,
        edge_click_selected_target=edge_clicked,
        zoom_before=before_zoom,
        zoom_after=after_zoom,
        pan_before=before_pan,
        pan_after=after_pan,
        shift_drag_selected_preferred_node=batch_selected,
        scope='real_focused_subnetwork',
        scope_features=len(gesture_scope),
        full_network_features=len(window.state.nodes),
    )
    return node_id


def _exercise_spectrum_gestures(window: MainWindow, inventory: ControlInventory) -> None:
    spectrum = window.workspace.spectrum
    if not (spectrum._query or spectrum._reference):
        raise RuntimeError('The selected real-data candidate has no displayed spectrum peaks')
    bounds = spectrum._plot_bounds()
    start = QPoint(int(bounds.left() + bounds.width() * 0.20), int(bounds.center().y()))
    finish = QPoint(int(bounds.left() + bounds.width() * 0.72), int(bounds.center().y()))
    QTest.mousePress(spectrum, Qt.LeftButton, pos=start)
    QTest.mouseMove(spectrum, finish)
    QTest.mouseRelease(spectrum, Qt.LeftButton, pos=finish)
    QApplication.processEvents()
    drag_range = spectrum._view_mz_range
    wheel_point = QPoint(int(bounds.center().x()), int(bounds.center().y()))
    _send_wheel(spectrum, wheel_point, 120)
    wheel_range = spectrum._view_mz_range
    if not ranges_materially_differ(drag_range, wheel_range):
        raise RuntimeError('Spectrum wheel gesture did not change the established drag-zoom range')
    QTest.mouseDClick(spectrum, Qt.LeftButton, pos=wheel_point)
    QApplication.processEvents()
    reset_range = spectrum._view_mz_range
    if drag_range is None or wheel_range is None or reset_range is not None:
        raise RuntimeError('Spectrum drag zoom or double-click reset did not update the real view range')
    inventory.covered(
        'main.workspace.spectrum_canvas',
        'Used real drag-zoom, wheel-zoom, and double-click reset gestures on the spectrum.',
        drag_range=list(drag_range),
        wheel_range=list(wheel_range) if wheel_range else None,
        reset_range=reset_range,
    )


def _read_exported_feature_ids(paths: Iterable[Path]) -> dict[str, list[str]]:
    results: dict[str, list[str]] = {}
    for path in paths:
        if not path.is_file():
            continue
        if path.suffix.lower() == '.json':
            payload = json.loads(path.read_text(encoding='utf-8'))
            ids = [str(row.get('feature_id', '')) for row in payload.get('features', [])]
        elif path.suffix.lower() == '.csv' and 'Spectrum' not in path.name:
            with path.open('r', encoding='utf-8-sig', newline='') as handle:
                ids = [str(row.get('feature_id', '')) for row in csv.DictReader(handle)]
        else:
            continue
        results[str(path)] = ids
    return results


def run_full_control_smoke(
    args: argparse.Namespace,
    prepared: PreparedRun | None = None,
) -> dict[str, Any]:
    prepared = prepared or prepare_run(args)
    run_dir = prepared.run_dir
    artifact_dir = prepared.artifact_dir
    config_path = prepared.config_path
    config = prepared.config
    output_dir = prepared.output_dir
    contract = prepared.contract
    os.environ['IAS_RUNTIME_DIR'] = str(artifact_dir / 'runtime')
    protected_before = snapshot_run_artifacts(run_dir, excluded_roots=[artifact_dir])

    inventory = ControlInventory()
    _add_main_inventory(inventory)
    runtime_reconciler = RuntimeControlReconciler()
    # Build once to obtain the exact dialog path-field contract.  This dialog
    # is not shown and is deleted before the interactive sweep begins.
    app = QApplication.instance() or QApplication([])
    apply_release_theme(app)
    probe_dialog = ProjectConfigDialog(None, config)
    path_keys = tuple(probe_dialog.path_fields)
    probe_dialog.deleteLater()
    app.processEvents()
    _add_config_inventory(inventory, path_keys)

    state, preparation_metrics = _build_real_state(run_dir, config, output_dir, contract)
    initial_graph = _graph_metrics(state)
    initial_ids = sorted(state.nodes, key=feature_id_natural_sort_key)
    if not initial_ids:
        raise RunNotReady('The completed run did not load any feature nodes')
    if not feature_ids_opaque_unique(initial_ids):
        raise RunNotReady('Completed run Feature IDs must be exact, non-empty, and unique')

    window = MainWindow()
    window.state = state
    window.scene.state = state
    window.current_project = artifact_dir / 'XP_UT_Full_Control.mnqproj'
    window.resize(1600, 980)
    window._refresh_all(fit_network=True)
    window.show()
    app.processEvents()
    main_runtime_mappings = _main_runtime_mappings(window)
    main_runtime_exemptions = _main_runtime_exemptions(window)
    runtime_reconciler.observe(
        window,
        main_runtime_mappings,
        surface='main_window_initial',
        explicit_exemptions=main_runtime_exemptions,
    )

    router = DialogBoundaryRouter(artifact_dir)
    backend_recorder = BackendBoundaryRecorder()
    os_open_calls: list[str] = []
    errors: list[str] = []
    warnings: list[str] = []
    timing: dict[str, float] = {}
    qprocess_created = False
    original_config = copy.deepcopy(window.state.project_config)
    original_output_dir = str(window.state.last_output_dir)
    config_acceptance: dict[str, Any] = {}

    def os_open_boundary(url: Any) -> bool:
        os_open_calls.append(str(url.toLocalFile() if hasattr(url, 'toLocalFile') else url))
        return True

    def timed(label: str, operation: Callable[[], Any]) -> Any:
        started = time.perf_counter()
        result = operation()
        timing[label] = time.perf_counter() - started
        return result

    try:
        # These are the only substituted application boundaries.  All widgets,
        # state transitions, layouts, archive I/O, and exports remain real.
        window._start_backend_process = backend_recorder  # type: ignore[method-assign]
        with mock.patch.object(QFileDialog, 'getSaveFileName', side_effect=router.save), mock.patch.object(
            QFileDialog, 'getOpenFileName', side_effect=router.open
        ), mock.patch.object(
            QFileDialog, 'getExistingDirectory', side_effect=router.directory
        ), mock.patch.object(QDesktopServices, 'openUrl', side_effect=os_open_boundary):
            # Project configuration is accepted exactly once, asserted in the
            # real MainWindow state, then restored.  A second opening exercises
            # Cancel and must leave the restored state unchanged.
            driver_errors: list[str] = []
            config_driver_results: list[dict[str, Any]] = []
            _schedule_config_driver(
                app,
                inventory,
                runtime_reconciler,
                driver_errors,
                accept=True,
                exercise_all=True,
                results=config_driver_results,
            )
            window.workflow_buttons['configure'].click()
            app.processEvents()
            if driver_errors:
                raise RuntimeError('; '.join(driver_errors))
            if len(config_driver_results) != 1:
                raise RuntimeError('Accepted configuration driver did not return exactly one observation record')
            applied_config = copy.deepcopy(window.state.project_config)
            expected_config_values = dict(config_driver_results[0].get('accepted_config_values') or {})
            original_dialog_values = dict(config_driver_results[0].get('accepted_original_values') or {})
            if not expected_config_values or set(expected_config_values) != set(original_dialog_values):
                raise RuntimeError('Accepted numeric/combo configuration observations are incomplete')
            mismatched_values = {
                key: {'expected': expected, 'actual': applied_config.get(key)}
                for key, expected in expected_config_values.items()
                if not config_values_equal(applied_config.get(key), expected)
            }
            unchanged_values = {
                key: expected
                for key, expected in expected_config_values.items()
                if config_values_equal(original_dialog_values.get(key), expected)
            }
            if mismatched_values or unchanged_values:
                raise RuntimeError(
                    'Accepted configuration values did not persist as changed values: '
                    f'mismatched={mismatched_values}, unchanged={unchanged_values}'
                )
            applied_species = str(applied_config.get('SPECIES_PRIOR_TARGET_NAME', '') or '')
            applied_strategy = str(applied_config.get('SPECIES_PRIOR_STRATEGY', '') or '')
            core_paths_preserved = all(
                str(applied_config.get(key, '') or '') == str(original_config.get(key, '') or '')
                for key in ('MGF_PATH', 'SEED_PATH', 'NETWORK_PATH', 'PATHWAY_PATH', 'MSP_PATH')
            )
            if applied_species.casefold() != 'oryza sativa' or applied_strategy != 'plant_target_soft':
                raise RuntimeError(
                    f'Accepted configuration did not reach MainWindow state: species={applied_species!r}, '
                    f'strategy={applied_strategy!r}'
                )
            if not core_paths_preserved:
                raise RuntimeError('Configuration interaction changed one or more completed-run input paths')
            config_acceptance = {
                'accepted_exactly_once': True,
                'species': applied_species,
                'strategy': applied_strategy,
                'accepted_numeric_combo_values': expected_config_values,
                'core_paths_preserved': core_paths_preserved,
                'state_asserted_before_restore': True,
            }
            inventory.covered(
                'main.workflow.import',
                'Clicked workflow Import Data, accepted one validated Oryza sativa soft-prior configuration, and asserted it in MainWindow state.',
                **config_acceptance,
            )

            window.state.project_config = copy.deepcopy(original_config)
            if window.state.project_config != original_config:
                raise RuntimeError('Project configuration did not restore after accepted-value assertions')
            window._dirty = False
            window._refresh_status_chrome()
            before_cancel = copy.deepcopy(window.state.project_config)
            driver_errors.clear()
            _schedule_config_driver(
                app,
                inventory,
                runtime_reconciler,
                driver_errors,
                accept=False,
                exercise_all=False,
            )
            window.file_actions['configure'].trigger()
            app.processEvents()
            if driver_errors:
                raise RuntimeError('; '.join(driver_errors))
            if window.state.project_config != before_cancel:
                raise RuntimeError('Cancel in ProjectConfigDialog altered MainWindow project configuration')
            inventory.covered(
                'menu.file.configure',
                'Triggered File > Configure Input Files, clicked the real Cancel button, and verified state remained unchanged.',
            )

            # Build and Run stop precisely at the process-start boundary.
            window.workflow_buttons['build'].click()
            if backend_recorder.calls != ['build_network'] or window.pipeline_process is not None:
                raise RuntimeError('Workflow Build did not stop cleanly at the process recorder')
            inventory.covered(
                'main.workflow.build',
                'Clicked Build Network; the process boundary recorded the request without starting a backend.',
                recorded=True,
            )
            window.workflow_buttons['run'].click()
            if backend_recorder.calls != ['build_network', 'run_iteration'] or window.pipeline_process is not None:
                raise RuntimeError('Workflow Run did not stop cleanly at the process recorder')
            inventory.covered(
                'main.workflow.run',
                'Clicked Run Qualification; the process boundary recorded the request without starting a backend.',
                recorded=True,
            )
            window.workflow_menu_actions['build'].trigger()
            if backend_recorder.calls[-1:] != ['build_network'] or window.pipeline_process is not None:
                raise RuntimeError('Workflow-menu Build bypassed or exceeded the recorder boundary')
            inventory.covered(
                'menu.workflow.build',
                'Triggered Build Molecular Network from the Workflow menu; only the process recorder ran.',
            )
            window.workflow_menu_actions['run'].trigger()
            if backend_recorder.calls[-1:] != ['run_iteration'] or window.pipeline_process is not None:
                raise RuntimeError('Workflow-menu Run bypassed or exceeded the recorder boundary')
            inventory.covered(
                'menu.workflow.run',
                'Triggered Run Iterative Qualification from the Workflow menu; only the process recorder ran.',
            )
            if backend_recorder.calls != ['build_network', 'run_iteration', 'build_network', 'run_iteration']:
                raise RuntimeError(f'Unexpected backend-boundary calls: {backend_recorder.calls}')

            # Feature list search, clear, status filter, and table activation.
            connected_graph, _ = window.state._graph_for_layout()
            connected_ids = set(connected_graph)
            candidate_feature_ids = ordered_feature_search_candidates(
                signal_id
                for signal_id, rows in window.state.candidate_profiles_by_signal.items()
                if rows and signal_id in window.state.nodes and signal_id in connected_ids
            )
            if not candidate_feature_ids:
                raise RuntimeError('No connected real-data feature has ranked candidates')
            target_id = ''
            filtered_rows = 0
            for candidate_id in candidate_feature_ids:
                window.feature_panel.search.clear()
                window.feature_panel.search.setFocus()
                QTest.keyClicks(window.feature_panel.search, candidate_id)
                _wait_while(
                    app,
                    lambda: window.feature_panel._filter_timer.isActive(),
                    timeout=5.0,
                    label='feature search filter',
                )
                candidate_row = window.feature_panel._row_by_id[candidate_id]
                filtered_rows = _visible_feature_rows(window)
                if filtered_rows == 1 and not window.feature_panel.table.isRowHidden(candidate_row):
                    target_id = candidate_id
                    break
            if not target_id:
                raise RuntimeError(
                    'No full connected Feature ID reduced the real Feature list to exactly one row'
                )
            target_row = window.feature_panel._row_by_id[target_id]
            if filtered_rows != 1 or window.feature_panel.table.isRowHidden(target_row):
                raise RuntimeError('Full Feature ID search did not produce exactly one matching row')
            inventory.covered(
                'main.feature.search',
                'Typed a full real Feature ID and verified exactly one matching row remained visible.',
                query=target_id,
                visible_rows=filtered_rows,
            )
            runtime_reconciler.observe(
                window,
                main_runtime_mappings,
                surface='main_window_feature_search_active',
                explicit_exemptions=main_runtime_exemptions,
            )
            clear_buttons = [
                child
                for child in window.feature_panel.search.findChildren(QToolButton)
                if child.isVisible()
            ]
            if clear_buttons:
                clear_buttons[0].click()
            else:
                QTest.keyClick(window.feature_panel.search, Qt.Key_A, Qt.ControlModifier)
                QTest.keyClick(window.feature_panel.search, Qt.Key_Backspace)
            _wait_while(
                app,
                lambda: window.feature_panel._filter_timer.isActive(),
                timeout=5.0,
                label='feature search clear',
            )
            cleared_rows = _visible_feature_rows(window)
            if window.feature_panel.search.text() or cleared_rows != len(window.state.nodes):
                raise RuntimeError('Feature-search clear did not restore every imported feature row')
            inventory.covered(
                'main.feature.search_clear',
                'Activated the embedded clear action (keyboard fallback only if Qt did not expose its child button).',
                used_embedded_button=bool(clear_buttons),
                visible_rows=cleared_rows,
            )
            statuses = {node.status for node in window.state.nodes.values()}
            status_value = next((value for value in ('confirmed', 'preliminary', 'conflict', 'unknown') if value in statuses), '')
            status_index = window.feature_panel.status_filter.findData(status_value)
            window.feature_panel.status_filter.setCurrentIndex(max(0, status_index))
            _wait_while(
                app,
                lambda: window.feature_panel._filter_timer.isActive(),
                timeout=5.0,
                label='feature status filter',
            )
            status_rows = _visible_feature_rows(window)
            expected_status_rows = sum(node.status == status_value for node in window.state.nodes.values())
            if status_index <= 0 or status_rows != expected_status_rows or status_rows < 1:
                raise RuntimeError('Review-status filter did not match the real state counts')
            window.feature_panel.status_filter.setCurrentIndex(0)
            _wait_while(
                app,
                lambda: window.feature_panel._filter_timer.isActive(),
                timeout=5.0,
                label='feature status reset',
            )
            if _visible_feature_rows(window) != len(window.state.nodes):
                raise RuntimeError('Review-status reset did not restore all feature rows')
            inventory.covered(
                'main.feature.status',
                'Selected a populated review-status filter and restored All features.',
                status=status_value,
                filtered_rows=status_rows,
            )
            row = window.feature_panel._row_by_id[target_id]
            feature_item = window.feature_panel.table.item(row, 0)
            window.feature_panel.table.scrollToItem(feature_item)
            app.processEvents()
            QTest.mouseClick(
                window.feature_panel.table.viewport(),
                Qt.LeftButton,
                pos=window.feature_panel.table.visualItemRect(feature_item).center(),
            )
            app.processEvents()
            if window.state.active_node_id != target_id:
                raise RuntimeError('Feature table activation did not select the requested real feature')
            inventory.covered(
                'main.feature.table',
                'Selected a real-data row through the Feature table and verified active Feature ID propagation.',
                feature_id=target_id,
            )

            candidate_table = window.workspace.candidate_panel.table
            if candidate_table.rowCount() < 1:
                raise RuntimeError(f'Feature {target_id} has no ranked candidates in the completed run')
            candidate_row = 1 if candidate_table.rowCount() > 1 else 0
            candidate_item = candidate_table.item(candidate_row, 0)
            candidate_table.scrollToItem(candidate_item)
            app.processEvents()
            QTest.mouseClick(
                candidate_table.viewport(),
                Qt.LeftButton,
                pos=candidate_table.visualItemRect(candidate_item).center(),
            )
            app.processEvents()
            expected_candidate_id = str(candidate_item.data(Qt.UserRole) or '')
            propagated_candidate_id = window._candidate_id(window._selected_candidate_profile)
            evidence_text = window.evidence_panel.candidate_name.text().strip()
            spectrum_feature = str(window.workspace.spectrum._feature_id)
            if (
                not expected_candidate_id
                or propagated_candidate_id != expected_candidate_id
                or not evidence_text
                or spectrum_feature != target_id
            ):
                raise RuntimeError(
                    'Candidate-table selection did not propagate consistently to state, evidence, and spectrum panels'
                )
            inventory.covered(
                'main.workspace.candidate_table',
                'Selected a ranked candidate row and verified candidate ID propagation to state, evidence, and spectrum panels.',
                feature_id=target_id,
                row=candidate_row,
                candidate_rows=candidate_table.rowCount(),
                candidate_id=propagated_candidate_id,
                evidence_text=evidence_text,
                spectrum_feature=spectrum_feature,
            )
            runtime_reconciler.observe(
                window,
                main_runtime_mappings,
                surface='main_window_active_candidate',
                explicit_exemptions=main_runtime_exemptions,
            )

            _exercise_review_button(
                window,
                inventory,
                'main.evidence.accept',
                window.evidence_panel.confirm_btn,
                'confirmed',
            )
            _exercise_review_button(
                window,
                inventory,
                'main.evidence.reject',
                window.evidence_panel.reject_btn,
                'conflict',
            )

            # Network threshold controls.  Values are restored after exercising
            # the actual debounce, visibility filtering, and default layout.
            baseline_edges = _visible_edge_ids(window.state)
            if not baseline_edges:
                raise RuntimeError('No displayed real-data edges are available for threshold verification')
            original_similarity = window.workspace.similarity_spin.value()
            next_similarity: float | None = None
            changed_similarity_edges: set[str] = set()
            for candidate_threshold in (1.0, 0.0, 0.95):
                if abs(candidate_threshold - original_similarity) < 1e-12:
                    continue
                window.workspace.similarity_spin.setValue(candidate_threshold)
                _wait_window_idle(app, window, float(args.layout_timeout), 'similarity change')
                candidate_edges = _visible_edge_ids(window.state)
                if candidate_edges != baseline_edges:
                    next_similarity = candidate_threshold
                    changed_similarity_edges = candidate_edges
                    break
            if next_similarity is None:
                raise RuntimeError('Similarity control did not change the displayed real-data edge set')
            window.workspace.similarity_spin.setValue(original_similarity)
            _wait_window_idle(app, window, float(args.layout_timeout), 'similarity restore')
            if _visible_edge_ids(window.state) != baseline_edges:
                raise RuntimeError('Similarity control did not restore the original displayed edge set')
            inventory.covered(
                'main.workspace.similarity',
                'Changed similarity, verified a different displayed edge set, then restored the exact original edge set.',
                original=original_similarity,
                exercised=next_similarity,
                edges_before=len(baseline_edges),
                edges_exercised=len(changed_similarity_edges),
            )

            original_topk = window.workspace.topk_spin.value()
            next_topk: int | None = None
            changed_topk_edges: set[str] = set()
            for candidate_topk in (1, 0, 2):
                if candidate_topk == original_topk:
                    continue
                window.workspace.topk_spin.setValue(candidate_topk)
                _wait_window_idle(app, window, float(args.layout_timeout), 'Top-K change')
                candidate_edges = _visible_edge_ids(window.state)
                if candidate_edges != baseline_edges:
                    next_topk = candidate_topk
                    changed_topk_edges = candidate_edges
                    break
            if next_topk is None:
                raise RuntimeError('Top-K control did not change the displayed real-data edge set')
            window.workspace.topk_spin.setValue(original_topk)
            _wait_window_idle(app, window, float(args.layout_timeout), 'Top-K restore')
            if _visible_edge_ids(window.state) != baseline_edges:
                raise RuntimeError('Top-K control did not restore the original displayed edge set')
            inventory.covered(
                'main.workspace.topk',
                'Changed Top-K, verified a different mutual-edge set, then restored the exact original edge set.',
                original=original_topk,
                exercised=next_topk,
                edges_before=len(baseline_edges),
                edges_exercised=len(changed_topk_edges),
            )

            # Two scalable deterministic layouts use the entire XP network.
            layout_runs: list[dict[str, Any]] = []
            for layout_name in ('Circular', DEFAULT_LAYOUT_NAME):
                positions_before = _position_snapshot(window.state)
                started = time.perf_counter()
                window.workspace.layout_combo.setCurrentText(layout_name)
                _wait_window_idle(
                    app,
                    window,
                    float(args.layout_timeout),
                    f'full-network {layout_name} layout',
                )
                positions_after = _position_snapshot(window.state)
                finite = _positions_finite(positions_after)
                changed = _positions_changed(positions_before, positions_after)
                if window.state.layout_name != layout_name or not finite or not changed:
                    raise RuntimeError(
                        f'Layout postcondition failed for full-network {layout_name}: '
                        f'state={window.state.layout_name!r}, finite={finite}, changed={changed}'
                    )
                layout_runs.append(
                    {
                        'layout': layout_name,
                        'scope': 'full_network',
                        'seconds': time.perf_counter() - started,
                        'positions_finite': finite,
                        'positions_changed': changed,
                        'features': len(positions_after),
                    }
                )

            # The three expensive exploratory layouts are real, but run on a
            # real-data one-hop subnetwork to avoid a second XP-scale compute.
            window._focus_neighborhood(target_id)
            app.processEvents()
            local_count = len(window.state.subnetwork_node_ids or set())
            if local_count < 2 or local_count >= len(initial_ids):
                raise RuntimeError(f'Local layout scope is not a proper real-data subnetwork: {local_count}')
            for layout_name in ('Force-directed', 'Hierarchical', 'Clustered'):
                positions_before = _position_snapshot(window.state)
                started = time.perf_counter()
                window.workspace.layout_combo.setCurrentText(layout_name)
                _wait_window_idle(
                    app,
                    window,
                    float(args.layout_timeout),
                    f'local {layout_name} layout',
                )
                positions_after = _position_snapshot(window.state)
                finite = _positions_finite(positions_after)
                changed = _positions_changed(positions_before, positions_after)
                if window.state.layout_name != layout_name or not finite or not changed:
                    raise RuntimeError(
                        f'Layout postcondition failed for local {layout_name}: '
                        f'state={window.state.layout_name!r}, finite={finite}, changed={changed}'
                    )
                layout_runs.append(
                    {
                        'layout': layout_name,
                        'scope': 'real_one_hop_subnetwork',
                        'seconds': time.perf_counter() - started,
                        'positions_finite': finite,
                        'positions_changed': changed,
                        'features': len(positions_after),
                    }
                )
            if {item['layout'] for item in layout_runs} != set(LAYOUT_NAMES):
                raise RuntimeError(f'Not all five exposed layouts ran: {layout_runs}')
            inventory.covered(
                'main.workspace.layout',
                'Ran all five exposed layouts: Circular and Cytoscape on the full XP graph; the other three on a real one-hop subnetwork.',
                runs=layout_runs,
                local_feature_count=local_count,
            )

            # Restore full network under the scalable default before testing
            # both visible Full Network entry points.
            window.state.layout_name = DEFAULT_LAYOUT_NAME
            window.workspace.layout_combo.blockSignals(True)
            window.workspace.layout_combo.setCurrentText(DEFAULT_LAYOUT_NAME)
            window.workspace.layout_combo.blockSignals(False)
            runtime_reconciler.observe(
                window,
                main_runtime_mappings,
                surface='main_window_focused_subnetwork',
                explicit_exemptions=main_runtime_exemptions,
            )
            window.workspace.full_network_btn.click()
            app.processEvents()
            if window.state.subnetwork_node_ids is not None:
                raise RuntimeError('Workspace Full Network did not clear the focused subnetwork')
            inventory.covered(
                'main.workspace.full_network',
                'Focused a real subnetwork and clicked the workspace Full Network button to restore all features.',
                restored=window.state.subnetwork_node_ids is None,
            )
            window._focus_neighborhood(target_id)
            app.processEvents()
            window.full_network_menu_action.trigger()
            app.processEvents()
            if window.state.subnetwork_node_ids is not None:
                raise RuntimeError('View > Show Full Network did not clear the focused subnetwork')
            inventory.covered(
                'menu.view.full_network',
                'Focused a real subnetwork and used View > Show Full Network to restore it.',
                restored=window.state.subnetwork_node_ids is None,
            )

            labels_original = window.workspace.labels_checkbox.isChecked()
            window.workspace.labels_checkbox.click()
            labels_exercised = window.state.show_labels
            window.workspace.labels_checkbox.click()
            if labels_exercised == labels_original or window.state.show_labels != labels_original:
                raise RuntimeError('Workspace Labels checkbox did not toggle and restore state')
            inventory.covered(
                'main.workspace.labels',
                'Toggled and restored labels through the workspace checkbox.',
                restored=window.workspace.labels_checkbox.isChecked() == labels_original,
            )
            window.labels_menu_action.trigger()
            menu_labels_exercised = window.state.show_labels
            window.labels_menu_action.trigger()
            if menu_labels_exercised == labels_original or window.state.show_labels != labels_original:
                raise RuntimeError('View labels action did not toggle and restore state')
            inventory.covered(
                'menu.view.labels',
                'Toggled and restored labels through the View menu action.',
                restored=window.state.show_labels == labels_original,
            )
            window.network_view.scale(1.2, 1.2)
            fit_before = float(window.network_view.transform().m11())
            window.workspace.fit_btn.click()
            app.processEvents()
            fit_after = float(window.network_view.transform().m11())
            if not (fit_after > 0 and fit_after == fit_after and abs(fit_after - fit_before) > 1e-12):
                raise RuntimeError('Workspace Fit did not produce a finite changed view transform')
            inventory.covered(
                'main.workspace.fit',
                'Clicked Fit after perturbing zoom and verified a finite changed fit-to-view transform.',
                before=fit_before,
                after=fit_after,
            )
            window.network_view.scale(1.15, 1.15)
            menu_fit_before = float(window.network_view.transform().m11())
            window.fit_network_menu_action.trigger()
            app.processEvents()
            menu_fit_after = float(window.network_view.transform().m11())
            if not (menu_fit_after > 0 and abs(menu_fit_after - menu_fit_before) > 1e-12):
                raise RuntimeError('View > Fit Network to View did not change the perturbed transform')
            inventory.covered(
                'menu.view.fit',
                'Triggered View > Fit Network to View and verified the perturbed transform was refitted.',
                before=menu_fit_before,
                after=menu_fit_after,
            )

            _exercise_splitters(window, inventory)
            window._focus_neighborhood(target_id)
            app.processEvents()
            gesture_scope = set(window.state.subnetwork_node_ids or set())
            if not proper_focused_scope(gesture_scope, len(initial_ids), target_id):
                raise RuntimeError(
                    'Could not establish a proper real-data focus scope before network pointer gestures: '
                    f'{len(gesture_scope)} of {len(initial_ids)} features'
                )
            window.reset_view()
            app.processEvents()
            network_node_id = _exercise_network_gestures(window, inventory, target_id)
            window.state.layout_name = DEFAULT_LAYOUT_NAME
            window.clear_subnetwork()
            app.processEvents()
            if window.state.subnetwork_node_ids is not None:
                raise RuntimeError('Full network was not restored after focused-subnetwork pointer gestures')

            # Node context accept/reject are also exercised with snapshot
            # restoration; focus/batch/edge actions operate on real graph data.
            window.on_node_activated(network_node_id)
            node_menu = window._build_node_context_menu(network_node_id)
            for fragment, control_id, expected in (
                ('Accept Selected', 'context.node.accept', 'confirmed'),
                ('Reject Current', 'context.node.reject', 'conflict'),
            ):
                action = _select_action(node_menu, fragment)
                if action is None or not action.isEnabled():
                    raise RuntimeError(f'Node context action unavailable: {fragment}')
                node = window.state.active_node()
                assert node is not None
                snapshot = copy.deepcopy(node)
                logs = list(window.state.logs)
                dirty = window._dirty
                action.trigger()
                observed = window.state.nodes[node.node_id].status
                if observed != expected:
                    raise RuntimeError(f'{fragment} produced {observed}, expected {expected}')
                _restore_review_snapshot(window, node.node_id, snapshot, logs, dirty)
                if window.state.nodes[node.node_id] != snapshot or window.state.logs != logs or window._dirty != dirty:
                    raise RuntimeError(f'{fragment} context-action snapshot restoration was incomplete')
                inventory.covered(
                    control_id,
                    'Triggered the real node-context review action, verified it, and restored the in-memory snapshot.',
                    observed_status=observed,
                )

            _popup_action(
                app,
                lambda: window.show_node_context(network_node_id, window.mapToGlobal(QPoint(25, 25))),
                'Focus Feature Neighborhood',
                reconciler=runtime_reconciler,
                surface='node_context_menu',
                action_control_map={
                    'Focus Feature Neighborhood': 'context.node.focus',
                    'Accept Selected Candidate': 'context.node.accept',
                    'Reject Current Annotation': 'context.node.reject',
                },
            )
            node_context_scope = set(window.state.subnetwork_node_ids or set())
            if network_node_id not in node_context_scope or len(node_context_scope) < 2:
                raise RuntimeError('Node context focus did not create a real neighborhood subnetwork')
            inventory.covered(
                'context.node.focus',
                'Opened the real node context popup and triggered Focus Feature Neighborhood.',
                subnetwork_features=len(window.state.subnetwork_node_ids or set()),
            )
            window.state.layout_name = DEFAULT_LAYOUT_NAME
            window.clear_subnetwork()
            app.processEvents()

            window.state.selected_nodes = {network_node_id}
            _popup_action(
                app,
                lambda: window.show_batch_context(window.mapToGlobal(QPoint(30, 30))),
                'Focus Selected Features',
                reconciler=runtime_reconciler,
                surface='batch_context_menu',
                action_control_map={'Focus Selected Features': 'context.batch.focus'},
            )
            batch_scope = set(window.state.subnetwork_node_ids or set())
            if network_node_id not in batch_scope or len(batch_scope) < 2:
                raise RuntimeError('Batch context focus did not create a real selected-feature subnetwork')
            inventory.covered(
                'context.batch.focus',
                'Opened the real batch context menu and triggered Focus Selected Features.',
                subnetwork_features=len(window.state.subnetwork_node_ids or set()),
            )
            window.state.layout_name = DEFAULT_LAYOUT_NAME
            window.clear_subnetwork()
            app.processEvents()

            edge = next(iter(window.state.edges.values()), None) or next(iter(window.state.result_edges.values()), None)
            if edge is None:
                raise RuntimeError('No real network edge exists for the edge context action')
            _popup_action(
                app,
                lambda: window.show_edge_context(edge.edge_id, window.mapToGlobal(QPoint(40, 40))),
                'Focus Connected Features',
                reconciler=runtime_reconciler,
                surface='edge_context_menu',
                action_control_map={'Focus Connected Features': 'context.edge.focus'},
            )
            edge_scope = set(window.state.subnetwork_node_ids or set())
            if not {edge.source, edge.target}.issubset(edge_scope):
                raise RuntimeError('Edge context focus did not retain both connected features')
            inventory.covered(
                'context.edge.focus',
                'Opened the real edge context menu and triggered Focus Connected Features.',
                edge_id=edge.edge_id,
                subnetwork_features=len(window.state.subnetwork_node_ids or set()),
            )
            window.state.layout_name = DEFAULT_LAYOUT_NAME
            window.clear_subnetwork()
            app.processEvents()

            # Spectrum gestures and every context action, including real PNG
            # and peak-table exports redirected into the artifact directory.
            window.on_node_activated(target_id)
            _exercise_spectrum_gestures(window, inventory)
            spectrum = window.workspace.spectrum
            context_position = QPoint(max(1, spectrum.width() // 2), max(1, spectrum.height() // 2))
            context_bounds = spectrum._plot_bounds()
            context_drag_start = QPoint(
                int(context_bounds.left() + context_bounds.width() * 0.25),
                int(context_bounds.center().y()),
            )
            context_drag_finish = QPoint(
                int(context_bounds.left() + context_bounds.width() * 0.70),
                int(context_bounds.center().y()),
            )
            QTest.mousePress(spectrum, Qt.LeftButton, pos=context_drag_start)
            QTest.mouseMove(spectrum, context_drag_finish)
            QTest.mouseRelease(spectrum, Qt.LeftButton, pos=context_drag_finish)
            app.processEvents()
            context_zoom_before_reset = spectrum._view_mz_range
            if context_zoom_before_reset is None:
                raise RuntimeError('Could not establish a zoom range before testing spectrum context Reset')
            _popup_action(
                app,
                lambda: spectrum._show_context_menu(context_position),
                'Reset spectrum zoom',
                reconciler=runtime_reconciler,
                surface='spectrum_context_reset',
                action_control_map={
                    'Reset spectrum zoom': 'context.spectrum.reset',
                    'Export spectrum image': 'context.spectrum.export_png',
                    'Export displayed peaks': 'context.spectrum.export_csv',
                },
            )
            if spectrum._view_mz_range is not None:
                raise RuntimeError('Spectrum context Reset did not clear the zoom range')
            inventory.covered(
                'context.spectrum.reset',
                'Established a real zoom, opened the spectrum context popup, triggered Reset, and verified the range cleared.',
                range_before_reset=list(context_zoom_before_reset),
            )
            before_files = set(artifact_dir.glob('*'))
            _popup_action(
                app,
                lambda: spectrum._show_context_menu(context_position),
                'Export spectrum image',
                reconciler=runtime_reconciler,
                surface='spectrum_context_export_png',
                action_control_map={
                    'Reset spectrum zoom': 'context.spectrum.reset',
                    'Export spectrum image': 'context.spectrum.export_png',
                    'Export displayed peaks': 'context.spectrum.export_csv',
                },
            )
            app.processEvents()
            png_files = sorted(set(artifact_dir.glob('*.png')) - {p for p in before_files if p.suffix == '.png'})
            if not png_files or any(path.stat().st_size <= 0 for path in png_files):
                raise RuntimeError('Spectrum context PNG export did not create a non-empty image')
            inventory.covered(
                'context.spectrum.export_png',
                'Triggered the real spectrum PNG export; only the file-dialog destination was redirected.',
                files=[str(path) for path in png_files],
            )
            _popup_action(
                app,
                lambda: spectrum._show_context_menu(context_position),
                'Export displayed peaks',
                reconciler=runtime_reconciler,
                surface='spectrum_context_export_csv',
                action_control_map={
                    'Reset spectrum zoom': 'context.spectrum.reset',
                    'Export spectrum image': 'context.spectrum.export_png',
                    'Export displayed peaks': 'context.spectrum.export_csv',
                },
            )
            app.processEvents()
            spectrum_csv = [path for path in artifact_dir.glob('*Spectrum_Peaks*.csv') if path.is_file()]
            if not spectrum_csv or any(path.stat().st_size <= 0 for path in spectrum_csv):
                raise RuntimeError('Spectrum context CSV export did not create a non-empty peak table')
            inventory.covered(
                'context.spectrum.export_csv',
                'Triggered the real displayed-peak CSV export; only the file-dialog destination was redirected.',
                files=[str(path) for path in sorted(spectrum_csv)],
            )
            # Modal informational controls are real; a timer dismisses them so
            # the headless sweep can continue without replacing QMessageBox.
            status_text = _close_next_message_box(app, window.header_status.click)
            if not status_text or 'Backend contract' not in status_text or 'Features:' not in status_text:
                raise RuntimeError('Header status dialog was not captured with current contract/feature details')
            inventory.covered(
                'main.header.status',
                'Clicked the header status pill and opened/dismissed its real workflow-status dialog.',
                dialog_text=status_text[:200],
            )
            about_action = next((action for action in _top_menu(window, 'Help').actions() if 'About' in action.text()), None)
            if about_action is None:
                raise RuntimeError('Help > About action is missing')
            about_text = _close_next_message_box(app, about_action.trigger)
            if not about_text or 'Backend contract' not in about_text:
                raise RuntimeError('Help > About dialog was not captured with backend-contract details')
            inventory.covered(
                'menu.help.about',
                'Triggered Help > About and opened/dismissed its real dialog.',
                dialog_text=about_text[:200],
            )

            # Real exports through every visible entry point.
            export_before = set(artifact_dir.glob('*'))
            before_action_files = set(artifact_dir.glob('*'))
            window.workflow_buttons['export'].click()
            workflow_export_files = set(artifact_dir.glob('*')) - before_action_files
            if not any(path.suffix.lower() == '.csv' and path.stat().st_size > 0 for path in workflow_export_files):
                raise RuntimeError('Workflow Export did not create a non-empty CSV')
            inventory.covered(
                'main.workflow.export',
                'Clicked workflow Export Results and verified a non-empty real CSV export.',
                files=[str(path) for path in sorted(workflow_export_files)],
            )
            before_action_files = set(artifact_dir.glob('*'))
            window.header_export_btn.click()
            header_export_files = set(artifact_dir.glob('*')) - before_action_files
            if not any(path.suffix.lower() == '.csv' and path.stat().st_size > 0 for path in header_export_files):
                raise RuntimeError('Header Export did not create a non-empty CSV')
            inventory.covered(
                'main.header.export',
                'Clicked header Export Results and verified a non-empty real CSV export.',
                files=[str(path) for path in sorted(header_export_files)],
            )
            before_action_files = set(artifact_dir.glob('*'))
            window.file_actions['export'].trigger()
            file_export_files = set(artifact_dir.glob('*')) - before_action_files
            if not any(path.suffix.lower() == '.csv' and path.stat().st_size > 0 for path in file_export_files):
                raise RuntimeError('File > Export Results did not create a non-empty CSV')
            inventory.covered(
                'menu.file.export',
                'Triggered File > Export Results and verified a non-empty real CSV export.',
                files=[str(path) for path in sorted(file_export_files)],
            )
            header_menu = window.header_export_menu
            assert header_menu is not None
            header_csv = _select_action(header_menu, 'as CSV')
            header_json = _select_action(header_menu, 'as JSON')
            if header_csv is None or header_json is None:
                raise RuntimeError('Header CSV/JSON export actions are missing')
            before_action_files = set(artifact_dir.glob('*'))
            header_csv.trigger()
            explicit_csv_files = set(artifact_dir.glob('*')) - before_action_files
            if not any(path.suffix.lower() == '.csv' and path.stat().st_size > 0 for path in explicit_csv_files):
                raise RuntimeError('Header CSV action did not create a non-empty feature table')
            inventory.covered(
                'main.header.export_csv',
                'Triggered the header CSV action and verified its non-empty feature table.',
                files=[str(path) for path in sorted(explicit_csv_files)],
            )
            before_action_files = set(artifact_dir.glob('*'))
            header_json.trigger()
            explicit_json_files = set(artifact_dir.glob('*')) - before_action_files
            if not any(path.suffix.lower() == '.json' and path.stat().st_size > 0 for path in explicit_json_files):
                raise RuntimeError('Header JSON action did not create a non-empty feature table')
            inventory.covered(
                'main.header.export_json',
                'Triggered the header JSON action and verified its non-empty feature table.',
                files=[str(path) for path in sorted(explicit_json_files)],
            )

            # Folder actions reach QDesktopServices, which is the only OS-open
            # boundary and is recorded rather than opening Explorer.
            os_calls_before = len(os_open_calls)
            window.header_output_action.trigger()
            if len(os_open_calls) != os_calls_before + 1 or Path(os_open_calls[-1]).resolve() != output_dir.resolve():
                raise RuntimeError('Header output-folder action did not reach the expected completed output path')
            inventory.covered(
                'main.header.open_output',
                'Triggered the header output-folder action; the OS-open boundary recorded the real completed output path.',
            )
            os_calls_before = len(os_open_calls)
            window.file_actions['open_output'].trigger()
            if len(os_open_calls) != os_calls_before + 1 or Path(os_open_calls[-1]).resolve() != output_dir.resolve():
                raise RuntimeError('File output-folder action did not reach the expected completed output path')
            inventory.covered(
                'menu.file.open_output',
                'Triggered File > Open Backend Output Folder; the OS-open boundary recorded it.',
            )
            # Save a state-only real-data project (no duplicate backend tables),
            # then exercise header save, File save/as/new/open in a reversible
            # order.  All files remain inside artifact_dir.
            window.state.last_output_dir = ''
            window.current_project = artifact_dir / 'XP_UT_Full_Control.mnqproj'
            window.header_save_btn.click()
            _wait_window_idle(app, window, float(args.project_timeout), 'header project save')
            if not window.current_project.is_file() or window.current_project.stat().st_size <= 0:
                raise RuntimeError('Header project save did not produce a non-empty archive')
            inventory.covered(
                'main.header.save',
                'Clicked header Save Project and completed a real state-only project archive write.',
                path=str(window.current_project),
            )
            save_path = Path(window.current_project)
            initial_save_stat = save_path.stat()
            initial_save_hash = sha256_file(save_path)
            original_saved_labels = bool(window.state.show_labels)
            window.workspace.labels_checkbox.click()
            app.processEvents()
            changed_saved_labels = bool(window.state.show_labels)
            if changed_saved_labels == original_saved_labels or not window._dirty:
                raise RuntimeError('Could not establish a reversible dirty label change before File > Save')
            time.sleep(0.01)
            window.file_actions['save'].trigger()
            _wait_window_idle(app, window, float(args.project_timeout), 'File save changed state')
            if not save_path.is_file() or save_path.stat().st_size <= 0 or window._dirty:
                raise RuntimeError('File > Save Project did not complete a clean non-empty archive write')
            changed_save_stat = save_path.stat()
            changed_save_hash = sha256_file(save_path)
            if (
                changed_save_hash == initial_save_hash
                or changed_save_stat.st_mtime_ns <= initial_save_stat.st_mtime_ns
            ):
                raise RuntimeError('File > Save did not update both the archive hash and mtime for dirty state')
            persisted_changed, changed_archive_info = load_project_archive(
                save_path,
                artifact_dir / 'save_verify_changed',
                recompute_layout=False,
            )
            if bool(persisted_changed.show_labels) != changed_saved_labels:
                raise RuntimeError('Changed label state was not persisted in the saved project archive')

            window.workspace.labels_checkbox.click()
            app.processEvents()
            if bool(window.state.show_labels) != original_saved_labels or not window._dirty:
                raise RuntimeError('Could not restore the reversible label change before the second save')
            time.sleep(0.01)
            window.file_actions['save'].trigger()
            _wait_window_idle(app, window, float(args.project_timeout), 'File save restored state')
            if window._dirty:
                raise RuntimeError('Second File > Save did not leave the restored state clean')
            restored_save_stat = save_path.stat()
            restored_save_hash = sha256_file(save_path)
            if (
                restored_save_hash == changed_save_hash
                or restored_save_stat.st_mtime_ns <= changed_save_stat.st_mtime_ns
            ):
                raise RuntimeError('Restoring and saving did not update both archive hash and mtime')
            persisted_restored, restored_archive_info = load_project_archive(
                save_path,
                artifact_dir / 'save_verify_restored',
                recompute_layout=False,
            )
            if (
                bool(persisted_restored.show_labels) != original_saved_labels
                or bool(window.state.show_labels) != original_saved_labels
            ):
                raise RuntimeError('Original label state was not restored in both live and persisted project state')
            inventory.covered(
                'menu.file.save',
                'Made a reversible dirty change, saved and read it back from the archive, then restored, saved, and read back the original state.',
                initial_hash=initial_save_hash,
                changed_hash=changed_save_hash,
                restored_hash=restored_save_hash,
                initial_mtime_ns=initial_save_stat.st_mtime_ns,
                changed_mtime_ns=changed_save_stat.st_mtime_ns,
                restored_mtime_ns=restored_save_stat.st_mtime_ns,
                persisted_changed_labels=bool(persisted_changed.show_labels),
                persisted_restored_labels=bool(persisted_restored.show_labels),
                changed_archive=changed_archive_info,
                restored_archive=restored_archive_info,
            )

            window.file_actions['save_as'].trigger()
            _wait_window_idle(app, window, float(args.project_timeout), 'File save as')
            saved_as = Path(window.current_project)
            if not saved_as.is_file() or saved_as.stat().st_size <= 0 or saved_as == save_path:
                raise RuntimeError('Save Project As did not produce a distinct non-empty archive')
            inventory.covered(
                'menu.file.save_as',
                'Triggered File > Save Project As, selected a smoke-owned path, and completed the real archive worker.',
                path=str(saved_as),
            )
            window._dirty = False
            window.file_actions['new'].trigger()
            app.processEvents()
            if window.state.nodes or window.current_project is not None:
                raise RuntimeError('New Project did not clear the active state/project path')
            inventory.covered(
                'menu.file.new',
                'Triggered File > New Project and verified a clean empty project was created.',
                feature_count=len(window.state.nodes),
            )
            router.project_to_open = saved_as
            window.file_actions['open'].trigger()
            _wait_window_idle(app, window, float(args.project_timeout), 'File open project')
            reopened_ids = sorted(window.state.nodes, key=feature_id_natural_sort_key)
            if reopened_ids != initial_ids or not feature_ids_opaque_unique(reopened_ids):
                raise RuntimeError('Reopened project did not preserve the exact opaque Feature ID set')
            inventory.covered(
                'menu.file.open',
                'Triggered File > Open Project and reopened the real-data project through the archive worker.',
                path=str(saved_as),
                feature_count=len(window.state.nodes),
            )
            window.state.last_output_dir = original_output_dir
            window.state.project_config = copy.deepcopy(original_config)
            window._refresh_status_chrome()

            # Ensure the context/output export collection was truly created.
            export_files = sorted(
                path
                for path in set(artifact_dir.glob('*')) - export_before
                if path.suffix.lower() in {'.csv', '.json'}
            )
            exported_ids = _read_exported_feature_ids(export_files)
            if not exported_ids:
                raise RuntimeError('No qualification CSV/JSON exports were readable')
            if not all(len(ids) == len(initial_ids) for ids in exported_ids.values()):
                raise RuntimeError('One or more qualification exports omitted real-data features')
            if not all(feature_ids_opaque_unique(ids) for ids in exported_ids.values()):
                raise RuntimeError('An export contains empty or duplicate Feature IDs')
            if not all(set(ids) == set(initial_ids) for ids in exported_ids.values()):
                raise RuntimeError('An export did not preserve the exact opaque Feature ID set')

            # Exit is intentionally last.  It exercises the real close action,
            # after all workers are idle and the in-memory project is clean.
            window._dirty = False
            window.file_actions['exit'].trigger()
            app.processEvents()
            if window.isVisible():
                raise RuntimeError('File > Exit did not close the idle clean window')
            inventory.covered(
                'menu.file.exit',
                'Triggered File > Exit after all real workers were idle and verified the window closed normally.',
                visible_after_trigger=False,
            )

    except Exception as exc:
        errors.append(f'{type(exc).__name__}: {exc}')
    finally:
        qprocess_created = window.pipeline_process is not None
        errors.extend(_shutdown_window(app, window, min(60.0, float(args.project_timeout))))

    protected_after = snapshot_run_artifacts(run_dir, excluded_roots=[artifact_dir])
    preservation = compare_run_artifacts(protected_before, protected_after)
    if not preservation['unchanged']:
        errors.append('Completed-run artifacts changed during the UI sweep.')
    if qprocess_created:
        errors.append('A QProcess object was created despite the backend-boundary interception policy.')

    if not feature_ids_opaque_unique(initial_ids):
        errors.append('The active real-data state does not use exact, non-empty, unique Feature IDs.')

    inventory.finalize_pending(
        'Not reached because an earlier required control failed; see the top-level errors list.'
        if errors
        else 'The control was not reached by the deterministic sweep.'
    )
    inventory_report = inventory.report()
    if inventory_report['required_not_covered']:
        errors.append(
            'Required controls not covered: ' + ', '.join(inventory_report['required_not_covered'])
        )
    runtime_inventory_report = runtime_reconciler.report(inventory_report)
    if not runtime_inventory_report['fully_reconciled']:
        errors.append(
            'Runtime interactive-control reconciliation failed: '
            f"{len(runtime_inventory_report['unreconciled'])} unreconciled, "
            f"{len(runtime_inventory_report['mapped_not_covered'])} mapped but not covered, "
            f"{len(runtime_inventory_report['duplicate_runtime_ids'])} duplicate runtime ids, "
            f"{len(runtime_inventory_report['disabled_without_reason'])} disabled without reason."
        )

    artifact_files = sorted(str(path) for path in artifact_dir.rglob('*') if path.is_file())
    return {
        'schema': REPORT_SCHEMA,
        'status': 'passed' if not errors else 'failed',
        'run_dir': str(run_dir),
        'config_path': str(config_path),
        'backend_output_dir': str(output_dir),
        'artifact_dir': str(artifact_dir),
        'report_path': str(prepared.report_path),
        'qt_platform': os.environ.get('QT_QPA_PLATFORM', ''),
        'safety_boundaries': {
            'backend_process_policy': 'record_at_MainWindow._start_backend_process_only',
            'backend_requests_recorded': backend_recorder.calls,
            'qprocess_created': qprocess_created,
            'file_dialog_policy': 'redirect_to_artifact_dir_or_cancel_without_guessing',
            'file_dialog_calls': router.calls,
            'os_open_policy': 'record_QDesktopServices.openUrl_without_opening_Explorer',
            'os_open_calls': os_open_calls,
            'run_artifacts': preservation,
            'artifact_path_policy': {
                'fresh_unique_direct_child': True,
                'smoke_root': str(run_dir / SMOKE_RUNS_DIRNAME),
                'report_inside_artifact': _strict_child(prepared.report_path, artifact_dir),
                'outside_backend_output': not _path_inside(artifact_dir, output_dir),
            },
        },
        'feature_identity': {
            'feature_count': len(initial_ids),
            'opaque_nonempty_unique': feature_ids_opaque_unique(initial_ids),
            'policy': 'opaque_exact_nonempty_unique',
            'examples': initial_ids[:10],
        },
        'configuration_acceptance': config_acceptance,
        'initial_graph': initial_graph,
        'preparation_metrics': preparation_metrics,
        'control_inventory': inventory_report,
        'runtime_interactive_inventory': runtime_inventory_report,
        'control_scope_classification': {
            'boundary_verified': [
                'main.workflow.build',
                'main.workflow.run',
                'menu.workflow.build',
                'menu.workflow.run',
                'config.path.*.browse',
                'config.output.browse',
                'main.header.open_output',
                'menu.file.open_output',
            ],
            'not_applicable_product_controls': [],
            'runtime_exemptions': (
                'Only recursively discovered Qt implementation children or top-level menu containers; '
                'each has an explicit reason in runtime_interactive_inventory.items.'
            ),
        },
        'timing_seconds': timing,
        'artifact_files': artifact_files,
        'expected_artifacts': {
            'report': str(prepared.report_path),
            'project_archives_glob': '*.mnqproj',
            'qualification_exports_glob': '*XP_UT_Qualification*.*',
            'spectrum_png_glob': '*XP_UT_Spectrum*.png',
            'spectrum_csv_glob': '*XP_UT_Spectrum_Peaks*.csv',
            'runtime_directory': str(artifact_dir / 'runtime'),
        },
        'warnings': warnings,
        'errors': errors,
    }


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description='Exercise every real UI control against a completed XP-UT run without launching the backend.',
    )
    parser.add_argument(
        '--run-dir',
        required=True,
        help='Explicit path to one completed, contract-valid run. No failed-run default is used.',
    )
    parser.add_argument('--config', '--config-path', dest='config_path', default='')
    parser.add_argument('--output', '--output-dir', dest='output_dir', default='')
    parser.add_argument('--artifact', '--artifact-dir', dest='artifact_dir', default='')
    parser.add_argument('--report', default='')
    parser.add_argument('--layout-timeout', type=float, default=600.0)
    parser.add_argument('--project-timeout', type=float, default=900.0)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    run_dir = Path(args.run_dir).resolve()
    prepared: PreparedRun | None = None
    try:
        prepared = prepare_run(args)
        payload = run_full_control_smoke(args, prepared)
    except RunNotReady as exc:
        payload = {
            'schema': REPORT_SCHEMA,
            'status': 'skipped_not_ready',
            'run_dir': str(run_dir),
            'reason': str(exc),
        }
        code = 2
    except Exception as exc:
        payload = {
            'schema': REPORT_SCHEMA,
            'status': 'failed',
            'run_dir': str(run_dir),
            'error_type': type(exc).__name__,
            'reason': str(exc),
        }
        code = 1
    else:
        code = 0 if payload.get('status') == 'passed' else 1
    if prepared is not None:
        _write_report(prepared.report_path, payload)
    print(json.dumps(payload, ensure_ascii=False, indent=2))
    return code


if __name__ == '__main__':
    raise SystemExit(main())
