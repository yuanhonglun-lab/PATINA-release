from __future__ import annotations

import csv
from pathlib import Path
from typing import Any, Dict, Optional

from PySide6.QtCore import QPointF, QRectF, Qt, QTimer, Signal
from PySide6.QtGui import QColor, QPainter, QPen, QPixmap
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QFrame,
    QFileDialog,
    QGridLayout,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QMenu,
    QMessageBox,
    QProgressBar,
    QPushButton,
    QScrollArea,
    QSizePolicy,
    QSpinBox,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .. import APP_NAME
from ..feature_ids import DEFAULT_SPECTRUM_KEY, feature_id_sort_key
from ..resources.icons import icon
from ..services.structure_renderer import render_structure_png
from ..state import AppState, LAYOUT_NAMES, normalize_layout_name
from ..utils import status_label
from .network_view import NetworkView


def _text(value: Any, default: str = '--') -> str:
    if value is None:
        return default
    text = str(value).strip()
    if not text or text.lower() in {'nan', 'none', 'null', '<na>'}:
        return default
    return text


def _float(value: Any, default: Optional[float] = None) -> Optional[float]:
    try:
        if value is None or str(value).strip().lower() in {'', 'nan', 'none', 'null', '<na>'}:
            return default
        return float(value)
    except (TypeError, ValueError):
        return default


def _profile_value(profile: Dict[str, Any], key: str, default: Any = '') -> Any:
    value = profile.get(key, None)
    if value not in (None, ''):
        return value
    raw = profile.get('raw_row', {})
    if isinstance(raw, dict):
        return raw.get(key, default)
    return default


_CANDIDATE_METRICS = (
    (
        'ms1_ppm_diff',
        'MS1 ppm difference',
        ('ms1_ppm_diff',),
        'ppm',
        False,
        'Signed precursor-mass difference: observed m/z minus candidate m/z.',
    ),
    (
        'ms2_similarity',
        'MS2 similarity score',
        ('ms2', 'ms2_score', 'cosine'),
        '',
        True,
        'MS2 spectral-similarity score used by the qualification backend.',
    ),
    (
        'rt_difference',
        'RT difference',
        ('delta_rt', 'abs_delta_rt'),
        'min',
        False,
        'Retention-time difference: observed RT minus candidate RT.',
    ),
    (
        'neighbor_score',
        'Neighbor score',
        ('neighbor', 'neighbor_score'),
        '',
        True,
        'Molecular-network neighbor evidence score.',
    ),
    (
        'final_score',
        'Final integrated score',
        ('final_score',),
        '',
        True,
        'Final integrated qualification score.',
    ),
)


def _candidate_metric_value(profile: Dict[str, Any], source_keys: tuple[str, ...]) -> Optional[float]:
    for source_key in source_keys:
        value = _float(_profile_value(profile, source_key, None))
        if value is not None and value > -900.0:
            return value
    return None


def _candidate_metric_text(value: Optional[float], unit: str) -> str:
    if value is None:
        return '--'
    if unit:
        return f'{value:+.3f} {unit}'
    return f'{value:.3f}'


def _humanize_source(value: Any) -> str:
    text = _text(value)
    if text == '--':
        return text
    text = text.replace('_plus_', ' + ').replace('_', ' ').strip()
    return ' '.join(part.upper() if part.lower() in {'prpn', 'ms1', 'ms2', 'nam'} else part.capitalize() for part in text.split())


class ElidingLabel(QLabel):
    """Single-line label that preserves its exact source text in a tooltip."""

    def __init__(self, text: str = '', parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._full_text = ''
        self.setText(text)

    def setText(self, text: str) -> None:
        self._full_text = str(text)
        self.setToolTip(self._full_text)
        self._sync_elision()

    def fullText(self) -> str:
        return self._full_text

    def _sync_elision(self) -> None:
        available_width = max(0, self.contentsRect().width())
        displayed = self.fontMetrics().elidedText(self._full_text, Qt.ElideRight, available_width)
        QLabel.setText(self, displayed)

    def resizeEvent(self, event) -> None:
        super().resizeEvent(event)
        self._sync_elision()


class _FeatureSortItem(QTableWidgetItem):
    """Table item with an explicit typed sort key."""

    def __init__(self, text: str, sort_key: Any) -> None:
        super().__init__(text)
        self._sort_key = sort_key

    def set_sort_key(self, sort_key: Any) -> None:
        self._sort_key = sort_key

    def __lt__(self, other: QTableWidgetItem) -> bool:
        if isinstance(other, _FeatureSortItem):
            return self._sort_key < other._sort_key
        return super().__lt__(other)


class FeatureListPanel(QFrame):
    featureActivated = Signal(str)

    def __init__(self) -> None:
        super().__init__()
        self.setObjectName('SidePanel')
        self.setMinimumWidth(280)
        self._state: Optional[AppState] = None
        self._row_by_id: Dict[str, int] = {}
        self._id_item_by_id: Dict[str, QTableWidgetItem] = {}
        self._suppress_activation = False
        self._filters_active = False
        self._sort_column = -1
        self._sort_order = Qt.AscendingOrder
        self._filter_timer = QTimer(self)
        self._filter_timer.setSingleShot(True)
        self._filter_timer.setInterval(140)
        self._filter_timer.timeout.connect(self._apply_filters)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(12, 12, 12, 10)
        layout.setSpacing(8)

        title_row = QHBoxLayout()
        title = QLabel('Features')
        title.setObjectName('PanelTitle')
        self.count_label = QLabel('0')
        self.count_label.setObjectName('MutedLabel')
        title_row.addWidget(title)
        title_row.addStretch(1)
        title_row.addWidget(self.count_label)
        layout.addLayout(title_row)

        self.search = QLineEdit()
        self.search.setPlaceholderText('Search ID, m/z, formula, annotation...')
        self.search.setClearButtonEnabled(True)
        self.search.textChanged.connect(self._schedule_filter)
        layout.addWidget(self.search)

        filter_row = QHBoxLayout()
        filter_row.addWidget(QLabel('Review status'))
        self.status_filter = QComboBox()
        self.status_filter.addItem('All features', '')
        self.status_filter.addItem('Unreviewed', 'unknown')
        self.status_filter.addItem('Provisional', 'preliminary')
        self.status_filter.addItem('Accepted', 'confirmed')
        self.status_filter.addItem('Rejected / conflict', 'conflict')
        self.status_filter.currentIndexChanged.connect(self._schedule_filter)
        filter_row.addWidget(self.status_filter, 1)
        layout.addLayout(filter_row)

        self.table = QTableWidget(0, 4)
        self.table.setObjectName('FeatureTable')
        self.table.setHorizontalHeaderLabels(['ID', 'm/z', 'RT', 'Status'])
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SingleSelection)
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.setAlternatingRowColors(True)
        self.table.setSortingEnabled(False)
        self.table.verticalHeader().setVisible(False)
        header = self.table.horizontalHeader()
        header.setSectionsClickable(True)
        header.setHighlightSections(False)
        header.setSortIndicatorShown(False)
        header.sectionClicked.connect(self._sort_by_column)
        header.setSectionResizeMode(0, QHeaderView.Fixed)
        header.setSectionResizeMode(1, QHeaderView.Fixed)
        header.setSectionResizeMode(2, QHeaderView.Fixed)
        header.setSectionResizeMode(3, QHeaderView.Stretch)
        self.table.setColumnWidth(0, 70)
        self.table.setColumnWidth(1, 62)
        self.table.setColumnWidth(2, 42)
        self.table.currentCellChanged.connect(self._activate_current_row)
        layout.addWidget(self.table, 1)

        self.footer = QLabel('No project data loaded')
        self.footer.setObjectName('MutedLabel')
        layout.addWidget(self.footer)

    def _reindex_rows(self) -> None:
        self._row_by_id = {}
        self._id_item_by_id = {}
        for row in range(self.table.rowCount()):
            item = self.table.item(row, 0)
            if item is None:
                continue
            node_id = str(item.data(Qt.UserRole) or item.text())
            self._row_by_id[node_id] = row
            self._id_item_by_id[node_id] = item

    def _row_for_id(self, node_id: str) -> int:
        wanted = str(node_id)
        row = self._row_by_id.get(wanted, -1)
        if row >= 0:
            item = self.table.item(row, 0)
            if item is not None and str(item.data(Qt.UserRole) or item.text()) == wanted:
                return row
        self._reindex_rows()
        return self._row_by_id.get(wanted, -1)

    def _current_feature_id(self) -> str:
        row = self.table.currentRow()
        item = self.table.item(row, 0) if row >= 0 else None
        return str(item.data(Qt.UserRole) or item.text()) if item is not None else ''

    def _apply_current_sort(self, *, selected_id: str = '') -> None:
        if self._sort_column < 0:
            self._reindex_rows()
            return
        selected_id = selected_id or self._current_feature_id()
        previous_suppression = self._suppress_activation
        self._suppress_activation = True
        self.table.blockSignals(True)
        self.table.sortItems(self._sort_column, self._sort_order)
        self._reindex_rows()
        selected_row = self._row_for_id(selected_id) if selected_id else -1
        if selected_row >= 0:
            self.table.setCurrentCell(selected_row, 0)
            self.table.selectRow(selected_row)
        self.table.blockSignals(False)
        self._suppress_activation = previous_suppression
        if self._state is not None:
            self._apply_filters()

    def _sort_by_column(self, column: int) -> None:
        if not 0 <= column < self.table.columnCount():
            return
        if self._sort_column == column:
            self._sort_order = (
                Qt.DescendingOrder
                if self._sort_order == Qt.AscendingOrder
                else Qt.AscendingOrder
            )
        else:
            self._sort_column = column
            self._sort_order = Qt.AscendingOrder
        header = self.table.horizontalHeader()
        header.setSortIndicatorShown(True)
        header.setSortIndicator(self._sort_column, self._sort_order)
        self._apply_current_sort()

    def sync_from_state(self, state: AppState) -> None:
        self._state = state
        active_id = state.active_node_id or ''
        self._row_by_id = {}
        self._id_item_by_id = {}
        self._suppress_activation = True
        self.table.setUpdatesEnabled(False)
        self.table.blockSignals(True)
        self.table.setRowCount(len(state.nodes))
        for row, node in enumerate(sorted(state.nodes.values(), key=lambda item: (item.rt, item.mz, item.node_id))):
            node_id_key = feature_id_sort_key(node.node_id)
            status_text = status_label(node.status)
            values = [
                node.node_id,
                f'{float(node.mz):.4f}',
                f'{float(node.rt):.2f}',
                status_text,
            ]
            sort_keys = [
                node_id_key,
                (float(node.mz), node_id_key),
                (float(node.rt), node_id_key),
                (status_text.casefold(), node_id_key),
            ]
            for column, (value, sort_key) in enumerate(zip(values, sort_keys)):
                item = _FeatureSortItem(value, sort_key)
                item.setData(Qt.UserRole, node.node_id)
                item.setToolTip(value)
                if column in {1, 2}:
                    item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                self.table.setItem(row, column, item)
        if self._sort_column >= 0:
            self.table.sortItems(self._sort_column, self._sort_order)
        self._reindex_rows()
        active_row = self._row_for_id(active_id) if active_id else -1
        if active_row >= 0:
            self.table.setCurrentCell(active_row, 0)
            self.table.selectRow(active_row)
        self.table.blockSignals(False)
        self.table.setUpdatesEnabled(True)
        self._suppress_activation = False
        self.count_label.setText(f'{len(state.nodes):,}')
        self.footer.setText(f'{len(state.nodes):,} features loaded' if state.nodes else 'No project data loaded')
        self._apply_filters()
        if active_row >= 0 and not self.table.isRowHidden(active_row):
            self.table.scrollToItem(self.table.item(active_row, 0), QAbstractItemView.PositionAtCenter)

    def _apply_filters(self) -> None:
        if self._state is None:
            return
        query = self.search.text().strip().lower()
        wanted_status = str(self.status_filter.currentData() or '')
        if not query and not wanted_status:
            if self._filters_active:
                self.table.setUpdatesEnabled(False)
                for row in range(self.table.rowCount()):
                    self.table.setRowHidden(row, False)
                self.table.setUpdatesEnabled(True)
            self._filters_active = False
            total = self.table.rowCount()
            self.footer.setText(f'Showing {total:,} of {total:,} features' if total else 'No project data loaded')
            return
        visible = 0
        self.table.setUpdatesEnabled(False)
        for row in range(self.table.rowCount()):
            item = self.table.item(row, 0)
            node_id = str(item.data(Qt.UserRole) if item else '')
            node = self._state.nodes.get(node_id)
            haystack = ' '.join(
                [
                    node_id,
                    _text(getattr(node, 'annotation', ''), ''),
                    _text(getattr(node, 'formula', ''), ''),
                    _text(getattr(node, 'mz', ''), ''),
                    _text(getattr(node, 'rt', ''), ''),
                ]
            ).lower()
            matches = bool(node) and (not query or query in haystack) and (not wanted_status or node.status == wanted_status)
            self.table.setRowHidden(row, not matches)
            if matches:
                visible += 1
        self.table.setUpdatesEnabled(True)
        self._filters_active = True
        total = self.table.rowCount()
        self.footer.setText(f'Showing {visible:,} of {total:,} features' if total else 'No project data loaded')

    def _schedule_filter(self, *_args) -> None:
        if self.table.rowCount() < 1000:
            self._apply_filters()
        else:
            self._filter_timer.start()

    def select_feature(self, node_id: str, *, scroll: bool = True) -> None:
        row = self._row_for_id(str(node_id))
        if row < 0:
            return
        self._suppress_activation = True
        self.table.setCurrentCell(row, 0)
        self.table.selectRow(row)
        if scroll and not self.table.isRowHidden(row):
            self.table.scrollToItem(self.table.item(row, 0), QAbstractItemView.PositionAtCenter)
        self._suppress_activation = False

    def update_feature(self, node_id: str) -> None:
        if self._state is None:
            return
        node = self._state.nodes.get(str(node_id))
        row = self._row_for_id(str(node_id))
        if node is None or row < 0:
            return
        selected_id = self._current_feature_id()
        node_id_key = feature_id_sort_key(node.node_id)
        status_text = status_label(node.status)
        values = (
            node.node_id,
            f'{float(node.mz):.4f}',
            f'{float(node.rt):.2f}',
            status_text,
        )
        sort_keys = (
            node_id_key,
            (float(node.mz), node_id_key),
            (float(node.rt), node_id_key),
            (status_text.casefold(), node_id_key),
        )
        for column, (value, sort_key) in enumerate(zip(values, sort_keys)):
            item = self.table.item(row, column)
            if item is not None:
                item.setText(value)
                if isinstance(item, _FeatureSortItem):
                    item.set_sort_key(sort_key)
        self._apply_current_sort(selected_id=selected_id)

    def _activate_current_row(self, row: int, _column: int, _previous_row: int, _previous_column: int) -> None:
        if self._suppress_activation or row < 0:
            return
        item = self.table.item(row, 0)
        if item is not None:
            self.featureActivated.emit(str(item.data(Qt.UserRole) or item.text()))


class CandidateTablePanel(QFrame):
    candidateSelected = Signal(object)

    def __init__(self) -> None:
        super().__init__()
        self.setObjectName('WorkbenchPane')
        self._profiles: list[Dict[str, Any]] = []
        self._suppress_activation = False

        layout = QVBoxLayout(self)
        layout.setContentsMargins(10, 8, 10, 10)
        layout.setSpacing(6)
        header_row = QHBoxLayout()
        title = QLabel('Ranked Candidates')
        title.setObjectName('PanelTitle')
        self.count_label = QLabel('0 candidates')
        self.count_label.setObjectName('MutedLabel')
        header_row.addWidget(title)
        header_row.addStretch(1)
        header_row.addWidget(self.count_label)
        layout.addLayout(header_row)

        self.table = QTableWidget(0, 4)
        self.table.setHorizontalHeaderLabels(['Rank', 'Candidate', 'Score', 'Source'])
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SingleSelection)
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.setAlternatingRowColors(True)
        self.table.verticalHeader().setVisible(False)
        header = self.table.horizontalHeader()
        header.setSectionsClickable(False)
        header.setHighlightSections(False)
        header.setSectionResizeMode(0, QHeaderView.ResizeToContents)
        header.setSectionResizeMode(1, QHeaderView.Stretch)
        for section in (2, 3):
            header.setSectionResizeMode(section, QHeaderView.ResizeToContents)
        self.table.currentCellChanged.connect(self._select_current_row)
        layout.addWidget(self.table, 1)

        self.empty_label = QLabel('Select a feature with qualification results to inspect ranked candidates.')
        self.empty_label.setObjectName('EmptyHint')
        self.empty_label.setAlignment(Qt.AlignCenter)
        self.empty_label.setWordWrap(True)
        layout.addWidget(self.empty_label)

    def sync_from_state(self, state: AppState, preferred_candidate_id: str = '') -> None:
        signal_id = state.active_node_id or ''
        self._profiles = [dict(profile) for profile in state.candidate_profiles_by_signal.get(signal_id, [])]
        self._suppress_activation = True
        self.table.blockSignals(True)
        self.table.setRowCount(len(self._profiles))
        selected_row = 0 if self._profiles else -1
        for row, profile in enumerate(self._profiles):
            candidate_id = _text(profile.get('candidate_id') or profile.get('cid'), '')
            if preferred_candidate_id and candidate_id == preferred_candidate_id:
                selected_row = row
            score = _float(profile.get('final_score'), 0.0) or 0.0
            values = [
                str(int(_float(profile.get('rank'), row + 1) or row + 1)),
                _text(profile.get('display_name') or profile.get('title') or profile.get('name') or candidate_id),
                f'{score:.3f}',
                _humanize_source(profile.get('candidate_source_type') or profile.get('support_mode')),
            ]
            for column, value in enumerate(values):
                item = QTableWidgetItem(value)
                item.setData(Qt.UserRole, candidate_id)
                item.setToolTip(value)
                if column in {0, 2}:
                    item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                self.table.setItem(row, column, item)
        if selected_row >= 0:
            self.table.setCurrentCell(selected_row, 0)
            self.table.selectRow(selected_row)
        self.table.blockSignals(False)
        self._suppress_activation = False
        self.count_label.setText(f'{len(self._profiles):,} candidates')
        self.table.setVisible(bool(self._profiles))
        self.empty_label.setVisible(not self._profiles)

    def current_profile(self) -> Optional[Dict[str, Any]]:
        row = self.table.currentRow()
        if row < 0 and self._profiles:
            row = 0
        return self._profiles[row] if 0 <= row < len(self._profiles) else None

    def _select_row(self, row: int, _column: int) -> None:
        if 0 <= row < len(self._profiles):
            self.candidateSelected.emit(self._profiles[row])

    def _select_current_row(self, row: int, column: int, _previous_row: int, _previous_column: int) -> None:
        if not self._suppress_activation:
            self._select_row(row, column)


class EvidencePanel(QFrame):
    acceptRequested = Signal()
    rejectRequested = Signal()

    def __init__(self) -> None:
        super().__init__()
        self.setObjectName('EvidencePanel')
        self.setMinimumWidth(330)

        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)
        outer.addWidget(scroll)

        content = QWidget()
        layout = QVBoxLayout(content)
        layout.setContentsMargins(14, 12, 14, 12)
        layout.setSpacing(10)
        scroll.setWidget(content)

        title = QLabel('Evidence Details')
        title.setObjectName('PanelTitle')
        layout.addWidget(title)

        feature_box = QFrame()
        feature_box.setObjectName('EvidenceSection')
        feature_grid = QGridLayout(feature_box)
        feature_grid.setContentsMargins(10, 8, 10, 8)
        self.feature_values: Dict[str, QLabel] = {}
        for row, (caption, key) in enumerate((('Feature ID', 'id'), ('m/z', 'mz'), ('RT', 'rt'), ('Review state', 'status'))):
            feature_grid.addWidget(QLabel(caption), row, 0)
            value = QLabel('--')
            value.setObjectName('ValueLabel')
            value.setTextInteractionFlags(Qt.TextSelectableByMouse)
            feature_grid.addWidget(value, row, 1)
            self.feature_values[key] = value
        layout.addWidget(feature_box)

        candidate_caption = QLabel('Selected Candidate')
        candidate_caption.setObjectName('SectionCaption')
        layout.addWidget(candidate_caption)
        self.candidate_name = QLabel('No candidate selected')
        self.candidate_name.setObjectName('CandidateName')
        self.candidate_name.setWordWrap(True)
        self.candidate_meta = QLabel('')
        self.candidate_meta.setObjectName('MutedLabel')
        self.candidate_meta.setWordWrap(True)
        layout.addWidget(self.candidate_name)
        layout.addWidget(self.candidate_meta)

        score_caption = QLabel('Score Breakdown')
        score_caption.setObjectName('SectionCaption')
        layout.addWidget(score_caption)
        self.score_bars: Dict[str, QProgressBar] = {}
        self.score_labels: Dict[str, QLabel] = {}
        self.score_values: Dict[str, QLabel] = {}
        score_box = QFrame()
        score_box.setObjectName('EvidenceSection')
        score_grid = QGridLayout(score_box)
        score_grid.setContentsMargins(10, 8, 10, 8)
        self.score_metric_sources: Dict[str, tuple[str, ...]] = {}
        self.score_metric_units: Dict[str, str] = {}
        for row, (key, caption, source_keys, unit, show_bar, tooltip) in enumerate(_CANDIDATE_METRICS):
            caption_label = QLabel(caption)
            caption_label.setToolTip(tooltip)
            score_grid.addWidget(caption_label, row, 0)
            self.score_labels[key] = caption_label
            if show_bar:
                bar = QProgressBar()
                bar.setRange(0, 1000)
                bar.setTextVisible(False)
                bar.setFixedHeight(8)
                bar.setToolTip(tooltip)
                score_grid.addWidget(bar, row, 1)
                self.score_bars[key] = bar
            else:
                delta_marker = QLabel('\u0394')
                delta_marker.setObjectName('MutedLabel')
                delta_marker.setAlignment(Qt.AlignCenter)
                delta_marker.setToolTip(tooltip)
                score_grid.addWidget(delta_marker, row, 1)
            value = QLabel('--')
            value.setMinimumWidth(78 if unit else 42)
            value.setAlignment(Qt.AlignRight | Qt.AlignVCenter)
            value.setTextInteractionFlags(Qt.TextSelectableByMouse)
            value.setToolTip(tooltip)
            score_grid.addWidget(value, row, 2)
            self.score_values[key] = value
            self.score_metric_sources[key] = source_keys
            self.score_metric_units[key] = unit
        layout.addWidget(score_box)

        evidence_caption = QLabel('Evidence & Gates')
        evidence_caption.setObjectName('SectionCaption')
        layout.addWidget(evidence_caption)
        evidence_box = QFrame()
        evidence_box.setObjectName('EvidenceSection')
        evidence_grid = QGridLayout(evidence_box)
        evidence_grid.setContentsMargins(10, 8, 10, 8)
        self.evidence_values: Dict[str, QLabel] = {}
        evidence_rows = (
            ('Auto-accept path', 'auto_accept_path'),
            ('Reason', 'auto_accept_reason'),
            ('NAM gate', 'nam_gate_passed'),
            ('Hub status', 'hub_status'),
            ('Seed support', 'seed_support'),
            ('Downstream reach', 'downstream_reach_count'),
            ('Final margin', 'final_score_margin'),
        )
        for row, (caption, key) in enumerate(evidence_rows):
            evidence_grid.addWidget(QLabel(caption), row, 0, alignment=Qt.AlignTop)
            value = QLabel('--')
            value.setWordWrap(True)
            value.setTextInteractionFlags(Qt.TextSelectableByMouse)
            evidence_grid.addWidget(value, row, 1)
            self.evidence_values[key] = value
        layout.addWidget(evidence_box)

        decision_caption = QLabel('Review Decision')
        decision_caption.setObjectName('SectionCaption')
        layout.addWidget(decision_caption)
        decision_row = QHBoxLayout()
        self.confirm_btn = QPushButton('Accept Candidate')
        self.confirm_btn.setMinimumHeight(34)
        self.confirm_btn.setIcon(icon('confirm', self.confirm_btn, '#FFFFFF'))
        self.confirm_btn.clicked.connect(self.acceptRequested.emit)
        self.reject_btn = QPushButton('Reject Annotation')
        self.reject_btn.setMinimumHeight(34)
        self.reject_btn.setProperty('role', 'danger')
        self.reject_btn.setIcon(icon('reject', self.reject_btn, '#FFFFFF'))
        self.reject_btn.clicked.connect(self.rejectRequested.emit)
        decision_row.addWidget(self.confirm_btn)
        decision_row.addWidget(self.reject_btn)
        layout.addLayout(decision_row)

        self.decision_status = QLabel('Select a feature and candidate to review.')
        self.decision_status.setObjectName('MutedLabel')
        self.decision_status.setWordWrap(True)
        layout.addWidget(self.decision_status)
        layout.addStretch(1)

    def sync_from_state(self, state: AppState, profile: Optional[Dict[str, Any]]) -> None:
        node = state.active_node()
        if node is None:
            for value in self.feature_values.values():
                value.setText('--')
            self._clear_candidate()
            self.confirm_btn.setEnabled(False)
            self.reject_btn.setEnabled(False)
            self.decision_status.setText('Select a feature and candidate to review.')
            return

        self.feature_values['id'].setText(node.node_id)
        self.feature_values['mz'].setText(f'{node.mz:.4f}')
        self.feature_values['rt'].setText(f'{node.rt:.2f} min')
        self.feature_values['status'].setText(status_label(node.status))
        self.reject_btn.setEnabled(True)

        if not profile:
            self._clear_candidate()
            self.confirm_btn.setEnabled(False)
            self.decision_status.setText('No ranked candidate is available for this feature.')
            return

        self.confirm_btn.setEnabled(True)
        name = _text(profile.get('display_name') or profile.get('title') or profile.get('name'))
        formula = _text(profile.get('formula'))
        adduct = _text(_profile_value(profile, 'adduct', _profile_value(profile, 'ion_mode', '--')))
        source = _humanize_source(profile.get('candidate_source_type') or profile.get('support_mode'))
        self.candidate_name.setText(name)
        self.candidate_meta.setText(f'Formula: {formula}   |   Adduct: {adduct}\nSource: {source}')

        for key, value_label in self.score_values.items():
            value = _candidate_metric_value(profile, self.score_metric_sources[key])
            value_label.setText(_candidate_metric_text(value, self.score_metric_units[key]))
            bar = self.score_bars.get(key)
            if bar is not None:
                bar.setValue(max(0, min(1000, int(round((value or 0.0) * 1000)))))

        nam_passed = profile.get('nam_gate_passed', False)
        if isinstance(nam_passed, str):
            nam_passed = nam_passed.strip().lower() in {'1', 'true', 'yes', 'passed'}
        seed_support = _float(profile.get('seed_support_raw'))
        if seed_support is None:
            seed_support = _float(profile.get('nam_fallback_seed_count'))
        evidence = {
            'auto_accept_path': _text(profile.get('auto_accept_path')).replace('_', ' ').capitalize(),
            'auto_accept_reason': _text(profile.get('auto_accept_reason')).replace('_', ' ').capitalize(),
            'nam_gate_passed': 'Passed' if nam_passed else 'Not passed',
            'hub_status': _text(profile.get('hub_status'), 'Normal').replace('_', ' ').title(),
            'seed_support': '--' if seed_support is None else f'{int(seed_support)} root seeds',
            'downstream_reach_count': _text(profile.get('downstream_reach_count')),
            'final_score_margin': '--' if _float(profile.get('final_score_margin')) is None else f"{_float(profile.get('final_score_margin')):.3f}",
        }
        for key, value in evidence.items():
            self.evidence_values[key].setText(value)
        self.decision_status.setText(f'{status_label(node.status)} — accepting applies the selected candidate to this feature.')

    def _clear_candidate(self) -> None:
        self.candidate_name.setText('No candidate selected')
        self.candidate_meta.setText('')
        for bar in self.score_bars.values():
            bar.setValue(0)
        for value in self.score_values.values():
            value.setText('--')
        for value in self.evidence_values.values():
            value.setText('--')


class NativeSpectrumWidget(QWidget):
    """Qt-native mirrored spectrum viewer using the real selected spectra."""

    def __init__(self) -> None:
        super().__init__()
        self.setMinimumHeight(180)
        self.setContextMenuPolicy(Qt.CustomContextMenu)
        self.customContextMenuRequested.connect(self._show_context_menu)
        self.setAccessibleName('Measured and reference MS/MS spectrum comparison')
        self.setFocusPolicy(Qt.StrongFocus)
        self.setMouseTracking(True)
        self._feature_id = ''
        self._candidate_name = ''
        self._query: list[tuple[float, float]] = []
        self._reference: list[tuple[float, float]] = []
        self._reference_source = ''
        self._score: Optional[float] = None
        self._matched_peaks = 0
        self._view_mz_range: Optional[tuple[float, float]] = None
        self._drag_origin: Optional[QPointF] = None
        self._drag_position: Optional[QPointF] = None

    def set_context(
        self,
        feature_id: str,
        spectrum_library: Dict[str, Dict[str, Any]],
        profile: Optional[Dict[str, Any]],
    ) -> None:
        self._feature_id = str(feature_id or '')
        profile = profile or {}
        fallback = (
            spectrum_library.get(
                self._feature_id,
                spectrum_library.get(DEFAULT_SPECTRUM_KEY, {}),
            )
            if spectrum_library
            else {}
        )
        self._query = self._normalize_peaks(profile.get('query') or fallback.get('query') or [])
        predicted = self._normalize_peaks(
            profile.get('predicted') or profile.get('simulated') or fallback.get('simulated') or []
        )
        seed_reference = self._normalize_peaks(profile.get('seed') or fallback.get('seed') or [])
        if predicted:
            self._reference = predicted
            self._reference_source = 'Predicted library spectrum'
        elif seed_reference:
            self._reference = seed_reference
            self._reference_source = 'Source seed spectrum'
        else:
            self._reference = []
            self._reference_source = ''
        self._candidate_name = _text(
            profile.get('display_name') or profile.get('title') or profile.get('name') or profile.get('candidate_id'),
            'No candidate selected',
        )
        self._score = _float(profile.get('ms2'))
        if self._score is None:
            self._score = _float(profile.get('final_score'))
        self._matched_peaks = self._count_matches(self._query, self._reference, 0.02)
        self.reset_zoom()
        self.setToolTip(
            f'Feature: {self._feature_id or "--"}\nCandidate: {self._candidate_name}\n'
            + (
                f'{self._reference_source}; matched peaks: {self._matched_peaks}\n'
                'Drag with the left mouse button to zoom; use the wheel to zoom in or out; double-click to reset.'
                if self._reference
                else 'Reference spectrum unavailable for this result'
            )
        )
        self.update()

    def clear_context(self) -> None:
        self._feature_id = ''
        self._candidate_name = ''
        self._query = []
        self._reference = []
        self._reference_source = ''
        self._score = None
        self._matched_peaks = 0
        self.reset_zoom()
        self.update()

    def _normalize_peaks(self, values: Any) -> list[tuple[float, float]]:
        peaks: list[tuple[float, float]] = []
        for value in values or []:
            try:
                mz, intensity = value[:2]
                mz_value = float(mz)
                intensity_value = max(0.0, float(intensity))
            except (TypeError, ValueError, IndexError):
                continue
            peaks.append((mz_value, intensity_value))
        maximum = max((intensity for _, intensity in peaks), default=0.0)
        if maximum > 0:
            peaks = [(mz, intensity / maximum * 100.0) for mz, intensity in peaks]
        return sorted(peaks)

    def _count_matches(
        self,
        left: list[tuple[float, float]],
        right: list[tuple[float, float]],
        tolerance: float,
    ) -> int:
        used: set[int] = set()
        count = 0
        for mz_left, _ in left:
            match = next(
                (index for index, (mz_right, _) in enumerate(right) if index not in used and abs(mz_left - mz_right) <= tolerance),
                None,
            )
            if match is not None:
                used.add(match)
                count += 1
        return count

    def _plot_bounds(self) -> QRectF:
        return QRectF(self.rect().adjusted(48, 48, -16, -34))

    def _full_mz_range(self) -> Optional[tuple[float, float]]:
        all_mz = [mz for mz, _ in self._query + self._reference]
        if not all_mz:
            return None
        minimum = min(all_mz)
        maximum = max(all_mz)
        span = max(1.0, maximum - minimum)
        return max(0.0, minimum - span * 0.04), maximum + span * 0.04

    def _current_mz_range(self) -> Optional[tuple[float, float]]:
        return self._view_mz_range or self._full_mz_range()

    def reset_zoom(self) -> None:
        self._view_mz_range = None
        self._drag_origin = None
        self._drag_position = None
        self.unsetCursor()
        self.update()

    def _set_zoom_range(self, minimum: float, maximum: float) -> None:
        full_range = self._full_mz_range()
        if full_range is None:
            return
        full_minimum, full_maximum = full_range
        minimum = max(full_minimum, float(minimum))
        maximum = min(full_maximum, float(maximum))
        if maximum - minimum < 0.25:
            return
        if minimum <= full_minimum + 1e-6 and maximum >= full_maximum - 1e-6:
            self._view_mz_range = None
        else:
            self._view_mz_range = (minimum, maximum)
        self.update()

    def _zoom_at(self, x_position: float, factor: float) -> None:
        bounds = self._plot_bounds()
        current = self._current_mz_range()
        if current is None or bounds.width() <= 1:
            return
        minimum, maximum = current
        fraction = max(0.0, min(1.0, (float(x_position) - bounds.left()) / bounds.width()))
        anchor = minimum + fraction * (maximum - minimum)
        new_minimum = anchor - (anchor - minimum) * float(factor)
        new_maximum = anchor + (maximum - anchor) * float(factor)
        self._set_zoom_range(new_minimum, new_maximum)

    def mousePressEvent(self, event) -> None:
        if event.button() == Qt.LeftButton and self._plot_bounds().contains(event.position()):
            self._drag_origin = event.position()
            self._drag_position = event.position()
            self.setCursor(Qt.CrossCursor)
            self.update()
            event.accept()
            return
        super().mousePressEvent(event)

    def mouseMoveEvent(self, event) -> None:
        if self._drag_origin is not None:
            bounds = self._plot_bounds()
            position = event.position()
            self._drag_position = QPointF(
                max(bounds.left(), min(bounds.right(), position.x())),
                max(bounds.top(), min(bounds.bottom(), position.y())),
            )
            self.update()
            event.accept()
            return
        super().mouseMoveEvent(event)

    def mouseReleaseEvent(self, event) -> None:
        if event.button() == Qt.LeftButton and self._drag_origin is not None:
            origin = self._drag_origin
            position = self._drag_position or event.position()
            self._drag_origin = None
            self._drag_position = None
            self.unsetCursor()
            bounds = self._plot_bounds()
            left = max(bounds.left(), min(origin.x(), position.x()))
            right = min(bounds.right(), max(origin.x(), position.x()))
            current = self._current_mz_range()
            if current is not None and right - left >= 8.0 and bounds.width() > 1:
                minimum, maximum = current
                span = maximum - minimum
                selected_minimum = minimum + ((left - bounds.left()) / bounds.width()) * span
                selected_maximum = minimum + ((right - bounds.left()) / bounds.width()) * span
                self._set_zoom_range(selected_minimum, selected_maximum)
            else:
                self.update()
            event.accept()
            return
        super().mouseReleaseEvent(event)

    def mouseDoubleClickEvent(self, event) -> None:
        if event.button() == Qt.LeftButton and self._plot_bounds().contains(event.position()):
            self.reset_zoom()
            event.accept()
            return
        super().mouseDoubleClickEvent(event)

    def wheelEvent(self, event) -> None:
        if self._plot_bounds().contains(event.position()) and self._current_mz_range() is not None:
            factor = 0.80 if event.angleDelta().y() > 0 else 1.25
            self._zoom_at(event.position().x(), factor)
            event.accept()
            return
        super().wheelEvent(event)

    def paintEvent(self, _event) -> None:
        painter = QPainter(self)
        painter.setRenderHint(QPainter.Antialiasing, False)
        painter.fillRect(self.rect(), QColor('#FFFFFF'))
        bounds = self._plot_bounds()
        if bounds.width() <= 10 or bounds.height() <= 10:
            return

        header = f'Feature {self._feature_id or "--"}  |  {self._candidate_name or "No candidate selected"}'
        if self._reference:
            reference_label = (
                'Predicted library ↓'
                if self._reference_source == 'Predicted library spectrum'
                else 'Source seed ↓'
            )
            metrics = f'Query ↑  |  {reference_label}'
            metrics += f'  |  MS2 {self._score:.3f}' if self._score is not None else '  |  MS2 --'
            metrics += f'  |  {self._matched_peaks} matched'
        else:
            metrics = 'Reference spectrum unavailable'
        painter.setPen(QColor('#334A62'))
        painter.drawText(QRectF(bounds.left(), 3, bounds.width(), 20), Qt.AlignLeft | Qt.AlignVCenter, header)
        painter.setPen(QColor('#66788A'))
        painter.drawText(QRectF(bounds.left(), 23, bounds.width(), 20), Qt.AlignLeft | Qt.AlignVCenter, metrics)

        baseline = bounds.center().y()
        painter.setPen(QPen(QColor('#5E6B78'), 1))
        painter.drawLine(QPointF(bounds.left(), baseline), QPointF(bounds.right(), baseline))
        painter.drawLine(QPointF(bounds.left(), bounds.top()), QPointF(bounds.left(), bounds.bottom()))

        mz_range = self._current_mz_range()
        if mz_range is None:
            painter.setPen(QColor('#66788A'))
            painter.drawText(bounds, Qt.AlignCenter, 'No measured/reference spectrum is available for this feature.')
            return
        min_mz, max_mz = mz_range
        span = max_mz - min_mz

        for tick in range(6):
            fraction = tick / 5
            x = bounds.left() + fraction * bounds.width()
            mz = min_mz + fraction * span
            painter.setPen(QPen(QColor('#D8E0E8'), 1))
            painter.drawLine(QPointF(x, bounds.top()), QPointF(x, bounds.bottom()))
            painter.setPen(QColor('#66788A'))
            painter.drawText(QRectF(x - 28, bounds.bottom() + 4, 56, 18), Qt.AlignHCenter | Qt.AlignTop, f'{mz:.0f}')

        half_height = max(20.0, bounds.height() / 2 - 12)
        self._draw_peaks(painter, bounds, baseline, half_height, min_mz, span, self._query, QColor('#1C6ED5'), -1)
        self._draw_peaks(painter, bounds, baseline, half_height, min_mz, span, self._reference, QColor('#D13C43'), 1)
        if not self._reference:
            painter.setPen(QColor('#7A8795'))
            painter.drawText(
                QRectF(bounds.left(), baseline + 12, bounds.width(), max(22, bounds.bottom() - baseline - 12)),
                Qt.AlignHCenter | Qt.AlignTop,
                'No reference-spectrum locator was stored in this legacy result.',
            )

        painter.save()
        painter.translate(10, bounds.center().y())
        painter.rotate(-90)
        painter.setPen(QColor('#53687C'))
        painter.drawText(QRectF(-bounds.height() / 2, 0, bounds.height(), 18), Qt.AlignCenter, 'Relative intensity (%)')
        painter.restore()
        painter.setPen(QColor('#53687C'))
        painter.drawText(QRectF(bounds.left(), bounds.bottom() + 18, bounds.width(), 18), Qt.AlignCenter, 'm/z')

        if self._drag_origin is not None and self._drag_position is not None:
            selection = QRectF(self._drag_origin, self._drag_position).normalized().intersected(bounds)
            if not selection.isEmpty():
                painter.fillRect(selection, QColor(28, 110, 213, 36))
                painter.setPen(QPen(QColor('#1C6ED5'), 1, Qt.DashLine))
                painter.drawRect(selection)

    def _draw_peaks(
        self,
        painter: QPainter,
        bounds: QRectF,
        baseline: float,
        half_height: float,
        min_mz: float,
        span: float,
        peaks: list[tuple[float, float]],
        color: QColor,
        direction: int,
    ) -> None:
        painter.setPen(QPen(color, 1.4))
        top_peaks = sorted(peaks, key=lambda pair: pair[1], reverse=True)[:5]
        label_mz: set[float] = set()
        label_x_positions: list[float] = []
        for mz, intensity in top_peaks:
            if mz < min_mz or mz > min_mz + span:
                continue
            if intensity < 20:
                continue
            x = bounds.left() + (mz - min_mz) / span * bounds.width()
            if all(abs(x - existing_x) >= 52.0 for existing_x in label_x_positions):
                label_mz.add(mz)
                label_x_positions.append(x)
        for mz, intensity in peaks:
            if mz < min_mz or mz > min_mz + span:
                continue
            x = bounds.left() + (mz - min_mz) / span * bounds.width()
            y = baseline + direction * (intensity / 100.0) * half_height
            painter.drawLine(QPointF(x, baseline), QPointF(x, y))
            if mz in label_mz:
                label_y = y + (4 if direction > 0 else -17)
                painter.drawText(QRectF(x - 28, label_y, 56, 14), Qt.AlignCenter, f'{mz:.4f}')

    def _build_context_menu(self) -> QMenu:
        menu = QMenu(self)
        has_peaks = bool(self._query or self._reference)
        reset_action = menu.addAction('Reset spectrum zoom', self.reset_zoom)
        reset_action.setEnabled(has_peaks)
        png_action = menu.addAction('Export spectrum image (PNG)', self._export_png)
        csv_action = menu.addAction('Export displayed peaks (CSV)', self._export_csv)
        png_action.setEnabled(has_peaks)
        csv_action.setEnabled(has_peaks)
        return menu

    def _show_context_menu(self, pos) -> None:
        menu = self._build_context_menu()
        menu.exec(self.mapToGlobal(pos))

    def _export_png(self) -> None:
        if not (self._query or self._reference):
            QMessageBox.information(self, APP_NAME, 'No displayed spectrum is available to export.')
            return
        filename, _ = QFileDialog.getSaveFileName(
            self,
            'Export Spectrum Image',
            str(Path.cwd() / f'{self._feature_id or "spectrum"}_msms.png'),
            'PNG Image (*.png)',
        )
        if filename:
            path = Path(filename)
            if path.suffix.lower() != '.png':
                path = path.with_suffix('.png')
            if not self.grab().save(str(path), 'PNG'):
                QMessageBox.warning(self, APP_NAME, f'Unable to save the spectrum image:\n{path}')

    def _export_csv(self) -> None:
        if not (self._query or self._reference):
            QMessageBox.information(self, APP_NAME, 'No displayed spectrum peaks are available to export.')
            return
        filename, _ = QFileDialog.getSaveFileName(
            self,
            'Export Displayed Spectrum Peaks',
            str(Path.cwd() / f'{self._feature_id or "spectrum"}_peaks.csv'),
            'CSV Table (*.csv)',
        )
        if not filename:
            return
        path = Path(filename)
        if path.suffix.lower() != '.csv':
            path = path.with_suffix('.csv')
        try:
            with path.open('w', encoding='utf-8-sig', newline='') as handle:
                writer = csv.writer(handle)
                writer.writerow(['spectrum', 'mz', 'relative_intensity'])
                for mz, intensity in self._query:
                    writer.writerow(['measured', f'{mz:.6f}', f'{intensity:.6f}'])
                for mz, intensity in self._reference:
                    writer.writerow(['reference', f'{mz:.6f}', f'{intensity:.6f}'])
        except Exception as exc:
            QMessageBox.critical(self, APP_NAME, f'Unable to export the displayed spectrum peaks.\n\n{exc}')


class StructureCard(QFrame):
    """Compact cached RDKit depiction for one real evidence structure."""

    def __init__(self, title: str) -> None:
        super().__init__()
        self.setObjectName('StructureCard')
        self.setMinimumWidth(220)
        self._source_pixmap = QPixmap()

        layout = QVBoxLayout(self)
        layout.setContentsMargins(8, 6, 8, 6)
        layout.setSpacing(4)
        self.title = QLabel(title)
        self.title.setObjectName('StructureCardTitle')
        layout.addWidget(self.title)
        self.image = QLabel('Structure unavailable')
        self.image.setObjectName('StructureImage')
        self.image.setAlignment(Qt.AlignCenter)
        self.image.setMinimumHeight(116)
        layout.addWidget(self.image, 1)
        self.meta = ElidingLabel('--')
        self.meta.setObjectName('MutedLabel')
        self.meta.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        self.meta.setAlignment(Qt.AlignCenter)
        self.meta.setWordWrap(False)
        layout.addWidget(self.meta)

    def set_structure(self, *, identifier: str, name: str, smiles: str) -> None:
        identifier = _text(identifier)
        name = _text(name)
        meta_parts = [part for part in (identifier, name) if part != '--']
        self.meta.setText('  |  '.join(meta_parts) or '--')
        smiles = str(smiles or '').strip()
        self.setToolTip(smiles)
        self._source_pixmap = QPixmap()
        if not smiles:
            self.image.clear()
            self.image.setText('Structure unavailable')
            return
        try:
            pixmap = QPixmap()
            if not pixmap.loadFromData(render_structure_png(smiles, 360, 150), 'PNG'):
                raise ValueError('RDKit returned an unreadable image')
            self._source_pixmap = pixmap
            self.image.setText('')
            self._sync_pixmap_size()
        except Exception:
            self.image.clear()
            self.image.setText('Structure unavailable')

    def clear_structure(self) -> None:
        self._source_pixmap = QPixmap()
        self.image.clear()
        self.image.setText('Structure unavailable')
        self.meta.setText('--')
        self.meta.setToolTip('')
        self.setToolTip('')

    def _sync_pixmap_size(self) -> None:
        if self._source_pixmap.isNull():
            return
        target = self.image.size()
        self.image.setPixmap(
            self._source_pixmap.scaled(target, Qt.KeepAspectRatio, Qt.SmoothTransformation)
        )

    def resizeEvent(self, event) -> None:
        super().resizeEvent(event)
        self._sync_pixmap_size()


class StructureEvidencePanel(QFrame):
    def __init__(self) -> None:
        super().__init__()
        self.setObjectName('StructureEvidencePanel')
        layout = QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(8)
        self.seed_card = StructureCard('Source seed structure')
        self.candidate_card = StructureCard('Candidate structure')
        layout.addWidget(self.seed_card, 1)
        layout.addWidget(self.candidate_card, 1)

    def set_profile(self, profile: Optional[Dict[str, Any]]) -> None:
        profile = profile or {}
        if not profile:
            self.clear_profile()
            return
        self.seed_card.set_structure(
            identifier=_text(profile.get('source_seed_id')),
            name=_text(profile.get('seed_name')),
            smiles=str(profile.get('seed_smiles') or ''),
        )
        self.candidate_card.set_structure(
            identifier=_text(profile.get('candidate_id') or profile.get('cid')),
            name=_text(profile.get('display_name') or profile.get('title') or profile.get('name')),
            smiles=str(profile.get('smiles') or ''),
        )

    def clear_profile(self) -> None:
        self.seed_card.clear_structure()
        self.candidate_card.clear_structure()


class AnalysisWorkspace(QFrame):
    layoutChanged = Signal(str)
    similarityChanged = Signal(float)
    topKChanged = Signal(int)
    labelsToggled = Signal(bool)
    resetRequested = Signal()
    fullNetworkRequested = Signal()
    candidateSelected = Signal(object)

    def __init__(self, network_view: NetworkView) -> None:
        super().__init__()
        self.setObjectName('AnalysisWorkspace')
        self.network_view = network_view
        self._state: Optional[AppState] = None

        layout = QVBoxLayout(self)
        layout.setContentsMargins(8, 8, 8, 8)
        layout.setSpacing(8)

        toolbar = QFrame()
        toolbar.setObjectName('WorkspaceToolbar')
        toolbar_layout = QVBoxLayout(toolbar)
        toolbar_layout.setContentsMargins(10, 6, 10, 6)
        toolbar_layout.setSpacing(4)

        header_row = QHBoxLayout()
        header_row.setSpacing(8)
        title = QLabel('Molecular Network')
        title.setObjectName('PanelTitle')
        self.network_summary = QLabel('No network loaded')
        self.network_summary.setObjectName('MutedLabel')
        self.network_summary.setToolTip(
            'The canvas hides isolated features by default. Every imported feature remains available in the left list.'
        )
        self.network_summary.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        header_row.addWidget(title)
        header_row.addWidget(self.network_summary, 1)

        self.fit_btn = QPushButton('Fit')
        self.fit_btn.setProperty('role', 'secondary')
        self.fit_btn.setIcon(icon('restore', self.fit_btn))
        self.fit_btn.clicked.connect(self.resetRequested.emit)
        header_row.addWidget(self.fit_btn)
        self.full_network_btn = QPushButton('Full Network')
        self.full_network_btn.setProperty('role', 'secondary')
        self.full_network_btn.setIcon(icon('home', self.full_network_btn))
        self.full_network_btn.clicked.connect(self.fullNetworkRequested.emit)
        header_row.addWidget(self.full_network_btn)
        toolbar_layout.addLayout(header_row)

        controls_row = QHBoxLayout()
        controls_row.setSpacing(8)

        controls_row.addWidget(QLabel('Min similarity'))
        self.similarity_spin = QDoubleSpinBox()
        self.similarity_spin.setRange(0.0, 1.0)
        self.similarity_spin.setSingleStep(0.05)
        self.similarity_spin.setDecimals(2)
        self.similarity_spin.valueChanged.connect(self.similarityChanged.emit)
        controls_row.addWidget(self.similarity_spin)

        controls_row.addWidget(QLabel('Layout'))
        self.layout_combo = QComboBox()
        self.layout_combo.addItems(list(LAYOUT_NAMES))
        self.layout_combo.currentTextChanged.connect(self.layoutChanged.emit)
        controls_row.addWidget(self.layout_combo)

        controls_row.addWidget(QLabel('Top K / feature'))
        self.topk_spin = QSpinBox()
        self.topk_spin.setRange(0, 1000)
        self.topk_spin.setSingleStep(1)
        self.topk_spin.setSpecialValueText('All')
        self.topk_spin.setMinimumWidth(76)
        self.topk_spin.setToolTip(
            'Keep only mutual Top-K neighboring edges for each feature. Set to All to show every qualifying edge.'
        )
        self.topk_spin.valueChanged.connect(self.topKChanged.emit)
        controls_row.addWidget(self.topk_spin)

        self.labels_checkbox = QCheckBox('Labels')
        self.labels_checkbox.toggled.connect(self.labelsToggled.emit)
        controls_row.addWidget(self.labels_checkbox)
        controls_row.addStretch(1)
        toolbar_layout.addLayout(controls_row)
        layout.addWidget(toolbar)

        vertical_splitter = QSplitter(Qt.Vertical)
        vertical_splitter.setChildrenCollapsible(False)
        self.network_view.setMinimumHeight(280)
        vertical_splitter.addWidget(self.network_view)

        lower_splitter = QSplitter(Qt.Horizontal)
        lower_splitter.setChildrenCollapsible(False)
        spectrum_pane = QFrame()
        spectrum_pane.setObjectName('WorkbenchPane')
        spectrum_layout = QVBoxLayout(spectrum_pane)
        spectrum_layout.setContentsMargins(10, 8, 10, 8)
        spectrum_layout.setSpacing(6)
        spectrum_header = QHBoxLayout()
        spectrum_title = QLabel('MS/MS Spectrum Match')
        spectrum_title.setObjectName('PanelTitle')
        spectrum_header.addWidget(spectrum_title)
        spectrum_hint = QLabel('Drag to zoom  ·  Wheel in/out  ·  Double-click to reset')
        spectrum_hint.setObjectName('MutedLabel')
        spectrum_hint.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        spectrum_hint.setAlignment(Qt.AlignRight | Qt.AlignVCenter)
        spectrum_header.addWidget(spectrum_hint, 1)
        spectrum_layout.addLayout(spectrum_header)
        self.spectrum = NativeSpectrumWidget()
        spectrum_layout.addWidget(self.spectrum, 1)
        structure_title = QLabel('Structure Evidence')
        structure_title.setObjectName('SectionCaption')
        spectrum_layout.addWidget(structure_title)
        self.structures = StructureEvidencePanel()
        spectrum_layout.addWidget(self.structures)
        lower_splitter.addWidget(spectrum_pane)

        self.candidate_panel = CandidateTablePanel()
        self.candidate_panel.setMinimumWidth(390)
        self.candidate_panel.candidateSelected.connect(self._on_candidate_selected)
        lower_splitter.addWidget(self.candidate_panel)
        lower_splitter.setSizes([600, 500])
        vertical_splitter.addWidget(lower_splitter)
        vertical_splitter.setSizes([460, 440])
        layout.addWidget(vertical_splitter, 1)

    def sync_from_state(
        self,
        state: AppState,
        preferred_candidate_id: str = '',
        *,
        graph_snapshot=None,
    ) -> Optional[Dict[str, Any]]:
        self._state = state
        self.similarity_spin.blockSignals(True)
        self.layout_combo.blockSignals(True)
        self.topk_spin.blockSignals(True)
        self.labels_checkbox.blockSignals(True)
        self.similarity_spin.setValue(float(state.similarity_threshold))
        self.layout_combo.setCurrentText(normalize_layout_name(state.layout_name))
        self.topk_spin.setValue(max(0, int(state.edge_top_k_per_node)))
        self.labels_checkbox.setChecked(bool(state.show_labels))
        self.similarity_spin.blockSignals(False)
        self.layout_combo.blockSignals(False)
        self.topk_spin.blockSignals(False)
        self.labels_checkbox.blockSignals(False)

        if graph_snapshot is None:
            graph_snapshot = state.visible_graph_snapshot(['propagation', 'highlight'])
        visible_nodes, raw_edges, result_edges = graph_snapshot
        visible_edges = list(raw_edges) + list(result_edges)
        if state.nodes:
            adjacency = {node_id: set() for node_id in visible_nodes}
            for edge in visible_edges:
                if edge.source in adjacency and edge.target in adjacency:
                    adjacency[edge.source].add(edge.target)
                    adjacency[edge.target].add(edge.source)
            remaining = (
                set(adjacency)
                if state.show_isolated_nodes
                else {node_id for node_id, neighbors in adjacency.items() if neighbors}
            )
            displayed_feature_count = len(remaining)
            family_count = 0
            while remaining:
                family_count += 1
                pending = [remaining.pop()]
                while pending:
                    node_id = pending.pop()
                    neighbors = adjacency[node_id] & remaining
                    remaining.difference_update(neighbors)
                    pending.extend(neighbors)
            feature_label = 'features' if state.show_isolated_nodes else 'connected features'
            self.network_summary.setText(
                f'{displayed_feature_count:,} {feature_label}  |  '
                f'{len(visible_edges):,} edges  |  {family_count:,} families'
            )
        else:
            self.network_summary.setText('No network loaded')
        self.full_network_btn.setEnabled(state.subnetwork_node_ids is not None)
        self.candidate_panel.sync_from_state(state, preferred_candidate_id)
        profile = self.candidate_panel.current_profile()
        self._update_spectrum(profile)
        return profile

    def sync_active_feature(self, state: AppState, preferred_candidate_id: str = '') -> Optional[Dict[str, Any]]:
        """Refresh only candidate/spectrum content after a feature selection."""
        self._state = state
        self.candidate_panel.sync_from_state(state, preferred_candidate_id)
        profile = self.candidate_panel.current_profile()
        self._update_spectrum(profile)
        return profile

    def current_profile(self) -> Optional[Dict[str, Any]]:
        return self.candidate_panel.current_profile()

    def _on_candidate_selected(self, profile: Dict[str, Any]) -> None:
        self._update_spectrum(profile)
        self.candidateSelected.emit(profile)

    def _update_spectrum(self, profile: Optional[Dict[str, Any]]) -> None:
        if self._state is None:
            return
        if not self._state.active_node_id or self._state.active_node_id not in self._state.nodes:
            self.spectrum.clear_context()
            self.structures.clear_profile()
            return
        node_id = self._state.active_node_id
        self.spectrum.set_context(node_id, self._state.spectrum_library, profile)
        self.structures.set_profile(profile)
