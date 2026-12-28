from __future__ import annotations

import os
import time
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import mock

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

from iterative_annotation_studio.native_runtime import prepare_native_runtime

prepare_native_runtime(preload_rdkit=True)

from PySide6.QtCore import QPoint, Qt
from PySide6.QtGui import QCloseEvent
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QLabel, QMessageBox, QPushButton, QSizePolicy, QSplitter

from iterative_annotation_studio.dialogs.project_config_dialog import ProjectConfigDialog
from iterative_annotation_studio.main_window import MainWindow
from iterative_annotation_studio.resources import icons
from iterative_annotation_studio.resources.theme import apply_release_theme
from iterative_annotation_studio.state import AppState
from iterative_annotation_studio.widgets.workbench import ElidingLabel


def qualification_fixture() -> AppState:
    state = AppState(with_demo_graph=True)
    state.active_node_id = '1032'
    state.candidate_profiles_by_signal['1032'] = [
        {
            'rank': 1,
            'candidate_id': 'PMD000001',
            'cid': 'PMD000001',
            'signal_id': '1032',
            'display_name': 'Quercetin-3-O-glucoside',
            'formula': 'C21H20O11',
            'final_score': 0.87,
            'ms1_ppm_diff': -1.25,
            'delta_rt': 0.38,
            'final_score_margin': 0.12,
            'ms1': 0.96,
            'ms2': 0.81,
            'rt': 0.74,
            'neighbor': 0.83,
            'candidate_source_type': 'pathway + library',
            'nam_gate_passed': True,
            'hub_status': 'normal',
            'seed_support_raw': 3,
            'downstream_reach_count': 14,
            'auto_accept_path': 'direct_or_prpn_supported',
            'auto_accept_reason': 'Direct MS2 + PRPN support; NAM gate passed',
            'query': [(151.0, 20.0), (179.0, 65.0), (301.0, 45.0), (463.0, 70.0), (611.0, 100.0)],
            'predicted': [(151.0, 19.0), (179.0, 61.0), (301.0, 43.0), (463.0, 72.0), (611.0, 96.0)],
            'raw_row': {'adduct': '[M-H]-'},
        },
        {
            'rank': 2,
            'candidate_id': 'PMD000002',
            'cid': 'PMD000002',
            'signal_id': '1032',
            'display_name': 'Isoquercitrin',
            'formula': 'C21H20O11',
            'final_score': 0.78,
            'ms2': 0.71,
            'candidate_source_type': 'library',
            'query': [(151.0, 20.0), (179.0, 65.0), (301.0, 45.0), (463.0, 70.0), (611.0, 100.0)],
            'predicted': [(151.0, 15.0), (179.0, 50.0), (301.0, 35.0), (463.0, 60.0), (611.0, 85.0)],
            'raw_row': {'adduct': '[M-H]-'},
        },
    ]
    return state


class WorkbenchUiTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.app = QApplication.instance() or QApplication([])
        apply_release_theme(cls.app)

    def setUp(self) -> None:
        self.window = MainWindow()

    def tearDown(self) -> None:
        self.window._dirty = False
        self.window.close()
        self.app.processEvents()

    def _load_fixture(self) -> AppState:
        state = qualification_fixture()
        self.window.state = state
        self.window.scene.state = state
        self.window._refresh_all()
        self.app.processEvents()
        return state

    def test_production_startup_is_empty_and_workflow_is_concise(self) -> None:
        self.assertEqual(len(self.window.state.nodes), 0)
        self.assertEqual(
            [action.text() for action in self.window.workflow_actions.values()],
            ['1  Import Data', '2  Build Network', '3  Run Qualification', '4  Export Results'],
        )
        menu_text = ' '.join(action.text() for action in self.window.menuBar().actions())
        self.assertEqual(menu_text, 'File Workflow View Help')

        visible_text = ' '.join(
            [widget.text() for widget in self.window.findChildren(QLabel)]
            + [widget.text() for widget in self.window.findChildren(QPushButton)]
        )
        for removed_entry in ('Plugin Manager', 'Batch Wizard', 'PCA', 'Heatmap', 'Statistics Dashboard'):
            self.assertNotIn(removed_entry, visible_text)
        self.assertFalse(self.window.workspace.fit_btn.isEnabled())
        self.assertFalse(self.window.fit_network_menu_action.isEnabled())
        self.assertFalse(self.window.workspace.layout_combo.isEnabled())
        self.assertFalse(self.window.workspace.similarity_spin.isEnabled())
        self.assertFalse(self.window.workspace.topk_spin.isEnabled())
        self.assertFalse(self.window.workspace.labels_checkbox.isEnabled())
        self.assertTrue(self.window.feature_panel.table.horizontalHeader().sectionsClickable())
        self.assertFalse(self.window.workspace.candidate_panel.table.horizontalHeader().sectionsClickable())
        self.assertTrue(all(not action.isEnabled() for action in self.window.workspace.spectrum._build_context_menu().actions()))

    def test_top_level_and_header_export_menus_remain_alive(self) -> None:
        self.window.show()
        self.app.processEvents()

        menus = (
            self.window.file_menu,
            self.window.workflow_menu,
            self.window.view_menu,
            self.window.help_menu,
        )
        self.assertEqual([menu.title() for menu in menus], ['File', 'Workflow', 'View', 'Help'])
        self.assertTrue(all(menu.actions() for menu in menus))
        self.assertEqual(
            [menu.menuAction() for menu in menus],
            self.window.menuBar().actions(),
        )
        self.assertIs(self.window.header_export_menu.parent(), self.window.header_export_btn)
        self.assertGreaterEqual(len(self.window.header_export_menu.actions()), 3)

    def test_all_visible_splitter_handles_move_at_release_size_without_cropping_panes(self) -> None:
        long_seed_name = 'Very long exact source seed compound name that must not widen the spectrum pane'
        long_candidate_name = 'Very long exact candidate compound name that must remain available by tooltip'
        self.window.workspace.network_summary.setText(
            '12,694 connected features  |  3,856 edges  |  70 families'
        )
        self.window.workspace.structures.set_profile(
            {
                'source_seed_id': '2509',
                'seed_name': long_seed_name,
                'candidate_id': 'PRPN000076894',
                'display_name': long_candidate_name,
            }
        )
        self.window.resize(1600, 980)
        self.window.show()
        self.app.processEvents()

        splitters = self.window.findChildren(QSplitter)
        primary = next(item for item in splitters if item.objectName() == 'MainWorkbenchSplitter')
        nested = [item for item in splitters if item is not primary]
        vertical = next(item for item in nested if item.orientation() == Qt.Vertical)
        details = next(item for item in nested if item.orientation() == Qt.Horizontal)
        self.assertEqual(set(splitters), {primary, vertical, details})

        def assert_panes_not_cropped(splitter: QSplitter) -> None:
            horizontal = splitter.orientation() == Qt.Horizontal
            for index in range(splitter.count()):
                pane = splitter.widget(index)
                actual = pane.width() if horizontal else pane.height()
                minimum_hint = pane.minimumSizeHint().width() if horizontal else pane.minimumSizeHint().height()
                explicit_minimum = pane.minimumWidth() if horizontal else pane.minimumHeight()
                self.assertGreaterEqual(actual, max(0, minimum_hint, explicit_minimum))

        for splitter in (primary, vertical, details):
            self.assertTrue(splitter.isVisible())
            assert_panes_not_cropped(splitter)
            for handle_index in range(1, splitter.count()):
                original = splitter.sizes()
                handle = splitter.handle(handle_index)
                position = handle.pos().x() if splitter.orientation() == Qt.Horizontal else handle.pos().y()
                minimum_position, maximum_position = splitter.getRange(handle_index)
                self.assertGreaterEqual(maximum_position - minimum_position, 12)
                target = position + 12 if position + 12 <= maximum_position else position - 12
                self.assertGreaterEqual(target, minimum_position)
                self.assertLessEqual(target, maximum_position)

                splitter.moveSplitter(target, handle_index)
                self.app.processEvents()
                self.assertNotEqual(splitter.sizes(), original)
                assert_panes_not_cropped(splitter)

                splitter.setSizes(original)
                self.app.processEvents()
                self.assertEqual(splitter.sizes(), original)

        self.assertIn(long_seed_name, self.window.workspace.structures.seed_card.meta.toolTip())
        self.assertIn(long_candidate_name, self.window.workspace.structures.candidate_card.meta.toolTip())

    def test_runtime_directory_can_move_outside_the_package(self) -> None:
        with TemporaryDirectory() as temporary_directory:
            runtime_path = Path(temporary_directory) / 'portable runtime'
            with mock.patch.dict(os.environ, {'IAS_RUNTIME_DIR': str(runtime_path)}):
                portable_window = MainWindow()
            try:
                self.assertEqual(portable_window.runtime_dir, runtime_path)
                self.assertTrue(runtime_path.is_dir())
            finally:
                portable_window._dirty = False
                portable_window.close()

    def test_topk_control_is_context_gated_persisted_and_refreshes_asynchronously(self) -> None:
        self.assertFalse(self.window.workspace.topk_spin.isEnabled())

        state = self._load_fixture()
        self.assertTrue(self.window.workspace.topk_spin.isEnabled())
        self.assertEqual(self.window.workspace.topk_spin.value(), state.edge_top_k_per_node)
        self.assertEqual(self.window.workspace.topk_spin.specialValueText(), 'All')

        self.window._dirty = False
        requested_top_k = 3 if state.edge_top_k_per_node != 3 else 4
        with mock.patch.object(self.window._similarity_refresh_timer, 'start') as refresh_request:
            started = time.perf_counter()
            self.window.workspace.topk_spin.setValue(requested_top_k)
            elapsed = time.perf_counter() - started

        self.assertEqual(state.edge_top_k_per_node, requested_top_k)
        self.assertEqual(state.project_config['NETWORK_DISPLAY_TOPK_PER_NODE'], requested_top_k)
        self.assertTrue(self.window._dirty)
        refresh_request.assert_called_once_with(80)
        self.assertIsNone(self.window.layout_thread)
        self.assertLess(elapsed, 0.25)

        with mock.patch.object(self.window.scene, 'refresh') as scene_refresh, mock.patch.object(
            self.window._layout_refresh_timer,
            'start',
        ) as layout_request:
            self.window._refresh_network()

        scene_refresh.assert_called_once()
        layout_request.assert_called_once_with(80)

    def test_default_scene_hides_isolates_but_feature_list_and_summary_remain_truthful(self) -> None:
        state = self._load_fixture()

        # All imported features remain searchable in the left interaction list.
        self.assertEqual(len(state.nodes), 8)
        self.assertEqual(self.window.feature_panel.table.rowCount(), 8)
        self.assertEqual(self.window.feature_panel.count_label.text(), '8')

        # At the fixture's 0.65 threshold only five features have a retained
        # edge. The three singletons are excluded from the canvas and family
        # count instead of being reported as one-node molecular families.
        self.assertEqual(set(self.window.scene.node_items), {
            '82', '1032', '114', '172', '2044',
        })
        self.assertNotIn('518', self.window.scene.node_items)
        self.assertEqual(state.visible_family_sizes(), [3, 2])
        self.assertEqual(
            self.window.workspace.network_summary.text(),
            '5 connected features  |  3 edges  |  2 families',
        )

    def test_selecting_hidden_isolate_temporarily_reveals_it_then_removes_it(self) -> None:
        state = self._load_fixture()
        self.assertNotIn('518', self.window.scene.node_items)

        with mock.patch.object(self.window.network_view, 'centerOn') as center_on_isolate:
            self.window.on_node_activated('518')
        self.app.processEvents()
        center_on_isolate.assert_called_once()
        self.assertEqual(state.selected_nodes, {'518'})
        self.assertIn('518', self.window.scene.node_items)
        self.assertEqual(len(self.window.scene.node_items), 6)
        self.assertEqual(self.window.feature_panel.table.rowCount(), 8)

        self.window.on_selection_finished([], [])
        self.assertEqual(state.selected_nodes, set())
        self.assertNotIn('518', self.window.scene.node_items)

        self.window.on_node_activated('518')
        with mock.patch.object(self.window.network_view, 'centerOn') as center_on_network:
            self.window.on_node_activated('1032')
        self.app.processEvents()
        center_on_network.assert_called_once()
        self.assertEqual(state.selected_nodes, {'1032'})
        self.assertNotIn('518', self.window.scene.node_items)
        self.assertEqual(len(self.window.scene.node_items), 5)
        self.assertEqual(self.window.feature_panel.table.rowCount(), 8)

    def test_feature_search_candidate_selection_and_evidence_are_synchronized(self) -> None:
        self._load_fixture()
        self.assertEqual(self.window.feature_panel.table.rowCount(), 8)
        self.assertEqual(self.window.workspace.candidate_panel.table.rowCount(), 2)
        self.assertEqual(self.window.evidence_panel.candidate_name.text(), 'Quercetin-3-O-glucoside')
        self.assertEqual(len(self.window.workspace.spectrum._query), 5)
        self.assertEqual(len(self.window.workspace.spectrum._reference), 5)
        self.assertTrue(all(action.isEnabled() for action in self.window.workspace.spectrum._build_context_menu().actions()))

        self.window.feature_panel.search.setText('1032')
        visible_rows = sum(
            not self.window.feature_panel.table.isRowHidden(row)
            for row in range(self.window.feature_panel.table.rowCount())
        )
        self.assertEqual(visible_rows, 1)

        self.window.workspace.candidate_panel._select_row(1, 0)
        self.app.processEvents()
        self.assertEqual(self.window.evidence_panel.candidate_name.text(), 'Isoquercitrin')

    def test_score_breakdown_uses_requested_scientific_metrics_and_units(self) -> None:
        self._load_fixture()
        panel = self.window.evidence_panel

        self.assertEqual(
            list(panel.score_values),
            ['ms1_ppm_diff', 'ms2_similarity', 'rt_difference', 'neighbor_score', 'final_score'],
        )
        self.assertEqual(panel.score_values['ms1_ppm_diff'].text(), '-1.250 ppm')
        self.assertEqual(panel.score_values['ms2_similarity'].text(), '0.810')
        self.assertEqual(panel.score_values['rt_difference'].text(), '+0.380 min')
        self.assertEqual(panel.score_values['neighbor_score'].text(), '0.830')
        self.assertEqual(panel.score_values['final_score'].text(), '0.870')
        self.assertEqual(set(panel.score_bars), {'ms2_similarity', 'neighbor_score', 'final_score'})
        self.assertEqual(panel.score_bars['ms2_similarity'].value(), 810)
        self.assertEqual(panel.score_bars['neighbor_score'].value(), 830)
        self.assertEqual(panel.score_bars['final_score'].value(), 870)

        visible_labels = {label.text() for label in panel.findChildren(QLabel)}
        self.assertTrue(
            {
                'MS1 ppm difference',
                'MS2 similarity score',
                'RT difference',
                'Neighbor score',
                'Final integrated score',
            }.issubset(
                visible_labels
            )
        )
        self.assertTrue({'Base final', 'Local evidence', 'Rerank', 'Network advantage'}.isdisjoint(visible_labels))

    def test_accept_and_reject_buttons_apply_real_review_state(self) -> None:
        state = self._load_fixture()
        self.window.workspace.candidate_panel._select_row(1, 0)
        self.window.evidence_panel.confirm_btn.click()
        self.app.processEvents()
        node = state.nodes['1032']
        self.assertEqual(node.annotation, 'Isoquercitrin')
        self.assertEqual(node.status, 'confirmed')
        self.assertAlmostEqual(node.score, 0.78)

        self.window.evidence_panel.reject_btn.click()
        self.app.processEvents()
        self.assertEqual(node.status, 'conflict')

    def test_project_save_runs_asynchronously_and_keeps_event_loop_responsive(self) -> None:
        self._load_fixture()
        with TemporaryDirectory() as temporary_dir:
            target = Path(temporary_dir) / 'responsive-save.mnqproj'
            self.window.current_project = target
            started = time.perf_counter()
            self.window.header_save_btn.click()
            event_loop_ticks = 0
            while self.window.project_save_thread is not None and time.perf_counter() - started < 5.0:
                self.app.processEvents()
                event_loop_ticks += 1
                time.sleep(0.001)
            self.app.processEvents()

            self.assertIsNone(self.window.project_save_thread)
            self.assertTrue(target.is_file())
            self.assertGreater(event_loop_ticks, 0)
            self.assertLess(time.perf_counter() - started, 5.0)

    def test_header_status_is_a_real_interactive_summary(self) -> None:
        self._load_fixture()
        with mock.patch.object(QMessageBox, 'information', return_value=QMessageBox.Ok) as information:
            self.window.header_status.click()
        information.assert_called_once()
        title = information.call_args.args[1]
        message = information.call_args.args[2]
        self.assertEqual(title, 'Workflow Status')
        self.assertIn('Backend contract:', message)
        self.assertIn('Features: 8', message)

    def test_workflow_and_network_buttons_have_real_contextual_behavior(self) -> None:
        state = self._load_fixture()

        with mock.patch.object(ProjectConfigDialog, 'exec', return_value=0) as configure_dialog:
            self.window.workflow_actions['configure'].trigger()
        configure_dialog.assert_called_once()

        with mock.patch.object(QMessageBox, 'information', return_value=QMessageBox.Ok) as information:
            self.window.workflow_actions['build'].trigger()
            self.window.workflow_actions['run'].trigger()
        self.assertEqual(information.call_count, 2)
        self.assertIsNone(self.window.pipeline_process)

        state.project_config.update(
            {
                'MGF_PATH': 'measured.mgf',
                'SEED_PATH': 'seeds.tsv',
                'PATHWAY_PATH': 'reactions.tsv',
                'MSP_PATH': 'predicted.msp',
            }
        )
        with mock.patch.object(self.window, '_start_backend_process') as start_backend:
            self.window.workflow_actions['build'].trigger()
            self.window.workflow_actions['run'].trigger()
        self.assertEqual(
            [call.args[0] for call in start_backend.call_args_list],
            ['build_network', 'run_iteration'],
        )

        state.extract_subnetwork({'1032'})
        self.window._refresh_all()
        self.assertTrue(self.window.workspace.full_network_btn.isEnabled())
        self.assertTrue(self.window.full_network_menu_action.isEnabled())
        self.window.workspace.full_network_btn.click()
        self.app.processEvents()
        self.assertIsNone(state.subnetwork_node_ids)
        self.assertFalse(self.window.workspace.full_network_btn.isEnabled())
        self.assertFalse(self.window.full_network_menu_action.isEnabled())

        original_labels = state.show_labels
        self.window.workspace.labels_checkbox.setChecked(not original_labels)
        self.app.processEvents()
        self.assertEqual(state.show_labels, not original_labels)

        with mock.patch.object(self.window.network_view, 'fit_graph') as fit_graph:
            self.window.workspace.fit_btn.click()
            self.app.processEvents()
        fit_graph.assert_called_once()

    def test_generic_export_honors_json_filter_and_writes_real_rows(self) -> None:
        self._load_fixture()
        with TemporaryDirectory() as temporary_dir:
            base_path = Path(temporary_dir) / 'qualification-results'
            with mock.patch(
                'iterative_annotation_studio.main_window.QFileDialog.getSaveFileName',
                return_value=(str(base_path), 'JSON Document (*.json)'),
            ):
                self.window.header_export_btn.click()
            output_path = base_path.with_suffix('.json')
            self.assertTrue(output_path.is_file())
            self.assertIn('"features"', output_path.read_text(encoding='utf-8'))

    def test_node_context_actions_target_the_clicked_node(self) -> None:
        state = self._load_fixture()
        self.window.workspace.candidate_panel.table.setCurrentCell(1, 0)
        self.app.processEvents()
        self.window.on_node_activated('1032')
        self.assertEqual(self.window.workspace.current_profile()['candidate_id'], 'PMD000002')
        same_node_menu = self.window._build_node_context_menu('1032')
        self.assertEqual(self.window.workspace.current_profile()['candidate_id'], 'PMD000002')
        same_node_accept = next(
            action for action in same_node_menu.actions() if action.text() == 'Accept Selected Candidate'
        )
        same_node_accept.trigger()
        self.assertEqual(state.nodes['1032'].annotation, 'Isoquercitrin')

        menu = self.window._build_node_context_menu('2044')

        self.assertEqual(self.window.state.active_node_id, '2044')
        accept_action = next(action for action in menu.actions() if action.text() == 'Accept Selected Candidate')
        self.assertFalse(accept_action.isEnabled())

    def test_busy_state_disables_every_mutating_duplicate_action(self) -> None:
        state = self._load_fixture()
        state.extract_subnetwork({'1032'})
        self.window._refresh_all()
        self.assertTrue(self.window.workspace.full_network_btn.isEnabled())

        self.window._set_backend_busy(True, 'run_iteration')
        try:
            self.window.on_node_activated('1032')
            self.assertFalse(self.window.evidence_panel.confirm_btn.isEnabled())
            self.assertFalse(self.window.evidence_panel.reject_btn.isEnabled())
            self.assertFalse(self.window.workspace.full_network_btn.isEnabled())
            self.assertFalse(self.window.full_network_menu_action.isEnabled())
            self.assertFalse(self.window.workspace.fit_btn.isEnabled())
            self.assertFalse(self.window.fit_network_menu_action.isEnabled())
            self.assertFalse(self.window.workspace.layout_combo.isEnabled())
            self.assertFalse(self.window.workspace.similarity_spin.isEnabled())
            self.assertFalse(self.window.workspace.labels_checkbox.isEnabled())
            self.assertTrue(all(not action.isEnabled() for action in self.window.workflow_menu_actions.values()))
            self.assertTrue(
                all(
                    not self.window.file_actions[key].isEnabled()
                    for key in ('new', 'open', 'save', 'save_as', 'configure', 'export')
                )
            )
            context_menu = self.window._build_node_context_menu('1032')
            self.assertTrue(
                all(not action.isEnabled() for action in context_menu.actions() if not action.isSeparator())
            )
        finally:
            self.window._set_backend_busy(False)

    def test_rectangle_selection_preserves_all_features_for_focus(self) -> None:
        state = self._load_fixture()
        self.window.on_selection_finished(['1032', '2044'], [])
        self.assertEqual(state.selected_nodes, {'1032', '2044'})
        self.window._focus_selected_features()
        self.assertTrue({'1032', '2044'}.issubset(state.subnetwork_node_ids or set()))

    def test_close_is_guarded_while_a_task_is_running(self) -> None:
        self.window._set_backend_busy(True, 'run_iteration')
        event = QCloseEvent()
        try:
            with mock.patch.object(QMessageBox, 'information', return_value=QMessageBox.Ok) as information:
                self.window.closeEvent(event)
            self.assertFalse(event.isAccepted())
            information.assert_called_once()
        finally:
            self.window._set_backend_busy(False)

        self.window._set_dirty(True)
        unsaved_event = QCloseEvent()
        with mock.patch.object(QMessageBox, 'warning', return_value=QMessageBox.Cancel) as warning:
            self.window.closeEvent(unsaved_event)
        self.assertFalse(unsaved_event.isAccepted())
        self.assertTrue(self.window._dirty)
        warning.assert_called_once()

    def test_unsaved_configuration_is_guarded_before_new_or_open(self) -> None:
        self.window.state.project_config['MGF_PATH'] = 'unsaved-input.mgf'
        self.window._set_dirty(True)

        with mock.patch.object(QMessageBox, 'warning', return_value=QMessageBox.Cancel):
            self.window.new_project()
        self.assertTrue(self.window._dirty)
        self.assertEqual(self.window.state.project_config['MGF_PATH'], 'unsaved-input.mgf')

        with mock.patch.object(QMessageBox, 'warning', return_value=QMessageBox.Discard), mock.patch(
            'iterative_annotation_studio.main_window.QFileDialog.getOpenFileName',
            return_value=('', ''),
        ):
            self.window.open_project()
        self.assertTrue(self.window._dirty)

        with mock.patch.object(QMessageBox, 'warning', return_value=QMessageBox.Discard):
            self.window.new_project()
        self.assertFalse(self.window._dirty)
        self.assertEqual(len(self.window.state.nodes), 0)

    def test_save_continuation_waits_for_success_and_cancel_keeps_changes(self) -> None:
        self._load_fixture()
        self.window._set_dirty(True)
        continuation = mock.Mock()

        with mock.patch.object(QMessageBox, 'warning', return_value=QMessageBox.Save), mock.patch(
            'iterative_annotation_studio.main_window.QFileDialog.getSaveFileName',
            return_value=('', ''),
        ):
            self.window._continue_after_unsaved_check('continuing', continuation)
        self.assertIsNone(self.window._pending_after_save)
        self.assertTrue(self.window._dirty)
        continuation.assert_not_called()

        with TemporaryDirectory() as temporary_dir:
            target = Path(temporary_dir) / 'guarded-save.mnqproj'
            self.window.current_project = target
            with mock.patch.object(QMessageBox, 'warning', return_value=QMessageBox.Save):
                self.window._continue_after_unsaved_check('continuing', continuation)
            started = time.perf_counter()
            while self.window.project_save_thread is not None and time.perf_counter() - started < 5.0:
                self.app.processEvents()
                time.sleep(0.001)
            self.app.processEvents()
            self.assertTrue(target.is_file())
            self.assertFalse(self.window._dirty)
            continuation.assert_called_once()

    def test_build_network_uses_official_linear_node_link_icon(self) -> None:
        self.assertEqual(icons._LIBRARY_ASSETS['network'], 'share')
        asset = Path(icons.__file__).with_name('bootstrap-icons') / 'share.svg'
        self.assertTrue(asset.is_file())
        brand_paths = [Path(path) for path in icons._BRAND_ICON_PATHS]
        self.assertEqual(
            {path.suffix for path in brand_paths},
            {'.ico', '.png'},
        )
        self.assertTrue(all(path.is_file() for path in brand_paths))
        brand = icons.brand_icon()
        self.assertFalse(brand.isNull())
        self.assertNotEqual(brand.cacheKey(), self.window.workflow_actions['build'].icon().cacheKey())
        for size in (16, 24, 32, 48, 64, 128, 256):
            self.assertFalse(brand.pixmap(size, size).isNull())
        self.assertFalse(self.window.windowIcon().isNull())
        self.assertFalse(self.window.workflow_actions['build'].icon().isNull())

    def test_spectrum_uses_source_seed_reference_and_supports_box_zoom(self) -> None:
        spectrum = self.window.workspace.spectrum
        spectrum.resize(700, 320)
        spectrum.set_context(
            '2339',
            {},
            {
                'display_name': 'KEGG:C18325',
                'ms2': 0.72,
                'query': [(50.0, 10.0), (100.0, 100.0), (200.0, 40.0), (300.0, 80.0)],
                'seed': [(60.0, 20.0), (100.01, 100.0), (210.0, 30.0), (310.0, 50.0)],
            },
        )
        self.window.show()
        self.app.processEvents()

        self.assertEqual(spectrum._reference_source, 'Source seed spectrum')
        self.assertEqual(len(spectrum._reference), 4)
        bounds = spectrum._plot_bounds()
        full_range = spectrum._current_mz_range()
        start = QPoint(int(bounds.left() + bounds.width() * 0.25), int(bounds.top() + 20))
        end = QPoint(int(bounds.left() + bounds.width() * 0.60), int(bounds.bottom() - 20))
        QTest.mousePress(spectrum, Qt.LeftButton, pos=start)
        QTest.mouseMove(spectrum, end)
        QTest.mouseRelease(spectrum, Qt.LeftButton, pos=end)
        self.app.processEvents()

        self.assertIsNotNone(spectrum._view_mz_range)
        self.assertLess(
            spectrum._view_mz_range[1] - spectrum._view_mz_range[0],
            full_range[1] - full_range[0],
        )
        QTest.mouseDClick(
            spectrum,
            Qt.LeftButton,
            pos=QPoint(int(bounds.center().x()), int(bounds.center().y())),
        )
        self.app.processEvents()
        self.assertIsNone(spectrum._view_mz_range)

    def test_structure_evidence_uses_real_rdkit_seed_and_candidate_depictions(self) -> None:
        panel = self.window.workspace.structures
        panel.resize(620, 180)
        panel.set_profile(
            {
                'source_seed_id': '2509',
                'seed_name': 'CPD-440',
                'seed_smiles': 'COc1cc(O)ccc1O',
                'candidate_id': 'PRPN000076894',
                'display_name': 'KEGG:C18325',
                'smiles': 'COc1cc(/C=C/C(=O)NCCCCNC(=N)N)ccc1O',
            }
        )
        self.app.processEvents()

        self.assertFalse(panel.seed_card.image.pixmap().isNull())
        self.assertFalse(panel.candidate_card.image.pixmap().isNull())
        self.assertIn('2509', panel.seed_card.meta.text())
        self.assertIn('PRPN000076894', panel.candidate_card.meta.text())

    def test_structure_metadata_elides_on_resize_and_retains_exact_tooltip(self) -> None:
        meta = self.window.workspace.structures.candidate_card.meta
        self.assertIsInstance(meta, ElidingLabel)
        self.assertEqual(meta.sizePolicy().horizontalPolicy(), QSizePolicy.Ignored)

        full_text = 'PRPN000076894  |  A deliberately long exact candidate compound name'
        label = ElidingLabel(full_text)
        label.setWordWrap(False)
        label.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        try:
            label.resize(120, 24)
            label.show()
            self.app.processEvents()
            narrow_height = label.minimumSizeHint().height()
            self.assertNotEqual(label.text(), full_text)
            self.assertTrue(label.text().endswith('\N{HORIZONTAL ELLIPSIS}'))
            self.assertEqual(label.fullText(), full_text)
            self.assertEqual(label.toolTip(), full_text)

            label.resize(label.fontMetrics().horizontalAdvance(full_text) + 24, 24)
            self.app.processEvents()
            self.assertEqual(label.text(), full_text)
            self.assertEqual(label.fullText(), full_text)
            self.assertEqual(label.toolTip(), full_text)
            self.assertEqual(label.minimumSizeHint().height(), narrow_height)
        finally:
            label.close()
            label.deleteLater()
            self.app.processEvents()


if __name__ == '__main__':
    unittest.main()
