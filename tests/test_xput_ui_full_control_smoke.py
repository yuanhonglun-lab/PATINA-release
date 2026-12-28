from __future__ import annotations

import contextlib
import hashlib
import io
import tempfile
import unittest
from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QApplication,
    QComboBox,
    QLineEdit,
    QMainWindow,
    QPushButton,
    QScrollBar,
    QSlider,
    QSpinBox,
    QSplitter,
    QToolBar,
    QToolButton,
    QVBoxLayout,
    QWidget,
    QWidgetAction,
)

from tools.xput_ui_full_control_smoke import (
    BackendBoundaryRecorder,
    ControlInventory,
    RuntimeControlReconciler,
    SMOKE_RUNS_DIRNAME,
    alternate_combo_index,
    alternate_numeric_value,
    build_parser,
    compare_run_artifacts,
    config_values_equal,
    create_fresh_artifact_dir,
    exercise_splitter_allocation,
    feature_id_natural_sort_key,
    feature_ids_opaque_unique,
    force_stop_uncooperative_threads,
    ordered_feature_search_candidates,
    proper_focused_scope,
    ranges_materially_differ,
    resolve_report_path,
    sha256_file,
    snapshot_run_artifacts,
)


class XputUiFullControlSmokeUnitTests(unittest.TestCase):
    def test_inventory_requires_unique_ids_and_explicit_reasons(self) -> None:
        inventory = ControlInventory()
        inventory.add('main.example', 'main', 'button', 'Example')
        with self.assertRaisesRegex(ValueError, 'Duplicate control id'):
            inventory.add('main.example', 'main', 'button', 'Duplicate')
        with self.assertRaisesRegex(ValueError, 'reason is required'):
            inventory.covered('main.example', '')
        inventory.covered('main.example', 'Clicked and verified.')
        report = inventory.report()
        self.assertTrue(report['unique_ids'])
        self.assertEqual(report['counts']['covered'], 1)
        self.assertEqual(report['required_not_covered'], [])

    def test_inventory_reports_skipped_required_control(self) -> None:
        inventory = ControlInventory()
        inventory.add('main.required', 'main', 'button', 'Required')
        inventory.add('main.conditional', 'main', 'button', 'Conditional', required=False)
        inventory.skipped('main.required', 'Earlier dependency failed.')
        inventory.not_applicable('main.conditional', 'No optional data was present.')
        report = inventory.report()
        self.assertEqual(report['required_not_covered'], ['main.required'])
        self.assertEqual(report['counts']['not_applicable'], 1)

    def test_run_snapshot_excludes_artifact_directory_and_detects_changes(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_dir:
            run_dir = Path(temporary_dir)
            protected = run_dir / 'backend_outputs' / 'summary.json'
            protected.parent.mkdir(parents=True)
            protected.write_text('{"ok": true}', encoding='utf-8')
            artifact_dir = run_dir / 'ui_full_control_smoke'
            artifact_dir.mkdir()
            (artifact_dir / 'report.json').write_text('{}', encoding='utf-8')

            before = snapshot_run_artifacts(run_dir, excluded_roots=[artifact_dir])
            (artifact_dir / 'new.png').write_bytes(b'png')
            after_artifact_write = snapshot_run_artifacts(run_dir, excluded_roots=[artifact_dir])
            self.assertTrue(compare_run_artifacts(before, after_artifact_write)['unchanged'])

            protected.write_text('{"ok": false}', encoding='utf-8')
            after_protected_write = snapshot_run_artifacts(run_dir, excluded_roots=[artifact_dir])
            comparison = compare_run_artifacts(before, after_protected_write)
            self.assertFalse(comparison['unchanged'])
            self.assertEqual(comparison['modified'], ['backend_outputs/summary.json'])

    def test_feature_identity_requires_exact_unique_nonempty_opaque_ids(self) -> None:
        self.assertTrue(
            feature_ids_opaque_unique(
                ['979', 'RMP2509', 'M0032-p', 'feature_2509', 'feature with space']
            )
        )
        self.assertTrue(feature_ids_opaque_unique(['001', '1']))
        self.assertTrue(feature_ids_opaque_unique(['A', 'a']))
        self.assertFalse(feature_ids_opaque_unique(['979', '979']))
        self.assertFalse(feature_ids_opaque_unique(['valid', '']))
        self.assertFalse(feature_ids_opaque_unique(['valid', '   ']))
        self.assertFalse(feature_ids_opaque_unique(['valid', None]))
        self.assertFalse(feature_ids_opaque_unique([]))

    def test_backend_boundary_recorder_accepts_only_safe_workflow_actions(self) -> None:
        recorder = BackendBoundaryRecorder()
        recorder('build_network')
        recorder('run_iteration')
        self.assertEqual(recorder.calls, ['build_network', 'run_iteration'])
        with self.assertRaisesRegex(RuntimeError, 'Unexpected backend action'):
            recorder('arbitrary_process')

    def test_fresh_artifacts_are_repeat_safe_direct_children(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_dir:
            run_dir = Path(temporary_dir)
            first = create_fresh_artifact_dir(run_dir, token='unit')
            second = create_fresh_artifact_dir(run_dir, token='unit')
            expected_root = (run_dir / SMOKE_RUNS_DIRNAME).resolve()
            self.assertEqual(first.parent, expected_root)
            self.assertEqual(second.parent, expected_root)
            self.assertNotEqual(first, second)
            self.assertTrue(first.is_dir())
            self.assertTrue(second.is_dir())
            report = resolve_report_path(second, 'report.json')
            self.assertEqual(report.parent, second)

    def test_dangerous_artifact_and_report_paths_are_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_dir:
            base = Path(temporary_dir)
            run_dir = base / 'run'
            run_dir.mkdir()
            output_dir = run_dir / 'backend_outputs'
            output_dir.mkdir()
            config_path = output_dir / 'backend_runtime_config.json'
            config_path.write_text('{}', encoding='utf-8')
            outside = base / 'outside'
            with self.assertRaisesRegex(ValueError, 'fresh direct child'):
                create_fresh_artifact_dir(
                    run_dir,
                    outside,
                    config_path=config_path,
                    output_dir=output_dir,
                )
            with self.assertRaisesRegex(ValueError, 'fresh direct child'):
                create_fresh_artifact_dir(
                    run_dir,
                    run_dir,
                    config_path=config_path,
                    output_dir=output_dir,
                )
            smoke_root = run_dir / SMOKE_RUNS_DIRNAME
            output_overlap = smoke_root / 'output_overlap'
            output_overlap.mkdir()
            with self.assertRaisesRegex(ValueError, 'overlaps the backend output'):
                create_fresh_artifact_dir(
                    run_dir,
                    output_overlap,
                    config_path=config_path,
                    output_dir=output_overlap,
                )
            config_overlap = smoke_root / 'config_overlap'
            config_overlap.write_text('{}', encoding='utf-8')
            with self.assertRaisesRegex(ValueError, 'protected run/config'):
                create_fresh_artifact_dir(
                    run_dir,
                    config_overlap,
                    config_path=config_overlap,
                    output_dir=output_dir,
                )
            existing = run_dir / SMOKE_RUNS_DIRNAME / 'existing'
            existing.parent.mkdir(exist_ok=True)
            existing.mkdir()
            with self.assertRaisesRegex(ValueError, 'must not already exist'):
                create_fresh_artifact_dir(
                    run_dir,
                    existing,
                    config_path=config_path,
                    output_dir=output_dir,
                )
            safe = create_fresh_artifact_dir(
                run_dir,
                token='safe',
                config_path=config_path,
                output_dir=output_dir,
            )
            with self.assertRaisesRegex(ValueError, 'inside the fresh artifact'):
                resolve_report_path(safe, base / 'escaped_report.json')

    def test_runtime_inventory_reconciles_tested_and_explicitly_exempt_controls(self) -> None:
        app = QApplication.instance() or QApplication([])
        root = QWidget()
        layout = QVBoxLayout(root)
        tested_button = QPushButton('Tested')
        exempt_button = QPushButton('Container helper')
        layout.addWidget(tested_button)
        layout.addWidget(exempt_button)
        root.show()
        app.processEvents()

        inventory = ControlInventory()
        inventory.add('unit.tested', 'unit', 'button', 'Tested')
        inventory.covered('unit.tested', 'Clicked and verified in the unit fixture.')
        reconciler = RuntimeControlReconciler()
        reconciler.observe(
            root,
            {tested_button: 'unit.tested'},
            surface='unit_fixture',
            explicit_exemptions={exempt_button: 'Fixture-only helper with no product action.'},
        )
        report = reconciler.report(inventory.report())
        self.assertTrue(report['fully_reconciled'])
        self.assertEqual(report['unreconciled'], [])
        root.close()
        root.deleteLater()
        app.processEvents()

    def test_runtime_inventory_flags_unmapped_interactive_widget(self) -> None:
        app = QApplication.instance() or QApplication([])
        root = QWidget()
        button = QPushButton('Unmapped', root)
        root.show()
        button.show()
        app.processEvents()
        reconciler = RuntimeControlReconciler()
        reconciler.observe(root, {}, surface='unknown_fixture')
        report = reconciler.report({'items': []})
        self.assertFalse(report['fully_reconciled'])
        self.assertEqual(len(report['unreconciled']), 1)
        root.close()
        root.deleteLater()
        app.processEvents()

    def test_runtime_ids_disambiguate_labels_that_only_differ_after_truncation(self) -> None:
        app = QApplication.instance() or QApplication([])
        root = QWidget()
        layout = QVBoxLayout(root)
        shared_prefix = 'E:/' + ('very_long_runtime_path/' * 5)
        first = QLineEdit(shared_prefix + 'first.tsv')
        second = QLineEdit(shared_prefix + 'second.tsv')
        layout.addWidget(first)
        layout.addWidget(second)
        root.show()
        app.processEvents()

        inventory = ControlInventory()
        mappings = {}
        for control_id, widget in (('unit.first', first), ('unit.second', second)):
            inventory.add(control_id, 'unit', 'line_edit', control_id)
            inventory.covered(control_id, 'Mapped and verified in the collision fixture.')
            mappings[widget] = control_id
        reconciler = RuntimeControlReconciler()
        reconciler.observe(root, mappings, surface='truncated_label_fixture')
        report = reconciler.report(inventory.report())
        line_edit_ids = [
            row['runtime_id']
            for row in report['items']
            if row['object_type'] == 'QLineEdit' and row['disposition'] == 'tested_control'
        ]
        self.assertEqual(len(line_edit_ids), 2)
        self.assertEqual(len(set(line_edit_ids)), 2)
        self.assertEqual(report['duplicate_runtime_ids'], [])
        self.assertTrue(report['fully_reconciled'])
        root.close()
        root.deleteLater()
        app.processEvents()

    def test_nested_editable_combo_implementation_children_resolve_to_mapped_combo(self) -> None:
        app = QApplication.instance() or QApplication([])
        root = QWidget()
        layout = QVBoxLayout(root)
        combo = QComboBox()
        combo.setEditable(True)
        combo.addItem('Oryza sativa')
        combo.lineEdit().setClearButtonEnabled(True)
        combo.setCurrentText('Oryza sativa')
        layout.addWidget(combo)
        root.show()
        app.processEvents()

        inventory = ControlInventory()
        inventory.add('unit.species', 'unit', 'combo_box', 'Species')
        inventory.covered('unit.species', 'Typed and selected the species in the unit fixture.')
        reconciler = RuntimeControlReconciler()
        reconciler.observe(root, {combo: 'unit.species'}, surface='editable_combo_fixture')
        report = reconciler.report(inventory.report())
        implementation_rows = [
            row
            for row in report['items']
            if row['object_type'] in {'QAction', 'QLineEdit', 'QToolButton'}
        ]
        self.assertTrue(implementation_rows)
        self.assertTrue(
            all(row['disposition'] == 'exempt_implementation_child' for row in implementation_rows)
        )
        self.assertTrue(report['fully_reconciled'])
        root.close()
        root.deleteLater()
        app.processEvents()

    def test_toolbar_container_exemptions_do_not_hide_embedded_product_control(self) -> None:
        app = QApplication.instance() or QApplication([])
        window = QMainWindow()
        toolbar = QToolBar('Qualification Workflow')
        window.addToolBar(toolbar)
        command_action = toolbar.addAction('Real command')
        command_button = toolbar.widgetForAction(command_action)
        toolbar.addWidget(QWidget())
        rogue_button = QPushButton('Rogue embedded product action')
        toolbar.addWidget(rogue_button)
        window.resize(1200, 300)
        window.show()
        app.processEvents()

        inventory = ControlInventory()
        inventory.add('unit.command', 'unit', 'button', 'Real command')
        inventory.covered('unit.command', 'Triggered and verified in the toolbar fixture.')
        mappings = {command_action: 'unit.command'}
        if isinstance(command_button, QToolButton):
            mappings[command_button] = 'unit.command'
        reconciler = RuntimeControlReconciler()
        reconciler.observe(window, mappings, surface='toolbar_fixture')
        report = reconciler.report(inventory.report())
        container_rows = [
            row for row in report['items'] if row['object_type'] == QWidgetAction.__name__
        ]
        rogue_rows = [
            row for row in report['items'] if row['label'] == 'Rogue embedded product action'
        ]
        self.assertTrue(container_rows)
        self.assertTrue(all(row['disposition'] == 'exempt_standard_qt' for row in container_rows))
        self.assertEqual(len(rogue_rows), 1)
        self.assertEqual(rogue_rows[0]['disposition'], 'unreconciled')
        self.assertFalse(report['fully_reconciled'])
        window.close()
        window.deleteLater()
        app.processEvents()

    def test_mapped_splitter_does_not_hide_rogue_product_button(self) -> None:
        app = QApplication.instance() or QApplication([])
        root = QWidget()
        layout = QVBoxLayout(root)
        splitter = QSplitter(Qt.Horizontal)
        rogue_button = QPushButton('Rogue product action')
        splitter.addWidget(rogue_button)
        splitter.addWidget(QWidget())
        layout.addWidget(splitter)
        root.show()
        app.processEvents()

        inventory = ControlInventory()
        inventory.add('unit.splitter', 'unit', 'splitter', 'Mapped splitter')
        inventory.covered('unit.splitter', 'Moved and restored in the unit fixture.')
        reconciler = RuntimeControlReconciler()
        reconciler.observe(root, {splitter: 'unit.splitter'}, surface='rogue_splitter_fixture')
        report = reconciler.report(inventory.report())
        rogue_rows = [row for row in report['items'] if row['label'] == 'Rogue product action']
        self.assertEqual(len(rogue_rows), 1)
        self.assertEqual(rogue_rows[0]['disposition'], 'unreconciled')
        self.assertFalse(report['fully_reconciled'])
        root.close()
        root.deleteLater()
        app.processEvents()

    def test_splitter_exercise_moves_away_from_first_pane_minimum_and_restores(self) -> None:
        app = QApplication.instance() or QApplication([])
        splitter = QSplitter(Qt.Vertical)
        first = QWidget()
        second = QWidget()
        first.setMinimumHeight(120)
        second.setMinimumHeight(40)
        splitter.addWidget(first)
        splitter.addWidget(second)
        splitter.resize(500, 500)
        splitter.show()
        app.processEvents()
        splitter.setSizes([120, 376])
        app.processEvents()

        original = splitter.sizes()
        self.assertEqual(original[0], 120)
        naive_delta = max(6, int(sum(original) * 0.015))
        splitter.setSizes([original[0] - naive_delta, original[1] + naive_delta])
        app.processEvents()
        self.assertEqual(splitter.sizes(), original)

        allocation = exercise_splitter_allocation(splitter)
        self.assertNotEqual(allocation['exercised'], original)
        self.assertGreater(allocation['exercised'][0], original[0])
        self.assertEqual(allocation['restored'], original)
        self.assertEqual(splitter.sizes(), original)
        splitter.close()
        splitter.deleteLater()
        app.processEvents()

    def test_splitter_exercise_moves_away_from_second_pane_minimum_and_restores(self) -> None:
        app = QApplication.instance() or QApplication([])
        splitter = QSplitter(Qt.Horizontal)
        first = QWidget()
        second = QWidget()
        first.setMinimumWidth(40)
        second.setMinimumWidth(120)
        splitter.addWidget(first)
        splitter.addWidget(second)
        splitter.resize(500, 400)
        splitter.show()
        app.processEvents()
        splitter.setSizes([376, 120])
        app.processEvents()

        original = splitter.sizes()
        self.assertEqual(original[1], 120)
        allocation = exercise_splitter_allocation(splitter)
        self.assertNotEqual(allocation['exercised'], original)
        self.assertLess(allocation['exercised'][0], original[0])
        self.assertEqual(allocation['restored'], original)
        self.assertEqual(splitter.sizes(), original)
        splitter.close()
        splitter.deleteLater()
        app.processEvents()

    def test_visible_disabled_control_is_enumerated_and_requires_reason(self) -> None:
        app = QApplication.instance() or QApplication([])
        root = QWidget()
        layout = QVBoxLayout(root)
        disabled_button = QPushButton('Disabled action')
        disabled_button.setEnabled(False)
        layout.addWidget(disabled_button)
        root.show()
        app.processEvents()

        unreconciled = RuntimeControlReconciler()
        unreconciled.observe(root, {}, surface='disabled_fixture')
        report = unreconciled.report({'items': []})
        row = next(item for item in report['items'] if item['label'] == 'Disabled action')
        self.assertTrue(row['observed_disabled'])
        self.assertIn(row['runtime_id'], report['disabled_controls'])
        self.assertEqual(row['disposition'], 'unreconciled')

        blank_reason = RuntimeControlReconciler()
        blank_reason.observe(
            root,
            {},
            surface='disabled_blank_reason_fixture',
            explicit_exemptions={disabled_button: ''},
        )
        self.assertFalse(blank_reason.report({'items': []})['fully_reconciled'])

        explicit = RuntimeControlReconciler()
        explicit.observe(
            root,
            {},
            surface='disabled_explicit_fixture',
            explicit_exemptions={disabled_button: 'Unavailable until a project is loaded.'},
        )
        explicit_report = explicit.report({'items': []})
        explicit_row = next(item for item in explicit_report['items'] if item['label'] == 'Disabled action')
        self.assertEqual(explicit_row['disposition'], 'exempt_explicit')
        self.assertEqual(explicit_row['reason'], 'Unavailable until a project is loaded.')
        self.assertTrue(explicit_report['fully_reconciled'])
        root.close()
        root.deleteLater()
        app.processEvents()

    def test_plain_slider_is_not_blanket_exempt_but_scrollbar_is(self) -> None:
        app = QApplication.instance() or QApplication([])
        root = QWidget()
        layout = QVBoxLayout(root)
        slider = QSlider(Qt.Horizontal)
        slider.setObjectName('ProductThresholdSlider')
        scrollbar = QScrollBar(Qt.Horizontal)
        layout.addWidget(slider)
        layout.addWidget(scrollbar)
        root.show()
        app.processEvents()

        reconciler = RuntimeControlReconciler()
        reconciler.observe(root, {}, surface='slider_fixture')
        report = reconciler.report({'items': []})
        slider_row = next(item for item in report['items'] if item['object_type'] == 'QSlider')
        scrollbar_row = next(item for item in report['items'] if item['object_type'] == 'QScrollBar')
        self.assertEqual(slider_row['disposition'], 'unreconciled')
        self.assertEqual(scrollbar_row['disposition'], 'exempt_standard_qt')
        self.assertFalse(report['fully_reconciled'])
        root.close()
        root.deleteLater()
        app.processEvents()

    def test_opaque_search_candidates_are_unique_and_naturally_sorted(self) -> None:
        candidates = ordered_feature_search_candidates(
            [
                'feature10',
                'feature2',
                'feature1',
                'RMP10',
                'RMP2',
                'M0032-p',
                'A_B',
                'A-2',
                'feature2',
                '',
                None,
            ]
        )
        self.assertEqual(
            candidates,
            ['A-2', 'A_B', 'feature1', 'feature2', 'feature10', 'M0032-p', 'RMP2', 'RMP10'],
        )
        self.assertEqual(
            sorted(candidates, key=feature_id_natural_sort_key),
            candidates,
        )

    def test_spectrum_range_change_helper_distinguishes_zoom_and_reset(self) -> None:
        self.assertTrue(ranges_materially_differ((100.0, 500.0), (150.0, 400.0)))
        self.assertFalse(ranges_materially_differ((100.0, 500.0), (100.0, 500.0)))
        self.assertTrue(ranges_materially_differ((100.0, 500.0), None))
        self.assertFalse(ranges_materially_differ(None, None))

    def test_alternate_config_helpers_choose_changed_persistable_values(self) -> None:
        app = QApplication.instance() or QApplication([])
        spin = QSpinBox()
        spin.setRange(0, 2)
        spin.setValue(1)
        numeric = alternate_numeric_value(spin)
        self.assertNotEqual(numeric, spin.value())
        spin.setValue(numeric)
        self.assertTrue(config_values_equal(spin.value(), numeric))

        combo = QComboBox()
        combo.addItem('First', 'first')
        combo.addItem('Second', 'second')
        combo.setCurrentIndex(0)
        alternate_index = alternate_combo_index(combo)
        self.assertEqual(alternate_index, 1)
        combo.setCurrentIndex(alternate_index)
        self.assertEqual(combo.currentData(), 'second')
        app.processEvents()

    def test_hash_helper_detects_persisted_file_change(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_dir:
            path = Path(temporary_dir) / 'archive.mnqproj'
            path.write_bytes(b'first archive')
            first = sha256_file(path)
            self.assertEqual(first, hashlib.sha256(b'first archive').hexdigest().upper())
            path.write_bytes(b'second archive')
            self.assertNotEqual(first, sha256_file(path))

    def test_uncooperative_thread_is_force_stopped_and_reported(self) -> None:
        class FakeThread:
            def __init__(self) -> None:
                self.running = True
                self.interrupted = False
                self.quit_requested = False
                self.terminated = False

            def isRunning(self) -> bool:
                return self.running

            def objectName(self) -> str:
                return 'FakeWorker'

            def requestInterruption(self) -> None:
                self.interrupted = True

            def quit(self) -> None:
                self.quit_requested = True

            def terminate(self) -> None:
                self.terminated = True

            def wait(self, _milliseconds: int | None = None) -> bool:
                if self.terminated:
                    self.running = False
                    return True
                return False

        thread = FakeThread()
        outcomes = force_stop_uncooperative_threads([thread], soft_wait_ms=1, hard_wait_ms=1)
        self.assertTrue(thread.interrupted)
        self.assertTrue(thread.quit_requested)
        self.assertTrue(thread.terminated)
        self.assertFalse(thread.isRunning())
        self.assertEqual(len(outcomes), 1)
        self.assertTrue(outcomes[0]['forced_termination'])
        self.assertTrue(outcomes[0]['stopped'])

    def test_focused_scope_requires_real_strict_subnetwork(self) -> None:
        self.assertTrue(proper_focused_scope({'10', '11'}, 10, '10'))
        self.assertFalse(proper_focused_scope({'10'}, 10, '10'))
        self.assertFalse(proper_focused_scope({str(value) for value in range(10)}, 10))
        self.assertFalse(proper_focused_scope({'10', '11'}, 10, '99'))

    def test_parser_supports_short_contract_argument_aliases(self) -> None:
        args = build_parser().parse_args(
            [
                '--run-dir',
                'run',
                '--config',
                'config.json',
                '--output',
                'backend',
                '--artifact',
                'artifacts',
            ]
        )
        self.assertEqual(args.run_dir, 'run')
        self.assertEqual(args.config_path, 'config.json')
        self.assertEqual(args.output_dir, 'backend')
        self.assertEqual(args.artifact_dir, 'artifacts')

    def test_parser_requires_explicit_completed_run(self) -> None:
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            build_parser().parse_args([])


if __name__ == '__main__':
    unittest.main()
