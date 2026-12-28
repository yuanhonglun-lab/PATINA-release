from __future__ import annotations

import os
import py_compile
import tempfile
import unittest
from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication

from iterative_annotation_studio.main_window import MainWindow
from iterative_annotation_studio import APP_NAME, APP_ORG, APP_VERSION
from iterative_annotation_studio.models.network_models import NodeData
from iterative_annotation_studio.services.pipeline_runner import PipelineRunner
from iterative_annotation_studio.feature_ids import DEFAULT_SPECTRUM_KEY
from iterative_annotation_studio.state import AppState
from iterative_annotation_studio.widgets.workbench import CandidateTablePanel, FeatureListPanel


@dataclass
class _BackendConfigStub:
    MGF_PATH: str = ''
    SEED_PATH: str = ''
    NETWORK_PATH: str = ''
    RESOLVED_NETWORK_PATH: str = ''
    PUBCHEM_MAP_PATH: str = ''
    PATHWAY_PATH: str = ''
    MSP_PATH: str = ''
    NETWORK_BUILDER_SCRIPT: str = ''
    RERANKER_MODEL_PATH: str = ''
    PRPN_D_CANDIDATE_EDGE_PATH: str = ''
    EVAL_UNKNOWN_IDS_PATH: str = ''
    PMD_DB_DIR: str = ''
    PMD_COMPOUND_ID_MAP_PATH: str = ''
    FLASH_INDEX_PATH: str = ''
    FLASH_METADATA_HDF5_PATH: str = ''
    FLASH_GROUP_INDEX_PATH: str = ''
    OUTPUT_DIR: str = ''
    USE_FLASH_HDF5_LIBRARY: bool = False
    PMD_AUTO_USE_RELEASE_REACTION_EDGE: bool = False
    AUTO_ACCEPT_MARGIN_GROUP_BY: str = 'compound_id'
    RERANKER_GROUP_BY: str = 'compound_id'


class _DataLoaderStub:
    @staticmethod
    def resolve_pmd_db_dir(*_args) -> str:
        return ''


class ProjectRelativeBackendConfigTests(unittest.TestCase):
    def test_all_portable_backend_inputs_resolve_from_project_directory(self) -> None:
        runner = PipelineRunner()
        backend = SimpleNamespace(Config=_BackendConfigStub, DataLoader=_DataLoaderStub)
        with tempfile.TemporaryDirectory() as temp_dir:
            project_dir = Path(temp_dir)
            relative_files = {
                'MGF_PATH': 'inputs/query.mgf',
                'SEED_PATH': 'inputs/seeds.tsv',
                'NETWORK_PATH': 'inputs/network.tsv',
                'RESOLVED_NETWORK_PATH': 'inputs/resolved-network.tsv',
                'PUBCHEM_MAP_PATH': 'inputs/pubchem.tsv',
                'PATHWAY_PATH': 'inputs/pathway.tsv',
                'MSP_PATH': 'inputs/library.msp',
                'NETWORK_BUILDER_SCRIPT': 'tools/build-network.py',
                'RERANKER_MODEL_PATH': 'models/reranker.joblib',
                'PRPN_D_CANDIDATE_EDGE_PATH': 'inputs/prpn-d.tsv',
                'EVAL_UNKNOWN_IDS_PATH': 'inputs/eval-ids.tsv',
                'PMD_COMPOUND_ID_MAP_PATH': 'pmd/compound-map.tsv',
                'FLASH_INDEX_PATH': 'flash/library.index',
                'FLASH_METADATA_HDF5_PATH': 'flash/metadata.h5',
                'FLASH_GROUP_INDEX_PATH': 'flash/groups.tsv',
            }
            for relative_path in relative_files.values():
                path = project_dir / relative_path
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text('test fixture\n', encoding='utf-8')
            pmd_dir = project_dir / 'pmd'
            pmd_dir.mkdir(exist_ok=True)

            config = {
                **relative_files,
                'PMD_DB_DIR': 'pmd',
                'OUTPUT_DIR': 'outputs/run-1',
                'USE_FLASH_HDF5_LIBRARY': True,
            }
            with mock.patch.object(runner, '_load_backend', return_value=backend):
                resolved = runner._build_backend_config(config, project_dir)

            for key, relative_path in relative_files.items():
                if key in {'NETWORK_PATH', 'RESOLVED_NETWORK_PATH'}:
                    continue
                expected = (project_dir / relative_path).resolve()
                self.assertEqual(Path(getattr(resolved, key)), expected, key)
            self.assertEqual(
                Path(resolved.NETWORK_PATH),
                (project_dir / relative_files['RESOLVED_NETWORK_PATH']).resolve(),
            )
            self.assertEqual(Path(resolved.PMD_DB_DIR), pmd_dir.resolve())
            self.assertEqual(Path(resolved.OUTPUT_DIR), project_dir / 'outputs/run-1')
            self.assertTrue(resolved.USE_FLASH_HDF5_LIBRARY)


class ProductionSpectrumRegressionTests(unittest.TestCase):
    def test_production_spectrum_defaults_never_fabricate_peaks(self) -> None:
        runner = PipelineRunner()
        library = runner._build_spectrum_library(['F001', 'F002'])

        for feature_id in (DEFAULT_SPECTRUM_KEY, 'F001', 'F002'):
            bundle = library[feature_id]
            self.assertEqual(bundle['query'], [], feature_id)
            self.assertEqual(bundle['simulated'], [], feature_id)
            self.assertEqual(bundle['seed'], [], feature_id)

        production_state = AppState(with_demo_graph=False)
        default_bundle = production_state.spectrum_library.get(DEFAULT_SPECTRUM_KEY, {})
        for spectrum_role in ('query', 'simulated', 'seed'):
            self.assertEqual(default_bundle.get(spectrum_role, []), [], spectrum_role)

    def test_only_real_runtime_spectra_are_copied_into_the_library(self) -> None:
        runner = PipelineRunner()
        runner.runtime_query_spectra['F001'] = [(101.1, 50.0), (202.2, 100.0)]
        runner.runtime_library_spectra['PMD000001'] = [(88.0, 25.0)]
        runner.runtime_seed_ids.add('F001')

        library = runner._build_spectrum_library(['F001', 'F002'], {'F001': 'PMD000001'})

        self.assertEqual(library['F001']['query'], [(101.1, 50.0), (202.2, 100.0)])
        self.assertEqual(library['F001']['seed'], library['F001']['query'])
        self.assertEqual(library['F001']['simulated'], [(88.0, 25.0)])
        self.assertEqual(library['F002'], {'query': [], 'simulated': [], 'seed': []})


class UiInteractionRegressionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.app = QApplication.instance() or QApplication([])

    def test_patina_window_identity_and_about_action(self) -> None:
        window = MainWindow()
        try:
            self.assertEqual(APP_NAME, 'PATINA 1.0.0')
            self.assertEqual(APP_ORG, 'PATINA')
            self.assertEqual(APP_VERSION, '1.0.0')
            self.assertTrue(window.windowTitle().endswith('PATINA 1.0.0'))
            self.assertIn(
                'About PATINA',
                {action.text() for action in window.help_menu.actions()},
            )
        finally:
            window.close()
            window.deleteLater()
            self.app.processEvents()

    def test_feature_status_and_candidate_source_are_human_readable(self) -> None:
        state = AppState(with_demo_graph=True, apply_default_layout=False)
        feature_panel = FeatureListPanel()
        candidate_panel = CandidateTablePanel()
        try:
            feature_panel.sync_from_state(state)
            statuses = {
                feature_panel.table.item(row, 3).text()
                for row in range(feature_panel.table.rowCount())
            }
            self.assertIn('Accepted', statuses)
            self.assertIn('Provisional', statuses)
            self.assertIn('Unreviewed', statuses)

            state.active_node_id = '1032'
            state.candidate_profiles_by_signal['1032'] = [
                {
                    'rank': 1,
                    'candidate_id': 'PMD000001',
                    'display_name': 'Quercetin 3-O-glucoside',
                    'final_score': 0.91,
                    'candidate_source_type': 'direct_or_prpn_supported',
                }
            ]
            candidate_panel.sync_from_state(state)
            source_text = candidate_panel.table.item(0, 3).text()
            self.assertEqual(source_text, 'Direct Or PRPN Supported')
            self.assertNotIn('_', source_text)
        finally:
            feature_panel.deleteLater()
            candidate_panel.deleteLater()
            self.app.processEvents()

    def test_feature_table_header_sorts_typed_columns_in_both_directions(self) -> None:
        state = AppState(with_demo_graph=False)

        def node(node_id: str, mz: float, rt: float, status: str) -> NodeData:
            return NodeData(
                node_id,
                node_id,
                mz,
                rt,
                1.0,
                '',
                status,
                '',
                0.0,
                0.0,
                0.0,
                'unknown',
            )

        state.nodes = {
            item.node_id: item
            for item in (
                node('RMP10', 10.0, 5.0, 'unknown'),
                node('001', 50.0, 4.0, 'preliminary'),
                node('M0032-p', 100.0, 3.0, 'conflict'),
                node('RMP2', 200.0, 2.0, 'preliminary'),
                node('1', 500.0, 1.0, 'confirmed'),
            )
        }
        state.active_node_id = 'RMP10'
        panel = FeatureListPanel()
        try:
            panel.sync_from_state(state)
            header = panel.table.horizontalHeader()
            self.assertTrue(header.sectionsClickable())

            def ordered_ids() -> list[str]:
                return [
                    str(panel.table.item(row, 0).data(Qt.UserRole))
                    for row in range(panel.table.rowCount())
                ]

            header.sectionClicked.emit(0)
            self.assertEqual(
                ordered_ids(),
                ['1', '001', 'M0032-p', 'RMP2', 'RMP10'],
            )
            header.sectionClicked.emit(0)
            self.assertEqual(
                ordered_ids(),
                ['RMP10', 'RMP2', 'M0032-p', '001', '1'],
            )

            header.sectionClicked.emit(1)
            self.assertEqual(ordered_ids(), ['RMP10', '001', 'M0032-p', 'RMP2', '1'])
            header.sectionClicked.emit(1)
            self.assertEqual(ordered_ids(), ['1', 'RMP2', 'M0032-p', '001', 'RMP10'])

            header.sectionClicked.emit(2)
            self.assertEqual(ordered_ids(), ['1', 'RMP2', 'M0032-p', '001', 'RMP10'])
            header.sectionClicked.emit(2)
            self.assertEqual(ordered_ids(), ['RMP10', '001', 'M0032-p', 'RMP2', '1'])

            header.sectionClicked.emit(3)
            self.assertEqual(
                [panel.table.item(row, 3).text() for row in range(panel.table.rowCount())],
                ['Accepted', 'Provisional', 'Provisional', 'Rejected / conflict', 'Unreviewed'],
            )
            header.sectionClicked.emit(3)
            self.assertEqual(
                [panel.table.item(row, 3).text() for row in range(panel.table.rowCount())],
                ['Unreviewed', 'Rejected / conflict', 'Provisional', 'Provisional', 'Accepted'],
            )
        finally:
            panel.deleteLater()
            self.app.processEvents()

    def test_feature_sort_preserves_selection_update_and_filter_binding(self) -> None:
        state = AppState(with_demo_graph=True, apply_default_layout=False)
        state.active_node_id = '2044'
        panel = FeatureListPanel()
        activated: list[str] = []
        panel.featureActivated.connect(activated.append)
        try:
            panel.sync_from_state(state)
            panel.table.horizontalHeader().sectionClicked.emit(1)
            panel.select_feature('2044')
            selected_item = panel.table.item(panel.table.currentRow(), 0)
            self.assertEqual(selected_item.data(Qt.UserRole), '2044')
            self.assertEqual(
                panel.table.currentRow(),
                panel._row_by_id['2044'],
            )

            state.nodes['2044'].mz = 1.0
            panel.update_feature('2044')
            self.assertEqual(panel._row_by_id['2044'], 0)
            self.assertEqual(
                panel.table.item(0, 0).data(Qt.UserRole),
                '2044',
            )

            panel.search.setText('2044')
            panel._apply_filters()
            visible_ids = [
                panel.table.item(row, 0).data(Qt.UserRole)
                for row in range(panel.table.rowCount())
                if not panel.table.isRowHidden(row)
            ]
            self.assertEqual(visible_ids, ['2044'])

            panel.table.setCurrentCell(panel._row_by_id['2044'], 0)
            self.assertTrue(not activated or activated[-1] == '2044')
        finally:
            panel.deleteLater()
            self.app.processEvents()

    def test_real_feature_selection_does_not_rebuild_the_network_scene(self) -> None:
        window = MainWindow()
        try:
            state = AppState(with_demo_graph=True, apply_default_layout=False)
            window.state = state
            window.scene.state = state
            window._refresh_all()
            self.app.processEvents()

            with mock.patch.object(window.scene, 'refresh') as full_refresh:
                window.on_node_activated('2044')
                self.app.processEvents()

            full_refresh.assert_not_called()
            self.assertEqual(window.state.active_node_id, '2044')
            self.assertEqual(window.state.selected_nodes, {'2044'})
            self.assertEqual(window.feature_panel.table.currentRow(), window.feature_panel._row_by_id['2044'])
        finally:
            window.close()
            window.deleteLater()
            self.app.processEvents()


class PythonRuntimeSyntaxTests(unittest.TestCase):
    def test_application_and_native_runtime_sources_compile(self) -> None:
        package_root = Path(__file__).resolve().parents[1]
        sources = [
            package_root / 'app.py',
            package_root / 'iterative_annotation_studio' / 'native_runtime.py',
            package_root / 'iterative_annotation_studio' / 'main_window.py',
            package_root / 'iterative_annotation_studio' / 'services' / 'pipeline_runner.py',
        ]
        with tempfile.TemporaryDirectory() as temp_dir:
            for index, source in enumerate(sources):
                py_compile.compile(
                    str(source),
                    cfile=str(Path(temp_dir) / f'{index}.pyc'),
                    doraise=True,
                )


if __name__ == '__main__':
    unittest.main()
