from __future__ import annotations

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import mock

from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QLabel

from iterative_annotation_studio.backend_contract import build_default_project_config
from iterative_annotation_studio.dialogs.project_config_dialog import ProjectConfigDialog
from iterative_annotation_studio.services.species_catalog import get_species_catalog
from tests.test_species_catalog import write_registry


class SpeciesPriorUiTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self) -> None:
        get_species_catalog.cache_clear()
        self.temporary_directory = TemporaryDirectory()
        self.registry_path = Path(self.temporary_directory.name) / 'species_registry.tsv'
        write_registry(self.registry_path)

    def tearDown(self) -> None:
        get_species_catalog.cache_clear()
        self.temporary_directory.cleanup()

    def _config(self, strategy: str = 'plant_wide_soft') -> dict:
        config = build_default_project_config()
        config['SPECIES_PRIOR_STRATEGY'] = strategy
        config['SPECIES_PRIOR_REGISTRY_PATH'] = str(self.registry_path)
        return config

    def test_species_prior_is_the_first_qualification_group_and_defaults_safe(self) -> None:
        dialog = ProjectConfigDialog(config=self._config())
        qualification_page = dialog.species_prior_group.parentWidget()

        self.assertIs(qualification_page.layout().itemAt(0).widget(), dialog.species_prior_group)
        self.assertEqual(dialog.species_prior_group.title(), 'Species Prior')
        self.assertEqual(dialog.species_strategy.currentData(), 'plant_wide_soft')
        self.assertFalse(dialog.species_search.isEnabled())
        visible_copy = ' '.join(label.text() for label in dialog.species_prior_group.findChildren(QLabel))
        self.assertIn('never exclude', visible_copy)
        dialog.close()

    def test_fuzzy_selection_persists_canonical_taxonomy_and_provenance(self) -> None:
        dialog = ProjectConfigDialog(config=self._config('plant_target_soft'))
        self.assertTrue(dialog.species_search.isEnabled())

        dialog._on_species_query_changed('Orysa satifa')
        self.assertGreater(dialog.species_search.count(), 0)
        dialog.species_search.setCurrentIndex(0)
        self.app.processEvents()
        values = dialog.values()

        self.assertEqual(values['SPECIES_PRIOR_STRATEGY'], 'plant_target_soft')
        self.assertEqual(values['SPECIES_PRIOR_TARGET_NAME'], 'Oryza sativa')
        self.assertEqual(values['SPECIES_PRIOR_TARGET_TAXON_ID'], 'wfo-rice')
        self.assertEqual(values['SPECIES_PRIOR_TARGET_FAMILY'], 'Poaceae')
        self.assertEqual(values['SPECIES_PRIOR_TARGET_UNIQUE_COMPOUNDS'], 2373)
        self.assertEqual(values['SPECIES_PRIOR_TARGET_SOURCE_DBS'], 'pcmd_occurrence;pmn17_occurrence')
        self.assertIn('2,373 reported compounds', dialog.species_summary.text())
        dialog.close()

    def test_saved_target_is_resolved_back_to_the_current_registry_record(self) -> None:
        config = self._config('plant_target_soft')
        config.update(
            {
                'SPECIES_PRIOR_TARGET_NAME': 'stale display name',
                'SPECIES_PRIOR_TARGET_TAXON_ID': 'wfo-rice',
                'SPECIES_PRIOR_TARGET_UNIQUE_COMPOUNDS': 1,
            }
        )
        dialog = ProjectConfigDialog(config=config)

        self.assertEqual(dialog._selected_species.scientific_name, 'Oryza sativa')
        self.assertEqual(dialog.values()['SPECIES_PRIOR_TARGET_UNIQUE_COMPOUNDS'], 2373)
        dialog.close()

    def test_missing_saved_registry_uses_launcher_environment_fallback(self) -> None:
        config = self._config('plant_target_soft')
        config['SPECIES_PRIOR_REGISTRY_PATH'] = str(Path(self.temporary_directory.name) / 'moved.tsv')
        with mock.patch.dict('os.environ', {'IAS_SPECIES_REGISTRY_PATH': str(self.registry_path)}):
            dialog = ProjectConfigDialog(config=config)

        self.assertTrue(dialog.species_catalog.available)
        self.assertEqual(dialog.species_catalog.registry_path, self.registry_path)
        dialog.close()

    def test_species_query_accepts_continuous_typing_without_popup_focus_theft(self) -> None:
        dialog = ProjectConfigDialog(config=self._config('plant_target_soft'))
        dialog.show()
        self.app.processEvents()
        editor = dialog.species_search.lineEdit()
        editor.clear()
        editor.setFocus()
        self.app.processEvents()

        expected = ''
        for character in 'Oryza sativa':
            expected += character
            QTest.keyClicks(editor, character)
            self.app.processEvents()
            self.assertEqual(editor.text(), expected)

        self.assertEqual(editor.text(), 'Oryza sativa')
        self.assertTrue(editor.hasFocus() or dialog.species_search.hasFocus())
        self.assertFalse(dialog.species_search.view().isVisible())
        records = [dialog.species_search.itemData(index) for index in range(dialog.species_search.count())]
        target_index = next(
            index for index, record in enumerate(records)
            if getattr(record, 'scientific_name', '') == 'Oryza sativa'
        )
        dialog.species_search.setCurrentIndex(target_index)
        self.app.processEvents()
        self.assertEqual(dialog.values()['SPECIES_PRIOR_TARGET_NAME'], 'Oryza sativa')
        dialog.close()

    def test_runtime_controls_use_full_width_compact_columns(self) -> None:
        dialog = ProjectConfigDialog(config=self._config())
        dialog.tabs.setCurrentIndex(2)
        dialog.show()
        self.app.processEvents()

        self.assertGreater(dialog.runtime_group.width(), 800)
        self.assertGreater(dialog.output_dir.width(), 700)
        controls = (dialog.max_iterations, dialog.num_processes, dialog.pathway_depth)
        self.assertEqual(len({control.y() for control in controls}), 1)
        self.assertTrue(all(control.width() > 240 for control in controls))
        positions = [control.parentWidget().x() for control in controls]
        self.assertLess(positions[0], positions[1])
        self.assertLess(positions[1], positions[2])
        dialog.close()


if __name__ == '__main__':
    unittest.main()
