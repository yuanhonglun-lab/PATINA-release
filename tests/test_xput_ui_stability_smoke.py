from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from tools.xput_ui_stability_smoke import (
    RunNotReady,
    _parse_layouts,
    _percentile,
    build_parser,
    discover_config_path,
)


class XputUiStabilitySmokeToolTests(unittest.TestCase):
    def test_run_directory_must_be_selected_explicitly(self) -> None:
        run_action = next(
            action for action in build_parser()._actions if action.dest == 'run_dir'
        )
        self.assertTrue(run_action.required)
        self.assertIsNone(run_action.default)

    def test_config_discovery_prefers_completed_backend_output_location(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_dir:
            run_dir = Path(temporary_dir)
            config_path = run_dir / 'backend_outputs' / 'backend_runtime_config.json'
            config_path.parent.mkdir(parents=True)
            config_path.write_text(json.dumps({'OUTPUT_DIR': str(config_path.parent)}), encoding='utf-8')

            self.assertEqual(discover_config_path(run_dir), config_path.resolve())

    def test_config_discovery_fails_clearly_when_run_is_not_ready(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_dir:
            with self.assertRaisesRegex(RunNotReady, 'Finish the backend run'):
                discover_config_path(Path(temporary_dir))

    def test_requested_layouts_are_normalized_and_deduplicated(self) -> None:
        self.assertEqual(
            _parse_layouts('Circular, Cytoscape layout, Circular'),
            ['Circular', 'Cytoscape'],
        )

    def test_percentile_matches_interaction_metric_convention(self) -> None:
        values = list(range(1, 41))
        self.assertEqual(_percentile(values, 0.50), 21.0)
        self.assertEqual(_percentile(values, 0.95), 39.0)
        self.assertEqual(_percentile([], 0.95), 0.0)


if __name__ == '__main__':
    unittest.main()
