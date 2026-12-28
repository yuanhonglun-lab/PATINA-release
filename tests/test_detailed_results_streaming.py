from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pandas as pd

from iterative_annotation_studio.backend_contract import (
    BackendContractError,
    LATEST_DETAILED_RESULTS_FILENAME,
)
from iterative_annotation_studio.feature_ids import DEFAULT_SPECTRUM_KEY, FeatureIdError
from iterative_annotation_studio.models.network_models import NodeData
from iterative_annotation_studio.services.pipeline_runner import PipelineRunner
from iterative_annotation_studio.state import AppState


def _node(feature_id: str, *, kind: str = 'unknown') -> NodeData:
    return NodeData(
        node_id=feature_id,
        label=feature_id,
        mz=100.0,
        rt=1.0,
        intensity=10.0,
        formula='',
        status='confirmed' if kind == 'seed' else 'unknown',
        annotation='Unassigned',
        x=0.0,
        y=0.0,
        score=0.2,
        kind=kind,
    )


def _candidate_rows() -> list[dict[str, object]]:
    common = {
        'ms1_score': 0.5,
        'rt_score': 0.4,
        'neighbor_score': 0.3,
        'source_seed_id': '9',
        'support_hop': 1,
        'winning_support_records_json': json.dumps([{'source_seed_id': '9'}]),
        'candidate_support_trace_json': json.dumps([{'unknown_id': '1', 'source_seed_id': '9'}]),
        'support_modes_all_json': json.dumps(['direct']),
        'support_seed_ids_all_json': json.dumps(['9']),
        'support_bridges_all_json': '[]',
    }
    return [
        dict(common, iteration=1, unknown_id='1', rank=1, candidate_internal_id='OLD1', candidate_display_name='Old 1', final_score=0.1, ms2_score=0.11),
        dict(common, iteration=2, unknown_id='1', rank=1, candidate_internal_id='NEW1', candidate_display_name='New 1', final_score=0.912345678901, ms2_score=0.81),
        dict(common, iteration=1, unknown_id='2', rank=1, candidate_internal_id='OLD2', candidate_display_name='Old 2', final_score=0.2, ms2_score=0.21),
        dict(common, iteration=3, unknown_id='2', rank=2, candidate_internal_id='NEW2B', candidate_display_name='New 2B', final_score=0.7, ms2_score=0.71),
        dict(common, iteration=3, unknown_id='2', rank=1, candidate_internal_id='NEW2A', candidate_display_name='New 2A', final_score=0.8, ms2_score=0.81),
    ]


def _write_mapping(path: Path) -> None:
    pd.DataFrame([
        {'signal_id': '1', 'annotation_primary_id': 'MAP1', 'annotation_display_name': 'Map 1', 'final_score': 0.9},
        {'signal_id': '2', 'annotation_primary_id': 'MAP2', 'annotation_display_name': 'Map 2', 'final_score': 0.8},
    ]).to_csv(path, index=False)


def _state() -> AppState:
    state = AppState(with_demo_graph=False, apply_default_layout=False)
    state.replace_graph([_node('1'), _node('2'), _node('9', kind='seed')], [], defer_layout=True)
    return state


class DetailedResultsStreamingTests(unittest.TestCase):
    def test_forced_stream_frame_matches_small_and_latest_single_row_drops_history(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            path = Path(temp_dir) / 'detailed.csv'
            pd.DataFrame(_candidate_rows()).to_csv(path, index=False)
            runner = PipelineRunner()
            small, small_col, small_streamed = runner._read_detailed_results_frame(
                path, stream_threshold_bytes=10**9
            )
            streamed, stream_col, was_streamed = runner._read_detailed_results_frame(
                path, stream_threshold_bytes=0, chunksize=2
            )

        self.assertEqual((small_col, stream_col), ('unknown_id', 'unknown_id'))
        self.assertFalse(small_streamed)
        self.assertTrue(was_streamed)
        pd.testing.assert_frame_equal(small, streamed)
        self.assertEqual(small['candidate_internal_id'].tolist(), ['NEW1', 'NEW2B', 'NEW2A'])
        self.assertEqual(float(small.loc[0, 'final_score']).hex(), float(0.912345678901).hex())

    def test_stream_preserves_distinct_text_ids_and_rejects_reserved_ids(self) -> None:
        runner = PipelineRunner()
        with tempfile.TemporaryDirectory() as temp_dir:
            path = Path(temp_dir) / 'collision.csv'
            pd.DataFrame([
                {'iteration': 1, 'unknown_id': 'RMP0001', 'rank': 1, 'final_score': 0.1},
                {'iteration': 2, 'unknown_id': '2', 'rank': 1, 'final_score': 0.2},
                {'iteration': 3, 'unknown_id': '1', 'rank': 1, 'final_score': 0.9},
            ]).to_csv(path, index=False)
            frame, signal_column, streamed = runner._read_detailed_results_frame(
                path,
                stream_threshold_bytes=0,
                chunksize=1,
            )
            self.assertTrue(streamed)
            self.assertEqual(signal_column, 'unknown_id')
            self.assertEqual(set(frame['unknown_id']), {'RMP0001', '2', '1'})

            pd.DataFrame([
                {'iteration': 1, 'unknown_id': DEFAULT_SPECTRUM_KEY, 'rank': 1, 'final_score': 0.1},
            ]).to_csv(path, index=False)
            with self.assertRaises(FeatureIdError):
                runner._read_detailed_results_frame(path, stream_threshold_bytes=0, chunksize=1)

    def test_signal_id_fallback_and_missing_iteration_keep_all_rows(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            path = Path(temp_dir) / 'legacy.csv'
            pd.DataFrame([
                {'signal_id': '1', 'rank': 2, 'final_score': 0.2},
                {'signal_id': '1', 'rank': 1, 'final_score': 0.3},
            ]).to_csv(path, index=False)
            frame, signal_col, _ = PipelineRunner()._read_detailed_results_frame(
                path, stream_threshold_bytes=0, chunksize=1
            )
        self.assertEqual(signal_col, 'signal_id')
        self.assertEqual(len(frame), 2)
        self.assertEqual(frame['signal_id'].tolist(), ['1', '1'])

    def test_sidecar_validation_and_explicit_empty_path_does_not_pick_stale_sibling(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            mapping = root / 'enhanced_mapping_table.csv'
            detailed = root / 'detailed_results_all_iterations.csv'
            sidecar = root / LATEST_DETAILED_RESULTS_FILENAME
            _write_mapping(mapping)
            pd.DataFrame(_candidate_rows()).to_csv(detailed, index=False)
            invalid_sidecar = pd.DataFrame(_candidate_rows()[:2])
            invalid_sidecar.to_csv(sidecar, index=False)
            runner = PipelineRunner()
            with self.assertRaises(BackendContractError):
                runner._read_detailed_results_frame(sidecar, require_latest_only=True)

            state = _state()
            runner.apply_results_to_state(
                state,
                {
                    'mapping_path': str(mapping),
                    'detailed_path': str(detailed),
                    'detailed_latest_path': '',
                    'output_dir': str(root),
                    'summary': {},
                },
                hydrate_runtime=False,
            )
        self.assertEqual([p['candidate_id'] for p in state.candidate_profiles_by_signal['1']], ['NEW1'])

    def test_backend_sidecar_writer_handles_latest_empty_and_no_iteration(self) -> None:
        from iterative_annotation_studio.backends.gork_pipeline_backend import (
            _write_latest_detailed_results_sidecar,
        )

        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            output = _write_latest_detailed_results_sidecar(pd.DataFrame(_candidate_rows()), root)
            latest = pd.read_csv(output)
            self.assertEqual(latest['candidate_internal_id'].tolist(), ['NEW1', 'NEW2B', 'NEW2A'])

            empty = pd.DataFrame(columns=['unknown_id', 'rank', 'final_score'])
            _write_latest_detailed_results_sidecar(empty, root)
            self.assertEqual(pd.read_csv(output).columns.tolist(), empty.columns.tolist())

            no_iteration = pd.DataFrame([
                {'unknown_id': '1', 'rank': 1, 'final_score': 0.4},
                {'unknown_id': '1', 'rank': 2, 'final_score': 0.3},
            ])
            _write_latest_detailed_results_sidecar(no_iteration, root)
            no_iteration_roundtrip = pd.read_csv(output)
            self.assertEqual(no_iteration_roundtrip['unknown_id'].astype(str).tolist(), ['1', '1'])
            self.assertEqual(no_iteration_roundtrip['rank'].tolist(), [1, 2])
            self.assertEqual(no_iteration_roundtrip['final_score'].tolist(), [0.4, 0.3])

    def test_forced_stream_and_small_apply_build_exact_profiles_without_full_width_read(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            mapping = root / 'enhanced_mapping_table.csv'
            detailed = root / 'detailed_results_all_iterations.csv'
            _write_mapping(mapping)
            pd.DataFrame(_candidate_rows()).to_csv(detailed, index=False)
            payload = {
                'mapping_path': str(mapping),
                'detailed_path': str(detailed),
                'detailed_latest_path': '',
                'output_dir': str(root),
                'summary': {},
            }

            small_runner = PipelineRunner()
            small_runner.DETAILED_RESULTS_STREAM_THRESHOLD_BYTES = 10**9
            small_state = _state()
            small_runner.apply_results_to_state(small_state, payload, hydrate_runtime=False)

            stream_runner = PipelineRunner()
            stream_runner.DETAILED_RESULTS_STREAM_THRESHOLD_BYTES = 0
            stream_runner.DETAILED_RESULTS_STREAM_CHUNKSIZE = 2
            stream_state = _state()
            real_read_csv = pd.read_csv
            with patch(
                'iterative_annotation_studio.services.pipeline_runner.pd.read_csv',
                wraps=real_read_csv,
            ) as read_csv:
                stream_runner.apply_results_to_state(stream_state, payload, hydrate_runtime=False)

            detailed_calls = [
                call
                for call in read_csv.call_args_list
                if call.args and Path(call.args[0]) == detailed
            ]
            self.assertTrue(detailed_calls)
            self.assertTrue(all(
                call.kwargs.get('chunksize') or call.kwargs.get('nrows') == 0
                for call in detailed_calls
            ))

        self.assertEqual(small_state.candidate_profiles_by_signal, stream_state.candidate_profiles_by_signal)
        self.assertEqual(small_state.candidate_meta_by_id, stream_state.candidate_meta_by_id)
        self.assertEqual(
            [p['candidate_id'] for p in stream_state.candidate_profiles_by_signal['1']],
            ['NEW1'],
        )
        self.assertEqual(
            [p['candidate_id'] for p in stream_state.candidate_profiles_by_signal['2']],
            ['NEW2A', 'NEW2B'],
        )
        profile = stream_state.candidate_profiles_by_signal['1'][0]
        self.assertEqual(profile['candidate_support_trace'][0]['source_seed_id'], '9')
        self.assertEqual(
            json.loads(profile['raw_row']['candidate_support_trace_json']),
            [{'unknown_id': '1', 'source_seed_id': '9'}],
        )
        self.assertEqual(profile['final_score'].hex(), small_state.candidate_profiles_by_signal['1'][0]['final_score'].hex())


if __name__ == '__main__':
    unittest.main()
