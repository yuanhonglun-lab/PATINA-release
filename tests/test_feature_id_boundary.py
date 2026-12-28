from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path
from zipfile import ZipFile

import pandas as pd

from iterative_annotation_studio.feature_ids import (
    DEFAULT_SPECTRUM_KEY,
    FeatureIdCollisionError,
    FeatureIdError,
    migrate_feature_id,
    require_feature_id,
)
from iterative_annotation_studio.models.network_models import EdgeData, NodeData
from iterative_annotation_studio.services.pipeline_runner import PipelineRunner
from iterative_annotation_studio.services.project_archive import (
    MANIFEST_FILENAME,
    PROJECT_FORMAT,
    PROJECT_SCHEMA_VERSION,
    STATE_PART_FOLDER,
    STATE_FILENAME,
    load_project_archive,
    save_project_archive,
)
from iterative_annotation_studio.state import AppState, FEATURE_ID_POLICY


UNICODE_FEATURE_ID = '水稻代谢物-α'
OPAQUE_FEATURE_IDS = (
    '1',
    '001',
    'RMP0001',
    'M0032-p',
    'A',
    'a',
    'Feature_12-A',
    UNICODE_FEATURE_ID,
)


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


def _spectrum_bundle(index: int) -> dict:
    return {
        'query': [(100.0 + index, 10.0)],
        'simulated': [],
        'seed': [],
    }


class FeatureIdHelperTests(unittest.TestCase):
    def test_input_and_output_boundaries_preserve_opaque_ids_exactly(self) -> None:
        for feature_id in OPAQUE_FEATURE_IDS:
            with self.subTest(feature_id=feature_id):
                self.assertEqual(migrate_feature_id(feature_id), feature_id)
                self.assertEqual(require_feature_id(feature_id), feature_id)

        self.assertEqual(migrate_feature_id('  M0032-p  '), 'M0032-p')
        self.assertEqual(migrate_feature_id(1), '1')

    def test_rmp_leading_zero_and_case_variants_remain_distinct(self) -> None:
        values = ('1', '001', 'RMP0001', 'A', 'a')
        self.assertEqual([migrate_feature_id(value) for value in values], list(values))
        self.assertEqual(len({migrate_feature_id(value) for value in values}), len(values))

    def test_boundary_rejects_only_null_control_and_reserved_values(self) -> None:
        invalid_values = (
            '',
            '   ',
            'nan',
            'None',
            None,
            True,
            'bad\nfeature',
            '__molnet_internal__:reserved',
        )
        for value in invalid_values:
            with self.subTest(value=value), self.assertRaises(FeatureIdError):
                require_feature_id(value)


class FeatureIdProjectBoundaryTests(unittest.TestCase):
    def _opaque_state(self) -> AppState:
        state = AppState(with_demo_graph=False, apply_default_layout=False)
        nodes = [
            _node(feature_id, kind='seed' if index == 0 else 'unknown')
            for index, feature_id in enumerate(OPAQUE_FEATURE_IDS)
        ]
        edges = [
            EdgeData(
                f'E{index}',
                OPAQUE_FEATURE_IDS[index],
                OPAQUE_FEATURE_IDS[index + 1],
                0.8,
                'ms2',
                6,
            )
            for index in range(len(OPAQUE_FEATURE_IDS) - 1)
        ]
        spectra = {
            feature_id: _spectrum_bundle(index)
            for index, feature_id in enumerate(OPAQUE_FEATURE_IDS)
        }
        state.replace_graph(nodes, edges, spectra, defer_layout=True)
        state.active_node_id = 'RMP0001'
        state.selected_nodes = {'001', 'A', 'a', UNICODE_FEATURE_ID}
        state.candidate_profiles_by_signal = {
            'RMP0001': [
                {
                    'signal_id': 'RMP0001',
                    'source_seed_id': '001',
                    'bridge_id': 'M0032-p',
                    'support_seed_ids_all': ['A', 'a'],
                    'support_bridges_all': ['Feature_12-A', UNICODE_FEATURE_ID],
                    'candidate_id': 'PRPN000123',
                }
            ]
        }
        state.candidate_meta_by_id = {
            'PRPN000123': {'internal_id': 'PMD000456', 'name': 'Compound'}
        }
        state.logs = ['Selected RMP0001, 001, A, a, and 水稻代谢物-α.']
        state.validate_feature_id_contract()
        return state

    def _schema_two_payload(self) -> dict:
        payload = self._opaque_state().to_payload(enforce_feature_ids=True)
        payload.pop('feature_id_policy', None)
        return payload

    def test_old_project_reader_and_current_round_trip_preserve_every_id(self) -> None:
        payload = self._schema_two_payload()
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            old_project = root / 'schema_two.mnqproj'
            with ZipFile(old_project, 'w') as archive:
                archive.writestr(STATE_FILENAME, json.dumps(payload, ensure_ascii=False))
                archive.writestr(
                    MANIFEST_FILENAME,
                    json.dumps({'format': PROJECT_FORMAT, 'schema_version': 2}),
                )

            state, _ = load_project_archive(old_project, root / 'extract_old')
            self.assertEqual(set(state.nodes), set(OPAQUE_FEATURE_IDS))
            self.assertEqual(state.active_node_id, 'RMP0001')
            self.assertEqual(state.selected_nodes, {'001', 'A', 'a', UNICODE_FEATURE_ID})
            self.assertEqual(
                set(state.spectrum_library).difference({DEFAULT_SPECTRUM_KEY}),
                set(OPAQUE_FEATURE_IDS),
            )
            self.assertEqual(
                state.signal_alias_map,
                {feature_id: feature_id for feature_id in OPAQUE_FEATURE_IDS},
            )
            self.assertEqual(state.feature_id_policy, FEATURE_ID_POLICY)
            self.assertIn('RMP0001', state.logs[0])
            profile = state.candidate_profiles_by_signal['RMP0001'][0]
            self.assertEqual(profile['signal_id'], 'RMP0001')
            self.assertEqual(profile['source_seed_id'], '001')
            self.assertEqual(profile['bridge_id'], 'M0032-p')
            self.assertEqual(profile['support_seed_ids_all'], ['A', 'a'])
            self.assertEqual(
                profile['support_bridges_all'],
                ['Feature_12-A', UNICODE_FEATURE_ID],
            )

            saved_project = root / 'saved.mnqproj'
            save_project_archive(saved_project, state)
            with ZipFile(saved_project) as archive:
                saved_state_bytes = archive.read(STATE_FILENAME)
                saved_payload = json.loads(saved_state_bytes.decode('utf-8'))
                manifest = json.loads(archive.read(MANIFEST_FILENAME).decode('utf-8'))
                candidate_meta_part = archive.read(
                    f'{STATE_PART_FOLDER}/candidate_meta_by_id.jsonl'
                )

            saved_node_ids = [row['node_id'] for row in saved_payload['nodes']]
            self.assertEqual(set(saved_node_ids), set(OPAQUE_FEATURE_IDS))
            self.assertEqual(manifest['schema_version'], PROJECT_SCHEMA_VERSION)
            self.assertEqual(manifest['feature_id_policy'], FEATURE_ID_POLICY)
            self.assertNotIn(b'\n', saved_state_bytes)
            self.assertIn('RMP0001', saved_state_bytes.decode('utf-8'))
            self.assertIn(UNICODE_FEATURE_ID, saved_state_bytes.decode('utf-8'))
            self.assertIn(b'PRPN000123', candidate_meta_part)
            self.assertIn(b'PMD000456', candidate_meta_part)

            restored, _ = load_project_archive(saved_project, root / 'extract_saved')
            self.assertEqual(set(restored.nodes), set(OPAQUE_FEATURE_IDS))
            self.assertIn('RMP0001', restored.candidate_profiles_by_signal)

    def test_exact_duplicate_node_identity_is_an_error(self) -> None:
        payload = self._schema_two_payload()
        payload['nodes'].append(dict(payload['nodes'][0]))
        with self.assertRaises(FeatureIdCollisionError):
            AppState.from_payload(payload, enforce_feature_ids=True)

    def test_numeric_like_rmp_and_case_distinct_cache_keys_do_not_merge(self) -> None:
        state = self._opaque_state()
        payload = state.to_payload(enforce_feature_ids=True)
        restored = AppState.from_payload(payload, enforce_feature_ids=True)
        self.assertTrue({'1', '001', 'RMP0001', 'A', 'a'}.issubset(restored.spectrum_library))
        self.assertNotEqual(
            restored.spectrum_library['1']['query'],
            restored.spectrum_library['001']['query'],
        )
        self.assertNotEqual(
            restored.spectrum_library['A']['query'],
            restored.spectrum_library['a']['query'],
        )

    def test_project_output_boundary_rejects_control_characters(self) -> None:
        state = AppState(with_demo_graph=False, apply_default_layout=False)
        state.nodes = {'bad\nfeature': _node('bad\nfeature')}
        with tempfile.TemporaryDirectory() as temp_dir, self.assertRaises(FeatureIdError):
            save_project_archive(Path(temp_dir) / 'invalid.mnqproj', state)

    def test_project_output_boundary_rejects_missing_node_references(self) -> None:
        state = AppState(with_demo_graph=False, apply_default_layout=False)
        state.replace_graph([_node('Feature_12-A')], [], defer_layout=True)
        state.selected_nodes = {'not-a-node'}
        with self.assertRaisesRegex(FeatureIdError, 'missing Feature ID'):
            state.to_payload(enforce_feature_ids=True)

    def test_project_archive_rejects_unknown_schema_and_format(self) -> None:
        state = self._opaque_state()
        payload = state.to_payload(enforce_feature_ids=True)
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            manifests = (
                (
                    'future.mnqproj',
                    {'format': PROJECT_FORMAT, 'schema_version': PROJECT_SCHEMA_VERSION + 1},
                ),
                ('foreign.mnqproj', {'format': 'ForeignProject', 'schema_version': 1}),
            )
            for name, manifest in manifests:
                archive_path = root / name
                with ZipFile(archive_path, 'w') as archive:
                    archive.writestr(STATE_FILENAME, json.dumps(payload, ensure_ascii=False))
                    archive.writestr(MANIFEST_FILENAME, json.dumps(manifest))
                with self.assertRaises(ValueError):
                    load_project_archive(archive_path, root / (name + '_extract'))

    def test_manifestless_archive_preserves_opaque_ids(self) -> None:
        state = self._opaque_state()
        payload = state.to_payload(enforce_feature_ids=True)
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            archive_path = root / 'legacy_without_manifest.mnqproj'
            with ZipFile(archive_path, 'w') as archive:
                archive.writestr(STATE_FILENAME, json.dumps(payload, ensure_ascii=False))
            restored, metadata = load_project_archive(archive_path, root / 'extract')
            self.assertEqual(set(restored.nodes), set(OPAQUE_FEATURE_IDS))
            self.assertEqual(metadata['manifest']['schema_version'], 1)
            self.assertTrue(metadata['manifest']['legacy_manifest_missing'])


class FeatureIdResultBindingTests(unittest.TestCase):
    def test_result_binding_preserves_all_opaque_feature_ids(self) -> None:
        state = AppState(with_demo_graph=False, apply_default_layout=False)
        state.replace_graph(
            [
                _node(feature_id, kind='seed' if index == 0 else 'unknown')
                for index, feature_id in enumerate(OPAQUE_FEATURE_IDS)
            ],
            [],
            defer_layout=True,
        )
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            mapping_path = root / 'enhanced_mapping_table.csv'
            pd.DataFrame(
                [
                    {
                        'signal_id': feature_id,
                        'annotation_primary_id': f'PRPN{index:09d}',
                        'annotation_display_name': f'Compound {index}',
                        'final_score': 0.91,
                        'confidence_level': 'high',
                    }
                    for index, feature_id in enumerate(OPAQUE_FEATURE_IDS, start=1)
                ]
            ).to_csv(mapping_path, index=False)

            PipelineRunner().apply_results_to_state(
                state,
                {'mapping_path': str(mapping_path), 'output_dir': str(root), 'summary': {}},
                hydrate_runtime=False,
            )

        state.validate_feature_id_contract()
        self.assertEqual(set(state.nodes), set(OPAQUE_FEATURE_IDS))
        for index, feature_id in enumerate(OPAQUE_FEATURE_IDS, start=1):
            with self.subTest(feature_id=feature_id):
                self.assertEqual(state.nodes[feature_id].annotation, f'Compound {index}')

    def test_single_numeric_like_result_id_does_not_bind_to_another_node(self) -> None:
        state = AppState(with_demo_graph=False, apply_default_layout=False)
        state.replace_graph([_node('1'), _node('001')], [], defer_layout=True)
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            mapping_path = root / 'enhanced_mapping_table.csv'
            pd.DataFrame(
                [
                    {
                        'signal_id': '001',
                        'annotation_primary_id': 'PRPN000000001',
                        'annotation_display_name': 'Leading-zero feature',
                        'final_score': 0.91,
                        'confidence_level': 'high',
                    }
                ]
            ).to_csv(mapping_path, index=False)

            PipelineRunner().apply_results_to_state(
                state,
                {'mapping_path': str(mapping_path), 'output_dir': str(root), 'summary': {}},
                hydrate_runtime=False,
            )

        self.assertEqual(state.nodes['001'].annotation, 'Leading-zero feature')
        self.assertEqual(state.nodes['1'].annotation, 'Unassigned')

    def test_nested_result_binding_preserves_provenance_feature_ids(self) -> None:
        state = AppState(with_demo_graph=False, apply_default_layout=False)
        state.replace_graph(
            [
                _node('M0032-p'),
                _node('001', kind='seed'),
                _node(UNICODE_FEATURE_ID),
            ],
            [],
            defer_layout=True,
        )
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            mapping_path = root / 'enhanced_mapping_table.csv'
            detailed_path = root / 'detailed_results_all_iterations.csv'
            pd.DataFrame(
                [
                    {
                        'signal_id': 'M0032-p',
                        'annotation_primary_id': 'PRPN000000777',
                        'annotation_pmd_compound_id': 'PMD000000888',
                        'annotation_display_name': 'Test compound',
                        'final_score': 0.91,
                        'confidence_level': 'high',
                    }
                ]
            ).to_csv(mapping_path, index=False)
            pd.DataFrame(
                [
                    {
                        'unknown_id': 'M0032-p',
                        'rank': 1,
                        'candidate_internal_id': 'PRPN000000777',
                        'candidate_pmd_compound_id': 'PMD000000888',
                        'candidate_display_name': 'Test compound',
                        'final_score': 0.91,
                        'source_seed_id': '001',
                        'bridge_id': UNICODE_FEATURE_ID,
                        'nam_fallback_seed_ids': 'multi_ce_aggregation;001',
                        'winning_support_records_json': json.dumps(
                            [
                                {
                                    'unknown_id': 'M0032-p',
                                    'source_seed_id': '001',
                                    'bridge_id': UNICODE_FEATURE_ID,
                                    'seed_cluster': 'cluster:001',
                                    'neighbor_group_key': '001|PRPN000000777',
                                    'pathway_branch': f'PRPN000000777>{UNICODE_FEATURE_ID}',
                                }
                            ],
                            ensure_ascii=False,
                        ),
                        'candidate_support_trace_json': json.dumps(
                            [
                                {
                                    'unknown_id': 'M0032-p',
                                    'source_seed_id': '001',
                                    'bridge_id': None,
                                }
                            ]
                        ),
                        'support_seed_ids_all_json': json.dumps(['001', None]),
                        'support_bridges_all_json': json.dumps(
                            ['None', None, UNICODE_FEATURE_ID],
                            ensure_ascii=False,
                        ),
                    }
                ]
            ).to_csv(detailed_path, index=False)

            PipelineRunner().apply_results_to_state(
                state,
                {
                    'mapping_path': str(mapping_path),
                    'detailed_path': str(detailed_path),
                    'output_dir': str(root),
                    'summary': {},
                },
                hydrate_runtime=False,
            )

        state.validate_feature_id_contract()
        profile = state.candidate_profiles_by_signal['M0032-p'][0]
        self.assertEqual(profile['source_seed_id'], '001')
        self.assertEqual(profile['nam_fallback_seed_ids'], '001')
        self.assertEqual(profile['support_seed_ids_all'], ['001'])
        self.assertEqual(profile['support_bridges_all'], [UNICODE_FEATURE_ID])
        self.assertEqual(
            profile['winning_support_records'][0]['bridge_id'],
            UNICODE_FEATURE_ID,
        )
        self.assertEqual(profile['winning_support_records'][0]['seed_cluster'], 'cluster:001')
        self.assertEqual(
            profile['winning_support_records'][0]['neighbor_group_key'],
            '001|PRPN000000777',
        )
        self.assertEqual(
            profile['winning_support_records'][0]['pathway_branch'],
            f'PRPN000000777>{UNICODE_FEATURE_ID}',
        )
        self.assertEqual(profile['candidate_support_trace'][0]['bridge_id'], '')

    def test_numeric_like_rmp_and_case_distinct_results_do_not_collide(self) -> None:
        runner = PipelineRunner()
        spectra = {
            feature_id: object()
            for feature_id in ('1', '001', 'RMP0001', 'M0032-p', 'A', 'a')
        }
        canonical_spectra = runner._canonicalize_spectra_mapping(
            spectra,
            context='MGF Feature IDs',
        )
        self.assertEqual(set(canonical_spectra), set(spectra))

        frame = runner._canonicalize_feature_frame(
            pd.DataFrame({'signal_id': list(OPAQUE_FEATURE_IDS)}),
            'signal_id',
            context='Result Feature IDs',
        )
        self.assertEqual(frame['signal_id'].tolist(), list(OPAQUE_FEATURE_IDS))


if __name__ == '__main__':
    unittest.main()
