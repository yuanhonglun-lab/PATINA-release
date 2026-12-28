from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

from iterative_annotation_studio.models.network_models import EdgeData, NodeData
from iterative_annotation_studio.services.project_archive import (
    MANIFEST_FILENAME,
    PROJECT_FORMAT,
    PROJECT_SCHEMA_VERSION,
    STATE_FILENAME,
    STATE_PART_ENCODING,
    STATE_PART_FIELDS,
    STATE_PART_FOLDER,
    load_project_archive,
    save_project_archive,
)
from iterative_annotation_studio.state import AppState


def _node(feature_id: str) -> NodeData:
    return NodeData(
        node_id=feature_id,
        label=feature_id,
        mz=100.0 + int(feature_id),
        rt=1.0,
        intensity=10.0,
        formula='',
        status='unknown',
        annotation='Unassigned',
        x=float(feature_id),
        y=0.0,
        score=0.0,
        kind='unknown',
    )


def _state_with_streamed_fields() -> AppState:
    state = AppState(with_demo_graph=False, apply_default_layout=False)
    state.replace_graph(
        [_node('1'), _node('2')],
        [EdgeData('E1', '1', '2', 0.8, 'ms2', 6)],
        {
            'default': {'query': [], 'simulated': [], 'seed': []},
            '2': {'query': [(20.0, 2.0)], 'simulated': [], 'seed': []},
            '1': {'query': [(10.0, 1.0)], 'simulated': [], 'seed': []},
        },
        defer_layout=True,
    )
    state.candidate_profiles_by_signal = {
        '1': [{'signal_id': '1', 'source_seed_id': '2', 'candidate_id': 'PRPN1'}]
    }
    state.support_records_by_signal = {'1': [{'signal_id': '1', 'source_seed_id': '2'}]}
    state.propagation_edges_by_signal = {'1': [{'source_signal_id': '1', 'target_signal_id': '2'}]}
    state.structure_meta_by_signal = {'1': {'signal_id': '1', 'smiles': 'CC'}}
    state.candidate_meta_by_id = {'PRPN1': {'name': 'Compound one', 'internal_id': 'PMD1'}}
    state.candidate_spectra_by_id = {'PRPN1': {'query': [(50.0, 100.0)]}}
    state.runtime_annotation_lookup = {'PRPN1': {'name': 'Compound one'}}
    state.runtime_smiles_lookup = {'PRPN1': 'CC'}
    return state


class ProjectArchiveStreamingTests(unittest.TestCase):
    def test_current_schema_round_trip_streams_deterministic_mapping_parts(self) -> None:
        state = _state_with_streamed_fields()
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            project_path = root / 'roundtrip.mnqproj'
            save_project_archive(project_path, state)

            with ZipFile(project_path) as archive:
                manifest = json.loads(archive.read(MANIFEST_FILENAME))
                compact_payload = json.loads(archive.read(STATE_FILENAME))
                self.assertEqual(manifest['schema_version'], PROJECT_SCHEMA_VERSION)
                self.assertEqual(
                    [spec['field'] for spec in manifest['state_parts']],
                    list(STATE_PART_FIELDS),
                )
                self.assertTrue(all(spec['encoding'] == STATE_PART_ENCODING for spec in manifest['state_parts']))
                self.assertTrue(set(STATE_PART_FIELDS).isdisjoint(compact_payload))

                for spec in manifest['state_parts']:
                    rows = [json.loads(line) for line in archive.read(spec['path']).splitlines()]
                    self.assertEqual(len(rows), spec['records'])
                    self.assertTrue(all(isinstance(row, list) and len(row) == 2 for row in rows))
                    self.assertEqual([row[0] for row in rows], sorted(row[0] for row in rows))

            restored, metadata = load_project_archive(project_path, root / 'extract')

        self.assertEqual(metadata['manifest']['schema_version'], PROJECT_SCHEMA_VERSION)
        self.assertEqual(set(restored.nodes), {'1', '2'})
        self.assertEqual(restored.candidate_profiles_by_signal, state.candidate_profiles_by_signal)
        self.assertEqual(restored.support_records_by_signal, state.support_records_by_signal)
        self.assertEqual(restored.candidate_meta_by_id, state.candidate_meta_by_id)
        self.assertEqual(restored.runtime_smiles_lookup, state.runtime_smiles_lookup)
        self.assertEqual(restored.spectrum_library['1']['query'], [(10.0, 1.0)])

    def test_schema_three_monolithic_archive_remains_loadable(self) -> None:
        state = _state_with_streamed_fields()
        payload = state.to_payload(enforce_feature_ids=True)
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            project_path = root / 'schema3.mnqproj'
            with ZipFile(project_path, 'w', compression=ZIP_DEFLATED) as archive:
                archive.writestr(STATE_FILENAME, json.dumps(payload, ensure_ascii=False))
                archive.writestr(
                    MANIFEST_FILENAME,
                    json.dumps({'format': PROJECT_FORMAT, 'schema_version': 3}),
                )
            restored, metadata = load_project_archive(project_path, root / 'extract')

        self.assertEqual(metadata['manifest']['schema_version'], 3)
        self.assertEqual(restored.candidate_meta_by_id, state.candidate_meta_by_id)
        self.assertEqual(restored.runtime_annotation_lookup, state.runtime_annotation_lookup)

    def test_project_name_with_parent_stem_cannot_escape_extract_root(self) -> None:
        state = _state_with_streamed_fields()
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            output_dir = root / 'source_outputs'
            output_dir.mkdir()
            (output_dir / 'result.csv').write_text('feature_id\n1\n', encoding='utf-8')
            state.last_output_dir = str(output_dir)

            project_path = root / '...mnqproj'
            self.assertEqual(project_path.stem, '..')
            save_project_archive(project_path, state)

            runtime_root = root / 'runtime'
            extract_root = runtime_root / 'opened_projects'
            extract_root.mkdir(parents=True)
            sentinel = runtime_root / 'must_survive.txt'
            sentinel.write_text('preserve', encoding='utf-8')

            restored, metadata = load_project_archive(project_path, extract_root)
            published_dir = Path(metadata['extract_dir'])

            self.assertTrue(sentinel.is_file())
            self.assertEqual(published_dir.parent, extract_root.resolve())
            self.assertNotIn(project_path.stem, published_dir.parts)
            self.assertTrue((Path(restored.last_output_dir) / 'result.csv').is_file())
            self.assertFalse(list(extract_root.glob('.mnqproj_load_*')))

    def test_corrupt_same_stem_open_preserves_existing_extracted_outputs(self) -> None:
        state = _state_with_streamed_fields()
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            output_dir = root / 'source_outputs'
            output_dir.mkdir()
            (output_dir / 'result.csv').write_text('feature_id\n1\n', encoding='utf-8')
            state.last_output_dir = str(output_dir)

            first_folder = root / 'first'
            second_folder = root / 'second'
            first_folder.mkdir()
            second_folder.mkdir()
            valid_project = first_folder / 'shared_name.mnqproj'
            corrupt_project = second_folder / 'shared_name.mnqproj'
            extract_root = root / 'opened_projects'
            save_project_archive(valid_project, state)

            restored, metadata = load_project_archive(valid_project, extract_root)
            existing_extract_dir = Path(metadata['extract_dir'])
            existing_output = Path(restored.last_output_dir) / 'result.csv'
            self.assertTrue(existing_output.is_file())

            with ZipFile(corrupt_project, 'w', compression=ZIP_DEFLATED) as archive:
                archive.writestr(STATE_FILENAME, '{}')
                archive.writestr(
                    MANIFEST_FILENAME,
                    json.dumps({'format': PROJECT_FORMAT, 'schema_version': 4, 'state_parts': []}),
                )

            with self.assertRaisesRegex(ValueError, 'missing state parts'):
                load_project_archive(corrupt_project, extract_root)

            self.assertTrue(existing_extract_dir.is_dir())
            self.assertTrue(existing_output.is_file())
            self.assertFalse(list(extract_root.glob('.mnqproj_load_*')))

    def test_schema_four_rejects_duplicate_jsonl_keys(self) -> None:
        state = _state_with_streamed_fields()
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            project_path = root / 'valid.mnqproj'
            corrupt_path = root / 'duplicate.mnqproj'
            save_project_archive(project_path, state)
            target = f'{STATE_PART_FOLDER}/candidate_meta_by_id.jsonl'
            with ZipFile(project_path) as source, ZipFile(corrupt_path, 'w', compression=ZIP_DEFLATED) as output:
                for info in source.infolist():
                    data = source.read(info.filename)
                    if info.filename == target:
                        data += data.splitlines()[0] + b'\n'
                    output.writestr(info, data)

            with self.assertRaisesRegex(ValueError, 'duplicate key'):
                load_project_archive(corrupt_path, root / 'extract')

    def test_schema_four_rejects_unsafe_part_names(self) -> None:
        state = _state_with_streamed_fields()
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            project_path = root / 'valid.mnqproj'
            corrupt_path = root / 'unsafe.mnqproj'
            save_project_archive(project_path, state)
            with ZipFile(project_path) as source:
                members = {info.filename: source.read(info.filename) for info in source.infolist()}
            manifest = json.loads(members[MANIFEST_FILENAME])
            manifest['state_parts'][0]['path'] = '../state.json'
            members[MANIFEST_FILENAME] = json.dumps(manifest).encode('utf-8')
            with ZipFile(corrupt_path, 'w', compression=ZIP_DEFLATED) as output:
                for name, data in members.items():
                    output.writestr(name, data)

            with self.assertRaisesRegex(ValueError, 'unsafe or unexpected path'):
                load_project_archive(corrupt_path, root / 'extract')

    def test_public_from_payload_keeps_nested_mutation_isolation(self) -> None:
        state = _state_with_streamed_fields()
        payload = state.to_payload(enforce_feature_ids=True)
        restored = AppState.from_payload(payload, enforce_feature_ids=True)

        restored.candidate_meta_by_id['PRPN1']['name'] = 'Changed in restored state'
        restored.support_records_by_signal['1'][0]['source_seed_id'] = '1'
        payload['runtime_annotation_lookup']['PRPN1']['name'] = 'Changed in source payload'

        self.assertEqual(state.candidate_meta_by_id['PRPN1']['name'], 'Compound one')
        self.assertEqual(state.support_records_by_signal['1'][0]['source_seed_id'], '2')
        self.assertEqual(restored.runtime_annotation_lookup['PRPN1']['name'], 'Compound one')


if __name__ == '__main__':
    unittest.main()
