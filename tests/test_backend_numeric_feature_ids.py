from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

import pandas as pd

from iterative_annotation_studio.backends.gork_pipeline_backend import (
    Config,
    DataLoader,
    MappingRecord,
    MetaboliteFeatureMappingTable,
    MetaboliteIdentifier,
    ScoringResult,
    _canonical_support_feature_ids,
)
from iterative_annotation_studio.feature_ids import FeatureIdCollisionError, FeatureIdError
from iterative_annotation_studio.tools.metdna3_mgf_to_similarity_pairs import parse_mgf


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


def _write_mgf(path: Path, feature_ids: list[str] | tuple[str, ...]) -> None:
    blocks = []
    for index, feature_id in enumerate(feature_ids, start=1):
        blocks.append(
            '\n'.join(
                [
                    'BEGIN IONS',
                    f'TITLE={feature_id}',
                    f'SCANS={index}',
                    f'PEPMASS={100 + index}',
                    '50 100',
                    '75 50',
                    'END IONS',
                ]
            )
        )
    path.write_text('\n'.join(blocks) + '\n', encoding='utf-8')


def _mapping_record(**updates: object) -> MappingRecord:
    values = {
        'signal_id': 'M0032-p',
        'annotation_key': 'PRPN000000777',
        'final_score': 0.91,
        'iteration': 0,
        'source_seed_id': '001',
        'bridge_id': UNICODE_FEATURE_ID,
        'root_seed_ids': '001',
        'support_seed_ids_all_json': '["001"]',
        'support_bridges_all_json': json.dumps(
            [UNICODE_FEATURE_ID],
            ensure_ascii=False,
        ),
        'winning_support_records_json': json.dumps(
            [
                {
                    'unknown_id': 'M0032-p',
                    'source_seed_id': '001',
                    'bridge_id': UNICODE_FEATURE_ID,
                }
            ],
            ensure_ascii=False,
        ),
        'candidate_support_trace_json': json.dumps(
            [
                {
                    'unknown_id': 'M0032-p',
                    'source_seed_id': '001',
                    'bridge_id': UNICODE_FEATURE_ID,
                }
            ],
            ensure_ascii=False,
        ),
    }
    values.update(updates)
    return MappingRecord(**values)


class BackendOpaqueFeatureIdTests(unittest.TestCase):
    def test_mgf_loaders_preserve_every_opaque_id_and_reject_exact_duplicates(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            mgf = root / 'features.mgf'
            _write_mgf(mgf, OPAQUE_FEATURE_IDS)

            spectra = DataLoader.load_mgf(str(mgf))
            self.assertEqual(list(spectra), list(OPAQUE_FEATURE_IDS))
            self.assertEqual(
                [item.compound_id for item in spectra.values()],
                list(OPAQUE_FEATURE_IDS),
            )
            self.assertEqual(
                [item.spec_id for item in parse_mgf(str(mgf))],
                list(OPAQUE_FEATURE_IDS),
            )

            duplicate = root / 'duplicate.mgf'
            _write_mgf(duplicate, ['A', 'A'])
            with self.assertRaises(FeatureIdCollisionError):
                DataLoader.load_mgf(str(duplicate))
            with self.assertRaises(FeatureIdCollisionError):
                parse_mgf(str(duplicate))

    def test_seed_loader_preserves_every_opaque_id_and_annotation_ids(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            seed_path = root / 'seeds.csv'
            rows = [
                {
                    'compound_id': feature_id,
                    'annotation_primary_id': f'PRPN{index:09d}',
                    'pmd_compound_id': f'PMD{index:09d}',
                }
                for index, feature_id in enumerate(OPAQUE_FEATURE_IDS, start=1)
            ]
            pd.DataFrame(rows).to_csv(seed_path, index=False)

            seeds, unknowns = DataLoader.load_seed_data(str(seed_path))
            self.assertTrue(unknowns.empty)
            self.assertEqual(seeds['compound_id'].tolist(), list(OPAQUE_FEATURE_IDS))
            self.assertEqual(
                seeds['annotation_primary_id'].tolist(),
                [row['annotation_primary_id'] for row in rows],
            )
            self.assertEqual(
                seeds['pmd_compound_id'].tolist(),
                [row['pmd_compound_id'] for row in rows],
            )

    def test_network_keeps_numeric_like_rmp_case_and_unicode_ids_distinct(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            path = Path(temp_dir) / 'network.csv'
            expected_pairs = {
                frozenset(('1', '001')),
                frozenset(('RMP0001', 'M0032-p')),
                frozenset(('A', 'a')),
                frozenset(('Feature_12-A', UNICODE_FEATURE_ID)),
            }
            pd.DataFrame(
                [
                    {'signal_a': '1', 'signal_b': '001', 'edge_score': 0.9},
                    {'signal_a': 'RMP0001', 'signal_b': 'M0032-p', 'edge_score': 0.8},
                    {'signal_a': 'A', 'signal_b': 'a', 'edge_score': 0.7},
                    {
                        'signal_a': 'Feature_12-A',
                        'signal_b': UNICODE_FEATURE_ID,
                        'edge_score': 0.6,
                    },
                    {'signal_a': 'A', 'signal_b': 'A', 'edge_score': 1.0},
                ]
            ).to_csv(path, index=False)
            config = Config(
                CORRELATION_NETWORK_MIN_ABS_SCORE=0.0,
                MAX_NETWORK_NEIGHBORS_PER_SIGNAL=0,
            )
            edges = DataLoader.load_network_data(str(path), config)

            actual_pairs = {
                frozenset((row.signal_a, row.signal_b))
                for row in edges.itertuples(index=False)
            }
            self.assertEqual(actual_pairs, expected_pairs)
            self.assertEqual(
                set(edges['signal_a']).union(edges['signal_b']),
                set(OPAQUE_FEATURE_IDS),
            )

    def test_writers_preserve_opaque_ids_and_prpn_pmd_metadata(self) -> None:
        table = MetaboliteFeatureMappingTable()
        table.mapping_table['M0032-p'] = _mapping_record()
        lookup = {
            'PRPN000000777': {
                'internal_id': 'PRPN000000777',
                'pmd_compound_id': 'PMD000000888',
                'compound_name': 'Reference compound',
            }
        }
        mapping = table.export_to_dataframe(annotation_lookup=lookup)
        self.assertEqual(
            mapping.loc[0, ['signal_id', 'source_seed_id', 'bridge_id']].tolist(),
            ['M0032-p', '001', UNICODE_FEATURE_ID],
        )
        self.assertEqual(mapping.loc[0, 'annotation_primary_id'], 'PRPN000000777')
        self.assertEqual(mapping.loc[0, 'annotation_pmd_compound_id'], 'PMD000000888')

        table.support_records = [
            {
                'unknown_id': 'RMP0001',
                'target_signal_id': 'RMP0001',
                'source_seed_id': 'A',
                'bridge_id': 'a',
                'target_pubchem_cid': 'PRPN000000777',
            }
        ]
        table.propagation_edges = [
            {
                'target_signal_id': 'Feature_12-A',
                'source_seed_id': '1',
                'bridge_id': UNICODE_FEATURE_ID,
                'target_pubchem_cid': 'PMD000000888',
            }
        ]
        support = table.export_support_records_dataframe()
        propagation = table.export_propagation_edges_dataframe()
        self.assertEqual(
            support.loc[
                0,
                ['unknown_id', 'target_signal_id', 'source_seed_id', 'bridge_id'],
            ].tolist(),
            ['RMP0001', 'RMP0001', 'A', 'a'],
        )
        self.assertEqual(
            propagation.loc[
                0,
                ['target_signal_id', 'source_seed_id', 'bridge_id'],
            ].tolist(),
            ['Feature_12-A', '1', UNICODE_FEATURE_ID],
        )
        self.assertEqual(support.loc[0, 'target_pubchem_cid'], 'PRPN000000777')
        self.assertEqual(propagation.loc[0, 'target_pubchem_cid'], 'PMD000000888')

        table.mapping_table['M0032-p'] = _mapping_record(source_seed_id='bad\nfeature')
        with self.assertRaises(FeatureIdError):
            table.export_to_dataframe(annotation_lookup=lookup)

    def test_nam_metadata_filtering_and_null_bridge_handling_preserve_ids(self) -> None:
        result = ScoringResult(
            unknown_id='M0032-p',
            annotation_key='PRPN000000777',
            final_score=0.8,
            associated_seeds=[
                ('1', 'PRPN000000001'),
                ('001', 'PRPN000000002'),
                ('RMP0001', 'PRPN000000003'),
                ('A', 'PRPN000000004'),
                ('a', 'PRPN000000005'),
                ('Feature_12-A', 'PRPN000000006'),
                (UNICODE_FEATURE_ID, 'PRPN000000007'),
                ('multi_ce_aggregation', 'enabled'),
                ('targeted_pathway_candidate', 'PRPN000000008'),
                ('targeted_pathway_entries', '4'),
                ('targeted_pathway_lookup', 'enabled'),
            ],
        )
        valid_feature_ids = set(OPAQUE_FEATURE_IDS)
        self.assertEqual(
            MetaboliteIdentifier._nam_associated_seed_ids(result, valid_feature_ids),
            valid_feature_ids.difference({'M0032-p'}),
        )

        bridges = _canonical_support_feature_ids(
            [
                {'bridge_id': None},
                {'bridge_id': 'None'},
                {'bridge_id': ''},
                {'bridge_id': 'A'},
                {'bridge_id': 'a'},
                {'bridge_id': UNICODE_FEATURE_ID},
            ],
            field_name='bridge_id',
            context='Test bridge',
        )
        self.assertEqual(set(bridges), {'A', 'a', UNICODE_FEATURE_ID})


if __name__ == '__main__':
    unittest.main()
