from __future__ import annotations

import unittest
from unittest.mock import patch

import pandas as pd

from iterative_annotation_studio.backends.gork_pipeline_backend import DataLoader, FlashHDF5ReferenceSearcher
from iterative_annotation_studio.services.pipeline_runner import PipelineRunner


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


class NetworkContractAdaptationTests(unittest.TestCase):
    @staticmethod
    def _dual_evidence_frame() -> pd.DataFrame:
        return pd.DataFrame(
            {
                'signal_a': ['RMP0001', 'RMP0001'],
                'signal_b': ['001', '001'],
                'edge_score': [0.91, 0.42],
                'network_type': ['ms2_similarity', 'correlation'],
                'n_matched_peaks': [6, 0],
            }
        )

    def test_backend_preserves_independent_evidence_types_for_same_pair(self) -> None:
        result = DataLoader._sort_and_deduplicate_edges(self._dual_evidence_frame())
        self.assertEqual(len(result), 2)
        self.assertEqual(set(result['network_type']), {'ms2_similarity', 'correlation'})

    def test_desktop_network_merge_preserves_independent_evidence_types(self) -> None:
        source = self._dual_evidence_frame()
        result = PipelineRunner()._merge_network_frames(source.iloc[[0]], source.iloc[[1]])
        self.assertEqual(len(result), 2)
        self.assertEqual(set(result['network_type']), {'ms2_similarity', 'correlation'})
        self.assertEqual(set(result['signal_a']), {'001'})
        self.assertEqual(set(result['signal_b']), {'RMP0001'})

    def test_desktop_network_merge_preserves_all_opaque_identities(self) -> None:
        source = pd.DataFrame(
            {
                'signal_a': ['1', 'RMP0001', 'A', 'Feature_12-A'],
                'signal_b': ['001', 'M0032-p', 'a', UNICODE_FEATURE_ID],
                'edge_score': [0.91, 0.82, 0.73, 0.64],
                'network_type': ['correlation'] * 4,
                'n_matched_peaks': [0] * 4,
            }
        )
        result = PipelineRunner()._merge_network_frames(source.iloc[:2], source.iloc[2:])
        self.assertEqual(
            {
                frozenset((row.signal_a, row.signal_b))
                for row in result.itertuples(index=False)
            },
            {
                frozenset(('1', '001')),
                frozenset(('RMP0001', 'M0032-p')),
                frozenset(('A', 'a')),
                frozenset(('Feature_12-A', UNICODE_FEATURE_ID)),
            },
        )
        self.assertEqual(
            set(result['signal_a']).union(result['signal_b']),
            set(OPAQUE_FEATURE_IDS),
        )

    def test_hdf5_annotation_lookup_does_not_walk_full_library(self) -> None:
        empty = pd.DataFrame()
        with (
            patch.object(DataLoader, 'load_seed_data', return_value=(empty, empty)),
            patch.object(DataLoader, '_collect_prediction_files', return_value=['large_library.hdf5']),
            patch.object(DataLoader, '_load_hdf5_file_metadata') as full_scan,
            patch.object(DataLoader, 'resolve_pmd_db_dir', return_value=''),
        ):
            result = DataLoader.build_annotation_lookup('seed.tsv', lib_source='large_library.hdf5')
        self.assertEqual(result, {})
        full_scan.assert_not_called()

    def test_pre_resolved_pmd_seed_ids_skip_multi_million_alias_index(self) -> None:
        frame = pd.DataFrame(
            {
                'compound_id': ['M0032-p', 'Feature_12-A'],
                'pmd_compound_id': ['PRPN000000001', 'PRPN000000002'],
            }
        )
        with (
            patch.object(DataLoader, 'resolve_pmd_db_dir', return_value='release'),
            patch.object(DataLoader, 'load_pmd_compound_alias_lookup') as alias_loader,
            patch.object(DataLoader, 'load_pmd_compound_metadata', return_value={}),
        ):
            mapped = DataLoader._apply_pmd_mapping_to_seed_frame(frame, 'release', '')
        alias_loader.assert_not_called()
        self.assertEqual(mapped['pmd_mapping_status'].tolist(), ['mapped', 'mapped'])

    def test_annotation_meta_uses_lazy_direct_pmd_metadata(self) -> None:
        original = DataLoader._PMD_META_CACHE
        DataLoader._PMD_META_CACHE = {
            'release': {
                'PRPN000000123': {
                    'compound_name': 'Example metabolite',
                    'inchikey': 'AAAAAAAAAAAAAA-BBBBBBBBBB-C',
                    'inchikey14': 'AAAAAAAAAAAAAA',
                    'canonical_smiles': 'CCO',
                    'smiles': 'CCO',
                }
            }
        }
        try:
            meta = DataLoader.resolve_annotation_meta({}, 'PRPN000000123')
        finally:
            DataLoader._PMD_META_CACHE = original
        self.assertEqual(meta['compound_name'], 'Example metabolite')
        self.assertEqual(meta['pmd_compound_id'], 'PRPN000000123')

    def test_pmd_display_name_cannot_rebind_a_stable_compound_id(self) -> None:
        target_id = 'PRPN000162067'
        unrelated_id = 'PRPN000679261'
        original = DataLoader._PMD_META_CACHE
        DataLoader._PMD_META_CACHE = {
            'release': {
                target_id: {
                    'compound_name': 'Cyclophosphamide',
                    'inchikey': 'CMSMOCZEIVJLDB-UHFFFAOYSA-N',
                    'inchikey14': 'CMSMOCZEIVJLDB',
                    'canonical_smiles': 'target-smiles',
                    'smiles': 'target-smiles',
                },
                unrelated_id: {
                    # This mirrors the PRPN v26.06.05 catalog collision that
                    # polluted the old eager annotation-alias lookup.
                    'compound_name': target_id,
                    'inchikey': 'FOYCPAILIPEVBT-UHFFFAOYSA-N',
                    'inchikey14': 'FOYCPAILIPEVBT',
                    'canonical_smiles': 'unrelated-smiles',
                    'smiles': 'unrelated-smiles',
                },
            }
        }
        try:
            searcher = object.__new__(FlashHDF5ReferenceSearcher)
            keys = searcher._candidate_lookup_keys(
                target_id,
                annotation_lookup={'unrelated-stable-id': {}},
            )
        finally:
            DataLoader._PMD_META_CACHE = original
        self.assertIn(target_id, keys)
        self.assertIn('CMSMOCZEIVJLDB', keys)
        self.assertNotIn(unrelated_id, keys)
        self.assertNotIn('FOYCPAILIPEVBT', keys)

    def test_pmd_catalog_display_names_are_not_materialized_as_identity_aliases(self) -> None:
        empty = pd.DataFrame()
        catalog = {
            'PRPN000162067': {
                'compound_name': 'Cyclophosphamide',
                'inchikey': 'CMSMOCZEIVJLDB-UHFFFAOYSA-N',
                'inchikey14': 'CMSMOCZEIVJLDB',
            },
            'PRPN000679261': {
                'compound_name': 'PRPN000162067',
                'inchikey': 'FOYCPAILIPEVBT-UHFFFAOYSA-N',
                'inchikey14': 'FOYCPAILIPEVBT',
            },
        }
        with (
            patch.object(DataLoader, 'load_seed_data', return_value=(empty, empty)),
            patch.object(DataLoader, 'resolve_pmd_db_dir', return_value='release'),
            patch.object(DataLoader, 'load_pmd_compound_metadata', return_value=catalog),
        ):
            lookup = DataLoader.build_annotation_lookup('seed.tsv', pmd_db_dir='release')
        self.assertEqual(lookup, {})

    def test_display_identifier_sources_are_rejected_by_pmd_alias_index(self) -> None:
        lookup = {}
        ambiguous = set()
        DataLoader._register_pmd_alias(
            lookup,
            ambiguous,
            'PRPN000162067',
            'PRPN000679261',
            'recommended_name',
        )
        DataLoader._register_pmd_alias(
            lookup,
            ambiguous,
            'Cyclophosphamide',
            'PRPN000162067',
            'name',
        )
        self.assertEqual(lookup, {})
        self.assertEqual(ambiguous, set())

    def test_seed_compound_name_is_metadata_not_an_identity_alias(self) -> None:
        target_id = 'PRPN000162067'
        unrelated_id = 'PRPN000679261'
        seed = pd.DataFrame(
            {
                'compound_id': [UNICODE_FEATURE_ID],
                'pmd_compound_id': [target_id],
                'annotation_primary_id': [target_id],
                'inchikey': ['CMSMOCZEIVJLDB-UHFFFAOYSA-N'],
                'inchikey14': ['CMSMOCZEIVJLDB'],
                'compound_name': [unrelated_id],
            }
        )
        with (
            patch.object(DataLoader, 'load_seed_data', return_value=(seed, pd.DataFrame())),
            patch.object(DataLoader, 'resolve_pmd_db_dir', return_value=''),
        ):
            lookup = DataLoader.build_annotation_lookup('seed.tsv')
        self.assertIn(target_id, lookup)
        self.assertNotIn(unrelated_id, lookup)

    def test_signal_key_preserves_opaque_identity_without_rmp_or_case_aliases(self) -> None:
        runner = PipelineRunner()
        for feature_id in OPAQUE_FEATURE_IDS:
            with self.subTest(feature_id=feature_id):
                self.assertEqual(runner._numeric_signal_key(feature_id), feature_id)
                self.assertEqual(runner._signal_aliases(feature_id), [feature_id])
        self.assertNotEqual(runner._numeric_signal_key('RMP0001'), '1')
        self.assertNotEqual(runner._numeric_signal_key('001'), '1')
        self.assertNotEqual(runner._numeric_signal_key('A'), runner._numeric_signal_key('a'))

    def test_large_dominant_component_uses_fast_preview_layout(self) -> None:
        runner = PipelineRunner()
        nodes = [f'Feature_{index:04d}-A' for index in range(1705)] + [UNICODE_FEATURE_ID]
        edges = pd.DataFrame(
            {
                'signal_a': nodes[:1704],
                'signal_b': nodes[1:1705],
                'edge_score': [0.8] * 1704,
            }
        )
        with patch('iterative_annotation_studio.services.pipeline_runner.nx.spring_layout') as spring:
            positions = runner._layout_positions(nodes, edges)
        spring.assert_not_called()
        self.assertEqual(len(positions), len(nodes))

    def test_preview_transports_only_real_top_intensity_peaks(self) -> None:
        runner = PipelineRunner()
        peaks = [(float(index), float(index)) for index in range(100)]
        preview = runner._preview_peaks(peaks)
        self.assertEqual(len(preview), runner.MAX_PREVIEW_PEAKS_PER_SPECTRUM)
        self.assertEqual(preview[0][0], 40.0)
        self.assertEqual(preview[-1][0], 99.0)


if __name__ == '__main__':
    unittest.main()
