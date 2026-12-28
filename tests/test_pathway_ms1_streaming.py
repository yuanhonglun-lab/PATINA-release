from __future__ import annotations

import unittest
from typing import Dict, Iterable, List, Set
from unittest.mock import patch

import numpy as np

from iterative_annotation_studio.backends.gork_pipeline_backend import (
    Config,
    DataLoader,
    MetaboliteIdentifier,
    SpectrumData,
    SupportRecord,
)


class PathwayMs1StreamingTests(unittest.TestCase):
    @staticmethod
    def _config() -> Config:
        config = Config()
        config.ADDUCTS = (('[M+H]+', 1.007276, 1.0, 1.0, None, 1.0),)
        config.MS1_PPM_CEILING = 30.0
        config.MZ_SIGMA_PPM_FALLBACK = 5.0
        config.MS1_SCORE_MODE = 'gaussian'
        config.PATHWAY_MS1_PREFILTER_MIN_SCORE = 0.0
        config.PATHWAY_MS1_PREFILTER_KEEP_MISSING_EXACT_MASS = True
        config.ADDUCT_PRIOR_IN_MS1 = False
        return config

    def test_default_adducts_include_molecular_radical_cation(self) -> None:
        config = Config()
        specs = {
            spec['name']: spec
            for spec in MetaboliteIdentifier._get_adduct_specs(config.ADDUCTS)
        }

        self.assertEqual(len(config.ADDUCTS), 12)
        self.assertIn('[M]+', specs)
        molecular_ion = specs['[M]+']
        self.assertAlmostEqual(molecular_ion['mass_shift'], -0.00054858, places=8)
        self.assertAlmostEqual(molecular_ion['prior'], 0.15, places=8)
        self.assertEqual(DataLoader._normalize_adduct_text('M+'), '[M]+')
        self.assertEqual(DataLoader._normalize_adduct_text('[M]+'), '[M]+')

        expected_mz = 99.99945142
        self.assertAlmostEqual(
            MetaboliteIdentifier._predict_adduct_precursor_mz(100.0, molecular_ion),
            expected_mz,
            places=8,
        )
        self.assertEqual(
            MetaboliteIdentifier._infer_adduct_from_precursor_mz(
                100.0,
                expected_mz,
                config.ADDUCTS,
                ppm_ceiling=5.0,
            ),
            '[M]+',
        )

    @staticmethod
    def _support(unknown_id: str, seed_id: str) -> SupportRecord:
        return SupportRecord(
            unknown_id=unknown_id,
            source_seed_id=seed_id,
            edge_score_raw=0.8,
            edge_score_norm=0.8,
        )

    @staticmethod
    def _legacy_union(
        process_unknown_ids: Iterable[str],
        unknown_to_active_supports: Dict[str, List[SupportRecord]],
        seed_id_to_cid: Dict[str, str],
        seed_path_cache: Dict[str, Dict[str, int]],
        cap: int = 0,
    ) -> Dict[str, Set[str]]:
        result: Dict[str, Set[str]] = {}
        for uid in process_unknown_ids:
            candidates: Set[str] = set()
            for support in unknown_to_active_supports.get(str(uid), []):
                seed_cid = seed_id_to_cid.get(str(support.source_seed_id))
                if seed_cid and seed_cid in seed_path_cache:
                    if cap > 0:
                        for candidate_cid in seed_path_cache[seed_cid].keys():
                            candidates.add(candidate_cid)
                            if len(candidates) >= cap:
                                break
                        if len(candidates) >= cap:
                            break
                    else:
                        candidates.update(seed_path_cache[seed_cid].keys())
            if candidates:
                result[str(uid)] = candidates
        return result

    def test_streaming_matches_legacy_materialize_then_filter(self) -> None:
        config = self._config()
        process_unknown_ids = ['U_valid', 'U_invalid', 'U_missing']
        unknown_to_active_supports = {
            uid: [self._support(uid, 'F1'), self._support(uid, 'F2')]
            for uid in process_unknown_ids
        }
        seed_id_to_cid = {'F1': 'S1', 'F2': 'S2'}
        seed_path_cache = {
            'S1': {'C_reject': 1, 'C_keep': 1},
            'S2': {'C_missing': 1, 'C_keep_2': 2},
        }
        candidate_universe = {
            cid for candidates in seed_path_cache.values() for cid in candidates
        }
        spectra = {
            'U_valid': SpectrumData('U_valid', 101.007276, 1.0),
            'U_invalid': SpectrumData('U_invalid', float('nan'), 1.0),
        }
        exact_masses = {
            'C_keep': 100.0,
            'C_keep_2': 100.0,
            'C_reject': 180.0,
            'C_missing': None,
        }

        legacy_union = self._legacy_union(
            process_unknown_ids,
            unknown_to_active_supports,
            seed_id_to_cid,
            seed_path_cache,
        )
        with patch.object(
            MetaboliteIdentifier,
            '_resolve_candidate_exact_mass_for_preload_filter',
            side_effect=lambda cid, *_args: exact_masses.get(cid),
        ):
            expected, expected_stats = MetaboliteIdentifier._filter_unknown_pathway_candidates_by_ms1(
                legacy_union,
                spectra,
                {},
                {},
                config,
            )
            actual, actual_stats = MetaboliteIdentifier._stream_filter_unknown_pathway_candidates_by_ms1(
                process_unknown_ids,
                unknown_to_active_supports,
                seed_id_to_cid,
                seed_path_cache,
                candidate_universe,
                spectra,
                {},
                {},
                config,
            )

        self.assertEqual(actual, expected)
        comparable_stat_keys = {
            key for key in expected_stats
            if key not in {'pathway_ms1_scoring_prefilter_index_mode'}
        }
        self.assertEqual(
            {key: actual_stats[key] for key in comparable_stat_keys},
            {key: expected_stats[key] for key in comparable_stat_keys},
        )
        self.assertEqual(actual['U_valid'], {'C_keep', 'C_keep_2', 'C_missing'})
        self.assertEqual(actual['U_invalid'], candidate_universe)
        self.assertEqual(actual['U_missing'], candidate_universe)

    def test_candidate_cap_is_applied_before_ms1_filtering(self) -> None:
        config = self._config()
        process_unknown_ids = ['U1']
        supports = {'U1': [self._support('U1', 'F1')]}
        seed_id_to_cid = {'F1': 'S1'}
        seed_path_cache = {
            'S1': {'C_reject': 1, 'C_missing': 1, 'C_keep_after_cap': 1}
        }
        universe = set(seed_path_cache['S1'])
        spectra = {'U1': SpectrumData('U1', 101.007276, 1.0)}
        exact_masses = {
            'C_reject': 180.0,
            'C_missing': None,
            'C_keep_after_cap': 100.0,
        }
        legacy_union = self._legacy_union(
            process_unknown_ids,
            supports,
            seed_id_to_cid,
            seed_path_cache,
            cap=2,
        )
        with patch.object(
            MetaboliteIdentifier,
            '_resolve_candidate_exact_mass_for_preload_filter',
            side_effect=lambda cid, *_args: exact_masses.get(cid),
        ):
            expected, _ = MetaboliteIdentifier._filter_unknown_pathway_candidates_by_ms1(
                legacy_union,
                spectra,
                {},
                {},
                config,
            )
            actual, stats = MetaboliteIdentifier._stream_filter_unknown_pathway_candidates_by_ms1(
                process_unknown_ids,
                supports,
                seed_id_to_cid,
                seed_path_cache,
                universe,
                spectra,
                {},
                {},
                config,
                pathway_unknown_candidate_cap=2,
            )

        self.assertEqual(actual, expected)
        self.assertEqual(actual['U1'], {'C_missing'})
        self.assertNotIn('C_keep_after_cap', actual['U1'])
        self.assertEqual(stats['pathway_ms1_scoring_prefilter_input_pair_count'], 2)
        self.assertEqual(stats['pathway_unknown_candidate_truncated_count'], 1)

    def test_high_fanout_marker_memory_scales_with_unique_cids_not_pairs(self) -> None:
        config = self._config()
        candidate_count = 5000
        unknown_count = 30
        seed_count = 20
        candidate_distances = {f'C{index}': 1 for index in range(candidate_count)}
        seed_path_cache = {
            f'S{seed_index}': candidate_distances
            for seed_index in range(seed_count)
        }
        seed_id_to_cid = {
            f'F{seed_index}': f'S{seed_index}'
            for seed_index in range(seed_count)
        }
        process_unknown_ids = [f'U{index}' for index in range(unknown_count)]
        supports = {
            uid: [self._support(uid, seed_id) for seed_id in seed_id_to_cid]
            for uid in process_unknown_ids
        }
        spectra = {
            uid: SpectrumData(uid, 101.007276, 1.0)
            for uid in process_unknown_ids
        }

        def _mass_for_candidate(cid: str, *_args: object) -> float:
            return 100.0 if cid == 'C0' else 200.0 + float(cid[1:])

        with patch.object(
            MetaboliteIdentifier,
            '_resolve_candidate_exact_mass_for_preload_filter',
            side_effect=_mass_for_candidate,
        ):
            actual, stats = MetaboliteIdentifier._stream_filter_unknown_pathway_candidates_by_ms1(
                process_unknown_ids,
                supports,
                seed_id_to_cid,
                seed_path_cache,
                candidate_distances.keys(),
                spectra,
                {},
                {},
                config,
            )

        expected_input_pairs = candidate_count * unknown_count
        self.assertEqual(stats['pathway_ms1_scoring_prefilter_input_pair_count'], expected_input_pairs)
        self.assertEqual(stats['pathway_ms1_scoring_prefilter_kept_pair_count'], unknown_count)
        self.assertEqual(stats['pathway_ms1_scoring_prefilter_candidate_index_universe_count'], candidate_count)
        self.assertEqual(
            stats['pathway_ms1_scoring_prefilter_streaming_marker_bytes'],
            candidate_count * (2 * np.dtype(np.uint32).itemsize + 2 * np.dtype(np.bool_).itemsize),
        )
        self.assertEqual(
            stats['pathway_ms1_scoring_prefilter_seed_path_index_bytes'],
            seed_count * candidate_count * np.dtype(np.int32).itemsize,
        )
        self.assertEqual(
            stats['pathway_ms1_scoring_prefilter_streaming_max_materialized_candidates_per_unknown'],
            1,
        )
        self.assertTrue(all(candidates == {'C0'} for candidates in actual.values()))


if __name__ == '__main__':
    unittest.main()
