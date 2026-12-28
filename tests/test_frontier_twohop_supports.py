from __future__ import annotations

import unittest
from collections import defaultdict
from typing import Dict, Iterable, List, Set, Tuple
from unittest.mock import patch

import numpy as np

from iterative_annotation_studio.backends.gork_pipeline_backend import (
    Config,
    MetaboliteIdentifier,
    SupportRecord,
)


NeighborMap = Dict[str, List[Tuple[str, float, str, int]]]


class FrontierTwoHopSupportTests(unittest.TestCase):
    @staticmethod
    def _config() -> Config:
        config = Config()
        config.FRONTIER_2HOP_PENALTY = 0.75
        config.CORRELATION_NETWORK_MIN_ABS_SCORE = 0.0
        config.NEIGHBOR_CORR_THRESHOLD = 0.0
        config.SIMILARITY_NETWORK_MIN_DP = 0.0
        config.NEIGHBOR_MATCHED_PEAK_TARGET = 1
        return config

    @staticmethod
    def _add_edge(
        neighbors: NeighborMap,
        left: str,
        right: str,
        score: float,
        edge_type: str = 'correlation',
        matched_peaks: int = 0,
    ) -> None:
        neighbors.setdefault(left, []).append((right, score, edge_type, matched_peaks))
        neighbors.setdefault(right, []).append((left, score, edge_type, matched_peaks))

    @staticmethod
    def _legacy_frontier_records(
        signal_neighbors: NeighborMap,
        frontier_seed_ids: Iterable[str],
        current_seed_ids: Set[str],
        unknown_set: Set[str],
        config: Config,
    ) -> Dict[str, List[SupportRecord]]:
        """Reference implementation of the former append-every-bridge loop."""
        records: Dict[str, List[SupportRecord]] = defaultdict(list)
        penalty = float(np.clip(config.FRONTIER_2HOP_PENALTY, 0.0, 1.0))
        corr_threshold = max(
            config.CORRELATION_NETWORK_MIN_ABS_SCORE,
            config.NEIGHBOR_CORR_THRESHOLD,
        )
        for frontier_seed in [str(value) for value in frontier_seed_ids if str(value)]:
            bridge_best: Dict[str, Tuple[float, str, int]] = {}
            for bridge_id, score, edge_type, matched_peaks in signal_neighbors.get(frontier_seed, []):
                bridge_id = str(bridge_id)
                if bridge_id in current_seed_ids:
                    continue
                first_hop = MetaboliteIdentifier._normalize_network_edge(
                    edge_score=score,
                    edge_type=edge_type,
                    n_matched_peaks=matched_peaks,
                    dp_threshold=config.SIMILARITY_NETWORK_MIN_DP,
                    corr_threshold=corr_threshold,
                    matched_peak_target=config.NEIGHBOR_MATCHED_PEAK_TARGET,
                )
                if first_hop <= 0:
                    continue
                previous = bridge_best.get(bridge_id)
                previous_score = previous[0] if previous is not None else 0.0
                if first_hop > previous_score:
                    bridge_best[bridge_id] = (first_hop, str(edge_type), int(matched_peaks))

            for bridge_id, (first_hop, _edge_type, _matched_peaks) in bridge_best.items():
                for unknown_id, score, edge_type, matched_peaks in signal_neighbors.get(bridge_id, []):
                    unknown_id = str(unknown_id)
                    if (
                        unknown_id not in unknown_set
                        or unknown_id in current_seed_ids
                        or unknown_id == frontier_seed
                    ):
                        continue
                    second_hop = MetaboliteIdentifier._normalize_network_edge(
                        edge_score=score,
                        edge_type=edge_type,
                        n_matched_peaks=matched_peaks,
                        dp_threshold=config.SIMILARITY_NETWORK_MIN_DP,
                        corr_threshold=corr_threshold,
                        matched_peak_target=config.NEIGHBOR_MATCHED_PEAK_TARGET,
                    )
                    if second_hop <= 0:
                        continue
                    combined = float(np.sqrt(first_hop * second_hop) * penalty)
                    if combined <= 0:
                        continue
                    records[unknown_id].append(
                        SupportRecord(
                            unknown_id=unknown_id,
                            source_seed_id=frontier_seed,
                            support_mode='frontier_2hop',
                            support_hop=2,
                            bridge_id=bridge_id,
                            bridge_edge_type=str(edge_type),
                            edge_type='frontier_2hop',
                            edge_score_raw=combined,
                            edge_score_norm=combined,
                            matched_peaks=max(int(matched_peaks), 1),
                            first_hop_score_norm=first_hop,
                            second_hop_score_norm=second_hop,
                            frontier_penalty=penalty,
                            frontier_combined_support=combined,
                        )
                    )
        return records

    @staticmethod
    def _downstream_best(entries: List[SupportRecord]) -> Dict[str, SupportRecord]:
        """Exact reducer used at the start of `_process_unknown_chunk`."""
        best: Dict[str, SupportRecord] = {}
        for support in entries:
            seed_id = str(support.source_seed_id)
            score = float(
                support.edge_score_norm
                if support.edge_score_norm is not None
                else (support.edge_score_raw or 0.0)
            )
            previous = best.get(seed_id)
            previous_score = (
                float(
                    previous.edge_score_norm
                    if previous and previous.edge_score_norm is not None
                    else (previous.edge_score_raw or 0.0)
                )
                if previous is not None
                else float('-inf')
            )
            if score > previous_score:
                best[seed_id] = support
        return best

    @staticmethod
    def _signature(records: Dict[str, SupportRecord]) -> Dict[str, Tuple[object, ...]]:
        return {
            seed_id: (
                support.support_mode,
                support.bridge_id,
                support.edge_score_norm,
                support.first_hop_score_norm,
                support.second_hop_score_norm,
            )
            for seed_id, support in records.items()
        }

    def test_online_dedup_matches_legacy_downstream_best_supports(self) -> None:
        neighbors: NeighborMap = {}
        self._add_edge(neighbors, 'F1', 'B1', 0.40)
        self._add_edge(neighbors, 'F1', 'B2', 0.90)
        self._add_edge(neighbors, 'F1', 'B3', 0.80)
        self._add_edge(neighbors, 'F1', 'B4', 0.80)
        self._add_edge(neighbors, 'B1', 'U1', 0.95)
        self._add_edge(neighbors, 'B2', 'U1', 0.55)
        self._add_edge(neighbors, 'B3', 'U1', 0.90)
        self._add_edge(neighbors, 'B4', 'U1', 0.90)
        self._add_edge(neighbors, 'B3', 'U2', 0.70)
        self._add_edge(neighbors, 'F2', 'C1', 0.70)
        self._add_edge(neighbors, 'F2', 'C2', 0.90)
        self._add_edge(neighbors, 'C1', 'U1', 0.60)
        self._add_edge(neighbors, 'C2', 'U1', 0.90)
        self._add_edge(neighbors, 'C2', 'U2', 0.50)

        config = self._config()
        seeds = ['F1', 'F2']
        current_seeds = set(seeds)
        unknowns = {'U1', 'U2'}
        legacy = self._legacy_frontier_records(neighbors, seeds, current_seeds, unknowns, config)
        optimized = MetaboliteIdentifier._build_frontier_twohop_supports(
            neighbors,
            seeds,
            current_seeds,
            unknowns,
            config,
        )

        self.assertGreater(len(legacy['U1']), len(optimized['U1']))
        for unknown_id, entries in optimized.items():
            self.assertEqual(
                len(entries),
                len({(unknown_id, str(entry.source_seed_id)) for entry in entries}),
            )

        legacy_frontier_best = self._downstream_best(legacy['U1'])
        f1_best_score = legacy_frontier_best['F1'].edge_score_norm
        direct_tie = SupportRecord(
            unknown_id='U1',
            source_seed_id='F1',
            support_mode='direct',
            edge_score_raw=f1_best_score,
            edge_score_norm=f1_best_score,
        )
        direct_lower = SupportRecord(
            unknown_id='U1',
            source_seed_id='F2',
            support_mode='direct',
            edge_score_raw=0.01,
            edge_score_norm=0.01,
        )
        direct_entries = [direct_tie, direct_lower]
        expected = self._downstream_best(direct_entries + legacy['U1'])
        actual = self._downstream_best(direct_entries + optimized['U1'])

        self.assertEqual(self._signature(actual), self._signature(expected))
        self.assertEqual(actual['F1'].support_mode, 'direct')
        self.assertEqual(actual['F2'].bridge_id, 'C2')
        self.assertEqual([entry.source_seed_id for entry in optimized['U1']], ['F1', 'F2'])
        self.assertEqual(
            next(entry for entry in optimized['U1'] if entry.source_seed_id == 'F1').bridge_id,
            'B3',
        )
        self.assertEqual(
            next(entry for entry in optimized['U1'] if entry.source_seed_id == 'F1').source_root_ids,
            ('F1',),
        )

    def test_high_fanout_record_count_is_bounded_by_unknown_seed_pairs(self) -> None:
        neighbors: NeighborMap = {}
        seeds = ['F1', 'F2', 'F3']
        unknowns = {'U1', 'U2'}
        bridges_per_seed = 200
        for seed_index, seed_id in enumerate(seeds):
            for bridge_index in range(bridges_per_seed):
                bridge_id = f'B{seed_index}_{bridge_index}'
                # Monotonically stronger paths force the former online
                # SupportRecord implementation to allocate on every update.
                first_score = 0.40 + bridge_index / float(bridges_per_seed * 2)
                self._add_edge(neighbors, seed_id, bridge_id, first_score)
                self._add_edge(neighbors, bridge_id, 'U1', 0.60)
                self._add_edge(neighbors, bridge_id, 'U2', 0.70)

        support_record_allocations: List[Tuple[Tuple[object, ...], Dict[str, object]]] = []

        def _counted_support_record(*args: object, **kwargs: object) -> SupportRecord:
            support_record_allocations.append((args, dict(kwargs)))
            return SupportRecord(*args, **kwargs)

        with patch(
            'iterative_annotation_studio.backends.gork_pipeline_backend.SupportRecord',
            side_effect=_counted_support_record,
        ):
            optimized = MetaboliteIdentifier._build_frontier_twohop_supports(
                neighbors,
                seeds,
                set(seeds),
                unknowns,
                self._config(),
            )

        retained_count = sum(len(entries) for entries in optimized.values())
        candidate_path_count = len(seeds) * len(unknowns) * bridges_per_seed
        self.assertEqual(retained_count, len(seeds) * len(unknowns))
        self.assertEqual(len(support_record_allocations), retained_count)
        self.assertLess(retained_count, candidate_path_count)
        self.assertEqual(candidate_path_count // len(support_record_allocations), bridges_per_seed)
        for entries in optimized.values():
            self.assertEqual({entry.source_seed_id for entry in entries}, set(seeds))


if __name__ == '__main__':
    unittest.main()
