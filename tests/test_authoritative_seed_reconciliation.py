from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

import pandas as pd

from iterative_annotation_studio.backend_contract import validate_result_contract
from iterative_annotation_studio.backends.gork_pipeline_backend import (
    Config,
    IterativeAnnotationManager,
    IterativeMetabolitePipeline,
    MappingRecord,
    SpectrumData,
)


GHOST_IDS = ("4118", "1377", "1114", "1950", "1046", "1796", "1069", "2171", "1057")
OWNER_IDS = tuple(str(5001 + index) for index in range(len(GHOST_IDS)))


def _annotation_key(index: int) -> str:
    return f"PRPN{index:09d}"


def _record(signal_id: str,
            annotation_key: str,
            score: float,
            iteration: int,
            winning_sources: tuple[str, ...],
            *,
            annotation_rt: float = 10.0,
            support_ids_all: tuple[str, ...] | None = None) -> MappingRecord:
    winning_rows = [
        {
            "unknown_id": signal_id,
            "source_seed_id": source_id,
            "support_mode": "direct",
            "support_hop": 1,
        }
        for source_id in winning_sources
    ]
    return MappingRecord(
        signal_id=signal_id,
        annotation_key=annotation_key,
        final_score=score,
        iteration=iteration,
        ms1_score=0.31,
        ms2_score=0.62,
        rt_score=0.55,
        neighbor_score=0.27,
        source_seed_id=winning_sources[0] if winning_sources else "",
        winning_support_count=len(winning_rows),
        winning_support_records_json=json.dumps(winning_rows),
        support_seed_ids_all_json=json.dumps(list(support_ids_all or winning_sources)),
        root_seed_ids="1",
        propagation_depth=max(iteration + 1, 1),
        query_rt=annotation_rt,
        annotation_rt=annotation_rt,
    )


def _manager(output_dir: str) -> IterativeAnnotationManager:
    config = Config(
        OUTPUT_DIR=output_dir,
        AUTO_ACCEPT_SCORE_THRESHOLD=0.20,
        AUTO_ACCEPT_MIN_MS2_SCORE=0.0,
        NAM_ENABLED=False,
        MAX_ITERATIONS=10,
        MIN_NEW_EFFECTIVE_ANNOTATIONS=1,
        PMD_DB_DIR="",
        PMD_COMPOUND_ID_MAP_PATH="",
        PATHWAY_PATH="",
    )
    manager = IterativeAnnotationManager(config)
    manager._annotation_lookup_cache = {}
    return manager


class AuthoritativeSeedReconciliationTests(unittest.TestCase):
    def _initialize_nine_id_conflict(self, output_dir: str) -> tuple[IterativeAnnotationManager, dict[str, SpectrumData]]:
        manager = _manager(output_dir)
        dependent_ids = ("8001", "8002", "8003", "8004")
        unknown_ids = list(GHOST_IDS) + list(OWNER_IDS) + list(dependent_ids)
        original_seeds = pd.DataFrame([
            {
                "compound_id": "1",
                "annotation_primary_id": _annotation_key(1),
                "seed_confidence": 1.0,
            },
            {
                "compound_id": "2",
                "annotation_primary_id": _annotation_key(2),
                "seed_confidence": 1.0,
            },
        ])
        unknown_catalog = pd.DataFrame({"compound_id": unknown_ids})
        manager.initialize_authoritative_runtime_state(original_seeds, unknown_catalog)

        spectra: dict[str, SpectrumData] = {}
        for index, (ghost_id, owner_id) in enumerate(zip(GHOST_IDS, OWNER_IDS), start=1):
            shared_key = _annotation_key(1000 + index)
            manager.mapping_manager.update_mapping(
                ghost_id,
                _record(ghost_id, shared_key, 0.60, 0, ("1",), annotation_rt=10.0),
            )
            manager.mapping_manager.update_mapping(
                owner_id,
                _record(owner_id, shared_key, 0.59, 1, ("1",), annotation_rt=10.0),
            )
            spectra[ghost_id] = SpectrumData(ghost_id, 100.0 + index, 30.0)
            spectra[owner_id] = SpectrumData(owner_id, 200.0 + index, 10.0)

        manager.mapping_manager.update_mapping(
            "8001",
            _record("8001", _annotation_key(2001), 0.51, 1, (GHOST_IDS[0],)),
        )
        manager.mapping_manager.update_mapping(
            "8002",
            _record("8002", _annotation_key(2002), 0.49, 2, ("8001",)),
        )
        # Both winning supports contributed to noisy-or/fusion.  Losing either
        # one invalidates the stored score even while the other remains active.
        manager.mapping_manager.update_mapping(
            "8003",
            _record("8003", _annotation_key(2003), 0.48, 2, (GHOST_IDS[1], "1")),
        )
        # A ghost appears only in the broad candidate/fallback support list;
        # the actual winning source is original seed 1, so this mapping survives.
        manager.mapping_manager.update_mapping(
            "8004",
            _record(
                "8004",
                _annotation_key(2004),
                0.47,
                2,
                ("1",),
                support_ids_all=("1", GHOST_IDS[3]),
            ),
        )
        manager.reconcile_authoritative_runtime_state(iteration=2)
        return manager, spectra

    def test_cross_round_conflicts_reenter_unknown_and_cascade_without_ghost_outputs(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            manager, spectra = self._initialize_nine_id_conflict(temp_dir)
            pre_conflict_ids = set(manager.runtime_seeds_snapshot["compound_id"])
            self.assertTrue(set(GHOST_IDS).issubset(pre_conflict_ids))

            conflict_updates = manager.resolve_global_conflicts(spectra, {})
            self.assertEqual(conflict_updates, {})
            seeds, unknowns = manager.reconcile_authoritative_runtime_state(iteration=3)

            withdrawn_dependents = {"8001", "8002", "8003"}
            withdrawn_ids = set(GHOST_IDS) | withdrawn_dependents
            self.assertTrue(withdrawn_ids.issubset(set(unknowns["compound_id"])))
            self.assertTrue(withdrawn_ids.isdisjoint(set(seeds["compound_id"])))
            self.assertIn("8004", set(seeds["compound_id"]))
            self.assertEqual(
                set(manager.last_state_reconciliation["reentered_unknown_signal_ids"]),
                withdrawn_ids,
            )
            seed_iterations, seed_depths, seed_roots = manager.get_seed_provenance_maps()
            self.assertTrue(withdrawn_ids.isdisjoint(seed_iterations))
            self.assertTrue(withdrawn_ids.isdisjoint(seed_depths))
            self.assertTrue(withdrawn_ids.isdisjoint(seed_roots))
            self.assertTrue(
                manager.should_continue_iteration(
                    3,
                    0,
                    state_changed_requires_revalidation=True,
                )
            )

            conflict_events = [
                row for row in manager.mapping_manager.history
                if row.get("event_type") == "withdraw_conflict"
            ]
            dependency_events = [
                row for row in manager.mapping_manager.history
                if row.get("event_type") == "withdraw_dependency"
            ]
            self.assertEqual({row["signal_id"] for row in conflict_events}, set(GHOST_IDS))
            self.assertEqual({row["signal_id"] for row in dependency_events}, withdrawn_dependents)

            pipeline = IterativeMetabolitePipeline(manager.config)
            pipeline.annotation_manager = manager
            pipeline._annotation_lookup_cache = {}
            pipeline._save_final_results({})
            runtime_path = Path(temp_dir) / "final_runtime_seeds_snapshot.csv"
            final_path = Path(temp_dir) / "final_annotated_seeds.csv"
            self.assertTrue(runtime_path.is_file())
            self.assertTrue(final_path.is_file())
            runtime = pd.read_csv(runtime_path, dtype=str)
            final = pd.read_csv(final_path, dtype=str)
            self.assertTrue(withdrawn_ids.isdisjoint(set(runtime["compound_id"])))
            self.assertTrue(withdrawn_ids.isdisjoint(set(final["compound_id"])))
            self.assertTrue((runtime["compound_id"] == runtime["feature_id"]).all())
            self.assertTrue((final["compound_id"] == final["feature_id"]).all())

            history_path = Path(temp_dir) / "enhanced_mapping_history.csv"
            manager.mapping_manager.save_history(history_path)
            history = pd.read_csv(history_path, dtype=str)
            self.assertEqual(set(history.loc[history["event_type"] == "withdraw_conflict", "signal_id"]), set(GHOST_IDS))

            # The withdrawn Feature is now an unknown again and can acquire a
            # different current mapping in a later qualification round.
            accepted, _ = manager.mapping_manager.update_mapping(
                GHOST_IDS[0],
                _record(GHOST_IDS[0], _annotation_key(9001), 0.66, 4, ("1",)),
            )
            self.assertTrue(accepted)
            reevaluated_seeds, reevaluated_unknowns = manager.reconcile_authoritative_runtime_state(iteration=4)
            self.assertIn(GHOST_IDS[0], set(reevaluated_seeds["compound_id"]))
            self.assertNotIn(GHOST_IDS[0], set(reevaluated_unknowns["compound_id"]))

    def test_reconciliation_preserves_no_conflict_mapping_order_and_float_values(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            manager = _manager(temp_dir)
            manager.initialize_authoritative_runtime_state(
                pd.DataFrame([{"compound_id": "1", "annotation_primary_id": _annotation_key(1)}]),
                pd.DataFrame({"compound_id": ["10", "11", "12"]}),
            )
            for signal_id, score in (("10", 0.30000000000000004), ("11", 0.27), ("12", 0.19)):
                manager.mapping_manager.update_mapping(
                    signal_id,
                    _record(signal_id, _annotation_key(3000 + int(signal_id)), score, 0, ("1",)),
                )
            before_order = list(manager.mapping_manager.mapping_table)
            before_hex = [record.final_score.hex() for record in manager.mapping_manager.mapping_table.values()]
            before_rank = manager.mapping_manager.export_to_dataframe()["signal_id"].tolist()

            seeds_one, unknowns_one = manager.reconcile_authoritative_runtime_state(iteration=0)
            seeds_two, unknowns_two = manager.reconcile_authoritative_runtime_state(iteration=0)

            self.assertEqual(list(manager.mapping_manager.mapping_table), before_order)
            self.assertEqual(
                [record.final_score.hex() for record in manager.mapping_manager.mapping_table.values()],
                before_hex,
            )
            self.assertEqual(manager.mapping_manager.export_to_dataframe()["signal_id"].tolist(), before_rank)
            self.assertEqual(seeds_one["compound_id"].tolist(), seeds_two["compound_id"].tolist())
            self.assertEqual(unknowns_one["compound_id"].tolist(), unknowns_two["compound_id"].tolist())

    def test_mapping_identity_change_invalidates_existing_dependents(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            manager = _manager(temp_dir)
            manager.initialize_authoritative_runtime_state(
                pd.DataFrame([{"compound_id": "1", "annotation_primary_id": _annotation_key(1)}]),
                pd.DataFrame({"compound_id": ["10", "11"]}),
            )
            manager.mapping_manager.update_mapping(
                "10",
                _record("10", _annotation_key(4010), 0.40, 0, ("1",)),
            )
            manager.mapping_manager.update_mapping(
                "11",
                _record("11", _annotation_key(4011), 0.39, 1, ("10",)),
            )
            manager.reconcile_authoritative_runtime_state(iteration=1)

            changed, _ = manager.mapping_manager.update_mapping(
                "10",
                _record("10", _annotation_key(5010), 0.55, 2, ("1",)),
            )
            self.assertTrue(changed)
            seeds, unknowns = manager.reconcile_authoritative_runtime_state(iteration=2)

            self.assertIn("10", set(seeds["compound_id"]))
            self.assertIn("11", set(unknowns["compound_id"]))
            self.assertNotIn("11", manager.mapping_manager.mapping_table)
            event = next(
                row for row in reversed(manager.mapping_manager.history)
                if row.get("signal_id") == "11" and row.get("event_type") == "withdraw_dependency"
            )
            self.assertEqual(event["withdraw_reason"], "declared_winning_support_mapping_changed")

    def test_required_final_seed_artifacts_exist_with_zero_iterative_mappings(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            manager = _manager(temp_dir)
            manager.initialize_authoritative_runtime_state(
                pd.DataFrame([{"compound_id": "1", "annotation_primary_id": _annotation_key(1)}]),
                pd.DataFrame({"compound_id": ["10"]}),
            )
            pipeline = IterativeMetabolitePipeline(manager.config)
            pipeline.annotation_manager = manager
            pipeline._annotation_lookup_cache = {}
            pipeline._save_final_results({})
            manager.save_iteration_summary()

            runtime_path = Path(temp_dir) / "final_runtime_seeds_snapshot.csv"
            annotated_path = Path(temp_dir) / "final_annotated_seeds.csv"
            self.assertTrue(runtime_path.is_file())
            self.assertTrue(annotated_path.is_file())
            self.assertEqual(pd.read_csv(runtime_path, dtype=str)["compound_id"].tolist(), ["1"])
            self.assertEqual(pd.read_csv(annotated_path, dtype=str)["compound_id"].tolist(), ["1"])
            contract = validate_result_contract(Path(temp_dir))
            self.assertTrue(contract["contract_ok"], contract["issues"])


if __name__ == "__main__":
    unittest.main()
