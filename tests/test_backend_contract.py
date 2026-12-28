from __future__ import annotations

import json
import os
import tempfile
import time
import unittest
from pathlib import Path
from types import SimpleNamespace

from iterative_annotation_studio.backend_contract import (
    RESULT_MANIFEST_FILENAME,
    backend_config_defaults,
    build_default_project_config,
    validate_result_contract,
    write_result_contract_manifest,
)
from iterative_annotation_studio.services.pipeline_runner import PipelineRunner


class BackendConfigContractTests(unittest.TestCase):
    def test_desktop_defaults_are_sourced_from_current_backend(self) -> None:
        backend = backend_config_defaults()
        desktop = build_default_project_config()

        self.assertGreaterEqual(len(backend), 230)
        for key in (
            "AUTO_ACCEPT_SCORE_THRESHOLD",
            "AUTO_ACCEPT_MIN_MS2_SCORE",
            "NAM_APPLY_MODE",
            "NAM_MIN_FINAL_SCORE",
            "NAM_MIN_MS2_SCORE",
            "MAX_ITERATIONS",
            "MS1_WEIGHT",
            "MS2_WEIGHT",
            "NEIGHBOR_WEIGHT",
        ):
            self.assertEqual(desktop[key], backend[key], key)

        self.assertEqual(desktop["AUTO_ACCEPT_SCORE_THRESHOLD"], 0.0)
        self.assertEqual(desktop["AUTO_ACCEPT_MIN_MS2_SCORE"], 0.20)
        self.assertEqual(desktop["NAM_APPLY_MODE"], "aggressive_tie_break")
        self.assertEqual(desktop["MAX_ITERATIONS"], 10)
        self.assertEqual(desktop["MS1_WEIGHT"], 0.20)
        self.assertEqual(desktop["MS2_WEIGHT"], 0.50)
        self.assertEqual(desktop["NEIGHBOR_WEIGHT"], 0.20)

        self.assertEqual(desktop["MGF_PATH"], "")
        self.assertEqual(desktop["SEED_PATH"], "")
        self.assertEqual(desktop["NETWORK_PATH"], "")
        self.assertFalse(desktop["USE_FLASH_HDF5_LIBRARY"])


class PmdReleaseContractTests(unittest.TestCase):
    def setUp(self) -> None:
        self.runner = PipelineRunner()
        self.temp_dir = tempfile.TemporaryDirectory()
        self.pmd_dir = Path(self.temp_dir.name) / "pmd_release"
        self.pmd_dir.mkdir()
        (self.pmd_dir / "reaction_edge.tsv").write_text("source\ttarget\n", encoding="utf-8")
        self.custom_pathway = Path(self.temp_dir.name) / "custom_pathway.tsv"
        self.custom_pathway.write_text("source\ttarget\n", encoding="utf-8")
        data_loader = SimpleNamespace(resolve_pmd_db_dir=lambda *_args: str(self.pmd_dir))
        self.backend = SimpleNamespace(DataLoader=data_loader)

    def tearDown(self) -> None:
        self.temp_dir.cleanup()

    def _config(self, pathway: str, auto_release: bool) -> SimpleNamespace:
        return SimpleNamespace(
            PMD_DB_DIR=str(self.pmd_dir),
            PMD_COMPOUND_ID_MAP_PATH="",
            PATHWAY_PATH=pathway,
            MSP_PATH="",
            PMD_AUTO_USE_RELEASE_REACTION_EDGE=auto_release,
            AUTO_ACCEPT_MARGIN_GROUP_BY="inchikey14",
            RERANKER_GROUP_BY="inchikey14",
        )

    def test_explicit_pathway_is_not_replaced_when_opt_out_is_set(self) -> None:
        cfg = self.runner._apply_pmd_release_config(
            self.backend,
            self._config(str(self.custom_pathway), False),
        )
        self.assertEqual(Path(cfg.PATHWAY_PATH), self.custom_pathway)
        self.assertEqual(cfg.AUTO_ACCEPT_MARGIN_GROUP_BY, "compound_id")
        self.assertEqual(cfg.RERANKER_GROUP_BY, "compound_id")

    def test_release_pathway_is_selected_when_enabled_or_path_is_empty(self) -> None:
        expected = self.pmd_dir / "reaction_edge.tsv"
        enabled = self.runner._apply_pmd_release_config(
            self.backend,
            self._config(str(self.custom_pathway), True),
        )
        empty = self.runner._apply_pmd_release_config(
            self.backend,
            self._config("", False),
        )
        self.assertEqual(Path(enabled.PATHWAY_PATH), expected)
        self.assertEqual(Path(empty.PATHWAY_PATH), expected)


class ResultArtifactContractTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temp_dir = tempfile.TemporaryDirectory()
        self.output_dir = Path(self.temp_dir.name)

    def tearDown(self) -> None:
        self.temp_dir.cleanup()

    def _write_required_artifacts(self) -> None:
        (self.output_dir / "iteration_summary.json").write_text(
            json.dumps({"pipeline_info": {"total_iterations": 1, "total_annotations": 1}}),
            encoding="utf-8",
        )
        (self.output_dir / "enhanced_mapping_table.csv").write_text(
            "signal_id,annotation_primary_id,annotation_pmd_compound_id,final_score,annotation_source,is_original_seed\n"
            "1,PRPN000001,PRPN000001,1.0,original,True\n"
            "2,PRPN000002,PRPN000002,0.8,iterative,False\n"
            "3,PRPN000001,PRPN000001,0.9,original,True\n",
            encoding="utf-8",
        )
        (self.output_dir / "detailed_results_all_iterations.csv").write_text(
            "unknown_id,rank,final_score\n2,1,0.8\n",
            encoding="utf-8",
        )
        (self.output_dir / "final_runtime_seeds_snapshot.csv").write_text(
            "compound_id,feature_id,annotation_primary_id,pmd_compound_id,seed_confidence\n"
            "1,1,PRPN000001,PRPN000001,1.0\n"
            "2,2,PRPN000002,PRPN000002,0.8\n"
            "3,3,PRPN000001,PRPN000001,0.9\n",
            encoding="utf-8",
        )
        (self.output_dir / "final_annotated_seeds.csv").write_text(
            "compound_id,feature_id,annotation_pmd_compound_id,annotation_primary_id,annotation_source,annotation_score\n"
            "1,1,PRPN000001,PRPN000001,original,1.0\n"
            "2,2,PRPN000002,PRPN000002,iterative,0.8\n",
            encoding="utf-8",
        )

    def test_validates_fresh_required_files_and_writes_manifest(self) -> None:
        started_at = time.time()
        self._write_required_artifacts()
        report = validate_result_contract(self.output_dir, run_started_at=started_at)
        self.assertTrue(report["contract_ok"], report["issues"])
        self.assertEqual(report["artifacts"]["mapping"]["columns"][0], "signal_id")
        self.assertTrue(report["set_invariants"]["ok"], report["set_invariants"])
        manifest_path = write_result_contract_manifest(self.output_dir, report)
        self.assertEqual(manifest_path.name, RESULT_MANIFEST_FILENAME)
        self.assertTrue(json.loads(manifest_path.read_text(encoding="utf-8"))["contract_ok"])

    def test_stale_optional_file_is_not_bound_into_a_new_run(self) -> None:
        self._write_required_artifacts()
        stale_path = self.output_dir / "support_records.csv"
        stale_path.write_text("target_signal_id,source_seed_id\nF1,S1\n", encoding="utf-8")
        stale_time = time.time() - 60
        os.utime(stale_path, (stale_time, stale_time))

        report = validate_result_contract(self.output_dir, run_started_at=time.time())
        optional = report["artifacts"]["support_records"]
        self.assertTrue(report["contract_ok"], report["issues"])
        self.assertTrue(optional["present"])
        self.assertFalse(optional["fresh"])
        self.assertEqual(optional["path"], "")

    def test_missing_or_malformed_required_files_fail_the_contract(self) -> None:
        (self.output_dir / "iteration_summary.json").write_text("[]", encoding="utf-8")
        (self.output_dir / "enhanced_mapping_table.csv").write_text(
            "signal_id,final_score\nF1,0.8\n",
            encoding="utf-8",
        )
        report = validate_result_contract(self.output_dir)
        self.assertFalse(report["contract_ok"])
        issues = "\n".join(report["issues"])
        self.assertIn("must contain a JSON object", issues)
        self.assertIn("missing required column groups", issues)
        self.assertIn("detailed_results_all_iterations.csv", issues)

    def test_run05_style_runtime_and_final_ghosts_fail_the_contract(self) -> None:
        self._write_required_artifacts()
        runtime_path = self.output_dir / "final_runtime_seeds_snapshot.csv"
        with runtime_path.open("a", encoding="utf-8") as handle:
            for feature_id in ("4118", "1377", "1114", "1950", "1046", "1796", "1069", "2171", "1057"):
                handle.write(f"{feature_id},{feature_id},PRPN_GHOST_{feature_id},PRPN_GHOST_{feature_id},0.3\n")
        annotated_path = self.output_dir / "final_annotated_seeds.csv"
        with annotated_path.open("a", encoding="utf-8") as handle:
            for feature_id in ("1046", "1057", "1069", "1950", "2171"):
                handle.write(f"{feature_id},{feature_id},PRPN_GHOST_{feature_id},PRPN_GHOST_{feature_id},iterative,0.3\n")

        report = validate_result_contract(self.output_dir)
        self.assertFalse(report["contract_ok"])
        runtime_check = report["set_invariants"]["checks"]["runtime_ids_equal_authoritative_mapping_ids"]
        final_check = report["set_invariants"]["checks"]["annotated_ids_subset_authoritative_mapping_ids"]
        self.assertEqual(runtime_check["unexpected_count"], 9)
        self.assertEqual(final_check["unexpected_count"], 5)

    def test_duplicate_or_stale_seed_identity_fails_the_contract(self) -> None:
        self._write_required_artifacts()
        runtime_path = self.output_dir / "final_runtime_seeds_snapshot.csv"
        with runtime_path.open("a", encoding="utf-8") as handle:
            handle.write("2,2,PRPN000002,PRPN000002,0.8\n")
        annotated_path = self.output_dir / "final_annotated_seeds.csv"
        annotated_path.write_text(
            "compound_id,feature_id,annotation_pmd_compound_id,annotation_primary_id,annotation_source,annotation_score\n"
            "1,1,PRPN000009,PRPN000009,original,1.0\n"
            "2,2,PRPN000002,PRPN000002,iterative,0.8\n",
            encoding="utf-8",
        )

        report = validate_result_contract(self.output_dir)
        self.assertFalse(report["contract_ok"])
        checks = report["set_invariants"]["checks"]
        self.assertFalse(checks["feature_ids_unique_and_canonical"]["ok"])
        self.assertFalse(checks["annotated_annotation_keys_match_and_are_unique"]["ok"])
        self.assertFalse(checks["annotated_feature_annotation_pairs_are_current"]["ok"])

    def test_feature_id_alias_must_be_canonical_and_match_compound_id(self) -> None:
        self._write_required_artifacts()
        runtime_path = self.output_dir / "final_runtime_seeds_snapshot.csv"
        runtime_path.write_text(
            "compound_id,feature_id,annotation_primary_id,pmd_compound_id,seed_confidence\n"
            "1,RMP000001,PRPN000001,PRPN000001,1.0\n"
            "2,3,PRPN000002,PRPN000002,0.8\n"
            "3,3,PRPN000001,PRPN000001,0.9\n",
            encoding="utf-8",
        )

        report = validate_result_contract(self.output_dir)
        self.assertFalse(report["contract_ok"])
        check = report["set_invariants"]["checks"]["feature_ids_unique_and_canonical"]
        self.assertFalse(check["ok"])
        self.assertEqual(check["runtime_alias_mismatch_count"], 2)

    def test_stale_runtime_annotation_pair_fails_the_contract(self) -> None:
        self._write_required_artifacts()
        runtime_path = self.output_dir / "final_runtime_seeds_snapshot.csv"
        runtime_path.write_text(
            "compound_id,feature_id,annotation_primary_id,pmd_compound_id,seed_confidence\n"
            "1,1,PRPN000009,PRPN000009,1.0\n"
            "2,2,PRPN000002,PRPN000002,0.8\n"
            "3,3,PRPN000001,PRPN000001,0.9\n",
            encoding="utf-8",
        )

        report = validate_result_contract(self.output_dir)
        self.assertFalse(report["contract_ok"])
        check = report["set_invariants"]["checks"]["runtime_feature_annotation_pairs_are_current"]
        self.assertFalse(check["ok"])
        self.assertEqual(check["unexpected_count"], 1)

    def test_empty_result_path_is_never_treated_as_current_directory(self) -> None:
        self.assertIsNone(PipelineRunner()._result_file(""))
        self.assertIsNone(PipelineRunner()._result_file("   "))


if __name__ == "__main__":
    unittest.main()
