from __future__ import annotations

import contextlib
import csv
import io
import json
import tempfile
import unittest
from pathlib import Path

from tools.audit_xput_numeric_feature_ids import audit_run, main


def _write_table(path: Path, rows: list[dict[str, object]], *, delimiter: str = ",") -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames: list[str] = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter=delimiter)
        writer.writeheader()
        writer.writerows(rows)


def _build_valid_run(root: Path) -> Path:
    runtime = root / "runtime_inputs"
    backend = root / "backend_outputs"
    runtime.mkdir(parents=True)
    backend.mkdir(parents=True)

    (runtime / "features.mgf").write_text(
        "\n".join(
            [
                "BEGIN IONS",
                "TITLE=101",
                "PEPMASS=100.0",
                "50 10",
                "END IONS",
                "BEGIN IONS",
                "TITLE=202",
                "PEPMASS=200.0",
                "75 20",
                "END IONS",
                "",
            ]
        ),
        encoding="utf-8",
    )

    seed_row = {
        "feature_id": "101",
        "compound_id": "101",
        "pmd_compound_id": "PRPN000000101",
        "annotation_primary_id": "PMD000000101",
        "inchikey": "ABCDEFGHIJKLMN-ABCDEFGHIJ-A",
    }
    for name in (
        "seed_prpn_v260605_merged591.tsv",
        "seed_prpn_v260605_merged591_loader_seed_preview.tsv",
        "seed_prpn_v260605_merged591_loader_unknown_preview.tsv",
    ):
        _write_table(runtime / name, [seed_row], delimiter="\t")

    network_rows = [
        {
            "signal_a": "101",
            "signal_b": "202",
            "edge_score": "0.9",
            "network_type": "correlation",
        }
    ]
    _write_table(
        runtime / "xput_new_1to2_model_abundance_network.gork_network.tsv",
        network_rows,
        delimiter="\t",
    )
    _write_table(
        runtime / "Rice_abio_P_20260629.ms2_similarity.gork_network.tsv",
        [{**network_rows[0], "network_type": "ms2_similarity"}],
        delimiter="\t",
    )
    _write_table(
        runtime / "xput_new_model_abundance_plus_ms2.fused_network.tsv",
        network_rows,
        delimiter="\t",
    )

    mapping_row = {
        "signal_id": "101",
        "source_seed_id": "202",
        "bridge_id": "",
        "root_seed_ids": "202;303",
        "support_seed_ids_all_json": json.dumps(["202", "303"]),
        "support_bridges_all_json": json.dumps([None, "404"]),
        "winning_support_records_json": json.dumps(
            [
                {
                    "unknown_id": "101",
                    "source_seed_id": "202",
                    "bridge_id": "",
                    "candidate_id": "PRPN000000777",
                    "pmd_compound_id": "PMD000000888",
                }
            ]
        ),
        "candidate_support_trace_json": json.dumps(
            [{"target_signal_id": "101", "source_signal_id": "202"}]
        ),
        # These are chemical identity fields and must never be interpreted as
        # Feature IDs by this audit.
        "candidate_id": "PRPN000000777",
        "annotation_pmd_compound_id": "PMD000000888",
        "pubchem_cid": "CID2244",
        "inchikey": "ABCDEFGHIJKLMN-ABCDEFGHIJ-A",
    }
    _write_table(backend / "enhanced_mapping_table.csv", [mapping_row])
    _write_table(
        backend / "detailed_results_all_iterations.csv",
        [
            {
                "unknown_id": "101",
                "source_seed_id": "202",
                "bridge_id": "404",
                "candidate_id": "PRPN000000777",
                "annotation_key": "PRPN000000777",
            }
        ],
    )
    _write_table(
        backend / "support_records.tsv",
        [
            {
                "target_signal_id": "101",
                "source_seed_id": "202",
                "bridge_id": "404",
                "target_pubchem_cid": "CID2244",
            }
        ],
        delimiter="\t",
    )
    (backend / "provenance_statistics.json").write_text(
        json.dumps(
            {
                "support": {
                    "target_signal_id": "101",
                    "source_seed_id": ["202", "303"],
                    "candidate_id": "PRPN000000777",
                    "pmd_compound_id": "PMD000000888",
                    "pubchem_cid": "CID2244",
                    "nested_json": json.dumps(
                        {"bridge_id": "404", "inchikey": "ABCDEFGHIJKLMN-ABCDEFGHIJ-A"}
                    ),
                }
            }
        ),
        encoding="utf-8",
    )
    return root


class AuditXputNumericFeatureIdsTests(unittest.TestCase):
    def test_final_seed_compound_id_is_audited_as_feature_id(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = _build_valid_run(Path(tmp))
            backend = run_dir / "backend_outputs"
            _write_table(
                backend / "final_annotated_seeds.csv",
                [{"compound_id": "RMP_0042", "pmd_compound_id": "PRPN000000042"}],
            )
            _write_table(
                backend / "final_runtime_seeds_snapshot.csv",
                [{"compound_id": "feature-99", "pmd_compound_id": "PMD000000099"}],
            )

            report = audit_run(run_dir)

            self.assertFalse(report["ok"])
            violations = {
                (item["path"], item["field"], item["value"])
                for item in report["violations"]
            }
            self.assertIn(
                ("backend_outputs/final_annotated_seeds.csv", "compound_id", "RMP_0042"),
                violations,
            )
            self.assertIn(
                (
                    "backend_outputs/final_runtime_seeds_snapshot.csv",
                    "compound_id",
                    "feature-99",
                ),
                violations,
            )
            self.assertEqual(report["summary"]["legacy_rmp_tokens"], 1)

    def test_numeric_run_passes_and_chemical_ids_are_not_misclassified(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_dir:
            run_dir = _build_valid_run(Path(temporary_dir))
            before = {
                path.relative_to(run_dir).as_posix(): path.read_bytes()
                for path in run_dir.rglob("*")
                if path.is_file()
            }
            report = audit_run(run_dir)
            after = {
                path.relative_to(run_dir).as_posix(): path.read_bytes()
                for path in run_dir.rglob("*")
                if path.is_file()
            }

        self.assertEqual(report["status"], "passed")
        self.assertTrue(report["read_only"])
        self.assertEqual(after, before)
        self.assertEqual(report["summary"]["violations"], 0)
        self.assertEqual(report["summary"]["legacy_rmp_tokens"], 0)
        self.assertGreater(report["summary"]["feature_id_tokens_checked"], 0)
        self.assertIn("candidate_id", report["scope"]["chemical_identity_fields_excluded"])
        self.assertTrue(report["warnings"])

    def test_rmp_and_other_prefixed_feature_ids_fail(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_dir:
            run_dir = _build_valid_run(Path(temporary_dir))
            (run_dir / "runtime_inputs" / "features.mgf").write_text(
                "BEGIN IONS\nTITLE=RMP000101\nPEPMASS=100\n50 10\nEND IONS\n",
                encoding="utf-8",
            )
            _write_table(
                run_dir / "backend_outputs" / "enhanced_mapping_table.csv",
                [{"signal_id": "101", "source_seed_id": "feature_202"}],
            )
            report = audit_run(run_dir)

        self.assertEqual(report["status"], "failed")
        self.assertEqual(report["summary"]["legacy_rmp_tokens"], 1)
        values = {item["value"] for item in report["violations"]}
        self.assertIn("RMP000101", values)
        self.assertIn("feature_202", values)
        self.assertTrue(
            all(item["reason"] == "non_numeric_feature_id" for item in report["violations"])
        )

    def test_nested_lists_and_serialized_trace_json_are_audited(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_dir:
            run_dir = _build_valid_run(Path(temporary_dir))
            nested_trace = json.dumps(
                [
                    {
                        "unknown_id": ["101", "102"],
                        "nested_json": json.dumps({"source_seed_id": "feature_202"}),
                    }
                ]
            )
            _write_table(
                run_dir / "backend_outputs" / "enhanced_mapping_table.csv",
                [
                    {
                        "signal_id": "101",
                        "root_seed_ids": "202;303",
                        "support_seed_ids_all_json": json.dumps(["202", "RMP000303"]),
                        "winning_support_records_json": nested_trace,
                    }
                ],
            )
            report = audit_run(run_dir)

        self.assertEqual(report["status"], "failed")
        self.assertEqual(report["summary"]["legacy_rmp_tokens"], 1)
        values = {item["value"] for item in report["violations"]}
        self.assertIn("RMP000303", values)
        self.assertIn("feature_202", values)
        self.assertNotIn("PRPN000000777", values)

    def test_missing_critical_input_fails_but_optional_artifacts_only_warn(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_dir:
            run_dir = _build_valid_run(Path(temporary_dir))
            passing = audit_run(run_dir)
            (run_dir / "runtime_inputs" / "xput_new_model_abundance_plus_ms2.fused_network.tsv").unlink()
            failing = audit_run(run_dir)

        self.assertEqual(passing["status"], "passed")
        self.assertGreater(passing["summary"]["skipped_optional"], 0)
        self.assertEqual(failing["status"], "failed")
        self.assertTrue(
            any(item["reason"].startswith("missing_critical_input") for item in failing["violations"])
        )

    def test_cli_prints_json_and_returns_nonzero_for_a_violation(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_dir:
            run_dir = _build_valid_run(Path(temporary_dir))
            output = io.StringIO()
            with contextlib.redirect_stdout(output):
                passed_code = main(["--run-dir", str(run_dir)])
            passed_payload = json.loads(output.getvalue())

            (run_dir / "runtime_inputs" / "seed_prpn_v260605_merged591.tsv").write_text(
                "compound_id\tpmd_compound_id\nfeature_101\tPRPN000000101\n",
                encoding="utf-8",
            )
            output = io.StringIO()
            with contextlib.redirect_stdout(output):
                failed_code = main(["--run-dir", str(run_dir)])
            failed_payload = json.loads(output.getvalue())

        self.assertEqual(passed_code, 0)
        self.assertEqual(passed_payload["status"], "passed")
        self.assertEqual(failed_code, 1)
        self.assertEqual(failed_payload["status"], "failed")


if __name__ == "__main__":
    unittest.main()
