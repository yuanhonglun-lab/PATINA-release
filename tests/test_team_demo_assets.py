from __future__ import annotations

import csv
import json
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from zipfile import ZipFile


PACKAGE_ROOT = Path(__file__).resolve().parents[1]
if str(PACKAGE_ROOT) not in sys.path:
    sys.path.insert(0, str(PACKAGE_ROOT))

from iterative_annotation_studio.backend_contract import (
    BACKEND_CONTRACT_VERSION,
    RESULT_CONTRACT_VERSION,
    validate_result_contract,
)
from iterative_annotation_studio import APP_NAME, APP_ORG, APP_VERSION
from iterative_annotation_studio.feature_ids import (
    FEATURE_ID_POLICY,
    FeatureIdError,
    require_feature_id,
)
from iterative_annotation_studio.services.project_archive import (
    PROJECT_SCHEMA_VERSION,
    load_project_archive,
)

ASSET_ROOT = PACKAGE_ROOT / "team_demo_assets"
INPUT_ROOT = ASSET_ROOT / "demo_inputs"
PROJECT_PATH = ASSET_ROOT / "demo" / "PRPN121_SpeciesPrior_Demo.mnqproj"
BRAND_PNG_PATH = PACKAGE_ROOT / "iterative_annotation_studio" / "resources" / "molnet_qualifier.png"
BRAND_ICO_PATH = PACKAGE_ROOT / "iterative_annotation_studio" / "resources" / "molnet_qualifier.ico"
MGF_PATH = INPUT_ROOT / "mgf_feature_ids.debug_subset.mgf"
NETWORK_PATH = INPUT_ROOT / "retained_edges_top200.debug_subset.gork_network.tsv"
SEED_PATH = INPUT_ROOT / "seed_prpn_v260605.tsv"
BUILD_SCRIPT = PACKAGE_ROOT / "tools" / "build_team_demo_package.ps1"
ENGLISH_README_PATH = ASSET_ROOT / "README_START_HERE_EN.md"
ENGLISH_WALKTHROUGH_PATH = ASSET_ROOT / "docs" / "DEMO_WALKTHROUGH_EN.md"
USER_FACING_SOURCE_PATHS = (
    ASSET_ROOT / "Start_Demo.cmd",
    ASSET_ROOT / "Validate_Demo.cmd",
    ASSET_ROOT / "Setup_Demo_Environment.cmd",
    ASSET_ROOT / "demo_runtime.ps1",
    ASSET_ROOT / "LICENSE",
    ENGLISH_README_PATH,
    ENGLISH_WALKTHROUGH_PATH,
)
CJK_TEXT = re.compile(r"[\u3400-\u4dbf\u4e00-\u9fff\uf900-\ufaff]")
LOCALIZED_DOC_REFERENCE = re.compile(
    r"(?:README_START_HERE|DEMO_WALKTHROUGH)_(?:CN|EN)\.md",
    re.IGNORECASE,
)


def _canonical_opaque(value: object) -> bool:
    raw = str(value)
    try:
        return require_feature_id(value) == raw
    except FeatureIdError:
        return False


class TeamDemoAssetTests(unittest.TestCase):
    def test_patina_release_identity_is_consistent(self) -> None:
        self.assertEqual(APP_NAME, "PATINA 1.0.0")
        self.assertEqual(APP_ORG, "PATINA")
        self.assertEqual(APP_VERSION, "1.0.0")

        launcher = (ASSET_ROOT / "demo_launcher.py").read_text(encoding="utf-8-sig")
        runtime = (ASSET_ROOT / "demo_runtime.ps1").read_text(encoding="utf-8-sig")
        readme = ENGLISH_README_PATH.read_text(encoding="utf-8-sig")
        internal_notice = (ASSET_ROOT / "LICENSE").read_text(
            encoding="utf-8-sig"
        )
        build_script = BUILD_SCRIPT.read_text(encoding="utf-8-sig")

        self.assertIn("PATINA 1.0.0", launcher)
        self.assertIn("PATINA 1.0.0", runtime)
        self.assertTrue(readme.startswith("# PATINA 1.0.0"))
        self.assertTrue(internal_notice.startswith("PATINA 1.0.0"))
        self.assertIn('$packageName = "PATINA_1.0.0_Team_Demo_$Version"', build_script)
        self.assertIn('app_name = "PATINA 1.0.0"', build_script)

    def test_brand_icon_assets_are_real_and_release_tracked(self) -> None:
        from PySide6.QtGui import QImage

        self.assertTrue(BRAND_PNG_PATH.is_file())
        self.assertTrue(BRAND_ICO_PATH.is_file())
        self.assertEqual(BRAND_PNG_PATH.read_bytes()[:8], b"\x89PNG\r\n\x1a\n")
        self.assertEqual(BRAND_ICO_PATH.read_bytes()[:4], b"\x00\x00\x01\x00")

        brand_image = QImage(str(BRAND_PNG_PATH))
        self.assertFalse(brand_image.isNull())
        self.assertEqual((brand_image.width(), brand_image.height()), (1024, 1024))
        self.assertTrue(brand_image.hasAlphaChannel())
        for point in (
            (0, 0),
            (512, 40),
            (40, 512),
            (984, 512),
            (512, 984),
            (512, 512),
        ):
            self.assertEqual(
                brand_image.pixelColor(*point).alpha(),
                0,
                msg=f"Brand icon background is not transparent at {point}",
            )
        for point in ((512, 220), (250, 720), (780, 720)):
            self.assertGreaterEqual(
                brand_image.pixelColor(*point).alpha(),
                250,
                msg=f"Brand icon subject is missing at {point}",
            )

        ico_bytes = BRAND_ICO_PATH.read_bytes()
        frame_count = int.from_bytes(ico_bytes[4:6], "little")
        self.assertEqual(frame_count, 9)
        ico_sizes = set()
        for frame_index in range(frame_count):
            offset = 6 + frame_index * 16
            width = ico_bytes[offset] or 256
            height = ico_bytes[offset + 1] or 256
            ico_sizes.add((width, height))
        self.assertEqual(
            ico_sizes,
            {(size, size) for size in (16, 20, 24, 32, 40, 48, 64, 128, 256)},
        )

        build_script = BUILD_SCRIPT.read_text(encoding="utf-8-sig")
        launcher = (ASSET_ROOT / "demo_launcher.py").read_text(encoding="utf-8-sig")
        for filename in ("molnet_qualifier.png", "molnet_qualifier.ico"):
            self.assertIn(filename, build_script)
            self.assertIn(filename, launcher)

    def test_english_only_package_source_audit(self) -> None:
        powershell = shutil.which("powershell.exe") or shutil.which("powershell")
        if not powershell:
            self.skipTest("PowerShell is required to audit the Windows demo package plan")

        completed = subprocess.run(
            [
                powershell,
                "-NoProfile",
                "-ExecutionPolicy",
                "Bypass",
                "-File",
                str(BUILD_SCRIPT),
                "-SourceAuditOnly",
            ],
            cwd=PACKAGE_ROOT,
            check=True,
            capture_output=True,
            text=True,
            encoding="utf-8",
        )
        report = json.loads(completed.stdout.strip().splitlines()[-1])
        self.assertTrue(report["ok"])
        self.assertEqual(report["mode"], "source_audit")
        self.assertEqual(report["documentation_language"], "English")
        self.assertEqual(
            report["entry_documents"],
            ["README_START_HERE.md", "docs/DEMO_WALKTHROUGH.md"],
        )
        self.assertEqual(report["legacy_rmp_feature_ids"], 0)
        self.assertEqual(report["cjk_user_documents"], 0)
        self.assertEqual(
            report["contract_source"],
            "iterative_annotation_studio.backend_contract",
        )
        self.assertEqual(report["backend_contract"], BACKEND_CONTRACT_VERSION)
        self.assertEqual(report["result_contract"], RESULT_CONTRACT_VERSION)
        self.assertEqual(report["feature_id_policy"], FEATURE_ID_POLICY)
        self.assertEqual(report["supported_project_schema"], PROJECT_SCHEMA_VERSION)
        self.assertTrue(report["opaque_feature_id_literals_allowed"])
        self.assertGreater(report["selected_package_sources"], 0)
        self.assertEqual(
            set(report["excluded_localized_sources"]),
            {
                "README_START_HERE_CN.md",
                "README_START_HERE_EN.md",
                "docs/DEMO_WALKTHROUGH_CN.md",
                "docs/DEMO_WALKTHROUGH_EN.md",
            },
        )

        python_audit = report["python_runtime_audit"]
        self.assertTrue(python_audit["ok"])
        self.assertEqual(python_audit["cjk_python_violations"], 0)
        self.assertEqual(python_audit["legacy_rmp_feature_ids"], 0)
        self.assertEqual(python_audit["legacy_rmp_references"], 0)
        self.assertGreater(python_audit["python_sources_audited"], 0)
        self.assertGreater(python_audit["python_string_literals_audited"], 0)
        self.assertEqual(
            set(python_audit["runtime_facing_categories_checked"]),
            {
                "print",
                "logger",
                "gui_text",
                "state_log",
                "argparse_help",
                "exception_message",
                "tqdm_description",
            },
        )
        python_destinations = set(python_audit["python_destinations"])
        self.assertTrue(
            {
                "app.py",
                "demo_launcher.py",
                "iterative_annotation_studio/backends/gork_pipeline_backend.py",
                "iterative_annotation_studio/main_window.py",
                "iterative_annotation_studio/services/pipeline_runner.py",
                "iterative_annotation_studio/state.py",
            }.issubset(python_destinations)
        )
        self.assertEqual(len(python_audit["allowed_legacy_cjk_input_aliases"]), 6)
        self.assertGreaterEqual(len(python_audit["allowed_legacy_rmp_parsers"]), 1)

    def test_staged_user_messages_use_canonical_english_documents(self) -> None:
        for path in USER_FACING_SOURCE_PATHS:
            text = path.read_text(encoding="utf-8-sig")
            self.assertIsNone(CJK_TEXT.search(text), msg=f"CJK text remains in {path.name}")
            self.assertIsNone(
                LOCALIZED_DOC_REFERENCE.search(text),
                msg=f"Localized document reference remains in {path.name}",
            )
        start_script = (ASSET_ROOT / "Start_Demo.cmd").read_text(encoding="utf-8-sig")
        self.assertIn("README_START_HERE.md", start_script)
        english_readme = ENGLISH_README_PATH.read_text(encoding="utf-8-sig")
        self.assertIn("docs/DEMO_WALKTHROUGH.md", english_readme)

        build_script = BUILD_SCRIPT.read_text(encoding="utf-8-sig")
        self.assertIn('Destination = "README_START_HERE.md"', build_script)
        self.assertIn('Destination = "docs/DEMO_WALKTHROUGH.md"', build_script)
        self.assertIn(
            '$validationOutput = & $validationPython -B (Join-Path $stage "demo_launcher.py") --validate',
            build_script,
        )
        self.assertIn(
            'Join-Path $stage ".runtime\\env\\python.exe"',
            build_script,
        )
        self.assertIn("Assert-PackageCacheFree $stage", build_script)
        self.assertIn(
            "bundled_project_schema = $bundledProjectSchema",
            build_script,
        )
        self.assertIn(
            "supported_project_schema = $supportedProjectSchema",
            build_script,
        )
        self.assertIn(
            "feature_id_policy = $contractVersions.feature_id_policy",
            build_script,
        )
        self.assertIn(
            "bundled_project_feature_id_policy = $bundledProjectFeatureIdPolicy",
            build_script,
        )
        self.assertIn(
            "bundled_project_policy_migration_pending = "
            "$bundledProjectFeatureIdPolicy -ne $contractVersions.feature_id_policy",
            build_script,
        )
        self.assertNotIn('feature_id_policy = "canonical_numeric"', build_script)
        self.assertNotIn("$legacyFeaturePattern", build_script)
        self.assertNotIn("project_schema = 3", build_script)
        self.assertLess(
            build_script.index("if ($SourceAuditOnly)"),
            build_script.index(
                'New-Item -ItemType Directory -Force -Path $distRoot | Out-Null'
            ),
        )

    def test_build_script_does_not_hardcode_backend_contract_versions(self) -> None:
        build_script = BUILD_SCRIPT.read_text(encoding="utf-8-sig")

        self.assertIn(
            "from iterative_annotation_studio.backend_contract import",
            build_script,
        )
        self.assertIn("BACKEND_CONTRACT_VERSION", build_script)
        self.assertIn("RESULT_CONTRACT_VERSION", build_script)
        self.assertIn(
            "Backend contract: $($contractVersions.backend_contract)",
            build_script,
        )
        self.assertIn(
            "Result contract: $($contractVersions.result_contract)",
            build_script,
        )
        self.assertIn(
            "backend_contract = $contractVersions.backend_contract",
            build_script,
        )
        self.assertIn(
            "result_contract = $contractVersions.result_contract",
            build_script,
        )
        self.assertIsNone(
            re.search(r"Backend contract:\s*20\d{2}\.\d{2}\.\d{2}", build_script)
        )
        self.assertIsNone(
            re.search(r"backend_contract\s*=\s*[\"']20\d{2}\.", build_script)
        )
        self.assertIsNone(
            re.search(r"result_contract\s*=\s*\d+", build_script)
        )

    def test_build_script_can_pin_a_qualified_scientific_backend(self) -> None:
        build_script = BUILD_SCRIPT.read_text(encoding="utf-8-sig")

        self.assertIn("[string]$PinnedScientificBackend", build_script)
        self.assertIn("[string]$PinnedScientificBackendSha256", build_script)
        self.assertIn("Pinned scientific backend SHA-256 mismatch", build_script)
        self.assertIn(
            "Qualification manifest scientific backend SHA-256 mismatch",
            build_script,
        )
        self.assertIn("pinned_qualified_source", build_script)
        self.assertIn("qualification/scientific_source_freeze.json", build_script)
        self.assertIn("qualification_manifest_sha256", build_script)

    def test_build_script_fails_closed_if_contract_import_fails(self) -> None:
        powershell = shutil.which("powershell.exe") or shutil.which("powershell")
        if not powershell:
            self.skipTest("PowerShell is required to exercise the package build guard")

        with tempfile.TemporaryDirectory(prefix="demo_contract_failure_") as tmp:
            fake_python = Path(tmp) / "fake_python.cmd"
            fake_python.write_text(
                "@echo off\r\n"
                ">&2 echo simulated backend contract import failure\r\n"
                "exit /b 19\r\n",
                encoding="ascii",
            )
            completed = subprocess.run(
                [
                    powershell,
                    "-NoProfile",
                    "-ExecutionPolicy",
                    "Bypass",
                    "-File",
                    str(BUILD_SCRIPT),
                    "-SourceAuditOnly",
                    "-Python",
                    str(fake_python),
                ],
                cwd=PACKAGE_ROOT,
                check=False,
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
            )

        self.assertNotEqual(completed.returncode, 0)
        combined_output = completed.stdout + completed.stderr
        self.assertIn("Could not load backend contract versions", combined_output)
        self.assertIn("simulated backend contract import failure", combined_output)

    def test_feature_id_policy_preserves_opaque_identifiers(self) -> None:
        accepted = ("00123", "RMP00042", "Feature_12-A", "M0032-p", "\u5cf0-\u03b1")
        self.assertTrue(all(_canonical_opaque(value) for value in accepted))
        self.assertEqual(len(set(accepted)), len(accepted))
        self.assertFalse(_canonical_opaque(""))
        self.assertFalse(_canonical_opaque(" Feature_12-A "))
        self.assertFalse(_canonical_opaque("e\u0301"))
        self.assertTrue(_canonical_opaque("\u00e9"))

    def test_source_inputs_use_non_empty_unique_opaque_feature_ids(self) -> None:
        self.assertTrue(MGF_PATH.is_file())
        self.assertTrue(NETWORK_PATH.is_file())
        self.assertTrue(SEED_PATH.is_file())

        titles = [
            line.removeprefix("TITLE=").strip()
            for line in MGF_PATH.read_text(encoding="utf-8").splitlines()
            if line.startswith("TITLE=")
        ]
        self.assertEqual(len(titles), 124)
        feature_ids = set(titles)
        self.assertEqual(len(feature_ids), 121)
        self.assertTrue(all(_canonical_opaque(title) for title in titles))

        with NETWORK_PATH.open(encoding="utf-8-sig", newline="") as handle:
            edges = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(len(edges), 978)
        self.assertTrue(
            all(
                _canonical_opaque(row["signal_a"])
                and _canonical_opaque(row["signal_b"])
                for row in edges
            )
        )
        self.assertTrue(
            {
                endpoint
                for row in edges
                for endpoint in (row["signal_a"], row["signal_b"])
            }.issubset(feature_ids)
        )

        with SEED_PATH.open(encoding="utf-8-sig", newline="") as handle:
            seeds = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(len(seeds), 111)
        seed_feature_ids = [row["compound_id"] for row in seeds]
        self.assertEqual(len(seed_feature_ids), len(set(seed_feature_ids)))
        self.assertTrue(all(_canonical_opaque(feature_id) for feature_id in seed_feature_ids))

    def test_project_archive_migrates_to_non_empty_unique_opaque_feature_ids(self) -> None:
        with ZipFile(PROJECT_PATH, "r") as archive:
            members = {name: archive.read(name) for name in archive.namelist()}

        manifest = json.loads(members["manifest.json"])
        self.assertEqual(manifest["schema_version"], PROJECT_SCHEMA_VERSION)
        self.assertEqual(manifest["feature_id_policy"], FEATURE_ID_POLICY)
        self.assertEqual(manifest["app_name"], "PATINA 1.0.0")
        self.assertEqual(
            manifest["scientific_provenance"],
            {
                "result_mode": "precomputed_review_only",
                "source_prpn_release": "PRPN_DB_v26.06.05",
                "full_rerun_required_prpn_release": "PRPN_DB_v26.07.22_candidate",
            },
        )
        self.assertTrue(manifest["state_parts"])
        for part in manifest["state_parts"]:
            self.assertEqual(part["encoding"], "jsonl-key-value-v1")
            self.assertIn(part["path"], members)

        runtime_config = json.loads(members["outputs/backend_runtime_config.json"])
        for key in (
            "MGF_PATH",
            "SEED_PATH",
            "NETWORK_PATH",
            "RESOLVED_NETWORK_PATH",
            "PMD_DB_DIR",
            "PATHWAY_PATH",
            "MSP_PATH",
            "FLASH_INDEX_PATH",
            "FLASH_METADATA_HDF5_PATH",
            "FLASH_GROUP_INDEX_PATH",
            "OUTPUT_DIR",
        ):
            value = str(runtime_config.get(key, ""))
            self.assertNotRegex(value, r"^[A-Za-z]:[\\/]")

        state = json.loads(members["state.json"])
        self.assertEqual(state["feature_id_policy"], FEATURE_ID_POLICY)
        self.assertEqual(state["layout_name"], "Cytoscape")
        self.assertNotIn(b'"nan"', members["state.json"].lower())
        node_ids = [str(node["node_id"]) for node in state["nodes"]]
        node_id_set = set(node_ids)
        self.assertEqual(len(node_ids), 121)
        self.assertEqual(len(node_id_set), 121)
        self.assertTrue(all(_canonical_opaque(node_id) for node_id in node_ids))
        self.assertNotIn("nan", {node_id.lower() for node_id in node_ids})
        self.assertTrue(
            all(
                _canonical_opaque(edge["source"])
                and _canonical_opaque(edge["target"])
                and edge["source"] in node_id_set
                and edge["target"] in node_id_set
                for edge in state["edges"]
            )
        )
        self.assertEqual(len(state["edge_layers"]["propagation"]), 5)
        self.assertTrue(
            all(
                _canonical_opaque(edge["source"])
                and _canonical_opaque(edge["target"])
                and edge["source"] in node_id_set
                and edge["target"] in node_id_set
                for edges in state["edge_layers"].values()
                for edge in edges
            )
        )
        self.assertTrue(
            all(
                _canonical_opaque(alias)
                and _canonical_opaque(signal_id)
                and signal_id in node_id_set
                for alias, signal_id in state["signal_alias_map"].items()
            )
        )

        nested_feature_list_fields = {
            "support_seed_ids_all",
            "support_bridges_all",
            "feature_ids",
        }

        def assert_nested_feature_references(value: object, path: str = "state") -> None:
            if isinstance(value, dict):
                for key, item in value.items():
                    child_path = f"{path}.{key}"
                    if key in nested_feature_list_fields and isinstance(
                        item, (list, tuple, set)
                    ):
                        self.assertTrue(
                            all(_canonical_opaque(entry) for entry in item),
                            msg=f"Invalid opaque Feature ID in {child_path}: {item!r}",
                        )
                    else:
                        assert_nested_feature_references(item, child_path)
            elif isinstance(value, list):
                for index, item in enumerate(value):
                    assert_nested_feature_references(item, f"{path}[{index}]")

        with tempfile.TemporaryDirectory(prefix="team_demo_opaque_archive_") as tmp:
            loaded_state, _project_meta = load_project_archive(
                PROJECT_PATH,
                Path(tmp),
                recompute_layout=False,
            )
            self.assertEqual(loaded_state.feature_id_policy, FEATURE_ID_POLICY)
            self.assertEqual(len(loaded_state.candidate_profiles_by_signal), 5)
            self.assertEqual(len(loaded_state.candidate_meta_by_id), 17)
            self.assertEqual(len(loaded_state.candidate_spectra_by_id), 17)
            self.assertEqual(len(loaded_state.spectrum_library), 122)
            loaded_payload = loaded_state.to_payload(enforce_feature_ids=True)

        assert_nested_feature_references(loaded_payload)

        config = state["project_config"]
        self.assertEqual(config["FEATURE_ID_POLICY"], FEATURE_ID_POLICY)
        self.assertEqual(
            config["MGF_PATH"],
            "../demo_inputs/mgf_feature_ids.debug_subset.mgf",
        )
        self.assertEqual(
            config["NETWORK_PATH"],
            "../demo_inputs/retained_edges_top200.debug_subset.gork_network.tsv",
        )
        self.assertEqual(config["RESOLVED_NETWORK_PATH"], config["NETWORK_PATH"])
        self.assertEqual(config["OUTPUT_DIR"], "")
        self.assertEqual(state["last_output_dir"], "")

        target_profiles = loaded_payload["candidate_profiles_by_signal"].get("2339", [])
        self.assertTrue(
            any(
                row.get("candidate_id") == "PRPN000076894"
                and row.get("source_seed_id") == "2509"
                for row in target_profiles
            )
        )

    def test_project_archive_satisfies_current_result_contract(self) -> None:
        with tempfile.TemporaryDirectory(prefix="team_demo_contract_") as tmp:
            state, _project_meta = load_project_archive(
                PROJECT_PATH,
                Path(tmp),
                recompute_layout=False,
            )
            report = validate_result_contract(Path(state.last_output_dir))

        self.assertTrue(report["contract_ok"], msg="\n".join(report["issues"]))
        self.assertTrue(report["set_invariants"]["ok"])
        checks = report["set_invariants"]["checks"]
        self.assertEqual(checks["feature_ids_unique_and_canonical"]["mapping_count"], 114)
        self.assertEqual(checks["feature_ids_unique_and_canonical"]["runtime_count"], 114)
        self.assertEqual(checks["feature_ids_unique_and_canonical"]["annotated_count"], 112)


if __name__ == "__main__":
    unittest.main()
