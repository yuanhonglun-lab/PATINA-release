from __future__ import annotations

import argparse
import hashlib
import json
import os
import sqlite3
import sys
import tempfile
import time
from pathlib import Path


ROOT = Path(__file__).resolve().parent
APP_ROOT = ROOT if (ROOT / "iterative_annotation_studio").is_dir() else ROOT.parent
PROJECT_PATH = ROOT / "demo" / "PRPN121_SpeciesPrior_Demo.mnqproj"
REGISTRY_PATH = (
    APP_ROOT
    / "iterative_annotation_studio"
    / "resources"
    / "species_prior"
    / "species_registry.tsv"
)
PRIOR_DB_PATH = (
    APP_ROOT
    / "iterative_annotation_studio"
    / "resources"
    / "species_prior"
    / "plant_occurrence_prior.sqlite"
)
BRAND_PNG_PATH = APP_ROOT / "iterative_annotation_studio" / "resources" / "molnet_qualifier.png"
BRAND_ICO_PATH = APP_ROOT / "iterative_annotation_studio" / "resources" / "molnet_qualifier.ico"
DEMO_RUNTIME_ROOT = ROOT / ".runtime" / "app"

EXPECTED_REGISTRY_SHA256 = "5D036EE6BDD018E64526BB7F4A040A0427A2B1042F36DE5BDCB8E744F9A5F61B"
EXPECTED_PRIOR_DB_SHA256 = "5D0D9CF96104C2D9B940B146B8E685E1A42D10B218DC0CC246E9C934EDE8FEC6"
TARGET_FEATURE_ID = "2339"
SOURCE_SEED_FEATURE_ID = "2509"


def _prepare_environment() -> None:
    os.chdir(ROOT)
    os.environ.setdefault("IAS_SPECIES_REGISTRY_PATH", str(REGISTRY_PATH))
    os.environ.setdefault("IAS_RUNTIME_DIR", str(DEMO_RUNTIME_ROOT))
    os.environ.setdefault("PYTHONUTF8", "1")
    if str(APP_ROOT) not in sys.path:
        sys.path.insert(0, str(APP_ROOT))
    from iterative_annotation_studio.native_runtime import prepare_native_runtime

    prepare_native_runtime(preload_rdkit=True)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def _database_metrics() -> dict[str, object]:
    with sqlite3.connect(f"file:{PRIOR_DB_PATH.as_posix()}?mode=ro", uri=True) as connection:
        integrity = str(connection.execute("PRAGMA integrity_check").fetchone()[0])
        species = int(connection.execute("SELECT COUNT(*) FROM species").fetchone()[0])
        plant_keys = int(connection.execute("SELECT COUNT(*) FROM plant_support").fetchone()[0])
        species_pairs = int(connection.execute("SELECT COUNT(*) FROM species_support").fetchone()[0])
        oryza_keys = int(
            connection.execute(
                """
                SELECT COUNT(*)
                FROM species_support AS support
                JOIN species ON species.species_id = support.species_id
                WHERE species.species_name = ?
                """,
                ("Oryza sativa",),
            ).fetchone()[0]
        )
    return {
        "integrity": integrity,
        "species": species,
        "plant_keys": plant_keys,
        "species_structure_pairs": species_pairs,
        "oryza_structure_keys": oryza_keys,
    }


def validate_demo() -> int:
    started = time.perf_counter()
    _prepare_environment()

    from iterative_annotation_studio.backend_contract import validate_result_contract
    from iterative_annotation_studio.feature_ids import (
        FEATURE_ID_POLICY,
        FeatureIdError,
        require_feature_id,
    )
    from iterative_annotation_studio.services.project_archive import load_project_archive
    from iterative_annotation_studio.services.species_catalog import get_species_catalog

    required_files = [PROJECT_PATH, REGISTRY_PATH, PRIOR_DB_PATH, BRAND_PNG_PATH, BRAND_ICO_PATH]
    missing_files = [str(path.relative_to(ROOT)) for path in required_files if not path.is_file()]
    if missing_files:
        print(json.dumps({"ok": False, "missing_files": missing_files}, indent=2))
        return 1

    get_species_catalog.cache_clear()
    search_started = time.perf_counter()
    catalog = get_species_catalog()
    oryza_exact = catalog.search("Oryza sativa", limit=3)
    oryza_fuzzy = catalog.search("Orysa satifa", limit=3)
    unsupported_common_name = catalog.search("rice", limit=3)
    search_ms = (time.perf_counter() - search_started) * 1000.0

    database = _database_metrics()
    with tempfile.TemporaryDirectory(prefix="molnet_demo_validate_") as temporary_directory:
        state, project_meta = load_project_archive(
            PROJECT_PATH,
            Path(temporary_directory),
            recompute_layout=False,
        )
        layout_graph, _ = state._graph_for_layout()
        displayed_raw, displayed_result = state._visible_edge_split(["propagation"])
        family_sizes = state.visible_family_sizes()
        maximum_degree = max((degree for _node, degree in layout_graph.degree()), default=0)
        candidate_features = sum(1 for rows in state.candidate_profiles_by_signal.values() if rows)
        candidate_rows = sum(len(rows) for rows in state.candidate_profiles_by_signal.values())
        candidate_structures = sum(
            bool(str(row.get("smiles") or "").strip())
            for rows in state.candidate_profiles_by_signal.values()
            for row in rows
        )
        target_profile = next(
            (
                row
                for row in state.candidate_profiles_by_signal.get(TARGET_FEATURE_ID, [])
                if str(row.get("candidate_id") or "") == "PRPN000076894"
            ),
            {},
        )
        result_contract = validate_result_contract(Path(state.last_output_dir))
        restored_output_is_local = False
        try:
            Path(state.last_output_dir).resolve().relative_to(Path(temporary_directory).resolve())
            restored_output_is_local = True
        except ValueError:
            pass

        def is_current_feature_id(value: object) -> bool:
            raw = str(value)
            try:
                return require_feature_id(value) == raw
            except FeatureIdError:
                return False

        feature_ids = [str(feature_id) for feature_id in state.nodes]
        feature_id_set = set(feature_ids)
        opaque_feature_ids = bool(feature_ids) and all(
            is_current_feature_id(feature_id) for feature_id in feature_ids
        )
        unique_feature_ids = len(feature_ids) == len(feature_id_set)
        opaque_signal_aliases = all(
            is_current_feature_id(alias)
            and is_current_feature_id(signal_id)
            and signal_id in feature_id_set
            for alias, signal_id in state.signal_alias_map.items()
        )
        source_archive_policy = str(
            (project_meta.get("manifest") or {}).get("feature_id_policy") or ""
        )

        project = {
            "features": len(state.nodes),
            "raw_edges": len(state.edges),
            "displayed_edges": len(displayed_raw) + len(displayed_result),
            "connected_features": layout_graph.number_of_nodes(),
            "hidden_isolates": len(state.nodes) - layout_graph.number_of_nodes(),
            "molecular_families": len(family_sizes),
            "largest_family": max(family_sizes, default=0),
            "maximum_displayed_degree": maximum_degree,
            "candidate_features": candidate_features,
            "candidate_rows": candidate_rows,
            "candidate_structures": candidate_structures,
            "feature_2339_query_peaks": len(target_profile.get("query") or []),
            "feature_2339_source_seed_peaks": len(target_profile.get("seed") or []),
            "feature_2339_seed_structure": bool(str(target_profile.get("seed_smiles") or "").strip()),
            "feature_2339_candidate_structure": bool(str(target_profile.get("smiles") or "").strip()),
            "source_seed_feature_id": str(target_profile.get("source_seed_id") or ""),
            "opaque_feature_ids": opaque_feature_ids,
            "unique_feature_ids": unique_feature_ids,
            "opaque_signal_aliases": opaque_signal_aliases,
            "feature_id_policy": FEATURE_ID_POLICY,
            "runtime_feature_id_policy": state.feature_id_policy,
            "source_archive_feature_id_policy": source_archive_policy,
            "source_archive_policy_migration_pending": source_archive_policy != FEATURE_ID_POLICY,
            "layout": state.layout_name,
            "top_k": state.edge_top_k_per_node,
            "show_isolated_nodes": state.show_isolated_nodes,
            "species_prior_strategy": state.project_config.get("SPECIES_PRIOR_STRATEGY", ""),
            "target_species": state.project_config.get("SPECIES_PRIOR_TARGET_NAME", ""),
            "bundled_outputs": len((project_meta.get("manifest") or {}).get("bundled_files") or []),
            "result_contract_ok": bool(result_contract.get("contract_ok", False)),
            "restored_output_is_local": restored_output_is_local,
        }

    checks = {
        "brand_icon_assets": BRAND_PNG_PATH.is_file() and BRAND_ICO_PATH.is_file(),
        "registry_hash": _sha256(REGISTRY_PATH) == EXPECTED_REGISTRY_SHA256,
        "prior_database_hash": _sha256(PRIOR_DB_PATH) == EXPECTED_PRIOR_DB_SHA256,
        "registry_species_count": catalog.species_count == 18037,
        "exact_species_search": bool(oryza_exact and oryza_exact[0].scientific_name == "Oryza sativa"),
        "fuzzy_species_search": bool(oryza_fuzzy and oryza_fuzzy[0].scientific_name == "Oryza sativa"),
        "no_fabricated_common_name": not unsupported_common_name,
        "database_integrity": database["integrity"] == "ok",
        "database_counts": (
            database["species"] == 18037
            and database["plant_keys"] == 52600
            and database["species_structure_pairs"] == 1101041
            and database["oryza_structure_keys"] == 2203
        ),
        "project_shape": (
            project["features"] == 121
            and project["raw_edges"] == 978
            and project["displayed_edges"] == 159
            and project["connected_features"] == 70
            and project["hidden_isolates"] == 51
            and project["molecular_families"] == 4
            and project["largest_family"] == 50
        ),
        "opaque_feature_ids": (
            project["opaque_feature_ids"]
            and project["unique_feature_ids"]
            and project["opaque_signal_aliases"]
            and project["feature_id_policy"] == FEATURE_ID_POLICY
            and project["runtime_feature_id_policy"] == FEATURE_ID_POLICY
        ),
        "network_policy": (
            project["layout"] == "Cytoscape"
            and project["top_k"] == 10
            and project["maximum_displayed_degree"] <= 10
            and not project["show_isolated_nodes"]
        ),
        "candidate_results": project["candidate_features"] == 5 and project["candidate_rows"] == 17,
        "spectrum_and_structure_evidence": (
            project["candidate_structures"] == 17
            and project["feature_2339_query_peaks"] == 39
            and project["feature_2339_source_seed_peaks"] == 36
            and project["feature_2339_seed_structure"]
            and project["feature_2339_candidate_structure"]
            and project["source_seed_feature_id"] == SOURCE_SEED_FEATURE_ID
        ),
        "species_prior_selection": (
            project["species_prior_strategy"] == "plant_target_soft"
            and project["target_species"] == "Oryza sativa"
        ),
        "portable_outputs": project["bundled_outputs"] == 15 and project["restored_output_is_local"],
        "result_contract": project["result_contract_ok"],
    }
    ok = all(checks.values())
    registry_path_report = str(catalog.registry_path)
    try:
        registry_path_report = (
            catalog.registry_path.resolve().relative_to(ROOT.resolve()).as_posix()
        )
    except ValueError:
        pass

    report = {
        "ok": ok,
        "scope": (
            "portable desktop application with packaged rerun engine and "
            "precomputed review project; scientific inputs supplied separately"
        ),
        "checks": checks,
        "species_search": {
            "registry_path": registry_path_report,
            "path_is_package_relative": not Path(registry_path_report).is_absolute(),
            "species_count": catalog.species_count,
            "load_and_queries_ms": round(search_ms, 3),
        },
        "database": database,
        "project": project,
        "validation_seconds": round(time.perf_counter() - started, 3),
    }
    print(json.dumps(report, ensure_ascii=False, indent=2))
    return 0 if ok else 1


def launch_demo(*, smoke_launch: bool = False, screenshot_path: str = "") -> int:
    _prepare_environment()
    if smoke_launch:
        print("smoke: environment ready", flush=True)

    from PySide6.QtCore import QTimer
    from PySide6.QtWidgets import QApplication, QMessageBox

    from iterative_annotation_studio import APP_NAME, APP_ORG, APP_VERSION
    from iterative_annotation_studio.main_window import MainWindow
    from iterative_annotation_studio.resources.icons import brand_icon
    from iterative_annotation_studio.resources.theme import apply_release_theme
    from iterative_annotation_studio.services.project_archive import load_project_archive
    from iterative_annotation_studio.services.species_catalog import preload_species_catalog_async

    app = QApplication(sys.argv)
    app.setApplicationName(APP_NAME)
    app.setOrganizationName(APP_ORG)
    app.setApplicationVersion(APP_VERSION)
    app.setWindowIcon(brand_icon())
    apply_release_theme(app)
    if not smoke_launch:
        preload_species_catalog_async()

    try:
        state, project_meta = load_project_archive(
            PROJECT_PATH,
            DEMO_RUNTIME_ROOT / "opened_projects",
            recompute_layout=False,
        )
        state.project_config["SPECIES_PRIOR_REGISTRY_PATH"] = str(REGISTRY_PATH)
        state.project_config["TAXONOMY_PRIOR_DB_PATH"] = str(PRIOR_DB_PATH)
        state.project_config["BACKEND_PYTHON"] = sys.executable
    except Exception as exc:
        QMessageBox.critical(None, APP_NAME, f"Unable to open the demo project.\n\n{exc}")
        return 1
    if smoke_launch:
        print("smoke: project restored", flush=True)

    window = MainWindow()
    window._on_project_loaded(PROJECT_PATH, state, project_meta)
    window.show()
    if smoke_launch:
        print("smoke: window rendered", flush=True)

        def finish_smoke() -> None:
            if screenshot_path:
                target = Path(screenshot_path).expanduser().resolve()
                target.parent.mkdir(parents=True, exist_ok=True)
                if not window.grab().save(str(target), "PNG"):
                    print(f"smoke: unable to save screenshot: {target}", file=sys.stderr)
                    window.close()
                    app.exit(1)
                    return
                print(f"smoke: screenshot saved: {target}", flush=True)
            window.close()
            app.exit(0)

        QTimer.singleShot(900 if screenshot_path else 300, finish_smoke)
    result = app.exec()
    if smoke_launch:
        print(json.dumps({"ok": result == 0, "project": PROJECT_PATH.name, "features": len(state.nodes)}))
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description="PATINA 1.0.0 team-demo launcher")
    parser.add_argument("--validate", action="store_true", help="Validate packaged data without opening the GUI")
    parser.add_argument("--smoke-launch", action="store_true", help="Open the packaged GUI briefly and exit")
    parser.add_argument("--screenshot", default="", help="Capture the smoke-launched main window to this PNG path")
    args = parser.parse_args()
    return (
        validate_demo()
        if args.validate
        else launch_demo(
            smoke_launch=args.smoke_launch or bool(args.screenshot),
            screenshot_path=args.screenshot,
        )
    )


if __name__ == "__main__":
    raise SystemExit(main())
