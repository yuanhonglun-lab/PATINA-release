from __future__ import annotations

import ast
import copy
import csv
import json
from collections import Counter
from functools import lru_cache
from pathlib import Path
from typing import Any, Dict, Iterable, Mapping, Sequence

from .feature_ids import (
    FEATURE_ID_POLICY,
    FeatureIdError,
    feature_id_sort_key,
    require_feature_id,
)
from .relational_profile import LOCKED_RELATIONAL_CONFIG


BACKEND_CONTRACT_VERSION = "2026.07.28.2"
PROJECT_CONFIG_SCHEMA_VERSION = 5
RESULT_CONTRACT_VERSION = 5
BACKEND_MODULE_FILENAME = "gork_pipeline_backend.py"
RESULT_MANIFEST_FILENAME = "backend_contract_manifest.json"
LATEST_DETAILED_RESULTS_FILENAME = "detailed_results_latest_candidates.csv"


class BackendContractError(RuntimeError):
    """Raised when the packaged backend no longer satisfies the GUI contract."""


def backend_source_path() -> Path:
    return Path(__file__).resolve().parent / "backends" / BACKEND_MODULE_FILENAME


@lru_cache(maxsize=1)
def _parsed_backend_config_defaults() -> Dict[str, Any]:
    """Read Config defaults without importing RDKit or the heavy backend runtime."""
    source_path = backend_source_path()
    tree = ast.parse(source_path.read_text(encoding="utf-8-sig"), filename=str(source_path))
    for node in tree.body:
        if not isinstance(node, ast.ClassDef) or node.name != "Config":
            continue
        defaults: Dict[str, Any] = {}
        dynamic_fields: list[str] = []
        for item in node.body:
            if not isinstance(item, ast.AnnAssign) or not isinstance(item.target, ast.Name) or item.value is None:
                continue
            try:
                defaults[item.target.id] = ast.literal_eval(item.value)
            except (TypeError, ValueError, SyntaxError):
                dynamic_fields.append(item.target.id)
        if dynamic_fields:
            joined = ", ".join(dynamic_fields)
            raise BackendContractError(f"Backend Config contains non-literal defaults: {joined}")
        if not defaults:
            raise BackendContractError("Backend Config was found but contains no readable defaults.")
        return defaults
    raise BackendContractError(f"Config dataclass was not found in {source_path}")


def backend_config_defaults() -> Dict[str, Any]:
    return copy.deepcopy(_parsed_backend_config_defaults())


def backend_config_field_names() -> set[str]:
    return set(_parsed_backend_config_defaults())


def build_default_project_config() -> Dict[str, Any]:
    """Create new-project defaults from the backend's own Config definition.

    Only file-selection and desktop-only settings are overridden here. Algorithm
    thresholds, evidence policies, score weights, NAM settings, and iteration
    behavior remain owned by the backend.
    """
    defaults = backend_config_defaults()
    defaults.update(
        {
            # A desktop project starts unbound and asks the user to select inputs.
            "MGF_PATH": "",
            "SEED_PATH": "",
            "PUBCHEM_MAP_PATH": "",
            "PMD_COMPOUND_ID_MAP_PATH": "",
            "NETWORK_PATH": "",
            "PATHWAY_PATH": "",
            "MSP_PATH": "",
            "FLASH_INDEX_PATH": "",
            "FLASH_METADATA_HDF5_PATH": "",
            "FLASH_GROUP_INDEX_PATH": "",
            "USE_FLASH_HDF5_LIBRARY": False,
            "OUTPUT_DIR": "results_gui_run",
            # Qualification-time biological context.  These desktop fields
            # select a soft occurrence prior; they never filter candidates.
            "SPECIES_PRIOR_STRATEGY": "plant_wide_soft",
            # Resolved by the species-catalog service.  Packaged builds prefer
            # the bundled registry and may be overridden with
            # IAS_SPECIES_REGISTRY_PATH.
            "SPECIES_PRIOR_REGISTRY_PATH": "",
            "SPECIES_PRIOR_TARGET_NAME": "",
            "SPECIES_PRIOR_TARGET_TAXON_ID": "",
            "SPECIES_PRIOR_TARGET_GENUS": "",
            "SPECIES_PRIOR_TARGET_FAMILY": "",
            "SPECIES_PRIOR_TARGET_ORDER": "",
            "SPECIES_PRIOR_TARGET_SOURCE": "",
            "SPECIES_PRIOR_TARGET_UNIQUE_COMPOUNDS": 0,
            "SPECIES_PRIOR_TARGET_OCCURRENCE_ROWS": 0,
            "SPECIES_PRIOR_TARGET_SOURCE_DBS": "",
            # Network-preview and desktop-only settings.
            "GENERATED_NETWORK_PATH": "",
            "RESOLVED_NETWORK_PATH": "",
            "BACKEND_PYTHON": "",
            "NETWORK_BUILDER_SCRIPT": "",
            "NETWORK_BUILDER_MIN_DP": 0.50,
            "NETWORK_BUILDER_MIN_MATCHED_PEAKS": 1,
            "NETWORK_BUILDER_FRAG_TOL": 0.01,
            "NETWORK_BUILDER_TOPK_PER_SPECTRUM": 0,
            # Optional abundance-informed relational network.  These fields
            # belong to the desktop build step and are deliberately excluded
            # from the qualification backend Config dataclass.
            "ABUNDANCE_NETWORK_ENABLED": False,
            "ABUNDANCE_MATRIX_PATH": "",
            "ABUNDANCE_MATRIX_SHEET": "1",
            "ABUNDANCE_FEATURE_ID_COLUMN": "Alignment ID",
            "ABUNDANCE_SAMPLE_INCLUDE_REGEX": "",
            "ABUNDANCE_SAMPLE_EXCLUDE_REGEX": "",
            "ABUNDANCE_SAMPLE_EXCLUDE_COLUMNS": "",
            "ABUNDANCE_MAX_FEATURE_MISSING": 0.50,
            "ABUNDANCE_MAX_SAMPLE_MISSING": 0.50,
            "GENERATED_ABUNDANCE_NETWORK_PATH": "",
            "RELATIONAL_RUN_MANIFEST_PATH": "",
            "NETWORK_BUILD_MANIFEST_PATH": "",
            "NETWORK_BUILD_INPUT_SIGNATURE": "",
            # GNPS Classic uses mutual Node TopK=10 by default. These are
            # display-only settings; the backend's analytical edge table is
            # never rewritten by the desktop view.
            "NETWORK_DISPLAY_TOPK_PER_NODE": 10,
            "SHOW_CROSS_CLUSTER_BRIDGES": True,
            "SHOW_ISOLATED_NODES": False,
            "STRICT_RESULT_BINDING": True,
            "DEMO_MODE": False,
            # Explicit schema/version markers support saved-project migration.
            "PROJECT_CONFIG_SCHEMA_VERSION": PROJECT_CONFIG_SCHEMA_VERSION,
            "BACKEND_CONTRACT_VERSION": BACKEND_CONTRACT_VERSION,
            "RESULT_CONTRACT_VERSION": RESULT_CONTRACT_VERSION,
            "CONFIG_PROFILE": "backend-default",
        }
    )
    defaults.update(LOCKED_RELATIONAL_CONFIG)
    return defaults


RESULT_ARTIFACTS: Dict[str, Dict[str, Any]] = {
    "summary": {"filename": "iteration_summary.json", "required": True, "kind": "json"},
    "mapping": {"filename": "enhanced_mapping_table.csv", "required": True, "kind": "csv"},
    "detailed": {"filename": "detailed_results_all_iterations.csv", "required": True, "kind": "csv"},
    "detailed_latest": {"filename": LATEST_DETAILED_RESULTS_FILENAME, "required": False, "kind": "csv"},
    "runtime_seeds": {"filename": "final_runtime_seeds_snapshot.csv", "required": True, "kind": "csv"},
    "annotated_seeds": {"filename": "final_annotated_seeds.csv", "required": True, "kind": "csv"},
    "history": {"filename": "iteration_history.csv", "required": False, "kind": "csv"},
    "support_records": {"filename": "support_records.csv", "required": False, "kind": "csv"},
    "propagation_edges": {"filename": "propagation_edges.csv", "required": False, "kind": "csv"},
    "provenance_statistics": {"filename": "provenance_statistics.json", "required": False, "kind": "json"},
    "mapping_statistics": {"filename": "enhanced_mapping_statistics.json", "required": False, "kind": "json"},
    "taxonomy_prior_manifest": {"filename": "taxonomy_prior_manifest.json", "required": False, "kind": "json"},
}


CSV_REQUIRED_COLUMN_GROUPS: Dict[str, Sequence[Sequence[str]]] = {
    "mapping": (
        ("signal_id", "unknown_id"),
        ("annotation_key", "annotation_primary_id", "annotation_internal_id", "annotation_pmd_compound_id"),
        ("final_score",),
    ),
    "detailed": (("unknown_id", "signal_id"), ("rank",), ("final_score",)),
    "detailed_latest": (("unknown_id", "signal_id"), ("rank",), ("final_score",)),
    "runtime_seeds": (("compound_id",), ("feature_id",), ("seed_confidence",)),
    "annotated_seeds": (
        ("compound_id",),
        ("feature_id",),
        ("annotation_pmd_compound_id", "annotation_primary_id", "annotation_inchikey14", "PubChem CID"),
        ("annotation_source",),
    ),
    "history": (("iteration",),),
    "support_records": (("target_signal_id", "unknown_id", "signal_id"), ("source_seed_id",)),
    "propagation_edges": (("target_signal_id", "unknown_id", "signal_id"), ("source_seed_id", "source_signal_id")),
}


def _csv_columns(path: Path) -> list[str]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        row = next(csv.reader(handle), [])
    return [str(value).strip() for value in row if str(value).strip()]


def _missing_column_groups(columns: Iterable[str], groups: Sequence[Sequence[str]]) -> list[list[str]]:
    available = set(columns)
    return [list(group) for group in groups if not any(candidate in available for candidate in group)]


_NULL_CSV_TEXT = {"", "nan", "none", "null", "<na>"}
_ANNOTATION_KEY_COLUMNS = (
    "annotation_pmd_compound_id",
    "pmd_compound_id",
    "annotation_primary_id",
    "annotation_inchikey14",
    "annotation_pubchem_cid",
    "PubChem CID",
    "annotation_key",
)


def _clean_csv_text(value: Any) -> str:
    text = str(value if value is not None else "").strip()
    return "" if text.lower() in _NULL_CSV_TEXT else text


def _read_csv_rows(path: Path) -> list[Dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle)]


def _annotation_key(row: Mapping[str, Any]) -> str:
    for column in _ANNOTATION_KEY_COLUMNS:
        value = _clean_csv_text(row.get(column, ""))
        if not value:
            continue
        if column == "annotation_inchikey14":
            return value.upper()
        if column in {"annotation_pubchem_cid", "PubChem CID"} and value.endswith(".0"):
            integer_part = value[:-2]
            if integer_part.isdigit():
                return integer_part
        return value
    return ""


def _validated_feature_ids(rows: Sequence[Mapping[str, Any]],
                           *,
                           column: str,
                           artifact_name: str,
                           issues: list[str]) -> tuple[list[str], bool]:
    values: list[str] = []
    invalid_examples: list[str] = []
    for index, row in enumerate(rows, start=2):
        raw = _clean_csv_text(row.get(column, ""))
        try:
            canonical = require_feature_id(raw, context=f"{artifact_name} {column} line {index}")
            if canonical != raw:
                raise FeatureIdError(f"non-canonical spelling {raw!r}; expected {canonical!r}")
            values.append(canonical)
        except FeatureIdError as exc:
            values.append("")
            if len(invalid_examples) < 20:
                invalid_examples.append(f"line {index}: {exc}")
    if invalid_examples:
        issues.append(
            f"{artifact_name} contains invalid or non-canonical {column} values: {invalid_examples}"
        )
    counts = Counter(value for value in values if value)
    duplicates = sorted(
        {value for value, count in counts.items() if count > 1},
        key=feature_id_sort_key,
    )
    if duplicates:
        issues.append(f"{artifact_name} contains duplicate {column} values: {duplicates[:20]}")
    return values, not invalid_examples and not duplicates


def _validate_seed_set_invariants(output_dir: Path,
                                  artifacts: Mapping[str, Mapping[str, Any]],
                                  issues: list[str]) -> Dict[str, Any]:
    required_names = ("mapping", "runtime_seeds", "annotated_seeds")
    if not all(artifacts.get(name, {}).get("path") for name in required_names):
        return {
            "evaluated": False,
            "ok": False,
            "reason": "Required authoritative seed artifacts are unavailable or stale.",
        }

    mapping_path = output_dir / str(artifacts["mapping"]["filename"])
    runtime_path = output_dir / str(artifacts["runtime_seeds"]["filename"])
    annotated_path = output_dir / str(artifacts["annotated_seeds"]["filename"])
    try:
        mapping_rows = _read_csv_rows(mapping_path)
        runtime_rows = _read_csv_rows(runtime_path)
        annotated_rows = _read_csv_rows(annotated_path)
    except Exception as exc:
        issues.append(f"Unable to evaluate authoritative seed-set invariants: {exc}")
        return {"evaluated": False, "ok": False, "reason": str(exc)}

    mapping_id_column = "signal_id" if "signal_id" in (mapping_rows[0] if mapping_rows else {}) else "unknown_id"
    mapping_ids, mapping_ids_ok = _validated_feature_ids(
        mapping_rows,
        column=mapping_id_column,
        artifact_name=mapping_path.name,
        issues=issues,
    )
    runtime_ids, runtime_ids_ok = _validated_feature_ids(
        runtime_rows,
        column="compound_id",
        artifact_name=runtime_path.name,
        issues=issues,
    )
    annotated_ids, annotated_ids_ok = _validated_feature_ids(
        annotated_rows,
        column="compound_id",
        artifact_name=annotated_path.name,
        issues=issues,
    )
    runtime_feature_ids, runtime_feature_ids_ok = _validated_feature_ids(
        runtime_rows,
        column="feature_id",
        artifact_name=runtime_path.name,
        issues=issues,
    )
    annotated_feature_ids, annotated_feature_ids_ok = _validated_feature_ids(
        annotated_rows,
        column="feature_id",
        artifact_name=annotated_path.name,
        issues=issues,
    )
    runtime_alias_mismatches = [
        [compound_id, feature_id]
        for compound_id, feature_id in zip(runtime_ids, runtime_feature_ids)
        if compound_id and feature_id and compound_id != feature_id
    ]
    annotated_alias_mismatches = [
        [compound_id, feature_id]
        for compound_id, feature_id in zip(annotated_ids, annotated_feature_ids)
        if compound_id and feature_id and compound_id != feature_id
    ]
    aliases_match = not runtime_alias_mismatches and not annotated_alias_mismatches
    if runtime_alias_mismatches:
        issues.append(
            f"{runtime_path.name} feature_id must equal compound_id row by row: "
            f"{runtime_alias_mismatches[:20]} ({len(runtime_alias_mismatches)} total)"
        )
    if annotated_alias_mismatches:
        issues.append(
            f"{annotated_path.name} feature_id must equal compound_id row by row: "
            f"{annotated_alias_mismatches[:20]} ({len(annotated_alias_mismatches)} total)"
        )

    mapping_set = {value for value in mapping_ids if value}
    runtime_set = {value for value in runtime_ids if value}
    annotated_set = {value for value in annotated_ids if value}
    missing_runtime = sorted(mapping_set - runtime_set, key=feature_id_sort_key)
    unexpected_runtime = sorted(runtime_set - mapping_set, key=feature_id_sort_key)
    unexpected_annotated = sorted(annotated_set - mapping_set, key=feature_id_sort_key)
    runtime_matches = not missing_runtime and not unexpected_runtime
    annotated_subset = not unexpected_annotated
    if not runtime_matches:
        issues.append(
            "final_runtime_seeds_snapshot.csv Feature IDs must exactly equal enhanced_mapping_table.csv; "
            f"missing={missing_runtime[:20]} ({len(missing_runtime)} total), "
            f"unexpected={unexpected_runtime[:20]} ({len(unexpected_runtime)} total)"
        )
    if not annotated_subset:
        issues.append(
            "final_annotated_seeds.csv contains Feature IDs outside enhanced_mapping_table.csv: "
            f"{unexpected_annotated[:20]} ({len(unexpected_annotated)} total)"
        )

    empty_mapping_key_lines: list[int] = []
    empty_runtime_key_lines: list[int] = []
    empty_annotated_key_lines: list[int] = []
    mapping_keys: list[str] = []
    runtime_keys: list[str] = []
    annotated_keys: list[str] = []
    mapping_pairs: set[tuple[str, str]] = set()
    runtime_pairs: set[tuple[str, str]] = set()
    annotated_pairs: set[tuple[str, str]] = set()
    for index, (row, feature_id) in enumerate(zip(mapping_rows, mapping_ids), start=2):
        key = _annotation_key(row)
        if not key:
            empty_mapping_key_lines.append(index)
            continue
        mapping_keys.append(key)
        if feature_id:
            mapping_pairs.add((feature_id, key))
    for index, (row, feature_id) in enumerate(zip(runtime_rows, runtime_ids), start=2):
        key = _annotation_key(row)
        if not key:
            empty_runtime_key_lines.append(index)
            continue
        runtime_keys.append(key)
        if feature_id:
            runtime_pairs.add((feature_id, key))
    for index, (row, feature_id) in enumerate(zip(annotated_rows, annotated_ids), start=2):
        key = _annotation_key(row)
        if not key:
            empty_annotated_key_lines.append(index)
            continue
        annotated_keys.append(key)
        if feature_id:
            annotated_pairs.add((feature_id, key))
    if empty_mapping_key_lines:
        issues.append(
            f"{mapping_path.name} has rows without a stable annotation key at lines {empty_mapping_key_lines[:20]}"
        )
    if empty_runtime_key_lines:
        issues.append(
            f"{runtime_path.name} has rows without a stable annotation key at lines {empty_runtime_key_lines[:20]}"
        )
    if empty_annotated_key_lines:
        issues.append(
            f"{annotated_path.name} has rows without a stable annotation key at lines {empty_annotated_key_lines[:20]}"
        )

    duplicate_annotated_keys = sorted(
        key for key, count in Counter(annotated_keys).items() if count > 1
    )
    annotated_keys_unique = not duplicate_annotated_keys
    if duplicate_annotated_keys:
        issues.append(
            f"{annotated_path.name} contains duplicate normalized annotation keys: {duplicate_annotated_keys[:20]}"
        )
    mapping_key_set = set(mapping_keys)
    annotated_key_set = set(annotated_keys)
    missing_annotation_keys = sorted(mapping_key_set - annotated_key_set)
    unexpected_annotation_keys = sorted(annotated_key_set - mapping_key_set)
    annotation_key_sets_match = not missing_annotation_keys and not unexpected_annotation_keys
    if not annotation_key_sets_match:
        issues.append(
            "final_annotated_seeds.csv annotation-key set must equal enhanced_mapping_table.csv; "
            f"missing={missing_annotation_keys[:20]} ({len(missing_annotation_keys)} total), "
            f"unexpected={unexpected_annotation_keys[:20]} ({len(unexpected_annotation_keys)} total)"
        )
    unexpected_pairs = sorted(annotated_pairs - mapping_pairs)
    annotated_pairs_match = not unexpected_pairs
    if not annotated_pairs_match:
        issues.append(
            "final_annotated_seeds.csv contains stale Feature ID/annotation pairs: "
            f"{unexpected_pairs[:20]} ({len(unexpected_pairs)} total)"
        )
    unexpected_runtime_pairs = sorted(runtime_pairs - mapping_pairs)
    runtime_pairs_match = not unexpected_runtime_pairs and not empty_runtime_key_lines
    if not runtime_pairs_match:
        issues.append(
            "final_runtime_seeds_snapshot.csv contains stale Feature ID/annotation pairs: "
            f"{unexpected_runtime_pairs[:20]} ({len(unexpected_runtime_pairs)} total)"
        )

    checks = {
        "feature_ids_unique_and_canonical": {
            "ok": (
                mapping_ids_ok and runtime_ids_ok and annotated_ids_ok and
                runtime_feature_ids_ok and annotated_feature_ids_ok and aliases_match
            ),
            "mapping_count": len(mapping_ids),
            "runtime_count": len(runtime_ids),
            "annotated_count": len(annotated_ids),
            "runtime_alias_mismatch_count": len(runtime_alias_mismatches),
            "annotated_alias_mismatch_count": len(annotated_alias_mismatches),
        },
        "runtime_ids_equal_authoritative_mapping_ids": {
            "ok": runtime_matches,
            "missing_count": len(missing_runtime),
            "unexpected_count": len(unexpected_runtime),
            "missing_examples": missing_runtime[:20],
            "unexpected_examples": unexpected_runtime[:20],
        },
        "annotated_ids_subset_authoritative_mapping_ids": {
            "ok": annotated_subset,
            "unexpected_count": len(unexpected_annotated),
            "unexpected_examples": unexpected_annotated[:20],
        },
        "annotated_annotation_keys_match_and_are_unique": {
            "ok": annotation_key_sets_match and annotated_keys_unique and not empty_mapping_key_lines and not empty_annotated_key_lines,
            "mapping_key_count": len(mapping_key_set),
            "annotated_key_count": len(annotated_key_set),
            "missing_count": len(missing_annotation_keys),
            "unexpected_count": len(unexpected_annotation_keys),
            "duplicate_count": len(duplicate_annotated_keys),
        },
        "annotated_feature_annotation_pairs_are_current": {
            "ok": annotated_pairs_match,
            "unexpected_count": len(unexpected_pairs),
            "unexpected_examples": [list(pair) for pair in unexpected_pairs[:20]],
        },
        "runtime_feature_annotation_pairs_are_current": {
            "ok": runtime_pairs_match,
            "unexpected_count": len(unexpected_runtime_pairs),
            "unexpected_examples": [list(pair) for pair in unexpected_runtime_pairs[:20]],
        },
    }
    return {
        "evaluated": True,
        "ok": all(check["ok"] for check in checks.values()),
        "checks": checks,
    }


def validate_result_contract(output_dir: Path, *, run_started_at: float | None = None) -> Dict[str, Any]:
    output_dir = Path(output_dir)
    issues: list[str] = []
    artifacts: Dict[str, Dict[str, Any]] = {}
    for name, spec in RESULT_ARTIFACTS.items():
        path = output_dir / str(spec["filename"])
        exists = path.is_file()
        fresh = bool(exists)
        if exists and run_started_at is not None:
            # FAT/NTFS timestamp resolution and antivirus scanning can skew by a fraction of a second.
            fresh = path.stat().st_mtime + 2.0 >= float(run_started_at)
        artifact: Dict[str, Any] = {
            "name": name,
            "filename": path.name,
            "path": str(path) if exists and fresh else "",
            "required": bool(spec["required"]),
            "present": exists,
            "fresh": fresh,
            "size_bytes": path.stat().st_size if exists else 0,
        }
        if exists and fresh and spec["kind"] == "csv":
            try:
                columns = _csv_columns(path)
                artifact["columns"] = columns
                missing_groups = _missing_column_groups(columns, CSV_REQUIRED_COLUMN_GROUPS.get(name, ()))
                if missing_groups:
                    artifact["missing_column_groups"] = missing_groups
                    issues.append(f"{path.name} is missing required column groups: {missing_groups}")
            except Exception as exc:
                artifact["read_error"] = str(exc)
                issues.append(f"Unable to read {path.name}: {exc}")
        elif exists and fresh and spec["kind"] == "json":
            try:
                payload = json.loads(path.read_text(encoding="utf-8-sig"))
                artifact["json_type"] = type(payload).__name__
                if name == "summary" and not isinstance(payload, Mapping):
                    issues.append(f"{path.name} must contain a JSON object.")
            except Exception as exc:
                artifact["read_error"] = str(exc)
                issues.append(f"Unable to read {path.name}: {exc}")
        if spec["required"] and not (exists and fresh):
            state = "stale" if exists else "missing"
            issues.append(f"Required result artifact is {state}: {path.name}")
        artifacts[name] = artifact

    set_invariants = _validate_seed_set_invariants(output_dir, artifacts, issues)

    return {
        "contract_ok": not issues,
        "backend_contract_version": BACKEND_CONTRACT_VERSION,
        "result_contract_version": RESULT_CONTRACT_VERSION,
        "feature_id_policy": FEATURE_ID_POLICY,
        "output_dir": str(output_dir),
        "issues": issues,
        "artifacts": artifacts,
        "set_invariants": set_invariants,
    }


def write_result_contract_manifest(output_dir: Path, report: Mapping[str, Any]) -> Path:
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    path = output_dir / RESULT_MANIFEST_FILENAME
    path.write_text(json.dumps(dict(report), ensure_ascii=False, indent=2), encoding="utf-8")
    return path
