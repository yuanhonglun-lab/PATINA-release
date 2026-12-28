from __future__ import annotations

"""Read-only audit of numeric Feature IDs in one completed XP-UT run.

The audit deliberately inspects only fields that belong to the Feature-ID
identity domain.  Chemical identifiers such as PRPN/PMD IDs, PubChem CIDs,
InChIKeys, and candidate IDs are never interpreted as Feature IDs.
"""

import argparse
import csv
import json
import re
import sys
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence


REPORT_SCHEMA = "xput-numeric-feature-id-audit/v1"
NUMERIC_FEATURE_ID = re.compile(r"^[0-9]+$")
LEGACY_RMP_FEATURE_ID = re.compile(
    r"(?<![A-Za-z0-9_])RMP[_:\-\s]*0*[0-9]+(?![A-Za-z0-9_])",
    flags=re.IGNORECASE,
)

# These keys mirror the backend's Feature-ID output boundary.  Chemical
# identity keys are intentionally absent.
SCALAR_FEATURE_ID_FIELDS = frozenset(
    {
        "feature_id",
        "feature_id_a",
        "feature_id_b",
        "signal_id",
        "signal_a",
        "signal_b",
        "unknown_id",
        "target_signal_id",
        "source_signal_id",
        "source_seed_id",
        "bridge_id",
        "query_signal_id",
        "source_root_id",
    }
)
LIST_FEATURE_ID_FIELDS = frozenset(
    {
        "root_seed_ids",
        "source_root_ids",
        "nam_fallback_seed_ids",
        # The Merged-591 postprocessor writes these as semicolon-separated
        # Feature IDs despite the historical compound wording.
        "root_seed_feature_id",
        "root_seed_compound_id",
    }
)
ID_LIST_JSON_FIELDS = frozenset(
    {
        "support_seed_ids_all_json",
        "support_bridges_all_json",
    }
)
STRUCTURED_TRACE_FIELDS = frozenset(
    {
        "winning_support_records_json",
        "candidate_support_trace_json",
        "winning_support_records",
        "candidate_support_trace",
    }
)
BACKEND_FILE_FEATURE_ID_FIELDS = {
    # These two backend artifacts use compound_id for the signal Feature ID,
    # while compound_id elsewhere in backend outputs can be a chemical ID.
    "final_annotated_seeds.csv": frozenset({"compound_id"}),
    "final_runtime_seeds_snapshot.csv": frozenset({"compound_id"}),
}
AUDITED_BACKEND_SUFFIXES = frozenset({".csv", ".tsv", ".json"})

REQUIRED_BACKEND_TABLES = (
    "enhanced_mapping_table.csv",
    "detailed_results_all_iterations.csv",
)
OPTIONAL_BACKEND_ARTIFACTS = (
    "support_records.csv",
    "propagation_edges.csv",
    "enhanced_mapping_table_with_seed_trace.csv",
    "detailed_results_all_iterations_with_seed_trace.csv",
    "root_seed_traceability_summary.json",
)


def _raise_csv_field_limit() -> None:
    limit = sys.maxsize
    while limit > 0:
        try:
            csv.field_size_limit(limit)
            return
        except OverflowError:
            limit //= 10


_raise_csv_field_limit()


@dataclass
class FileAudit:
    path: str
    role: str
    critical: bool
    kind: str
    records_scanned: int = 0
    feature_id_values_checked: int = 0
    feature_id_tokens_checked: int = 0
    legacy_rmp_tokens: int = 0
    violations: int = 0


class NumericFeatureIdAuditor:
    def __init__(self, run_dir: Path, *, max_violations: int = 200) -> None:
        self.run_dir = Path(run_dir).expanduser().resolve()
        self.max_violations = max(1, int(max_violations))
        self.files: list[FileAudit] = []
        self.requirements: list[dict[str, Any]] = []
        self.warnings: list[str] = []
        self.skipped_optional: list[str] = []
        self.violations: list[dict[str, Any]] = []
        self.violation_count = 0
        self.legacy_rmp_tokens = 0

    def _relative(self, path: Path) -> str:
        try:
            return Path(path).resolve().relative_to(self.run_dir).as_posix()
        except ValueError:
            return str(Path(path).resolve())

    @staticmethod
    def _shown_value(value: Any, limit: int = 180) -> str:
        text = str(value)
        return text if len(text) <= limit else text[: limit - 3] + "..."

    def _add_violation(
        self,
        *,
        path: Path,
        location: str,
        field: str,
        value: Any,
        reason: str,
        stats: FileAudit | None = None,
    ) -> None:
        self.violation_count += 1
        if stats is not None:
            stats.violations += 1
        if len(self.violations) < self.max_violations:
            self.violations.append(
                {
                    "path": self._relative(path),
                    "location": str(location),
                    "field": str(field),
                    "value": self._shown_value(value),
                    "reason": str(reason),
                }
            )

    def _new_file(self, path: Path, *, role: str, critical: bool, kind: str) -> FileAudit:
        stats = FileAudit(
            path=self._relative(path),
            role=role,
            critical=bool(critical),
            kind=kind,
        )
        self.files.append(stats)
        return stats

    def _record_requirement(
        self,
        name: str,
        paths: Sequence[Path],
        *,
        critical: bool,
        expected: str,
    ) -> None:
        present = bool(paths)
        self.requirements.append(
            {
                "name": name,
                "critical": bool(critical),
                "present": present,
                "paths": [self._relative(path) for path in paths],
                "expected": expected,
            }
        )
        if present:
            return
        if critical:
            self._add_violation(
                path=self.run_dir,
                location="run layout",
                field=name,
                value="",
                reason=f"missing_critical_input: {expected}",
            )
        else:
            message = f"Optional input not present (skipped): {expected}"
            self.warnings.append(message)
            self.skipped_optional.append(name)

    def _check_token(
        self,
        token: Any,
        *,
        path: Path,
        location: str,
        field: str,
        stats: FileAudit,
    ) -> None:
        if token is None or token == "":
            return
        text = str(token)
        stats.feature_id_tokens_checked += 1
        legacy_matches = len(LEGACY_RMP_FEATURE_ID.findall(text))
        if legacy_matches:
            stats.legacy_rmp_tokens += legacy_matches
            self.legacy_rmp_tokens += legacy_matches
        if NUMERIC_FEATURE_ID.fullmatch(text) is None:
            self._add_violation(
                path=path,
                location=location,
                field=field,
                value=text,
                reason="non_numeric_feature_id",
                stats=stats,
            )

    @staticmethod
    def _looks_like_json(text: str) -> bool:
        stripped = text.strip()
        return (
            bool(stripped)
            and stripped[:1] in {"[", "{"}
            and stripped[-1:] in {"]", "}"}
        )

    def _decode_json(
        self,
        value: Any,
        *,
        path: Path,
        location: str,
        field: str,
        stats: FileAudit,
    ) -> tuple[bool, Any]:
        if not isinstance(value, str):
            return True, value
        text = value.strip()
        if not text:
            return True, None
        try:
            payload: Any = json.loads(text)
        except (json.JSONDecodeError, TypeError, ValueError):
            # The container is part of the audited Feature-ID domain even when
            # malformed JSON prevents token-level traversal.  Preserve a
            # separate legacy-token count without scanning unrelated chemical
            # metadata elsewhere in the row.
            legacy_matches = len(LEGACY_RMP_FEATURE_ID.findall(value))
            if legacy_matches:
                stats.legacy_rmp_tokens += legacy_matches
                self.legacy_rmp_tokens += legacy_matches
            self._add_violation(
                path=path,
                location=location,
                field=field,
                value=value,
                reason="invalid_nested_json",
                stats=stats,
            )
            return False, None
        # Some exported cells contain a JSON string that itself contains a
        # JSON array/object.  Decode at most two additional layers.
        for _ in range(2):
            if not isinstance(payload, str) or not self._looks_like_json(payload):
                break
            try:
                payload = json.loads(payload)
            except (json.JSONDecodeError, TypeError, ValueError):
                break
        return True, payload

    def _check_feature_value(
        self,
        value: Any,
        *,
        path: Path,
        location: str,
        field: str,
        stats: FileAudit,
        list_value: bool = False,
        count_value: bool = True,
    ) -> None:
        if count_value:
            stats.feature_id_values_checked += 1
        if value is None or value == "":
            return
        if isinstance(value, Mapping):
            self._add_violation(
                path=path,
                location=location,
                field=field,
                value=value,
                reason="feature_id_field_contains_object",
                stats=stats,
            )
            return
        if isinstance(value, Sequence) and not isinstance(value, (str, bytes, bytearray)):
            for index, item in enumerate(value):
                self._check_feature_value(
                    item,
                    path=path,
                    location=f"{location}[{index}]",
                    field=field,
                    stats=stats,
                    list_value=False,
                    count_value=False,
                )
            return

        if isinstance(value, str):
            if not value:
                return
            if self._looks_like_json(value):
                valid, decoded = self._decode_json(
                    value,
                    path=path,
                    location=location,
                    field=field,
                    stats=stats,
                )
                if valid:
                    self._check_feature_value(
                        decoded,
                        path=path,
                        location=location,
                        field=field,
                        stats=stats,
                        list_value=list_value,
                        count_value=False,
                    )
                return
            if list_value:
                for index, item in enumerate(value.split(";")):
                    if item == "":
                        continue
                    self._check_token(
                        item,
                        path=path,
                        location=f"{location}[{index}]",
                        field=field,
                        stats=stats,
                    )
                return

        self._check_token(
            value,
            path=path,
            location=location,
            field=field,
            stats=stats,
        )

    def _walk_json(
        self,
        value: Any,
        *,
        path: Path,
        location: str,
        stats: FileAudit,
        depth: int = 0,
        values_are_ids: bool = False,
    ) -> None:
        if depth > 32:
            self._add_violation(
                path=path,
                location=location,
                field="nested_json",
                value="",
                reason="nested_json_depth_exceeded",
                stats=stats,
            )
            return
        if values_are_ids:
            if isinstance(value, Mapping):
                for key, nested in value.items():
                    self._walk_json(
                        nested,
                        path=path,
                        location=f"{location}.{key}",
                        stats=stats,
                        depth=depth + 1,
                    )
                return
            if isinstance(value, Sequence) and not isinstance(value, (str, bytes, bytearray)):
                for index, nested in enumerate(value):
                    self._check_feature_value(
                        nested,
                        path=path,
                        location=f"{location}[{index}]",
                        field="feature_id_list",
                        stats=stats,
                    )
                return
            self._check_feature_value(
                value,
                path=path,
                location=location,
                field="feature_id_list",
                stats=stats,
            )
            return

        if isinstance(value, Mapping):
            for raw_key, nested in value.items():
                key = str(raw_key).strip().casefold()
                nested_location = f"{location}.{raw_key}"
                if key in SCALAR_FEATURE_ID_FIELDS:
                    self._check_feature_value(
                        nested,
                        path=path,
                        location=nested_location,
                        field=key,
                        stats=stats,
                    )
                elif key in LIST_FEATURE_ID_FIELDS:
                    self._check_feature_value(
                        nested,
                        path=path,
                        location=nested_location,
                        field=key,
                        stats=stats,
                        list_value=True,
                    )
                elif key in ID_LIST_JSON_FIELDS:
                    valid, decoded = self._decode_json(
                        nested,
                        path=path,
                        location=nested_location,
                        field=key,
                        stats=stats,
                    )
                    if valid and decoded is not None:
                        self._walk_json(
                            decoded,
                            path=path,
                            location=nested_location,
                            stats=stats,
                            depth=depth + 1,
                            values_are_ids=True,
                        )
                elif key in STRUCTURED_TRACE_FIELDS:
                    valid, decoded = self._decode_json(
                        nested,
                        path=path,
                        location=nested_location,
                        field=key,
                        stats=stats,
                    )
                    if valid and decoded is not None:
                        self._walk_json(
                            decoded,
                            path=path,
                            location=nested_location,
                            stats=stats,
                            depth=depth + 1,
                        )
                else:
                    self._walk_json(
                        nested,
                        path=path,
                        location=nested_location,
                        stats=stats,
                        depth=depth + 1,
                    )
            return
        if isinstance(value, Sequence) and not isinstance(value, (str, bytes, bytearray)):
            for index, nested in enumerate(value):
                self._walk_json(
                    nested,
                    path=path,
                    location=f"{location}[{index}]",
                    stats=stats,
                    depth=depth + 1,
                )
            return
        if isinstance(value, str) and self._looks_like_json(value):
            valid, decoded = self._decode_json(
                value,
                path=path,
                location=location,
                field="nested_json",
                stats=stats,
            )
            if valid and decoded is not None:
                self._walk_json(
                    decoded,
                    path=path,
                    location=location,
                    stats=stats,
                    depth=depth + 1,
                )

    @staticmethod
    def _delimiter(path: Path) -> str:
        return "\t" if path.suffix.lower() == ".tsv" else ","

    def _scan_mgf(self, path: Path, *, role: str, critical: bool) -> None:
        stats = self._new_file(path, role=role, critical=critical, kind="mgf")
        title_count = 0
        try:
            with path.open("r", encoding="utf-8-sig", errors="replace") as handle:
                for line_number, raw_line in enumerate(handle, start=1):
                    line = raw_line.rstrip("\r\n")
                    match = re.match(r"^\s*TITLE\s*=(.*)$", line, flags=re.IGNORECASE)
                    if not match:
                        continue
                    title_count += 1
                    self._check_feature_value(
                        match.group(1),
                        path=path,
                        location=f"line {line_number}",
                        field="TITLE",
                        stats=stats,
                    )
        except OSError as exc:
            self._add_violation(
                path=path,
                location="file",
                field="TITLE",
                value="",
                reason=f"file_read_error: {exc}",
                stats=stats,
            )
            return
        stats.records_scanned = title_count
        if title_count == 0:
            self._add_violation(
                path=path,
                location="file",
                field="TITLE",
                value="",
                reason="missing_feature_id_values",
                stats=stats,
            )

    def _scan_runtime_table(
        self,
        path: Path,
        *,
        role: str,
        critical: bool,
        fields: Iterable[str],
    ) -> None:
        stats = self._new_file(path, role=role, critical=critical, kind="table")
        wanted = {str(field).casefold() for field in fields}
        try:
            with path.open("r", encoding="utf-8-sig", newline="") as handle:
                reader = csv.DictReader(handle, delimiter=self._delimiter(path))
                columns = {
                    str(name or "").strip().casefold(): str(name or "")
                    for name in (reader.fieldnames or [])
                }
                missing = sorted(wanted - set(columns))
                if missing:
                    self._add_violation(
                        path=path,
                        location="header",
                        field=",".join(missing),
                        value=",".join(columns.values()),
                        reason="missing_feature_id_columns",
                        stats=stats,
                    )
                for row_index, row in enumerate(reader, start=2):
                    stats.records_scanned += 1
                    for key in sorted(wanted & set(columns)):
                        original = columns[key]
                        self._check_feature_value(
                            row.get(original),
                            path=path,
                            location=f"row {row_index}",
                            field=key,
                            stats=stats,
                        )
        except (OSError, csv.Error, UnicodeError) as exc:
            self._add_violation(
                path=path,
                location="file",
                field="table",
                value="",
                reason=f"file_read_error: {exc}",
                stats=stats,
            )

    def _scan_backend_table(self, path: Path, *, critical: bool) -> None:
        stats = self._new_file(path, role="backend_output", critical=critical, kind="table")
        try:
            with path.open("r", encoding="utf-8-sig", newline="") as handle:
                reader = csv.DictReader(handle, delimiter=self._delimiter(path))
                columns = {
                    str(name or "").strip().casefold(): str(name or "")
                    for name in (reader.fieldnames or [])
                }
                file_specific_fields = BACKEND_FILE_FEATURE_ID_FIELDS.get(
                    path.name.casefold(), frozenset()
                )
                direct = sorted(
                    set(columns)
                    & (SCALAR_FEATURE_ID_FIELDS | LIST_FEATURE_ID_FIELDS | file_specific_fields)
                )
                containers = sorted(set(columns) & (ID_LIST_JSON_FIELDS | STRUCTURED_TRACE_FIELDS))
                if critical and not direct:
                    self._add_violation(
                        path=path,
                        location="header",
                        field="feature_id_columns",
                        value=",".join(columns.values()),
                        reason="missing_feature_id_columns",
                        stats=stats,
                    )
                for row_index, row in enumerate(reader, start=2):
                    stats.records_scanned += 1
                    for key in direct:
                        self._check_feature_value(
                            row.get(columns[key]),
                            path=path,
                            location=f"row {row_index}",
                            field=key,
                            stats=stats,
                            list_value=key in LIST_FEATURE_ID_FIELDS,
                        )
                    for key in containers:
                        raw_value = row.get(columns[key])
                        if raw_value in (None, ""):
                            continue
                        valid, decoded = self._decode_json(
                            raw_value,
                            path=path,
                            location=f"row {row_index}",
                            field=key,
                            stats=stats,
                        )
                        if not valid or decoded is None:
                            continue
                        self._walk_json(
                            decoded,
                            path=path,
                            location=f"row {row_index}.{key}",
                            stats=stats,
                            values_are_ids=key in ID_LIST_JSON_FIELDS,
                        )
        except (OSError, csv.Error, UnicodeError) as exc:
            self._add_violation(
                path=path,
                location="file",
                field="table",
                value="",
                reason=f"file_read_error: {exc}",
                stats=stats,
            )

    def _scan_backend_json(self, path: Path, *, critical: bool = False) -> None:
        stats = self._new_file(path, role="backend_output", critical=critical, kind="json")
        try:
            payload = json.loads(path.read_text(encoding="utf-8-sig"))
        except (OSError, UnicodeError, json.JSONDecodeError) as exc:
            self._add_violation(
                path=path,
                location="$",
                field="json",
                value="",
                reason=f"file_read_error: {exc}",
                stats=stats,
            )
            return
        stats.records_scanned = 1
        self._walk_json(payload, path=path, location="$", stats=stats)

    @staticmethod
    def _unique(paths: Iterable[Path]) -> list[Path]:
        return sorted({Path(path).resolve() for path in paths}, key=lambda item: str(item).casefold())

    def _glob_many(self, root: Path, patterns: Sequence[str]) -> list[Path]:
        return self._unique(
            path
            for pattern in patterns
            for path in root.glob(pattern)
            if path.is_file()
        )

    def run(self) -> dict[str, Any]:
        if not self.run_dir.is_dir():
            self._record_requirement(
                "run_dir",
                [],
                critical=True,
                expected=f"XP-UT run directory: {self.run_dir}",
            )
            return self.report()

        runtime_dir = self.run_dir / "runtime_inputs"
        backend_dir = self.run_dir / "backend_outputs"
        if not runtime_dir.is_dir():
            self._record_requirement(
                "runtime_inputs_dir",
                [],
                critical=True,
                expected=str(runtime_dir),
            )
        else:
            mgf_paths = self._glob_many(runtime_dir, ("*.mgf",))
            full_seed_paths = self._unique(
                path
                for path in runtime_dir.glob("*merged591*.tsv")
                if path.is_file() and "loader_" not in path.name.casefold()
            )
            loader_seed_paths = self._glob_many(runtime_dir, ("*loader_seed_preview.tsv",))
            loader_unknown_paths = self._glob_many(runtime_dir, ("*loader_unknown_preview.tsv",))
            fused_paths = self._glob_many(runtime_dir, ("*fused_network*.tsv", "*fused*.tsv"))
            abundance_paths = self._glob_many(runtime_dir, ("*abundance_network*.tsv", "*abundance*.gork_network.tsv"))
            ms2_network_paths = self._glob_many(runtime_dir, ("*ms2_similarity*.tsv", "*ms2*.gork_network.tsv"))

            groups = (
                ("runtime_mgf", mgf_paths, True, "runtime MGF with numeric TITLE values"),
                ("full_merged591_seed", full_seed_paths, True, "full Merged-591 seed TSV"),
                ("loader_seed_preview", loader_seed_paths, True, "backend loader seed preview TSV"),
                ("loader_unknown_preview", loader_unknown_paths, False, "backend loader unknown preview TSV"),
                ("fused_network", fused_paths, True, "fused network TSV"),
                ("abundance_network", abundance_paths, True, "raw abundance network TSV"),
                ("ms2_network", ms2_network_paths, True, "raw MS2 network TSV"),
            )
            for name, paths, critical, expected in groups:
                self._record_requirement(name, paths, critical=critical, expected=expected)

            for path in mgf_paths:
                self._scan_mgf(path, role="runtime_mgf", critical=True)
            for path in full_seed_paths:
                self._scan_runtime_table(
                    path,
                    role="full_merged591_seed",
                    critical=True,
                    fields=("compound_id",),
                )
            for path in loader_seed_paths:
                self._scan_runtime_table(
                    path,
                    role="loader_seed_preview",
                    critical=True,
                    fields=("compound_id",),
                )
            for path in loader_unknown_paths:
                self._scan_runtime_table(
                    path,
                    role="loader_unknown_preview",
                    critical=False,
                    fields=("compound_id",),
                )
            for role, paths in (
                ("fused_network", fused_paths),
                ("abundance_network", abundance_paths),
                ("ms2_network", ms2_network_paths),
            ):
                for path in paths:
                    self._scan_runtime_table(
                        path,
                        role=role,
                        critical=True,
                        fields=("signal_a", "signal_b"),
                    )

        if not backend_dir.is_dir():
            self._record_requirement(
                "backend_outputs_dir",
                [],
                critical=True,
                expected=str(backend_dir),
            )
        else:
            required_backend_paths = [backend_dir / name for name in REQUIRED_BACKEND_TABLES]
            for path in required_backend_paths:
                self._record_requirement(
                    f"backend_{path.stem}",
                    [path] if path.is_file() else [],
                    critical=True,
                    expected=str(path),
                )
            for name in OPTIONAL_BACKEND_ARTIFACTS:
                path = backend_dir / name
                self._record_requirement(
                    f"optional_backend_{Path(name).stem}",
                    [path] if path.is_file() else [],
                    critical=False,
                    expected=str(path),
                )

            for path in sorted(backend_dir.rglob("*"), key=lambda item: str(item).casefold()):
                if not path.is_file() or path.suffix.lower() not in AUDITED_BACKEND_SUFFIXES:
                    continue
                critical = path.name in REQUIRED_BACKEND_TABLES
                if path.suffix.lower() == ".json":
                    self._scan_backend_json(path, critical=critical)
                else:
                    self._scan_backend_table(path, critical=critical)

        return self.report()

    def report(self) -> dict[str, Any]:
        totals = {
            "files_scanned": len(self.files),
            "records_scanned": sum(item.records_scanned for item in self.files),
            "feature_id_values_checked": sum(item.feature_id_values_checked for item in self.files),
            "feature_id_tokens_checked": sum(item.feature_id_tokens_checked for item in self.files),
            "legacy_rmp_tokens": self.legacy_rmp_tokens,
            "violations": self.violation_count,
            "warnings": len(self.warnings),
            "skipped_optional": len(self.skipped_optional),
        }
        return {
            "schema": REPORT_SCHEMA,
            "ok": self.violation_count == 0,
            "status": "passed" if self.violation_count == 0 else "failed",
            "run_dir": str(self.run_dir),
            "read_only": True,
            "feature_id_pattern": NUMERIC_FEATURE_ID.pattern,
            "legacy_rmp_pattern": LEGACY_RMP_FEATURE_ID.pattern,
            "scope": {
                "runtime_mgf_title": True,
                "runtime_seed_compound_id": True,
                "runtime_network_signal_endpoints": True,
                "backend_whitelisted_feature_id_fields": sorted(
                    SCALAR_FEATURE_ID_FIELDS | LIST_FEATURE_ID_FIELDS
                ),
                "backend_file_specific_feature_id_fields": {
                    name: sorted(fields)
                    for name, fields in sorted(BACKEND_FILE_FEATURE_ID_FIELDS.items())
                },
                "nested_support_trace_json": sorted(
                    ID_LIST_JSON_FIELDS | STRUCTURED_TRACE_FIELDS
                ),
                "chemical_identity_fields_excluded": [
                    "annotation_key",
                    "candidate_id",
                    "compound_id (except runtime and final seed Feature-ID tables)",
                    "inchikey",
                    "pmd_compound_id",
                    "pubchem_cid",
                ],
            },
            "summary": totals,
            "requirements": self.requirements,
            "files": [asdict(item) for item in self.files],
            "warnings": self.warnings,
            "skipped_optional": self.skipped_optional,
            "violations": self.violations,
            "violations_truncated": max(0, self.violation_count - len(self.violations)),
        }


def audit_run(run_dir: str | Path, *, max_violations: int = 200) -> dict[str, Any]:
    return NumericFeatureIdAuditor(
        Path(run_dir),
        max_violations=max_violations,
    ).run()


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Read one XP-UT run without modifying it and verify that every audited "
            "Feature-ID token is numeric-only."
        )
    )
    parser.add_argument("--run-dir", required=True, help="Completed XP-UT run directory to audit.")
    parser.add_argument(
        "--max-violations",
        type=int,
        default=200,
        help="Maximum violation details retained in stdout JSON (default: 200).",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    payload = audit_run(args.run_dir, max_violations=max(1, args.max_violations))
    print(json.dumps(payload, ensure_ascii=True, indent=2))
    return 0 if payload.get("status") == "passed" else 1


if __name__ == "__main__":
    raise SystemExit(main())
