from __future__ import annotations

import argparse
import ast
import json
import re
from collections import Counter
from dataclasses import dataclass
from pathlib import Path, PurePosixPath
from typing import Iterable, Iterator


CJK_TEXT = re.compile(r"[\u3400-\u4dbf\u4e00-\u9fff\uf900-\ufaff]")
LEGACY_FEATURE_ID = re.compile(
    r"(?<![A-Za-z0-9_])RMP[_:\-\s]*0*[0-9]+(?![A-Za-z0-9_])",
    re.IGNORECASE,
)
LEGACY_RMP_REFERENCE = re.compile(
    r"(?<![A-Za-z0-9_])RMP(?![A-Za-z0-9_])",
    re.IGNORECASE,
)
LOCALIZED_DESTINATION = re.compile(
    r"(?:^|/)[^/]*_(?:CN|ZH|EN)(?:[_.]|$)",
    re.IGNORECASE,
)

EXCLUDED_TEAM_ASSETS = frozenset(
    {
        "README_START_HERE_CN.md",
        "README_START_HERE_EN.md",
        "docs/DEMO_WALKTHROUGH_CN.md",
        "docs/DEMO_WALKTHROUGH_EN.md",
    }
)
TEXT_EXTENSIONS = frozenset(
    {
        ".bat",
        ".cmd",
        ".csv",
        ".html",
        ".json",
        ".md",
        ".mgf",
        ".ps1",
        ".py",
        ".rst",
        ".tsv",
        ".txt",
        ".yaml",
        ".yml",
    }
)
USER_DOCUMENT_EXTENSIONS = frozenset(
    {".bat", ".cmd", ".html", ".md", ".ps1", ".rst", ".txt"}
)

LOGGER_METHODS = frozenset(
    {"critical", "debug", "error", "exception", "info", "log", "warning", "warn"}
)
GUI_TEXT_METHODS = frozenset(
    {
        "addItem",
        "addItems",
        "addTab",
        "insertItem",
        "insertItems",
        "insertTab",
        "setAccessibleDescription",
        "setAccessibleName",
        "setDetailedText",
        "setFormat",
        "setHeaderLabels",
        "setHorizontalHeaderLabels",
        "setInformativeText",
        "setItemText",
        "setLabelText",
        "setPlaceholderText",
        "setPrefix",
        "setStatusTip",
        "setSuffix",
        "setTabText",
        "setTabToolTip",
        "setText",
        "setTitle",
        "setToolTip",
        "setVerticalHeaderLabels",
        "setWhatsThis",
        "setWindowTitle",
        "showMessage",
    }
)
GUI_TEXT_CONSTRUCTORS = frozenset(
    {
        "QAction",
        "QCheckBox",
        "QCommandLinkButton",
        "QDockWidget",
        "QErrorMessage",
        "QGroupBox",
        "QLabel",
        "QLineEdit",
        "QListWidgetItem",
        "QMenu",
        "QMessageBox",
        "QProgressDialog",
        "QPushButton",
        "QRadioButton",
        "QStandardItem",
        "QTableWidgetItem",
        "QToolButton",
        "QTreeWidgetItem",
    }
)
GUI_DIALOG_TYPES = frozenset({"QFileDialog", "QInputDialog", "QMessageBox"})
ARGPARSE_CALLS = frozenset(
    {"ArgumentParser", "add_argument", "add_parser", "add_subparsers"}
)
ARGPARSE_TEXT_KEYWORDS = frozenset(
    {"description", "epilog", "help", "metavar", "prog"}
)
TQDM_CALLS = frozenset(
    {"set_description", "set_description_str", "tqdm", "trange", "write"}
)
EXCEPTION_NAMES = frozenset(
    {
        "AssertionError",
        "Exception",
        "FileNotFoundError",
        "ImportError",
        "KeyError",
        "LookupError",
        "NotImplementedError",
        "OSError",
        "RuntimeError",
        "StopIteration",
        "TypeError",
        "ValueError",
    }
)

LEGACY_LAYOUT_ALIASES = frozenset(
    {"\u529b\u5bfc\u5411", "\u5706\u5f62", "\u5c42\u6b21", "\u805a\u7c7b"}
)
LEGACY_SEED_COLUMN_ALIASES = frozenset({"\u4e0a\u673aID", "\u4e0a\u673aid"})
LEGACY_RMP_PARSER_PATTERN = (
    r"^(?:RMP|M|MET|PEAK|PEAKID|SIGNAL|SIGNAL_ID|FEATURE|FEATURE_ID|SPEC_ID|"
    r"QUERY_TITLE|TITLE|ID)[_\-:\s]*0*(\d+)$"
)
LEGACY_FEATURE_ID_PATTERN = r"^RMP0*([0-9]+)$"
LEGACY_FEATURE_ID_TOKEN_PATTERN = (
    r"(?<![A-Za-z0-9_])RMP0*([0-9]+)(?![A-Za-z0-9_])"
)


@dataclass(frozen=True)
class SelectedSource:
    source: Path
    destination: PurePosixPath


def _filtered_tree(source: Path, destination_root: str) -> Iterator[SelectedSource]:
    if not source.is_dir():
        return
    for path in sorted(source.rglob("*")):
        if not path.is_file():
            continue
        relative = path.relative_to(source)
        if "__pycache__" in relative.parts or path.suffix.lower() in {".pyc", ".pyo"}:
            continue
        destination = PurePosixPath(destination_root) / PurePosixPath(relative.as_posix())
        yield SelectedSource(path, destination)


def selected_package_sources(source_root: Path) -> list[SelectedSource]:
    source_root = source_root.resolve()
    selected = list(
        _filtered_tree(
            source_root / "iterative_annotation_studio",
            "iterative_annotation_studio",
        )
    )

    team_root = source_root / "team_demo_assets"
    for entry in _filtered_tree(team_root, ""):
        relative = entry.source.relative_to(team_root).as_posix()
        if relative in EXCLUDED_TEAM_ASSETS:
            continue
        selected.append(SelectedSource(entry.source, PurePosixPath(relative)))

    selected.extend(
        [
            SelectedSource(
                team_root / "README_START_HERE_EN.md",
                PurePosixPath("README_START_HERE.md"),
            ),
            SelectedSource(
                team_root / "docs" / "DEMO_WALKTHROUGH_EN.md",
                PurePosixPath("docs/DEMO_WALKTHROUGH.md"),
            ),
            SelectedSource(source_root / "app.py", PurePosixPath("app.py")),
            SelectedSource(
                source_root / "environment.yml",
                PurePosixPath("environment.yml"),
            ),
            SelectedSource(
                source_root / "requirements.txt",
                PurePosixPath("requirements.txt"),
            ),
            SelectedSource(
                source_root / "README.md",
                PurePosixPath("docs/TECHNICAL_README.md"),
            ),
        ]
    )
    return selected


def _qualified_name(node: ast.AST) -> str:
    parts: list[str] = []
    cursor: ast.AST | None = node
    while isinstance(cursor, ast.Attribute):
        parts.append(cursor.attr)
        cursor = cursor.value
    if isinstance(cursor, ast.Name):
        parts.append(cursor.id)
    return ".".join(reversed(parts))


def _parents(tree: ast.AST) -> dict[ast.AST, ast.AST]:
    return {
        child: parent
        for parent in ast.walk(tree)
        for child in ast.iter_child_nodes(parent)
    }


def _ancestors(
    node: ast.AST,
    parents: dict[ast.AST, ast.AST],
) -> Iterator[ast.AST]:
    cursor = node
    while cursor in parents:
        cursor = parents[cursor]
        yield cursor


def _docstring_nodes(tree: ast.AST) -> set[ast.AST]:
    result: set[ast.AST] = set()
    owners = (ast.Module, ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)
    for node in ast.walk(tree):
        if not isinstance(node, owners) or not node.body:
            continue
        first = node.body[0]
        if (
            isinstance(first, ast.Expr)
            and isinstance(first.value, ast.Constant)
            and isinstance(first.value.value, str)
        ):
            result.add(first.value)
    return result


def _enclosing_function(
    node: ast.AST,
    parents: dict[ast.AST, ast.AST],
) -> str:
    for ancestor in _ancestors(node, parents):
        if isinstance(ancestor, (ast.FunctionDef, ast.AsyncFunctionDef)):
            return ancestor.name
    return ""


def _assigned_container(
    node: ast.AST,
    parents: dict[ast.AST, ast.AST],
    *,
    target_name: str,
    container_types: tuple[type[ast.AST], ...],
) -> ast.AST | None:
    container = parents.get(node)
    if not isinstance(container, container_types):
        return None
    assignment = parents.get(container)
    if not isinstance(assignment, ast.Assign):
        return None
    if any(
        isinstance(target, ast.Name) and target.id == target_name
        for target in assignment.targets
    ):
        return container
    return None


def _allowlisted_cjk_alias(
    destination: str,
    node: ast.Constant,
    parents: dict[ast.AST, ast.AST],
) -> str:
    value = str(node.value)
    function_name = _enclosing_function(node, parents)
    if (
        destination == "iterative_annotation_studio/state.py"
        and value in LEGACY_LAYOUT_ALIASES
        and function_name == "normalize_layout_name"
    ):
        container = _assigned_container(
            node,
            parents,
            target_name="aliases",
            container_types=(ast.Dict,),
        )
        if isinstance(container, ast.Dict) and any(key is node for key in container.keys):
            return "legacy_layout_input_alias"

    if (
        destination
        == "iterative_annotation_studio/backends/gork_pipeline_backend.py"
        and value in LEGACY_SEED_COLUMN_ALIASES
        and function_name in {"_build_compound_id_column", "_validate_seed_file"}
    ):
        container = _assigned_container(
            node,
            parents,
            target_name="id_candidates",
            container_types=(ast.List, ast.Set, ast.Tuple),
        )
        if container is not None:
            return "legacy_seed_column_input_alias"
    return ""


def _assigned_re_compile(
    node: ast.Constant,
    parents: dict[ast.AST, ast.AST],
    *,
    target_name: str,
) -> bool:
    call = parents.get(node)
    if (
        not isinstance(call, ast.Call)
        or _qualified_name(call.func) != "re.compile"
        or not call.args
        or call.args[0] is not node
    ):
        return False
    assignment = parents.get(call)
    return isinstance(assignment, ast.Assign) and any(
        isinstance(target, ast.Name) and target.id == target_name
        for target in assignment.targets
    )


def _allowlisted_rmp_parser(
    destination: str,
    node: ast.Constant,
    parents: dict[ast.AST, ast.AST],
) -> str:
    if (
        destination == "iterative_annotation_studio/feature_ids.py"
        and node.value == LEGACY_FEATURE_ID_PATTERN
        and _assigned_re_compile(
            node,
            parents,
            target_name="_LEGACY_FEATURE_ID_RE",
        )
    ):
        return "legacy_input_only_feature_id_parser"
    if (
        destination == "iterative_annotation_studio/feature_ids.py"
        and node.value == LEGACY_FEATURE_ID_TOKEN_PATTERN
        and _assigned_re_compile(
            node,
            parents,
            target_name="_LEGACY_FEATURE_ID_TOKEN_RE",
        )
    ):
        return "legacy_input_only_feature_id_token_migrator"
    if (
        destination
        != "iterative_annotation_studio/services/pipeline_runner.py"
        or node.value != LEGACY_RMP_PARSER_PATTERN
        or _enclosing_function(node, parents) != "_numeric_signal_key"
    ):
        return ""
    if (
        _assigned_container(
            node,
            parents,
            target_name="patterns",
            container_types=(ast.List, ast.Tuple),
        )
        is not None
    ):
        return "legacy_input_only_rmp_to_numeric_parser"
    return ""


def _keyword_before_call(
    node: ast.AST,
    call: ast.Call,
    parents: dict[ast.AST, ast.AST],
) -> str:
    cursor = node
    while cursor in parents and parents[cursor] is not call:
        cursor = parents[cursor]
        if isinstance(cursor, ast.keyword):
            return str(cursor.arg or "")
    return ""


def _classify_runtime_context(
    node: ast.Constant,
    parents: dict[ast.AST, ast.AST],
) -> str:
    ancestors = list(_ancestors(node, parents))
    if any(isinstance(ancestor, ast.Raise) for ancestor in ancestors):
        return "exception_message"

    for ancestor in ancestors:
        if not isinstance(ancestor, ast.Call):
            continue
        qualified = _qualified_name(ancestor.func)
        parts = qualified.split(".") if qualified else []
        last = parts[-1] if parts else ""
        lowered = [part.lower() for part in parts]
        keyword = _keyword_before_call(node, ancestor, parents)

        if last == "print":
            return "print"
        if last == "log" and "state" in lowered[:-1]:
            return "state_log"
        if last.lower() in LOGGER_METHODS and any(
            part in {"log", "logger", "logging"} or part.endswith("logger")
            for part in lowered[:-1]
        ):
            return "logger"
        if last in EXCEPTION_NAMES or last.endswith(("Error", "Exception")):
            return "exception_message"
        if last in ARGPARSE_CALLS and (
            not keyword or keyword in ARGPARSE_TEXT_KEYWORDS
        ):
            return "argparse_help"
        if (
            last in TQDM_CALLS
            and ("tqdm" in lowered or last in {"tqdm", "trange", "set_description", "set_description_str"})
        ) or keyword == "desc":
            return "tqdm_description"
        if (
            last in GUI_TEXT_METHODS
            or last in GUI_TEXT_CONSTRUCTORS
            or any(part in GUI_DIALOG_TYPES for part in parts)
        ):
            return "gui_text"
    return "python_literal"


def _excerpt(value: str, limit: int = 160) -> str:
    compact = " ".join(value.split())
    return compact if len(compact) <= limit else compact[: limit - 3] + "..."


def _violation(
    kind: str,
    destination: str,
    *,
    line: int,
    column: int = 0,
    text: str = "",
) -> dict[str, object]:
    return {
        "kind": kind,
        "path": destination,
        "line": int(line),
        "column": int(column),
        "text": _excerpt(text),
    }


def audit_python_text(text: str, destination: str) -> dict[str, object]:
    try:
        tree = ast.parse(text, filename=destination)
    except SyntaxError as exc:
        return {
            "violations": [
                _violation(
                    "python_syntax",
                    destination,
                    line=int(exc.lineno or 0),
                    column=int(exc.offset or 0),
                    text=str(exc),
                )
            ],
            "string_literals": 0,
            "docstrings_ignored": 0,
            "allowed_cjk_aliases": [],
            "allowed_rmp_parsers": [],
        }

    parents = _parents(tree)
    docstrings = _docstring_nodes(tree)
    violations: list[dict[str, object]] = []
    allowed_cjk_aliases: list[dict[str, object]] = []
    allowed_rmp_parsers: list[dict[str, object]] = []
    string_literals = 0

    for node in ast.walk(tree):
        if not isinstance(node, ast.Constant) or not isinstance(node.value, str):
            continue
        if node in docstrings:
            continue
        string_literals += 1
        value = str(node.value)

        if CJK_TEXT.search(value):
            allowlist_rule = _allowlisted_cjk_alias(destination, node, parents)
            if allowlist_rule:
                allowed_cjk_aliases.append(
                    {
                        "rule": allowlist_rule,
                        "path": destination,
                        "line": int(node.lineno),
                        "value": value,
                    }
                )
            else:
                violations.append(
                    _violation(
                        _classify_runtime_context(node, parents),
                        destination,
                        line=int(node.lineno),
                        column=int(node.col_offset),
                        text=value,
                    )
                )

        # Feature identifiers are opaque release data.  RMP-prefixed and
        # alphanumeric values are valid literals, not source violations.
        # Retain the narrow parser inventory for compatibility/audit context,
        # but never reject a source merely because such an ID is present.
        if LEGACY_FEATURE_ID.search(value) or LEGACY_RMP_REFERENCE.search(value):
            rmp_allowlist_rule = _allowlisted_rmp_parser(destination, node, parents)
            if rmp_allowlist_rule:
                allowed_rmp_parsers.append(
                    {
                        "rule": rmp_allowlist_rule,
                        "path": destination,
                        "line": int(node.lineno),
                    }
                )

    return {
        "violations": violations,
        "string_literals": string_literals,
        "docstrings_ignored": len(docstrings),
        "allowed_cjk_aliases": allowed_cjk_aliases,
        "allowed_rmp_parsers": allowed_rmp_parsers,
    }


def _line_number(text: str, offset: int) -> int:
    return text.count("\n", 0, max(offset, 0)) + 1


def audit_package_sources(source_root: Path) -> dict[str, object]:
    source_root = source_root.resolve()
    selected = selected_package_sources(source_root)
    violations: list[dict[str, object]] = []
    allowed_cjk_aliases: list[dict[str, object]] = []
    allowed_rmp_parsers: list[dict[str, object]] = []
    python_destinations: list[str] = []
    python_string_literals = 0
    docstrings_ignored = 0

    for entry in selected:
        destination = entry.destination.as_posix().lstrip("./")
        if LOCALIZED_DESTINATION.search(destination):
            violations.append(
                _violation("localized_destination", destination, line=0, text=destination)
            )
        if not entry.source.is_file():
            violations.append(
                _violation("missing_source", destination, line=0, text=str(entry.source))
            )
            continue

        extension = entry.source.suffix.lower()
        if extension not in TEXT_EXTENSIONS:
            continue
        try:
            text = entry.source.read_text(encoding="utf-8-sig")
        except UnicodeError as exc:
            violations.append(
                _violation("invalid_utf8", destination, line=0, text=str(exc))
            )
            continue

        if extension == ".py":
            python_destinations.append(destination)
            python_report = audit_python_text(text, destination)
            violations.extend(python_report["violations"])
            allowed_cjk_aliases.extend(python_report["allowed_cjk_aliases"])
            allowed_rmp_parsers.extend(python_report["allowed_rmp_parsers"])
            python_string_literals += int(python_report["string_literals"])
            docstrings_ignored += int(python_report["docstrings_ignored"])
            continue

        if extension in USER_DOCUMENT_EXTENSIONS:
            match = CJK_TEXT.search(text)
            if match:
                violations.append(
                    _violation(
                        "cjk_user_document",
                        destination,
                        line=_line_number(text, match.start()),
                        text=text[match.start() : match.start() + 80],
                    )
                )
        # Non-Python package text may also contain opaque Feature IDs.

    categories = Counter(str(row["kind"]) for row in violations)
    cjk_categories = {
        "argparse_help",
        "cjk_user_document",
        "exception_message",
        "gui_text",
        "logger",
        "print",
        "python_literal",
        "state_log",
        "tqdm_description",
    }
    report: dict[str, object] = {
        "ok": not violations,
        "mode": "semantic_package_source_audit",
        "selected_package_sources": len(selected),
        "python_sources_audited": len(python_destinations),
        "python_destinations": sorted(python_destinations),
        "python_string_literals_audited": python_string_literals,
        "python_docstrings_ignored": docstrings_ignored,
        "runtime_facing_categories_checked": [
            "print",
            "logger",
            "gui_text",
            "state_log",
            "argparse_help",
            "exception_message",
            "tqdm_description",
        ],
        "cjk_python_violations": sum(
            count for kind, count in categories.items() if kind in cjk_categories
        ),
        "legacy_rmp_feature_ids": categories.get("legacy_rmp_feature_id", 0),
        "legacy_rmp_references": categories.get("legacy_rmp_reference", 0),
        "allowed_legacy_cjk_input_aliases": allowed_cjk_aliases,
        "allowed_legacy_rmp_parsers": allowed_rmp_parsers,
        "violation_counts": dict(sorted(categories.items())),
        "violations": violations,
    }
    return report


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Audit the exact team-demo package source selection without staging files."
    )
    parser.add_argument(
        "--source-root",
        required=True,
        type=Path,
        help="Package repository root containing iterative_annotation_studio and team_demo_assets.",
    )
    return parser


def main(argv: Iterable[str] | None = None) -> int:
    args = _build_parser().parse_args(argv)
    report = audit_package_sources(args.source_root)
    print(json.dumps(report, ensure_ascii=True, separators=(",", ":")))
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
