from __future__ import annotations

import ast
import io
import re
import tokenize
import unittest
from collections import Counter
from pathlib import Path
from typing import Iterable, Set, Tuple


BACKEND_PATH = (
    Path(__file__).resolve().parents[1]
    / "iterative_annotation_studio"
    / "backends"
    / "gork_pipeline_backend.py"
)
CJK_RE = re.compile(r"[\u3400-\u4dbf\u4e00-\u9fff\uf900-\ufaff]")
LEGACY_INPUT_ALIASES = {"\u4e0a\u673aID", "\u4e0a\u673aid"}
LOGGER_METHODS = {"debug", "info", "warning", "error", "exception", "critical"}


def _string_constants(node: ast.AST) -> Iterable[ast.Constant]:
    for child in ast.walk(node):
        if isinstance(child, ast.Constant) and isinstance(child.value, str):
            yield child


def _docstring_positions(tree: ast.AST) -> Set[Tuple[int, int]]:
    positions: Set[Tuple[int, int]] = set()
    owners = [tree]
    owners.extend(
        node
        for node in ast.walk(tree)
        if isinstance(node, (ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef))
    )
    for owner in owners:
        body = getattr(owner, "body", [])
        if not body or not isinstance(body[0], ast.Expr):
            continue
        value = body[0].value
        if isinstance(value, ast.Constant) and isinstance(value.value, str):
            positions.add((value.lineno, value.col_offset))
    return positions


def _call_name(call: ast.Call) -> str:
    func = call.func
    if isinstance(func, ast.Name):
        return func.id
    if isinstance(func, ast.Attribute):
        base = func.value.id if isinstance(func.value, ast.Name) else ""
        return f"{base}.{func.attr}" if base else func.attr
    return ""


def _is_runtime_facing_call(call: ast.Call) -> bool:
    name = _call_name(call)
    if name in {"print", "tqdm"}:
        return True
    if name.startswith("logger.") and name.rsplit(".", 1)[-1] in LOGGER_METHODS:
        return True
    return False


class BackendRuntimeEnglishAuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.source = BACKEND_PATH.read_text(encoding="utf-8")
        cls.tree = ast.parse(cls.source, filename=str(BACKEND_PATH))
        cls.docstring_positions = _docstring_positions(cls.tree)

    def test_runtime_calls_and_raised_errors_have_no_cjk(self) -> None:
        violations = []
        for node in ast.walk(self.tree):
            if isinstance(node, ast.Call) and _is_runtime_facing_call(node):
                for literal in _string_constants(node):
                    if CJK_RE.search(literal.value):
                        violations.append((literal.lineno, _call_name(node), literal.value))
            elif isinstance(node, ast.Raise) and node.exc is not None:
                for literal in _string_constants(node.exc):
                    if CJK_RE.search(literal.value):
                        violations.append((literal.lineno, "raise", literal.value))
        self.assertEqual([], violations)

    def test_only_docstrings_and_legacy_input_aliases_retain_cjk_literals(self) -> None:
        aliases = Counter()
        violations = []
        for literal in _string_constants(self.tree):
            if not CJK_RE.search(literal.value):
                continue
            position = (literal.lineno, literal.col_offset)
            if position in self.docstring_positions:
                continue
            if literal.value in LEGACY_INPUT_ALIASES:
                aliases[literal.value] += 1
                continue
            violations.append((literal.lineno, literal.value))

        self.assertEqual([], violations)
        self.assertEqual(Counter({"\u4e0a\u673aID": 1, "\u4e0a\u673aid": 1}), aliases)

    def test_token_inventory_matches_the_same_boundary(self) -> None:
        violations = []
        for token in tokenize.generate_tokens(io.StringIO(self.source).readline):
            if token.type == tokenize.COMMENT or not CJK_RE.search(token.string):
                continue
            if token.type != tokenize.STRING:
                violations.append((token.start[0], tokenize.tok_name[token.type], token.string))
                continue
            if token.start in self.docstring_positions:
                continue
            try:
                value = ast.literal_eval(token.string)
            except (SyntaxError, ValueError):
                value = None
            if value not in LEGACY_INPUT_ALIASES:
                violations.append((token.start[0], "STRING", token.string))
        self.assertEqual([], violations)


if __name__ == "__main__":
    unittest.main()
