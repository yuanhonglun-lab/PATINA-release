from __future__ import annotations

import unittest
from collections import Counter

from tools.audit_team_demo_package_sources import (
    LEGACY_FEATURE_ID_PATTERN,
    LEGACY_FEATURE_ID_TOKEN_PATTERN,
    LEGACY_RMP_PARSER_PATTERN,
    audit_python_text,
)


class TeamDemoSemanticSourceAuditTests(unittest.TestCase):
    def test_runtime_facing_cjk_categories_are_detected(self) -> None:
        cjk = "\u4e2d\u6587"
        source = f'''"""{cjk} module docstring is intentionally ignored."""
# {cjk} comment is intentionally ignored.
def run(items):
    """{cjk} function docstring is intentionally ignored."""
    print("{cjk}")
    logger.info("{cjk}")
    QLabel("{cjk}")
    widget.setText("{cjk}")
    state.log("{cjk}")
    parser.add_argument("--value", help="{cjk}")
    tqdm(items, desc="{cjk}")
    raise ValueError("{cjk}")
'''
        report = audit_python_text(
            source,
            "iterative_annotation_studio/runtime_fixture.py",
        )
        categories = Counter(row["kind"] for row in report["violations"])
        self.assertEqual(
            categories,
            Counter(
                {
                    "print": 1,
                    "logger": 1,
                    "gui_text": 2,
                    "state_log": 1,
                    "argparse_help": 1,
                    "tqdm_description": 1,
                    "exception_message": 1,
                }
            ),
        )
        self.assertEqual(report["docstrings_ignored"], 2)

    def test_unclassified_python_cjk_literal_is_not_silently_allowed(self) -> None:
        cjk = "\u4e2d\u6587"
        report = audit_python_text(
            f'INTERNAL_MESSAGE = "{cjk}"\n',
            "iterative_annotation_studio/runtime_fixture.py",
        )
        self.assertEqual(
            [row["kind"] for row in report["violations"]],
            ["python_literal"],
        )

    def test_only_structural_legacy_input_aliases_are_allowlisted(self) -> None:
        force = "\u529b\u5bfc\u5411"
        circular = "\u5706\u5f62"
        instrument_upper = "\u4e0a\u673aID"
        instrument_lower = "\u4e0a\u673aid"

        state_source = f'''def normalize_layout_name(value):
    aliases = {{"{force}": "Force-directed", "{circular}": "Circular"}}
    return aliases.get(value)
'''
        state_report = audit_python_text(
            state_source,
            "iterative_annotation_studio/state.py",
        )
        self.assertFalse(state_report["violations"])
        self.assertEqual(
            {row["rule"] for row in state_report["allowed_cjk_aliases"]},
            {"legacy_layout_input_alias"},
        )

        backend_source = f'''class FileValidator:
    @staticmethod
    def _validate_seed_file():
        id_candidates = {{"compound_id", "{instrument_lower}"}}
        return id_candidates

class DataLoader:
    @staticmethod
    def _build_compound_id_column():
        id_candidates = ["compound_id", "{instrument_upper}"]
        return id_candidates

print("{instrument_lower}")
'''
        backend_report = audit_python_text(
            backend_source,
            "iterative_annotation_studio/backends/gork_pipeline_backend.py",
        )
        self.assertEqual(
            [row["kind"] for row in backend_report["violations"]],
            ["print"],
        )
        self.assertEqual(len(backend_report["allowed_cjk_aliases"]), 2)
        self.assertEqual(
            {row["rule"] for row in backend_report["allowed_cjk_aliases"]},
            {"legacy_seed_column_input_alias"},
        )

    def test_rmp_and_alphanumeric_feature_ids_are_valid_opaque_literals(self) -> None:
        central_parser_source = f'''import re
_LEGACY_FEATURE_ID_RE = re.compile({LEGACY_FEATURE_ID_PATTERN!r}, flags=re.IGNORECASE)
_LEGACY_FEATURE_ID_TOKEN_RE = re.compile(
    {LEGACY_FEATURE_ID_TOKEN_PATTERN!r},
    flags=re.IGNORECASE,
)
'''
        central_report = audit_python_text(
            central_parser_source,
            "iterative_annotation_studio/feature_ids.py",
        )
        self.assertFalse(central_report["violations"])
        self.assertEqual(
            {row["rule"] for row in central_report["allowed_rmp_parsers"]},
            {
                "legacy_input_only_feature_id_parser",
                "legacy_input_only_feature_id_token_migrator",
            },
        )

        parser_source = f'''class Loader:
    def _numeric_signal_key(self, value):
        patterns = [{LEGACY_RMP_PARSER_PATTERN!r}]
        return patterns

emitted_feature = "rMp_00042"
other_features = ["M0032-p", "feature_2509", "feature with space"]
'''
        report = audit_python_text(
            parser_source,
            "iterative_annotation_studio/services/pipeline_runner.py",
        )
        self.assertFalse(report["violations"])
        self.assertEqual(len(report["allowed_rmp_parsers"]), 1)
        self.assertEqual(
            report["allowed_rmp_parsers"][0]["rule"],
            "legacy_input_only_rmp_to_numeric_parser",
        )

        wrong_location = audit_python_text(
            f'''def unrelated():
    patterns = [{LEGACY_RMP_PARSER_PATTERN!r}]
    return patterns
''',
            "iterative_annotation_studio/services/pipeline_runner.py",
        )
        self.assertFalse(wrong_location["violations"])

        arbitrary_literals = audit_python_text(
            '''FEATURE_IDS = ["RMP2509", "M0032-p", "A_B", "A-10", "feature with space"]\n''',
            "iterative_annotation_studio/runtime_fixture.py",
        )
        self.assertFalse(arbitrary_literals["violations"])


if __name__ == "__main__":
    unittest.main()
