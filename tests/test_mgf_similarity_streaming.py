from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


PKG_ROOT = Path(__file__).resolve().parents[1]
BUILDER = (
    PKG_ROOT
    / "iterative_annotation_studio"
    / "tools"
    / "metdna3_mgf_to_similarity_pairs.py"
)

UNICODE_FEATURE_ID = "水稻代谢物-α"
OPAQUE_FEATURE_IDS = (
    "1",
    "001",
    "RMP0001",
    "M0032-p",
    "A",
    "a",
    "Feature_12-A",
    UNICODE_FEATURE_ID,
)


def _write_tiny_mgf(path: Path) -> None:
    blocks = []
    for index, feature_id in enumerate(OPAQUE_FEATURE_IDS, start=1):
        blocks.append(
            "\n".join(
                [
                    "BEGIN IONS",
                    f"TITLE={feature_id}",
                    f"SCANS={index}",
                    f"PEPMASS={100 + index}",
                    "50 100",
                    "75 50",
                    "END IONS",
                ]
            )
        )
    path.write_text(
        "\n".join(blocks) + "\n",
        encoding="utf-8",
    )


def _run_builder(mgf: Path, candidates: Path, out: Path, processes: int) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [
            sys.executable,
            str(BUILDER),
            "--mgf",
            str(mgf),
            "--candidate-pairs",
            str(candidates),
            "--out",
            str(out),
            "--min-dp",
            "0.8",
            "--pair-chunk-size",
            "2",
            "--num-processes",
            str(processes),
        ],
        check=True,
        capture_output=True,
        text=True,
    )


class MgfSimilarityStreamingTests(unittest.TestCase):
    def test_streamed_candidate_pairs_are_deduped_and_multiprocessing_is_deterministic(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            tmp_path = Path(temp_dir)
            mgf = tmp_path / "tiny.mgf"
            candidates = tmp_path / "candidate_pairs.tsv"
            one_process = tmp_path / "one_process.csv"
            two_processes = tmp_path / "two_processes.csv"
            _write_tiny_mgf(mgf)

            # Include forward/reverse duplicates, a self-pair, an unresolved ID, and
            # every supported opaque-ID shape.  The misleading .tsv suffix also
            # exercises dialect detection used by the historical XP-UT wrapper.
            candidates.write_text(
                "spec_id_a,spec_id_b\n"
                "1,001\n"
                "001,1\n"
                "1,001\n"
                "RMP0001,M0032-p\n"
                "A,a\n"
                f"Feature_12-A,{UNICODE_FEATURE_ID}\n"
                "A,A\n"
                "missing,A\n",
                encoding="utf-8",
            )

            result_one = _run_builder(mgf, candidates, one_process, 1)
            result_two = _run_builder(mgf, candidates, two_processes, 2)

            self.assertEqual(one_process.read_bytes(), two_processes.read_bytes())
            with one_process.open("r", encoding="utf-8", newline="") as fh:
                rows = list(csv.DictReader(fh))
            self.assertEqual(
                [(row["spec_id_a"], row["spec_id_b"]) for row in rows],
                [
                    ("1", "001"),
                    ("RMP0001", "M0032-p"),
                    ("A", "a"),
                    ("Feature_12-A", UNICODE_FEATURE_ID),
                ],
            )
            self.assertEqual(
                [(row["title_a"], row["title_b"]) for row in rows],
                [
                    ("1", "001"),
                    ("RMP0001", "M0032-p"),
                    ("A", "a"),
                    ("Feature_12-A", UNICODE_FEATURE_ID),
                ],
            )
            self.assertIn("2 duplicate rows skipped", result_one.stdout)
            self.assertIn("1 unresolved", result_one.stdout)
            self.assertIn("1 self-pairs", result_one.stdout)
            self.assertEqual(
                result_one.stdout.replace(str(one_process), "<out>"),
                result_two.stdout.replace(str(two_processes), "<out>"),
            )


if __name__ == "__main__":
    unittest.main()
