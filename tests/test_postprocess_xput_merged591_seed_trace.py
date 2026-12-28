from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import pandas as pd
from pandas.testing import assert_frame_equal

from tools import postprocess_xput_merged591_seed_trace as streaming


def _reference_lookup(seed_path: Path) -> dict[str, dict[str, object]]:
    """Small in-test copy of the frozen Merged-591 lookup contract."""
    seed = pd.read_csv(seed_path, sep="\t", dtype=str).fillna("")
    lookup: dict[str, dict[str, object]] = {}
    for _, row in seed.iterrows():
        compound_id = streaming.clean_text(row.get("compound_id"))
        if not compound_id:
            continue
        source = streaming.clean_text(row.get("seed_source")) or "unknown"
        lookup[compound_id] = {
            "compound_id": compound_id,
            "seed_source": source,
            "is_original_seed": streaming.truthy(row.get("is_original_seed"))
            or source == "original_seed",
            "is_virtual_seed": streaming.truthy(row.get("is_virtual_seed"))
            or source == "virtual_direct_sim",
            "is_public_resourse_seed": streaming.truthy(
                row.get("is_public_resourse_seed")
            )
            or source == "public_resourse_seed",
            "direct_sim_entropy_similarity": streaming.clean_text(
                row.get("direct_sim_entropy_similarity")
            ),
            "direct_sim_ms1_ppm": streaming.clean_text(
                row.get("direct_sim_ms1_ppm")
            ),
            "direct_sim_is_oryza_reported": streaming.clean_text(
                row.get("direct_sim_is_oryza_reported")
            ),
            "public_resourse_ms1_ppm": streaming.clean_text(
                row.get("public_resourse_ms1_ppm")
            ),
            "public_resourse_score_fwd": streaming.clean_text(
                row.get("public_resourse_score_fwd")
            ),
            "public_resourse_score_rev": streaming.clean_text(
                row.get("public_resourse_score_rev")
            ),
            "public_resourse_cg_score": streaming.clean_text(
                row.get("public_resourse_cg_score")
            ),
            "public_resourse_ms2_best_score": streaming.clean_text(
                row.get("public_resourse_ms2_best_score")
            ),
            "public_resourse_is_oryza_reported": streaming.clean_text(
                row.get("public_resourse_is_oryza_reported")
            ),
        }
    return lookup


def _reference_trace(
    row: pd.Series,
    lookup: dict[str, dict[str, object]],
) -> dict[str, object]:
    """Reference row-wise implementation retained independently of chunk I/O."""
    roots = streaming.split_root_ids(row.get("root_seed_ids"))
    if not roots:
        roots = streaming.split_root_ids(row.get("source_seed_id"))
    if not roots:
        unknown_id = streaming.clean_text(row.get("unknown_id") or row.get("signal_id"))
        if unknown_id in lookup:
            roots = [unknown_id]
    roots = list(dict.fromkeys(roots))
    traces = [lookup.get(root, {"seed_source": "unknown"}) for root in roots]
    sources = {
        streaming.clean_text(trace.get("seed_source"))
        for trace in traces
        if streaming.clean_text(trace.get("seed_source"))
    }
    known_sources = sources - {"unknown"}
    if len(known_sources) > 1:
        root_source = "mixed"
    elif "public_resourse_seed" in known_sources:
        root_source = "public_resourse_seed"
    elif "virtual_direct_sim" in known_sources:
        root_source = "virtual_direct_sim"
    elif "original_seed" in known_sources:
        root_source = "original_seed"
    else:
        root_source = "unknown"

    def joined(field: str, fallback: str = "") -> str:
        values = []
        for trace in traces:
            value = streaming.clean_text(trace.get(field))
            if not value and fallback:
                value = streaming.clean_text(trace.get(fallback))
            if value:
                values.append(value)
        return ";".join(values)

    return {
        "root_seed_feature_id": ";".join(roots),
        "root_seed_compound_id": ";".join(roots),
        "root_seed_source": root_source,
        "root_seed_is_original": any(
            bool(trace.get("is_original_seed")) for trace in traces
        ),
        "root_seed_is_virtual": any(
            bool(trace.get("is_virtual_seed")) for trace in traces
        ),
        "root_seed_is_public_resourse": any(
            bool(trace.get("is_public_resourse_seed")) for trace in traces
        ),
        "root_seed_direct_sim_entropy_similarity": joined(
            "direct_sim_entropy_similarity"
        ),
        "root_seed_direct_sim_ms1_ppm": joined(
            "direct_sim_ms1_ppm", "public_resourse_ms1_ppm"
        ),
        "root_seed_is_oryza_reported": joined(
            "direct_sim_is_oryza_reported", "public_resourse_is_oryza_reported"
        ),
        "root_seed_public_resourse_score_fwd": joined("public_resourse_score_fwd"),
        "root_seed_public_resourse_score_rev": joined("public_resourse_score_rev"),
        "root_seed_public_resourse_cg_score": joined("public_resourse_cg_score"),
        "root_seed_public_resourse_ms2_best_score": joined(
            "public_resourse_ms2_best_score"
        ),
    }


def _seed_rows(count: int = 591) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for index in range(1, count + 1):
        source = "original_seed"
        if index == 2:
            source = "virtual_direct_sim"
        elif index == 3:
            source = "public_resourse_seed"
        rows.append(
            {
                "compound_id": str(index),
                "seed_source": source,
                "is_original_seed": source == "original_seed",
                "is_virtual_seed": source == "virtual_direct_sim",
                "is_public_resourse_seed": source == "public_resourse_seed",
                "direct_sim_entropy_similarity": "0.91" if index == 2 else "",
                "direct_sim_ms1_ppm": "1.2" if index == 2 else "",
                "direct_sim_is_oryza_reported": "True" if index == 2 else "",
                "public_resourse_ms1_ppm": "2.3" if index == 3 else "",
                "public_resourse_score_fwd": "0.81" if index == 3 else "",
                "public_resourse_score_rev": "0.79" if index == 3 else "",
                "public_resourse_cg_score": "0.77" if index == 3 else "",
                "public_resourse_ms2_best_score": "0.81" if index == 3 else "",
                "public_resourse_is_oryza_reported": "True" if index == 3 else "",
            }
        )
    return rows


def _write_seed(path: Path, count: int = 591) -> None:
    pd.DataFrame(_seed_rows(count)).to_csv(
        path,
        sep="\t",
        index=False,
        encoding="utf-8",
    )


def _backend_rows() -> list[dict[str, object]]:
    return [
        {
            "unknown_id": "1001",
            "signal_id": "1001",
            "root_seed_ids": "1",
            "source_seed_id": "",
            "confidence_level": "High",
            "annotation": 'comma, quote " and\nnewline',
        },
        {
            "unknown_id": "1002",
            "signal_id": "1002",
            "root_seed_ids": json.dumps(["2", "3"]),
            "source_seed_id": "",
            "confidence_level": "low",
            "annotation": "mixed",
        },
        {
            "unknown_id": "1003",
            "signal_id": "1003",
            "root_seed_ids": "",
            "source_seed_id": "3",
            "confidence_level": "accepted",
            "annotation": "source fallback",
        },
        {
            "unknown_id": "1004",
            "signal_id": "1004",
            "root_seed_ids": "999",
            "source_seed_id": "",
            "confidence_level": "Medium",
            "annotation": "unknown explicit root",
        },
        {
            "unknown_id": "4",
            "signal_id": "4",
            "root_seed_ids": "",
            "source_seed_id": "",
            "confidence_level": " high ",
            "annotation": "unknown-id lookup fallback",
        },
    ]


def _old_semantic_result(source: Path, seed_path: Path) -> tuple[pd.DataFrame, dict]:
    lookup = _reference_lookup(seed_path)
    source_frame = pd.read_csv(source, dtype=str).fillna("")
    trace_frame = pd.DataFrame(
        [_reference_trace(row, lookup) for _, row in source_frame.iterrows()]
    )
    enhanced = source_frame.copy()
    for column in trace_frame.columns:
        enhanced[column] = trace_frame[column].values
    summary = {
        "root_seed_source_counts": {
            str(key): int(value)
            for key, value in enhanced["root_seed_source"]
            .fillna("unknown")
            .astype(str)
            .value_counts()
            .items()
        },
        "accepted_by_root_seed_source": {
            str(key): int(value)
            for key, value in enhanced.loc[
                enhanced["confidence_level"]
                .astype(str)
                .str.lower()
                .isin({"high", "medium", "accepted"}),
                "root_seed_source",
            ]
            .fillna("unknown")
            .astype(str)
            .value_counts()
            .items()
        },
    }
    return enhanced, summary


class StreamingMerged591SeedTraceTests(unittest.TestCase):
    def test_streamed_tables_and_summary_match_frozen_helper_semantics(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_dir:
            root = Path(temporary_dir)
            output_dir = root / "backend_outputs"
            output_dir.mkdir()
            seed_path = root / "seed_prpn_v260605_merged591.tsv"
            _write_seed(seed_path)

            sources = {}
            for filename in streaming.SOURCE_FILENAMES:
                source = output_dir / filename
                frame = pd.DataFrame(_backend_rows())
                if filename.startswith("detailed"):
                    frame = frame.iloc[::-1].reset_index(drop=True)
                frame.to_csv(source, index=False, encoding="utf-8")
                sources[filename] = source

            expected_frames = {}
            expected_summary: dict[str, object] = {"seed_trace_lookup_count": 591}
            for filename, source in sources.items():
                enhanced, old_counts = _old_semantic_result(source, seed_path)
                expected_frames[filename] = enhanced
                expected_summary[f"{filename}_exists"] = True
                expected_summary[f"{filename}_with_seed_trace_path"] = str(
                    output_dir / filename.replace(".csv", "_with_seed_trace.csv")
                )
                expected_summary[f"{filename}_root_seed_source_counts"] = old_counts[
                    "root_seed_source_counts"
                ]
                expected_summary[f"{filename}_accepted_by_root_seed_source"] = old_counts[
                    "accepted_by_root_seed_source"
                ]

            custom_summary = root / "evidence" / "trace_summary.json"
            actual_summary = streaming.postprocess_xput_merged591_seed_trace(
                output_dir,
                seed_path,
                summary_path=custom_summary,
                chunksize=2,
            )

            self.assertEqual(actual_summary, expected_summary)
            self.assertEqual(
                json.loads(custom_summary.read_text(encoding="utf-8")),
                expected_summary,
            )
            self.assertEqual(actual_summary["seed_trace_lookup_count"], 591)

            for filename, expected in expected_frames.items():
                actual_path = output_dir / filename.replace(
                    ".csv", "_with_seed_trace.csv"
                )
                actual = pd.read_csv(actual_path, dtype=str).fillna("")

                expected_path = root / f"expected_{filename}"
                expected.to_csv(expected_path, index=False, encoding="utf-8")
                expected_roundtrip = pd.read_csv(expected_path, dtype=str).fillna("")
                self.assertEqual(list(actual.columns), list(expected_roundtrip.columns))
                assert_frame_equal(actual, expected_roundtrip, check_dtype=False)

            enhanced = pd.read_csv(
                output_dir / "enhanced_mapping_table_with_seed_trace.csv",
                dtype=str,
            ).fillna("")
            unknown = enhanced.loc[enhanced["unknown_id"] == "1004"].iloc[0]
            self.assertEqual(unknown["root_seed_feature_id"], "999")
            self.assertEqual(unknown["root_seed_source"], "unknown")
            self.assertEqual(unknown["root_seed_is_original"], "False")
            fallback = enhanced.loc[enhanced["unknown_id"] == "4"].iloc[0]
            self.assertEqual(fallback["root_seed_feature_id"], "4")
            self.assertEqual(fallback["root_seed_source"], "original_seed")

    def test_rejects_loader_preview_instead_of_silently_tracing_570_seeds(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_dir:
            root = Path(temporary_dir)
            output_dir = root / "backend_outputs"
            output_dir.mkdir()
            seed_path = root / "seed_loader_preview_570.tsv"
            _write_seed(seed_path, count=570)

            with self.assertRaisesRegex(ValueError, "570-row backend-loader seed preview"):
                streaming.postprocess_xput_merged591_seed_trace(
                    output_dir,
                    seed_path,
                    chunksize=1,
                )

            self.assertFalse(
                (output_dir / "root_seed_traceability_summary.json").exists()
            )

    def test_rejects_591_rows_when_normalized_lookup_is_not_complete(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_dir:
            root = Path(temporary_dir)
            output_dir = root / "backend_outputs"
            output_dir.mkdir()
            seed_path = root / "seed_with_duplicate_compound_id.tsv"
            rows = _seed_rows()
            rows[-1]["compound_id"] = rows[-2]["compound_id"]
            pd.DataFrame(rows).to_csv(
                seed_path,
                sep="\t",
                index=False,
                encoding="utf-8",
            )

            with self.assertRaisesRegex(
                ValueError,
                "591 rows and 590 lookup entries",
            ):
                streaming.postprocess_xput_merged591_seed_trace(
                    output_dir,
                    seed_path,
                    chunksize=1,
                )

            self.assertFalse(
                (output_dir / "root_seed_traceability_summary.json").exists()
            )

    def test_interrupted_chunk_does_not_publish_partial_outputs_or_summary(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_dir:
            root = Path(temporary_dir)
            output_dir = root / "backend_outputs"
            output_dir.mkdir()
            seed_path = root / "seed_prpn_v260605_merged591.tsv"
            _write_seed(seed_path)
            for filename in streaming.SOURCE_FILENAMES:
                pd.DataFrame(_backend_rows()[:3]).to_csv(
                    output_dir / filename,
                    index=False,
                    encoding="utf-8",
                )

            real_enhance = streaming._enhance_chunk
            call_count = 0

            def interrupt_on_second_chunk(frame, lookup):
                nonlocal call_count
                call_count += 1
                if call_count == 2:
                    raise KeyboardInterrupt("simulated interruption")
                return real_enhance(frame, lookup)

            with mock.patch.object(
                streaming,
                "_enhance_chunk",
                side_effect=interrupt_on_second_chunk,
            ):
                with self.assertRaisesRegex(KeyboardInterrupt, "simulated interruption"):
                    streaming.postprocess_xput_merged591_seed_trace(
                        output_dir,
                        seed_path,
                        chunksize=1,
                    )

            for filename in streaming.SOURCE_FILENAMES:
                self.assertFalse(
                    (
                        output_dir
                        / filename.replace(".csv", "_with_seed_trace.csv")
                    ).exists()
                )
            self.assertFalse(
                (output_dir / "root_seed_traceability_summary.json").exists()
            )
            self.assertEqual(list(output_dir.glob(".*.tmp")), [])


if __name__ == "__main__":
    unittest.main()
