from __future__ import annotations

"""Attach Merged-591 root-seed trace fields without materializing large CSVs.

This tool preserves the trace and summary semantics of the frozen XP-UT
Merged-591 wrapper while reading each backend table in bounded pandas chunks.
The small 591-row seed table is intentionally loaded in full and validated so
that the 570-row backend-loader preview cannot be used by mistake.
"""

import argparse
import json
import math
import os
import re
import tempfile
from collections import Counter
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

import pandas as pd


EXPECTED_SEED_COUNT = 591
SOURCE_FILENAMES = (
    "enhanced_mapping_table.csv",
    "detailed_results_all_iterations.csv",
)
ACCEPTED_CONFIDENCE_LEVELS = frozenset({"high", "medium", "accepted"})
TRACE_COLUMNS = (
    "root_seed_feature_id",
    "root_seed_compound_id",
    "root_seed_source",
    "root_seed_is_original",
    "root_seed_is_virtual",
    "root_seed_is_public_resourse",
    "root_seed_direct_sim_entropy_similarity",
    "root_seed_direct_sim_ms1_ppm",
    "root_seed_is_oryza_reported",
    "root_seed_public_resourse_score_fwd",
    "root_seed_public_resourse_score_rev",
    "root_seed_public_resourse_cg_score",
    "root_seed_public_resourse_ms2_best_score",
)


def clean_text(value: Any) -> str:
    """Match the frozen XP-UT wrapper's text normalization."""

    if value is None:
        return ""
    if isinstance(value, float) and math.isnan(value):
        return ""
    text = str(value).strip()
    if text.lower() in {"", "nan", "none", "na", "null", "<na>"}:
        return ""
    if re.fullmatch(r"\d+\.0", text):
        text = text[:-2]
    return text


def truthy(value: Any) -> bool:
    return str(value).strip().lower() in {"true", "1", "yes", "y", "t"}


def split_root_ids(value: Any) -> list[str]:
    """Match the frozen wrapper's JSON/semicolon/comma/pipe root parsing."""

    text = clean_text(value)
    if not text:
        return []
    if text.startswith("[") and text.endswith("]"):
        try:
            data = json.loads(text)
            if isinstance(data, list):
                return [clean_text(item) for item in data if clean_text(item)]
        except Exception:
            pass
    parts = re.split(r"[;,|]\s*", text)
    return [
        clean_text(part)
        for part in parts
        if clean_text(part) and clean_text(part).lower() not in {"nan", "none"}
    ]


def load_merged591_seed_trace_lookup(
    seed_path: Path,
) -> dict[str, dict[str, Any]]:
    """Load and strictly validate the complete Merged-591 trace table."""

    seed_path = Path(seed_path)
    if not seed_path.is_file():
        raise FileNotFoundError(f"Merged-591 seed table does not exist: {seed_path}")

    seed = pd.read_csv(seed_path, sep="\t", dtype=str).fillna("")
    if "compound_id" not in seed.columns:
        raise ValueError(
            f"Merged-591 seed table is missing the required compound_id column: {seed_path}"
        )

    lookup: dict[str, dict[str, Any]] = {}
    for _, row in seed.iterrows():
        compound_id = clean_text(row.get("compound_id"))
        if not compound_id:
            continue
        source = clean_text(row.get("seed_source")) or "unknown"
        lookup[compound_id] = {
            "compound_id": compound_id,
            "seed_source": source,
            "is_original_seed": truthy(row.get("is_original_seed"))
            or source == "original_seed",
            "is_virtual_seed": truthy(row.get("is_virtual_seed"))
            or source == "virtual_direct_sim",
            "is_public_resourse_seed": truthy(row.get("is_public_resourse_seed"))
            or source == "public_resourse_seed",
            "direct_sim_entropy_similarity": clean_text(
                row.get("direct_sim_entropy_similarity")
            ),
            "direct_sim_ms1_ppm": clean_text(row.get("direct_sim_ms1_ppm")),
            "direct_sim_is_oryza_reported": clean_text(
                row.get("direct_sim_is_oryza_reported")
            ),
            "public_resourse_ms1_ppm": clean_text(
                row.get("public_resourse_ms1_ppm")
            ),
            "public_resourse_score_fwd": clean_text(
                row.get("public_resourse_score_fwd")
            ),
            "public_resourse_score_rev": clean_text(
                row.get("public_resourse_score_rev")
            ),
            "public_resourse_cg_score": clean_text(
                row.get("public_resourse_cg_score")
            ),
            "public_resourse_ms2_best_score": clean_text(
                row.get("public_resourse_ms2_best_score")
            ),
            "public_resourse_is_oryza_reported": clean_text(
                row.get("public_resourse_is_oryza_reported")
            ),
        }

    row_count = int(len(seed))
    lookup_count = int(len(lookup))
    if row_count != EXPECTED_SEED_COUNT or lookup_count != EXPECTED_SEED_COUNT:
        raise ValueError(
            "The complete Merged-591 seed table is required: expected exactly "
            f"{EXPECTED_SEED_COUNT} rows and {EXPECTED_SEED_COUNT} unique, non-empty "
            f"compound_id values; got {row_count} rows and {lookup_count} lookup entries. "
            "Do not use the 570-row backend-loader seed preview."
        )
    return lookup


def merged591_root_trace_for_row(
    row: pd.Series,
    seed_lookup: Mapping[str, Mapping[str, Any]],
) -> dict[str, Any]:
    """Return one trace row using the frozen wrapper's precedence rules."""

    roots = split_root_ids(row.get("root_seed_ids"))
    if not roots:
        roots = split_root_ids(row.get("source_seed_id"))
    if not roots:
        unknown_id = clean_text(row.get("unknown_id") or row.get("signal_id"))
        if unknown_id in seed_lookup:
            roots = [unknown_id]
    roots = list(dict.fromkeys(roots))
    traces = [seed_lookup.get(root, {"seed_source": "unknown"}) for root in roots]
    sources = {
        clean_text(trace.get("seed_source"))
        for trace in traces
        if clean_text(trace.get("seed_source"))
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
        "root_seed_direct_sim_entropy_similarity": ";".join(
            clean_text(trace.get("direct_sim_entropy_similarity"))
            for trace in traces
            if clean_text(trace.get("direct_sim_entropy_similarity"))
        ),
        "root_seed_direct_sim_ms1_ppm": ";".join(
            clean_text(
                trace.get("direct_sim_ms1_ppm")
                or trace.get("public_resourse_ms1_ppm")
            )
            for trace in traces
            if clean_text(
                trace.get("direct_sim_ms1_ppm")
                or trace.get("public_resourse_ms1_ppm")
            )
        ),
        "root_seed_is_oryza_reported": ";".join(
            clean_text(
                trace.get("direct_sim_is_oryza_reported")
                or trace.get("public_resourse_is_oryza_reported")
            )
            for trace in traces
            if clean_text(
                trace.get("direct_sim_is_oryza_reported")
                or trace.get("public_resourse_is_oryza_reported")
            )
        ),
        "root_seed_public_resourse_score_fwd": ";".join(
            clean_text(trace.get("public_resourse_score_fwd"))
            for trace in traces
            if clean_text(trace.get("public_resourse_score_fwd"))
        ),
        "root_seed_public_resourse_score_rev": ";".join(
            clean_text(trace.get("public_resourse_score_rev"))
            for trace in traces
            if clean_text(trace.get("public_resourse_score_rev"))
        ),
        "root_seed_public_resourse_cg_score": ";".join(
            clean_text(trace.get("public_resourse_cg_score"))
            for trace in traces
            if clean_text(trace.get("public_resourse_cg_score"))
        ),
        "root_seed_public_resourse_ms2_best_score": ";".join(
            clean_text(trace.get("public_resourse_ms2_best_score"))
            for trace in traces
            if clean_text(trace.get("public_resourse_ms2_best_score"))
        ),
    }


def add_merged591_root_seed_trace(
    frame: pd.DataFrame,
    seed_lookup: Mapping[str, Mapping[str, Any]],
) -> pd.DataFrame:
    """Add trace columns with the same ordering and values as the old helper."""

    if frame.empty:
        output = frame.copy()
        for column in TRACE_COLUMNS:
            if column not in output.columns:
                output[column] = pd.Series(dtype=object)
        return output
    trace_rows = [
        merged591_root_trace_for_row(row, seed_lookup)
        for _, row in frame.iterrows()
    ]
    trace_frame = pd.DataFrame(trace_rows)
    output = frame.copy()
    for column in trace_frame.columns:
        output[column] = trace_frame[column].values
    return output


# This indirection is a deliberate test seam for interruption/cleanup checks.
def _enhance_chunk(
    frame: pd.DataFrame,
    seed_lookup: Mapping[str, Mapping[str, Any]],
) -> pd.DataFrame:
    return add_merged591_root_seed_trace(frame, seed_lookup)


def _make_temporary_path(final_path: Path) -> Path:
    final_path.parent.mkdir(parents=True, exist_ok=True)
    descriptor, raw_path = tempfile.mkstemp(
        prefix=f".{final_path.name}.",
        suffix=".tmp",
        dir=final_path.parent,
    )
    os.close(descriptor)
    return Path(raw_path)


def _ordered_counts(counter: Counter[str]) -> dict[str, int]:
    # pandas value_counts sorts descending and keeps first-observed order for ties.
    return {
        str(key): int(value)
        for key, value in sorted(counter.items(), key=lambda item: -item[1])
    }


def _update_counts(counter: Counter[str], values: Iterable[Any]) -> None:
    for value in values:
        text = "unknown" if pd.isna(value) else str(value)
        counter[text] += 1


def _stage_enhanced_table(
    source_path: Path,
    final_path: Path,
    seed_lookup: Mapping[str, Mapping[str, Any]],
    *,
    chunksize: int,
) -> tuple[Path, dict[str, int], dict[str, int] | None]:
    """Build one complete temporary CSV and return its streamed counters."""

    temporary_path = _make_temporary_path(final_path)
    source_counts: Counter[str] = Counter()
    accepted_counts: Counter[str] = Counter()
    has_confidence_level: bool | None = None
    wrote_header = False
    expected_columns: list[str] | None = None

    try:
        with temporary_path.open("w", encoding="utf-8", newline="") as handle:
            with pd.read_csv(
                source_path,
                dtype=str,
                chunksize=chunksize,
            ) as reader:
                for frame in reader:
                    frame = frame.fillna("")
                    enhanced = _enhance_chunk(frame, seed_lookup)
                    columns = list(enhanced.columns)
                    if expected_columns is None:
                        expected_columns = columns
                        has_confidence_level = "confidence_level" in enhanced.columns
                    elif columns != expected_columns:
                        raise RuntimeError(
                            "CSV columns changed between chunks while reading "
                            f"{source_path}"
                        )

                    enhanced.to_csv(handle, index=False, header=not wrote_header)
                    wrote_header = True
                    _update_counts(source_counts, enhanced["root_seed_source"])
                    if has_confidence_level:
                        accepted_mask = (
                            enhanced["confidence_level"]
                            .astype(str)
                            .str.lower()
                            .isin(ACCEPTED_CONFIDENCE_LEVELS)
                        )
                        _update_counts(
                            accepted_counts,
                            enhanced.loc[accepted_mask, "root_seed_source"],
                        )

            if not wrote_header:
                empty = pd.read_csv(source_path, dtype=str, nrows=0).fillna("")
                enhanced = _enhance_chunk(empty, seed_lookup)
                has_confidence_level = "confidence_level" in enhanced.columns
                enhanced.to_csv(handle, index=False)

            handle.flush()
            os.fsync(handle.fileno())
    except BaseException:
        temporary_path.unlink(missing_ok=True)
        raise

    return (
        temporary_path,
        _ordered_counts(source_counts),
        _ordered_counts(accepted_counts) if has_confidence_level else None,
    )


def _stage_json(final_path: Path, payload: Mapping[str, Any]) -> Path:
    temporary_path = _make_temporary_path(final_path)
    try:
        with temporary_path.open("w", encoding="utf-8", newline="") as handle:
            json.dump(payload, handle, ensure_ascii=False, indent=2)
            handle.flush()
            os.fsync(handle.fileno())
    except BaseException:
        temporary_path.unlink(missing_ok=True)
        raise
    return temporary_path


def postprocess_xput_merged591_seed_trace(
    output_dir: Path,
    seed_path: Path,
    *,
    summary_path: Path | None = None,
    chunksize: int = 50_000,
) -> dict[str, Any]:
    """Stream both backend tables, atomically publish them, and write summary."""

    output_dir = Path(output_dir)
    seed_path = Path(seed_path)
    if chunksize <= 0:
        raise ValueError(f"chunksize must be positive, got {chunksize}")
    if not output_dir.is_dir():
        raise NotADirectoryError(f"Backend output directory does not exist: {output_dir}")

    summary_path = (
        Path(summary_path)
        if summary_path is not None
        else output_dir / "root_seed_traceability_summary.json"
    )
    seed_lookup = load_merged591_seed_trace_lookup(seed_path)
    summary: dict[str, Any] = {"seed_trace_lookup_count": int(len(seed_lookup))}

    staged_tables: list[tuple[Path, Path]] = []
    staged_summary: Path | None = None
    try:
        for filename in SOURCE_FILENAMES:
            source_path = output_dir / filename
            if not source_path.is_file():
                summary[f"{filename}_exists"] = False
                continue

            final_path = output_dir / filename.replace(
                ".csv", "_with_seed_trace.csv"
            )
            temporary_path, source_counts, accepted_counts = _stage_enhanced_table(
                source_path,
                final_path,
                seed_lookup,
                chunksize=chunksize,
            )
            staged_tables.append((temporary_path, final_path))
            summary[f"{filename}_exists"] = True
            summary[f"{filename}_with_seed_trace_path"] = str(final_path)
            summary[f"{filename}_root_seed_source_counts"] = source_counts
            if accepted_counts is not None:
                summary[f"{filename}_accepted_by_root_seed_source"] = accepted_counts

        staged_summary = _stage_json(summary_path, summary)

        # Publish only after every source has been completely staged.  The
        # summary is committed last and therefore serves as the completion
        # record for the complete set of outputs.
        for temporary_path, final_path in staged_tables:
            os.replace(temporary_path, final_path)
        os.replace(staged_summary, summary_path)
        staged_summary = None
    except BaseException:
        for temporary_path, _ in staged_tables:
            temporary_path.unlink(missing_ok=True)
        if staged_summary is not None:
            staged_summary.unlink(missing_ok=True)
        raise

    return summary


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Attach complete Merged-591 root-seed trace fields to XP-UT backend "
            "CSVs using bounded-memory streaming."
        )
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        required=True,
        help="Directory containing the completed backend output CSVs.",
    )
    parser.add_argument(
        "--seed-path",
        type=Path,
        required=True,
        help="Complete 591-row seed TSV; the 570-row loader preview is rejected.",
    )
    parser.add_argument(
        "--summary-path",
        type=Path,
        default=None,
        help=(
            "Optional summary JSON path. Defaults to "
            "<output-dir>/root_seed_traceability_summary.json."
        ),
    )
    parser.add_argument(
        "--chunksize",
        type=int,
        default=50_000,
        help="Rows per pandas chunk (default: 50000).",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    summary = postprocess_xput_merged591_seed_trace(
        args.output_dir,
        args.seed_path,
        summary_path=args.summary_path,
        chunksize=args.chunksize,
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
