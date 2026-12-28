from __future__ import annotations

import hashlib
import json
import math
import os
import re
import shutil
import subprocess
from collections import defaultdict, deque
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable

import numpy as np
import pandas as pd

from ..feature_ids import FeatureIdError, migrate_feature_id
from ..relational_profile import (
    RELATIONAL_PROFILE_ID,
    apply_locked_relational_profile,
)


RELATIONAL_WORKFLOW_VERSION = "2026.07.28.2"
PRPN_REACTION_TYPES = ("PRPN-R", "PRPN-C")
_NULL_TEXT = {"", "nan", "none", "null", "<na>"}
_PRPN_ID_RE = re.compile(r"(?<![A-Za-z0-9])((?:PRPN|PMD)\d+)(?![A-Za-z0-9])", re.IGNORECASE)


class RelationalNetworkError(RuntimeError):
    """Raised when the optional abundance-network contract cannot be satisfied."""


def _clean_text(value: Any) -> str:
    if value is None:
        return ""
    text = str(value).strip()
    if text.lower() in _NULL_TEXT:
        return ""
    if re.fullmatch(r"\d+\.0+", text):
        text = text.split(".", 1)[0]
    return text


def _json_write(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    temporary.replace(path)


def file_sha256(path: Path, *, block_size: int = 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while block := handle.read(block_size):
            digest.update(block)
    return digest.hexdigest()


def _read_table(path: Path, *, sheet: str | int = 1) -> pd.DataFrame:
    suffix = path.suffix.lower()
    if suffix in {".xlsx", ".xlsm", ".xls"}:
        sheet_name: str | int
        sheet_text = str(sheet or "1").strip()
        sheet_name = max(0, int(sheet_text) - 1) if sheet_text.isdigit() else sheet_text
        return pd.read_excel(path, sheet_name=sheet_name, dtype=object)
    if suffix in {".tsv", ".txt"}:
        header_row = 0
        try:
            with path.open("r", encoding="utf-8-sig", errors="replace") as handle:
                for index, line in enumerate(handle):
                    if index >= 20:
                        break
                    cells = {cell.strip().casefold() for cell in line.rstrip("\r\n").split("\t")}
                    if cells.intersection(
                        {
                            "alignment id",
                            "feature_id",
                            "feature id",
                            "signal_id",
                            "compound_id",
                        }
                    ):
                        header_row = index
                        break
        except OSError:
            header_row = 0
        frame = pd.read_csv(
            path,
            sep="\t",
            dtype=object,
            low_memory=False,
            skiprows=header_row,
        )
        if header_row > 0:
            frame.attrs["msdial_export"] = True
            frame.attrs["source_header_row"] = header_row + 1
        return frame
    if suffix == ".csv":
        return pd.read_csv(path, dtype=object, low_memory=False)
    try:
        return pd.read_csv(path, sep=None, engine="python", dtype=object)
    except Exception as exc:
        raise RelationalNetworkError(
            f"Unsupported abundance or seed table format: {path.name}. Use XLSX, CSV, or TSV."
        ) from exc


def _canonical_feature_id(value: Any, *, context: str) -> str:
    if not _clean_text(value):
        return ""
    try:
        return migrate_feature_id(value, context=context)
    except FeatureIdError as exc:
        raise RelationalNetworkError(str(exc)) from exc


def _load_mgf_feature_ids(path: Path) -> set[str]:
    """Return the same valid MGF signal universe used by qualification."""
    try:
        from ..backends.gork_pipeline_backend import DataLoader

        feature_ids = set(DataLoader.load_mgf(str(path)))
    except Exception as exc:
        raise RelationalNetworkError(
            f"The measured spectra MGF could not be loaded: {exc}"
        ) from exc
    if not feature_ids:
        raise RelationalNetworkError(
            f"No valid spectra could be read from the MGF file: {path}"
        )
    return feature_ids


def _resolve_column(frame: pd.DataFrame, requested: str, candidates: Iterable[str]) -> str:
    names = {str(column).strip().casefold(): str(column) for column in frame.columns}
    requested_text = str(requested or "").strip()
    if requested_text and requested_text.casefold() in names:
        return names[requested_text.casefold()]
    for candidate in candidates:
        if candidate.casefold() in names:
            return names[candidate.casefold()]
    return ""


def _prepare_abundance(
    abundance_path: Path,
    *,
    sheet: str,
    feature_id_column: str,
    include_regex: str,
    exclude_regex: str,
    exclude_columns: str,
    max_feature_missing: float,
    max_sample_missing: float,
) -> tuple[np.ndarray, list[str], list[str], dict[str, Any]]:
    raw = _read_table(abundance_path, sheet=sheet)
    if raw.empty:
        raise RelationalNetworkError("The abundance matrix is empty.")

    id_column = _resolve_column(
        raw,
        feature_id_column,
        ("Alignment ID", "feature_id", "Feature ID", "signal_id", "compound_id", "Sample Name"),
    )
    if not id_column:
        raise RelationalNetworkError(
            f"Feature ID column {feature_id_column!r} was not found in {abundance_path.name}."
        )

    explicit_exclusions = {
        value.strip().casefold()
        for value in re.split(r"[,;\n]+", str(exclude_columns or ""))
        if value.strip()
    }
    include_pattern = re.compile(include_regex) if str(include_regex or "").strip() else None
    exclude_pattern = re.compile(exclude_regex) if str(exclude_regex or "").strip() else None
    sample_columns: list[str] = []
    numeric_columns: dict[str, pd.Series] = {}
    msdial_sample_columns: set[str] | None = None
    if bool(raw.attrs.get("msdial_export")) and not include_pattern:
        columns = [str(column) for column in raw.columns]
        boundary = next(
            (
                index
                for index, column in enumerate(columns)
                if column.strip().casefold() == "ms/ms spectrum"
            ),
            -1,
        )
        if boundary >= 0 and len(columns) - boundary >= 5:
            # MS-DIAL alignment exports place sample abundance columns after
            # MS/MS spectrum and append Average/Stdev as the final two fields.
            msdial_sample_columns = set(columns[boundary + 1 : -2])

    for raw_column in raw.columns:
        column = str(raw_column)
        if column == id_column or column.casefold() in explicit_exclusions:
            continue
        if msdial_sample_columns is not None and column not in msdial_sample_columns:
            continue
        if include_pattern is not None and not include_pattern.search(column):
            continue
        if exclude_pattern is not None and exclude_pattern.search(column):
            continue
        numeric = pd.to_numeric(raw[raw_column], errors="coerce")
        nonempty = raw[raw_column].map(_clean_text).ne("")
        numeric_fraction = float(numeric.notna().sum()) / max(1, int(nonempty.sum()))
        if numeric_fraction >= 0.50:
            sample_columns.append(column)
            numeric_columns[column] = numeric

    if len(sample_columns) < 4:
        raise RelationalNetworkError(
            "At least four numeric abundance sample columns are required. "
            "Adjust the sample include/exclude rules or select the correct worksheet."
        )

    abundance = pd.DataFrame(numeric_columns)
    feature_ids = [
        _canonical_feature_id(value, context=f"Abundance {id_column}")
        for value in raw[id_column].tolist()
    ]
    valid_id = pd.Series(feature_ids).ne("")
    abundance = abundance.loc[valid_id.to_numpy(), :].copy()
    abundance.insert(0, "_feature_id", pd.Series(feature_ids)[valid_id].to_numpy())
    invalid_feature_rows = int((~valid_id).sum())

    sample_missing = abundance[sample_columns].isna().mean(axis=0)
    retained_samples = [
        column for column in sample_columns
        if float(sample_missing[column]) <= float(max_sample_missing)
    ]
    if len(retained_samples) < 4:
        raise RelationalNetworkError(
            "Fewer than four abundance samples remain after the sample-missingness filter."
        )

    values = abundance[retained_samples].copy()
    values[values < 0] = np.nan
    feature_missing = values.isna().mean(axis=1)
    keep_features = feature_missing <= float(max_feature_missing)
    abundance = abundance.loc[keep_features, ["_feature_id"]].copy()
    values = values.loc[keep_features, :].copy()
    if len(values) < 10:
        raise RelationalNetworkError(
            "Fewer than ten features remain after abundance missingness filtering."
        )

    duplicate_feature_rows = int(
        abundance["_feature_id"].duplicated(keep=False).sum()
    )
    # Exact duplicate input IDs are a common export artifact.  They are
    # resolved by taking the maximum per sample; distinct textual IDs are
    # never collapsed.
    values.insert(0, "_feature_id", abundance["_feature_id"].to_numpy())
    values = values.groupby("_feature_id", sort=True, as_index=True).max()
    values = values.astype(float)

    row_medians = values.median(axis=1, skipna=True)
    values = values.T.fillna(row_medians).T
    values = np.log2(values.clip(lower=0.0) + 1.0)
    matrix = values.to_numpy(dtype=np.float64, copy=True)
    feature_ids_out = [str(value) for value in values.index]

    row_sd = np.nanstd(matrix, axis=1)
    nonconstant = np.isfinite(row_sd) & (row_sd > 0)
    removed_constant = int((~nonconstant).sum())
    matrix = matrix[nonconstant, :]
    feature_ids_out = [
        feature_id for feature_id, keep in zip(feature_ids_out, nonconstant, strict=True) if keep
    ]
    if len(feature_ids_out) < 10:
        raise RelationalNetworkError(
            "Fewer than ten non-constant abundance profiles remain after preprocessing."
        )

    summary = {
        "input_rows": int(len(raw)),
        "input_columns": int(len(raw.columns)),
        "feature_id_column": id_column,
        "detected_sample_columns": int(len(sample_columns)),
        "retained_sample_columns": int(len(retained_samples)),
        "retained_samples": retained_samples,
        "invalid_feature_id_rows": invalid_feature_rows,
        "duplicate_feature_id_rows_resolved": duplicate_feature_rows,
        "removed_constant_features": removed_constant,
        "retained_features": int(len(feature_ids_out)),
        "source_format": (
            "MS-DIAL alignment text export"
            if bool(raw.attrs.get("msdial_export"))
            else abundance_path.suffix.lower().lstrip(".").upper()
        ),
        "source_header_row": int(raw.attrs.get("source_header_row") or 1),
        "log_transform": "log2(max(x, 0) + 1)",
        "missing_value_imputation": "row_median",
    }
    return matrix, feature_ids_out, retained_samples, summary


def _load_seed_mapping(
    seed_path: Path,
    abundance_ids: set[str],
    *,
    pmd_db_dir: str = "",
    pmd_map_path: str = "",
    pubchem_map_path: str = "",
) -> tuple[pd.DataFrame, dict[str, Any]]:
    seed = _read_table(seed_path, sheet=1)
    if seed.empty:
        raise RelationalNetworkError("The main Seed table is empty.")
    raw_seed_rows = int(len(seed))
    seed_resolution = "direct_seed_columns"

    # The qualification pipeline resolves the original Seed table against the
    # selected PRPN release before it decides which rows can diffuse.  Reuse
    # that exact loader here; otherwise an original Seed file that contains
    # InChIKey/CAS identities but not yet a PRPN ID would silently train the
    # abundance model on only a small subset of the main seeds.
    try:
        from ..backends.gork_pipeline_backend import DataLoader

        resolved_release = DataLoader.resolve_pmd_db_dir(
            pmd_db_dir,
            pmd_map_path,
        )
        if resolved_release:
            resolved_seed, _ = DataLoader.load_seed_data(
                str(seed_path),
                str(pubchem_map_path or ""),
                str(resolved_release),
                str(pmd_map_path or ""),
            )
            if resolved_seed is not None and not resolved_seed.empty:
                seed = resolved_seed
                seed_resolution = "main_qualification_seed_loader"
    except Exception as exc:
        raise RelationalNetworkError(
            "The main Seed table could not be resolved with the selected PRPN "
            f"release: {exc}"
        ) from exc

    feature_columns = [
        column for column in (
            _resolve_column(
                seed,
                "",
                ("feature_id", "signal_id", "unknown_id", "query_peak_id", "Alignment ID", "compound_id"),
            ),
            _resolve_column(seed, "", ("query_title", "title")),
        )
        if column
    ]
    prpn_columns = [
        column for column in (
            _resolve_column(seed, "", ("pmd_compound_id",)),
            _resolve_column(seed, "", ("annotation_pmd_compound_id",)),
            _resolve_column(seed, "", ("annotation_primary_id",)),
            _resolve_column(seed, "", ("prpn_compound_id",)),
            _resolve_column(seed, "", ("compound_id",)),
        )
        if column
    ]
    confidence_column = _resolve_column(
        seed,
        "",
        ("seed_confidence", "cg_score", "final_score", "score"),
    )
    if not feature_columns:
        raise RelationalNetworkError("The main Seed table has no recognizable Feature ID column.")
    if not prpn_columns:
        raise RelationalNetworkError(
            "The main Seed table has no PRPN/PMD annotation identifier column."
        )

    records: list[dict[str, Any]] = []
    for row_index, row in seed.iterrows():
        feature_id = ""
        for column in feature_columns:
            feature_id = _canonical_feature_id(
                row.get(column), context=f"Seed row {row_index + 1} Feature ID"
            )
            if feature_id:
                break
        if not feature_id or feature_id not in abundance_ids:
            continue
        prpn_id = ""
        for column in prpn_columns:
            match = _PRPN_ID_RE.search(_clean_text(row.get(column)))
            if match:
                prpn_id = match.group(1).upper()
                break
        if not prpn_id:
            continue
        confidence = (
            pd.to_numeric(pd.Series([row.get(confidence_column)]), errors="coerce").iloc[0]
            if confidence_column
            else np.nan
        )
        records.append(
            {
                "feature_id": feature_id,
                "prpn_compound_id": prpn_id,
                "seed_confidence": float(confidence) if pd.notna(confidence) else 0.0,
                "seed_row": int(row_index) + 2,
            }
        )
    mapping = pd.DataFrame.from_records(records)
    if mapping.empty:
        raise RelationalNetworkError(
            "No main Seed annotations could be mapped simultaneously to abundance Feature IDs and PRPN IDs."
        )
    mapping = (
        mapping.sort_values(
            ["seed_confidence", "feature_id", "prpn_compound_id"],
            ascending=[False, True, True],
        )
        .drop_duplicates("feature_id", keep="first")
        .drop_duplicates("prpn_compound_id", keep="first")
        .reset_index(drop=True)
    )
    summary = {
        "seed_rows": raw_seed_rows,
        "seed_rows_after_main_loader": int(len(seed)),
        "seed_resolution": seed_resolution,
        "seed_rows_mapped_to_abundance_and_prpn": int(len(records)),
        "unique_seed_features": int(mapping["feature_id"].nunique()),
        "unique_prpn_nodes": int(mapping["prpn_compound_id"].nunique()),
        "one_feature_per_prpn_node": True,
        "feature_columns_checked": feature_columns,
        "prpn_columns_checked": prpn_columns,
        "confidence_column": confidence_column,
    }
    return mapping, summary


def _load_prpn_graph(reaction_edge_path: Path) -> tuple[dict[str, set[str]], dict[str, int], int]:
    header = pd.read_csv(reaction_edge_path, sep="\t", nrows=0)
    column_map = {str(column).strip().casefold(): str(column) for column in header.columns}
    required = ("substrate_compound_id", "product_compound_id", "reaction_type")
    missing = [column for column in required if column not in column_map]
    if missing:
        raise RelationalNetworkError(
            "PRPN reaction_edge.tsv is missing columns: " + ", ".join(missing)
        )
    columns = [column_map[column] for column in required]
    edges = pd.read_csv(
        reaction_edge_path,
        sep="\t",
        usecols=columns,
        dtype=str,
        low_memory=False,
    ).fillna("")
    edges.columns = list(required)
    edges["reaction_type"] = edges["reaction_type"].str.strip().str.upper()
    edges = edges.loc[edges["reaction_type"].isin(PRPN_REACTION_TYPES), :]
    adjacency: dict[str, set[str]] = defaultdict(set)
    undirected_keys: set[tuple[str, str]] = set()
    for a_raw, b_raw in edges[
        ["substrate_compound_id", "product_compound_id"]
    ].itertuples(index=False, name=None):
        a = _clean_text(a_raw).upper()
        b = _clean_text(b_raw).upper()
        if not a or not b or a == b:
            continue
        left, right = sorted((a, b))
        if (left, right) in undirected_keys:
            continue
        undirected_keys.add((left, right))
        adjacency[left].add(right)
        adjacency[right].add(left)
    if not adjacency:
        raise RelationalNetworkError(
            "No PRPN-R or PRPN-C edges were found in the selected PRPN release."
        )
    degrees = {node: len(neighbors) for node, neighbors in adjacency.items()}
    return dict(adjacency), degrees, len(undirected_keys)


def _bounded_distances(adjacency: dict[str, set[str]], source: str, cutoff: int = 6) -> dict[str, int]:
    distances = {source: 0}
    queue: deque[str] = deque([source])
    while queue:
        node = queue.popleft()
        distance = distances[node]
        if distance >= cutoff:
            continue
        for neighbor in adjacency.get(node, ()):
            if neighbor not in distances:
                distances[neighbor] = distance + 1
                queue.append(neighbor)
    return distances


def _degree_matched_training_pairs(
    labeled: pd.DataFrame,
    *,
    negative_ratio: int,
    random_seed: int,
) -> pd.DataFrame:
    positives = labeled.loc[labeled["label"].eq(1)].copy()
    negatives = labeled.loc[labeled["label"].eq(0)].copy()
    if len(positives) < 10 or len(negatives) < 10:
        raise RelationalNetworkError(
            f"PRPN-R/C path labeling produced too few training pairs "
            f"(positive={len(positives)}, negative={len(negatives)}; at least 10 of each are required)."
        )
    total_negative = min(len(negatives), int(math.ceil(len(positives) * max(1, negative_ratio))))
    combined = pd.concat([positives, negatives], ignore_index=True)
    for source in ("degree_min", "degree_max"):
        values = np.log1p(combined[source].to_numpy(dtype=float))
        cuts = np.unique(np.quantile(values, [0.0, 1 / 3, 2 / 3, 1.0]))
        if len(cuts) < 2:
            combined[source + "_bin"] = 0
        else:
            cuts[0] = -np.inf
            cuts[-1] = np.inf
            combined[source + "_bin"] = np.digitize(values, cuts[1:-1], right=True)
    positives = combined.loc[combined["label"].eq(1)].copy()
    negatives = combined.loc[combined["label"].eq(0)].copy()
    positives["_stratum"] = (
        positives["degree_min_bin"].astype(str) + ":" + positives["degree_max_bin"].astype(str)
    )
    negatives["_stratum"] = (
        negatives["degree_min_bin"].astype(str) + ":" + negatives["degree_max_bin"].astype(str)
    )

    rng = np.random.default_rng(random_seed)
    selected_indices: list[int] = []
    positive_counts = positives["_stratum"].value_counts()
    for stratum, positive_count in positive_counts.items():
        pool = negatives.index[negatives["_stratum"].eq(stratum)].to_numpy()
        target = max(1, int(round(total_negative * positive_count / len(positives))))
        if len(pool):
            chosen = rng.choice(pool, size=min(target, len(pool)), replace=False)
            selected_indices.extend(int(value) for value in chosen)
    selected_indices = list(dict.fromkeys(selected_indices))
    if len(selected_indices) < total_negative:
        remaining = np.setdiff1d(negatives.index.to_numpy(), np.asarray(selected_indices, dtype=int))
        if len(remaining):
            extra = rng.choice(
                remaining,
                size=min(total_negative - len(selected_indices), len(remaining)),
                replace=False,
            )
            selected_indices.extend(int(value) for value in extra)
    if len(selected_indices) > total_negative:
        selected_indices = [
            int(value)
            for value in rng.choice(
                np.asarray(selected_indices), size=total_negative, replace=False
            )
        ]
    sampled_negative = combined.loc[selected_indices].copy()
    output = pd.concat([positives, sampled_negative], ignore_index=True)
    output = output.sample(frac=1.0, random_state=random_seed).reset_index(drop=True)
    return output.drop(
        columns=["degree_min_bin", "degree_max_bin", "_stratum"],
        errors="ignore",
    )


def _build_path_labels(
    mapping: pd.DataFrame,
    adjacency: dict[str, set[str]],
    degrees: dict[str, int],
    *,
    negative_ratio: int,
    random_seed: int,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    mapped = mapping.loc[mapping["prpn_compound_id"].isin(adjacency), :].copy()
    mapped = mapped.sort_values(["prpn_compound_id", "feature_id"]).reset_index(drop=True)
    if len(mapped) < 10:
        raise RelationalNetworkError(
            f"Only {len(mapped)} main Seed annotations occur in the selected PRPN-R/C graph; "
            "at least ten are required."
        )
    records: list[dict[str, Any]] = []
    rows = list(mapped.itertuples(index=False))
    for left_index, left in enumerate(rows):
        distances = _bounded_distances(adjacency, left.prpn_compound_id, cutoff=6)
        for right in rows[left_index + 1 :]:
            distance = distances.get(right.prpn_compound_id)
            if distance is not None and distance <= 2:
                label = 1
                path_length: float = float(distance)
            elif distance is None:
                label = 0
                path_length = math.inf
            else:
                continue
            degree_a = degrees.get(left.prpn_compound_id, 0)
            degree_b = degrees.get(right.prpn_compound_id, 0)
            records.append(
                {
                    "cid_a": str(left.feature_id),
                    "cid_b": str(right.feature_id),
                    "graph_a": str(left.prpn_compound_id),
                    "graph_b": str(right.prpn_compound_id),
                    "path_len": path_length,
                    "label": label,
                    "degree_min": min(degree_a, degree_b),
                    "degree_max": max(degree_a, degree_b),
                }
            )
    full = pd.DataFrame.from_records(records)
    if full.empty:
        raise RelationalNetworkError("PRPN-R/C path labeling produced no usable Seed pairs.")
    training = _degree_matched_training_pairs(
        full,
        negative_ratio=negative_ratio,
        random_seed=random_seed,
    )
    summary = {
        "mapped_seed_nodes_in_prpn_rc_graph": int(len(mapped)),
        "labeled_pairs": int(len(full)),
        "positive_pairs_path_len_le_2": int(full["label"].eq(1).sum()),
        "negative_pairs_path_len_ge_7_or_disconnected": int(full["label"].eq(0).sum()),
        "ambiguous_path_len_3_to_6_policy": "excluded",
        "training_pairs": int(len(training)),
        "training_positive_pairs": int(training["label"].eq(1).sum()),
        "training_negative_pairs": int(training["label"].eq(0).sum()),
        "negative_sampling": f"degree-matched {max(1, negative_ratio)}:1",
    }
    return full, training, summary


def _row_normalize(matrix: np.ndarray) -> np.ndarray:
    centered = matrix - np.mean(matrix, axis=1, keepdims=True)
    norms = np.sqrt(np.sum(centered * centered, axis=1, keepdims=True))
    norms[norms <= 0] = 1.0
    return centered / norms


def _normal_two_sided_p_from_correlation(correlation: np.ndarray, n_samples: int) -> np.ndarray:
    clipped = np.clip(np.abs(correlation), 0.0, 1.0 - 1e-12)
    z_value = np.arctanh(clipped) * math.sqrt(max(1, n_samples - 3))
    x = z_value / math.sqrt(2.0)
    # Abramowitz-Stegun 7.1.26, vectorized.  This avoids making SciPy a
    # desktop runtime dependency while retaining sub-1e-7 absolute error.
    t = 1.0 / (1.0 + 0.3275911 * x)
    a1, a2, a3, a4, a5 = (
        0.254829592,
        -0.284496736,
        1.421413741,
        -1.453152027,
        1.061405429,
    )
    erf = 1.0 - (((((a5 * t + a4) * t) + a3) * t + a2) * t + a1) * t * np.exp(
        -(x * x)
    )
    return np.clip(1.0 - erf, np.finfo(float).tiny, 1.0)


def _bh_q_values_for_prefiltered(
    p_values: np.ndarray,
    *,
    total_hypotheses: int,
) -> np.ndarray:
    if len(p_values) == 0:
        return np.asarray([], dtype=float)
    order = np.argsort(p_values, kind="mergesort")
    ranked = p_values[order] * float(total_hypotheses) / np.arange(1, len(p_values) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q_values = np.empty_like(ranked)
    q_values[order] = np.clip(ranked, 0.0, 1.0)
    return q_values


def _correlation_shrinkage_intensity(rank_normalized: np.ndarray) -> float:
    """Return the Schäfer-Strimmer correlation shrinkage intensity.

    This is the unweighted ``corpcor::estimate.lambda`` calculation used by
    the source relational workflow, expressed with an n-by-n sample Gram
    matrix so it remains practical when features greatly outnumber samples.
    """
    feature_count, sample_count = rank_normalized.shape
    if feature_count < 2 or sample_count < 3:
        return 1.0
    sample_gram = np.einsum(
        "pi,pj->ij",
        rank_normalized,
        rank_normalized,
        optimize=False,
    )
    squared_correlation_sum = float(
        np.sum(sample_gram * sample_gram) - feature_count
    )
    if squared_correlation_sum <= np.finfo(float).eps:
        return 1.0
    squared = rank_normalized * rank_normalized
    per_sample_sum = np.sum(squared, axis=0)
    per_sample_fourth = np.sum(squared * squared, axis=0)
    expected_squared_sum = float(
        sample_count
        * np.sum(per_sample_sum * per_sample_sum - per_sample_fourth)
    )
    intensity = (
        (expected_squared_sum - squared_correlation_sum)
        / squared_correlation_sum
        / float(sample_count - 1)
    )
    return float(np.clip(intensity, 0.0, 1.0))


def _candidate_correlations(
    rank_normalized: np.ndarray,
    *,
    min_abs_r: float,
    fdr: float,
    shrinkage: bool = True,
    topk_per_feature: int = 10,
    block_rows: int = 256,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, dict[str, Any]]:
    feature_count, sample_count = rank_normalized.shape
    shrinkage_intensity = (
        _correlation_shrinkage_intensity(rank_normalized)
        if bool(shrinkage)
        else 0.0
    )
    shrinkage_factor = 1.0 - shrinkage_intensity
    topk = max(0, int(topk_per_feature))
    total_pairs = feature_count * (feature_count - 1) // 2
    no_prefilter = (
        float(min_abs_r) <= 0.0
        and topk == 0
        and not bool(shrinkage)
        and float(fdr) >= 1.0
    )
    if no_prefilter:
        left, right = np.triu_indices(feature_count, k=1)
        left = left.astype(np.int32, copy=False)
        right = right.astype(np.int32, copy=False)
        correlations = _pairwise_row_dots(
            rank_normalized,
            left,
            right,
            chunk_size=250_000,
        )
        q_values = np.full(len(correlations), np.nan, dtype=float)
        return (
            left,
            right,
            correlations,
            q_values,
            {
                "all_pair_hypotheses": int(total_pairs),
                "pairs_meeting_min_abs_r": int(total_pairs),
                "candidate_topk_per_feature": 0,
                "candidate_edges_after_endpoint_topk_union": int(total_pairs),
                "pairs_passing_statistical_filter": int(total_pairs),
                "pairs_passing_bh_fdr": None,
                "shrinkage_enabled": False,
                "shrinkage_method": "none",
                "shrinkage_intensity_lambda": 0.0,
                "shrinkage_factor": 1.0,
                "p_value_method": "not used for candidate filtering",
                "multiple_testing": "not applied; frozen all-pair candidate universe",
                "candidate_universe": "all feature pairs without correlation prefilter",
            },
        )
    feature_indices = np.arange(feature_count, dtype=np.int32)
    left_parts: list[np.ndarray] = []
    right_parts: list[np.ndarray] = []
    correlation_parts: list[np.ndarray] = []
    pairs_meeting_threshold = 0
    for start in range(0, feature_count, block_rows):
        stop = min(feature_count, start + block_rows)
        # ``einsum(..., optimize=False)`` is deliberately used instead of a
        # BLAS matrix product.  It is fast for this tall-and-thin workload and
        # avoids vendor BLAS thread initialization stalls observed in portable
        # Windows scientific runtimes.
        block = np.clip(
            np.einsum(
                'ik,jk->ij',
                rank_normalized[start:stop],
                rank_normalized,
                optimize=False,
            ),
            -1.0,
            1.0,
        )
        if shrinkage_factor != 1.0:
            block *= shrinkage_factor
        for local_index, feature_index in enumerate(range(start, stop)):
            row = block[local_index]
            absolute = np.abs(row)
            eligible = absolute >= min_abs_r
            eligible[feature_index] = False
            pairs_meeting_threshold += int(
                np.count_nonzero(
                    eligible & (feature_indices > feature_index)
                )
            )
            candidates = np.flatnonzero(eligible)
            if topk and len(candidates) > topk:
                candidate_abs = absolute[candidates]
                selected = np.argpartition(-candidate_abs, topk - 1)[:topk]
                candidates = candidates[selected]
            if len(candidates):
                # Stable tie-breaking by the other Feature ID index makes the
                # endpoint Top-K union bit-for-bit deterministic.
                order = np.lexsort((candidates, -absolute[candidates]))
                candidates = candidates[order]
            if len(candidates):
                left_parts.append(
                    np.minimum(feature_index, candidates).astype(
                        np.int32,
                        copy=False,
                    )
                )
                right_parts.append(
                    np.maximum(feature_index, candidates).astype(
                        np.int32,
                        copy=False,
                    )
                )
                correlation_parts.append(row[candidates].astype(np.float64, copy=False))
    if not correlation_parts:
        raise RelationalNetworkError(
            "No abundance correlations met the minimum "
            f"|{'shrunken ' if shrinkage else ''}Spearman r| of {min_abs_r:.3f}."
        )
    left = np.concatenate(left_parts)
    right = np.concatenate(right_parts)
    correlations = np.concatenate(correlation_parts)
    pair_keys = left.astype(np.int64) * int(feature_count) + right.astype(np.int64)
    key_order = np.argsort(pair_keys, kind="mergesort")
    pair_keys = pair_keys[key_order]
    unique = np.ones(len(pair_keys), dtype=bool)
    unique[1:] = pair_keys[1:] != pair_keys[:-1]
    selected = key_order[unique]
    left = left[selected]
    right = right[selected]
    correlations = correlations[selected]
    if shrinkage:
        # This matches build_corr_graph(..., shrink=TRUE) in the source
        # relational project: shrunken correlations are thresholded directly
        # and their q attribute is defined as zero.
        q_values = np.zeros(len(correlations), dtype=float)
        keep = np.ones(len(correlations), dtype=bool)
        p_value_method = "not applied (Schäfer-Strimmer shrinkage workflow)"
        multiple_testing = "q=0 by source workflow contract when shrinkage is enabled"
    else:
        p_values = _normal_two_sided_p_from_correlation(
            correlations,
            sample_count,
        )
        q_values = _bh_q_values_for_prefiltered(
            p_values,
            total_hypotheses=total_pairs,
        )
        keep = q_values <= float(fdr)
        p_value_method = "Fisher z normal approximation"
        multiple_testing = (
            "Benjamini-Hochberg with the full feature-pair family size"
        )
    summary = {
        "all_pair_hypotheses": int(total_pairs),
        "pairs_meeting_min_abs_r": int(pairs_meeting_threshold),
        "candidate_topk_per_feature": int(topk),
        "candidate_edges_after_endpoint_topk_union": int(len(correlations)),
        "pairs_passing_statistical_filter": int(keep.sum()),
        "pairs_passing_bh_fdr": (
            None if shrinkage else int(keep.sum())
        ),
        "shrinkage_enabled": bool(shrinkage),
        "shrinkage_method": (
            "Schaefer-Strimmer / corpcor correlation shrinkage"
            if shrinkage
            else "none"
        ),
        "shrinkage_intensity_lambda": float(shrinkage_intensity),
        "shrinkage_factor": float(shrinkage_factor),
        "p_value_method": p_value_method,
        "multiple_testing": multiple_testing,
    }
    if not keep.any():
        raise RelationalNetworkError(
            f"No abundance correlations passed BH-FDR <= {float(fdr):.3g}."
        )
    return left[keep], right[keep], correlations[keep], q_values[keep], summary


def _edge_ranks_and_degrees(
    left: np.ndarray,
    right: np.ndarray,
    correlations: np.ndarray,
    feature_count: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    degree = np.bincount(
        np.concatenate([left, right]),
        minlength=feature_count,
    ).astype(np.int32)
    edge_count = len(left)
    directed = pd.DataFrame(
        {
            "node": np.concatenate([left, right]),
            "edge": np.concatenate([np.arange(edge_count), np.arange(edge_count)]),
            "side": np.concatenate(
                [np.zeros(edge_count, dtype=np.int8), np.ones(edge_count, dtype=np.int8)]
            ),
            "abs_r": np.concatenate([np.abs(correlations), np.abs(correlations)]),
        }
    )
    directed["rank"] = directed.groupby("node", sort=False)["abs_r"].rank(
        method="average", ascending=False
    )
    rank_a = np.empty(edge_count, dtype=float)
    rank_b = np.empty(edge_count, dtype=float)
    first = directed.loc[directed["side"].eq(0), ["edge", "rank"]]
    second = directed.loc[directed["side"].eq(1), ["edge", "rank"]]
    rank_a[first["edge"].to_numpy(dtype=int)] = first["rank"].to_numpy(dtype=float)
    rank_b[second["edge"].to_numpy(dtype=int)] = second["rank"].to_numpy(dtype=float)
    mutual_rank = np.sqrt(rank_a * rank_b)
    return degree, mutual_rank, np.column_stack([rank_a, rank_b])


def _feature_frame(
    left: np.ndarray,
    right: np.ndarray,
    *,
    matrix: np.ndarray,
    normalized: np.ndarray,
    rank_normalized: np.ndarray,
    degree: np.ndarray,
    mutual_rank: np.ndarray,
    feature_ids: list[str],
    spearman_correlation: np.ndarray | None = None,
    q_values: np.ndarray | None = None,
    labels: np.ndarray | None = None,
) -> pd.DataFrame:
    pearson = _pairwise_row_dots(normalized, left, right)
    spearman = (
        np.asarray(spearman_correlation, dtype=float)
        if spearman_correlation is not None
        else _pairwise_row_dots(rank_normalized, left, right)
    )
    pearson_p = _normal_two_sided_p_from_correlation(pearson, matrix.shape[1])
    spearman_p = _normal_two_sided_p_from_correlation(spearman, matrix.shape[1])
    row_mean = np.mean(matrix, axis=1)
    row_sd = np.std(matrix, axis=1, ddof=1)
    row_cv = row_sd / np.maximum(np.abs(row_mean), np.finfo(float).eps)
    presence = np.mean(matrix > 0, axis=1)
    data: dict[str, Any] = {
        "cid_a": np.asarray(feature_ids, dtype=object)[left],
        "cid_b": np.asarray(feature_ids, dtype=object)[right],
        "pearson_r": pearson,
        "pearson_abs_r": np.abs(pearson),
        "pearson_neglog10p": -np.log10(pearson_p),
        "spearman_r": spearman,
        "spearman_abs_r": np.abs(spearman),
        "spearman_neglog10p": -np.log10(spearman_p),
        "mutual_rank": mutual_rank,
        "log_mutual_rank": np.log1p(mutual_rank),
        "corr_degree_a": degree[left],
        "corr_degree_b": degree[right],
        "corr_degree_min": np.minimum(degree[left], degree[right]),
        "corr_degree_max": np.maximum(degree[left], degree[right]),
        "mean_a": row_mean[left],
        "mean_b": row_mean[right],
        "sd_a": row_sd[left],
        "sd_b": row_sd[right],
        "cv_a": row_cv[left],
        "cv_b": row_cv[right],
        "presence_a": presence[left],
        "presence_b": presence[right],
        "mean_abs_diff": np.abs(row_mean[left] - row_mean[right]),
        "sd_abs_diff": np.abs(row_sd[left] - row_sd[right]),
        "cv_abs_diff": np.abs(row_cv[left] - row_cv[right]),
        "mean_min": np.minimum(row_mean[left], row_mean[right]),
        "mean_max": np.maximum(row_mean[left], row_mean[right]),
        "cv_min": np.minimum(row_cv[left], row_cv[right]),
        "cv_max": np.maximum(row_cv[left], row_cv[right]),
    }
    if q_values is not None:
        data["spearman_q_value"] = np.asarray(q_values, dtype=float)
    if labels is not None:
        data["label"] = np.asarray(labels, dtype=np.int8)
    return pd.DataFrame(data)


def _pairwise_row_dots(
    normalized: np.ndarray,
    left: np.ndarray,
    right: np.ndarray,
    *,
    chunk_size: int = 100_000,
) -> np.ndarray:
    """Compute selected row-pair dots without an edges-by-samples allocation."""
    result = np.empty(len(left), dtype=np.float64)
    for start in range(0, len(left), chunk_size):
        stop = min(len(left), start + chunk_size)
        result[start:stop] = np.einsum(
            "ij,ij->i",
            normalized[left[start:stop]],
            normalized[right[start:stop]],
            optimize=False,
        )
    return np.clip(result, -1.0, 1.0)


def _prepare_model_inputs(
    matrix: np.ndarray,
    feature_ids: list[str],
    training_pairs: pd.DataFrame,
    *,
    min_abs_r: float,
    fdr: float,
    shrinkage: bool,
    topk_per_feature: int,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    normalized = _row_normalize(matrix)
    ranks = pd.DataFrame(matrix).rank(axis=1, method="average").to_numpy(dtype=np.float64)
    rank_normalized = _row_normalize(ranks)
    left, right, correlations, q_values, correlation_summary = _candidate_correlations(
        rank_normalized,
        min_abs_r=min_abs_r,
        fdr=fdr,
        shrinkage=shrinkage,
        topk_per_feature=topk_per_feature,
    )
    degree, candidate_mutual_rank, endpoint_ranks = _edge_ranks_and_degrees(
        left,
        right,
        correlations,
        len(feature_ids),
    )
    candidate_features = _feature_frame(
        left,
        right,
        matrix=matrix,
        normalized=normalized,
        rank_normalized=rank_normalized,
        degree=degree,
        mutual_rank=candidate_mutual_rank,
        feature_ids=feature_ids,
        spearman_correlation=correlations,
        q_values=q_values,
    )

    index_by_feature = {feature_id: index for index, feature_id in enumerate(feature_ids)}
    training_left = training_pairs["cid_a"].map(index_by_feature).to_numpy(dtype=np.int32)
    training_right = training_pairs["cid_b"].map(index_by_feature).to_numpy(dtype=np.int32)
    swap = training_left > training_right
    training_left[swap], training_right[swap] = (
        training_right[swap].copy(),
        training_left[swap].copy(),
    )

    candidate_lookup: dict[tuple[int, int], float] = {}
    training_keys = set(zip(training_left.tolist(), training_right.tolist()))
    for edge_index, key in enumerate(zip(left.tolist(), right.tolist())):
        if key in training_keys:
            candidate_lookup[key] = float(candidate_mutual_rank[edge_index])
    training_mutual_rank = np.asarray(
        [
            candidate_lookup.get(
                (int(a), int(b)),
                math.sqrt(float(degree[a] + 1) * float(degree[b] + 1)),
            )
            for a, b in zip(training_left, training_right)
        ],
        dtype=float,
    )
    training_features = _feature_frame(
        training_left,
        training_right,
        matrix=matrix,
        normalized=normalized,
        rank_normalized=rank_normalized,
        degree=degree,
        mutual_rank=training_mutual_rank,
        feature_ids=feature_ids,
        labels=training_pairs["label"].to_numpy(dtype=np.int8),
    )
    correlation_summary.update(
        {
            "candidate_edges": int(len(candidate_features)),
            "candidate_nodes": int(
                len(set(candidate_features["cid_a"]) | set(candidate_features["cid_b"]))
            ),
            "training_feature_rows": int(len(training_features)),
            "candidate_rank_definition": (
                "geometric mean of endpoint ranks across the frozen "
                "all-pair raw Spearman candidate universe"
                if int(topk_per_feature) == 0
                else "geometric mean of endpoint ranks among the retained "
                "correlation endpoint Top-K union"
            ),
            "training_nonedge_rank_policy": "sqrt((degree_a + 1) * (degree_b + 1))",
        }
    )
    return training_features, candidate_features, correlation_summary


def _packaged_rscript_candidates(package_root: Path | None = None) -> list[Path]:
    root = (
        Path(package_root).resolve()
        if package_root is not None
        else Path(__file__).resolve().parents[2]
    )
    candidates: list[Path] = []
    for runtime_root in (
        root / "runtime" / "R",
        root / ".runtime" / "R",
        root / "r_runtime",
    ):
        candidates.extend(
            [
                runtime_root / "bin" / "Rscript.exe",
                runtime_root / "bin" / "x64" / "Rscript.exe",
            ]
        )
    return candidates


def _discover_rscript(
    configured: str = "",
    *,
    package_root: Path | None = None,
) -> str:
    environment_path = str(os.environ.get("IAS_RSCRIPT_PATH") or "").strip()
    if environment_path and Path(environment_path).is_file():
        return str(Path(environment_path).resolve())
    for candidate in _packaged_rscript_candidates(package_root):
        if candidate.is_file():
            return str(candidate.resolve())
    # Compatibility only: old project files may still contain this hidden
    # field.  New projects cannot set it in the desktop UI.
    configured_text = str(configured or "").strip()
    configured_path = Path(configured_text) if configured_text else None
    if configured_path is not None and configured_path.is_file():
        return str(configured_path.resolve())
    found = shutil.which("Rscript")
    if found:
        return found
    candidates: list[Path] = []
    for base in (Path(r"C:\Program Files\R"), Path(r"C:\Program Files (x86)\R")):
        if base.is_dir():
            candidates.extend(base.glob(r"R-*\bin\x64\Rscript.exe"))
            candidates.extend(base.glob(r"R-*\bin\Rscript.exe"))
    candidates = sorted({path.resolve() for path in candidates}, reverse=True)
    if candidates:
        return str(candidates[0])
    raise RelationalNetworkError(
        "The packaged R runtime is missing and no compatible system Rscript "
        "could be found. Reinstall the portable application package."
    )


def _r_home_from_rscript(rscript: str | Path) -> Path | None:
    executable = Path(rscript).resolve()
    parent = executable.parent
    if parent.name.casefold() == "x64" and parent.parent.name.casefold() == "bin":
        root = parent.parent.parent
    elif parent.name.casefold() == "bin":
        root = parent.parent
    else:
        return None
    return root if (root / "library").is_dir() else None


def _r_environment_for(
    rscript: str | Path,
    *,
    base_environment: dict[str, str] | None = None,
) -> dict[str, str]:
    environment = dict(base_environment or os.environ)
    r_home = _r_home_from_rscript(rscript)
    if r_home is None:
        return environment
    library = r_home / "library"
    environment["R_HOME"] = str(r_home)
    environment["R_LIBS"] = str(library)
    environment["R_LIBS_USER"] = str(library)
    path_parts = [str(r_home / "bin" / "x64"), str(r_home / "bin")]
    existing_path = str(environment.get("PATH") or "").strip()
    if existing_path:
        path_parts.append(existing_path)
    environment["PATH"] = os.pathsep.join(path_parts)
    return environment


def build_relational_abundance_network(
    config: dict[str, Any],
    *,
    run_dir: Path,
    input_signature: str,
) -> dict[str, Any]:
    """Train and screen the optional PRPN-R/C abundance network.

    The Python stage performs deterministic input mapping, preprocessing, and
    PRPN path labeling.  The packaged R stage reproduces the frozen NTD32-WT2
    21-feature workflow, selects the OOF threshold, scores every feature pair
    in blocks, and applies the endpoint Top-200 union.  No external workflow
    source directory is required.
    """
    config = apply_locked_relational_profile(config)
    run_dir = run_dir.resolve()
    run_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = run_dir / "relational_run_manifest.json"
    if manifest_path.is_file():
        try:
            existing = json.loads(manifest_path.read_text(encoding="utf-8"))
            network_path = Path(str(existing.get("network_path") or ""))
            if (
                existing.get("ok") is True
                and existing.get("input_signature") == input_signature
                and network_path.is_file()
            ):
                return {**existing, "reused": True}
        except Exception:
            pass

    abundance_path = Path(str(config.get("ABUNDANCE_MATRIX_PATH") or "")).resolve()
    seed_path = Path(str(config.get("SEED_PATH") or "")).resolve()
    pmd_dir = Path(str(config.get("PMD_DB_DIR") or "")).resolve()
    reaction_edge_path = pmd_dir / "reaction_edge.tsv"
    for path, label in (
        (abundance_path, "abundance matrix"),
        (seed_path, "main Seed table"),
        (reaction_edge_path, "PRPN reaction_edge.tsv"),
    ):
        if not path.is_file():
            raise RelationalNetworkError(f"The {label} does not exist: {path}")

    matrix, feature_ids, sample_names, abundance_summary = _prepare_abundance(
        abundance_path,
        sheet=str(config.get("ABUNDANCE_MATRIX_SHEET") or "1"),
        feature_id_column=str(
            config.get("ABUNDANCE_FEATURE_ID_COLUMN") or "Alignment ID"
        ),
        include_regex=str(config.get("ABUNDANCE_SAMPLE_INCLUDE_REGEX") or ""),
        exclude_regex=str(config.get("ABUNDANCE_SAMPLE_EXCLUDE_REGEX") or ""),
        exclude_columns=str(config.get("ABUNDANCE_SAMPLE_EXCLUDE_COLUMNS") or ""),
        max_feature_missing=float(config.get("ABUNDANCE_MAX_FEATURE_MISSING", 0.50)),
        max_sample_missing=float(config.get("ABUNDANCE_MAX_SAMPLE_MISSING", 0.50)),
    )
    mgf_text = str(config.get("MGF_PATH") or "").strip()
    if mgf_text:
        mgf_path = Path(mgf_text).resolve()
        if not mgf_path.is_file():
            raise RelationalNetworkError(
                f"The measured spectra MGF does not exist: {mgf_path}"
            )
        mgf_feature_ids = _load_mgf_feature_ids(mgf_path)
        keep = np.asarray(
            [feature_id in mgf_feature_ids for feature_id in feature_ids],
            dtype=bool,
        )
        abundance_before_mgf_intersection = len(feature_ids)
        matrix = matrix[keep, :]
        feature_ids = [
            feature_id
            for feature_id, retained in zip(feature_ids, keep, strict=True)
            if retained
        ]
        if len(feature_ids) < 10:
            raise RelationalNetworkError(
                "Fewer than ten abundance features also occur in the measured "
                "spectra MGF."
            )
        abundance_summary.update(
            {
                "mgf_feature_ids": int(len(mgf_feature_ids)),
                "features_before_mgf_intersection": int(
                    abundance_before_mgf_intersection
                ),
                "features_in_mgf_network_universe": int(len(feature_ids)),
                "features_excluded_outside_mgf_universe": int(
                    abundance_before_mgf_intersection - len(feature_ids)
                ),
                "network_universe": "intersection of abundance and measured MGF Feature IDs",
            }
        )
    else:
        abundance_summary["network_universe"] = (
            "abundance Feature IDs (direct service invocation without MGF_PATH)"
        )
    mapping, seed_summary = _load_seed_mapping(
        seed_path,
        set(feature_ids),
        pmd_db_dir=str(pmd_dir),
        pmd_map_path=str(config.get("PMD_COMPOUND_ID_MAP_PATH") or ""),
        pubchem_map_path=str(config.get("PUBCHEM_MAP_PATH") or ""),
    )
    adjacency, degrees, graph_edge_count = _load_prpn_graph(reaction_edge_path)
    full_pairs, training_pairs, labeling_summary = _build_path_labels(
        mapping,
        adjacency,
        degrees,
        negative_ratio=int(config.get("ABUNDANCE_RF_NEGATIVE_RATIO", 2) or 2),
        random_seed=int(config.get("ABUNDANCE_RF_RANDOM_SEED", 2025) or 2025),
    )
    total_candidate_pairs = len(feature_ids) * (len(feature_ids) - 1) // 2
    correlation_summary = {
        "all_pair_hypotheses": int(total_candidate_pairs),
        "pairs_meeting_min_abs_r": int(total_candidate_pairs),
        "candidate_topk_per_feature": 0,
        "candidate_edges_after_endpoint_topk_union": int(total_candidate_pairs),
        "pairs_passing_statistical_filter": int(total_candidate_pairs),
        "pairs_passing_bh_fdr": None,
        "shrinkage_enabled": False,
        "shrinkage_method": "none",
        "shrinkage_intensity_lambda": 0.0,
        "shrinkage_factor": 1.0,
        "p_value_method": "not used for candidate filtering",
        "multiple_testing": "not applied; frozen all-pair candidate universe",
        "candidate_universe": "all feature pairs without correlation prefilter",
        "candidate_edges": int(total_candidate_pairs),
        "candidate_nodes": int(len(feature_ids)),
        "training_feature_rows": int(len(training_pairs)),
        "feature_extraction": (
            "packaged locked R runner; exact legacy Pearson/Spearman mutual-rank "
            "feature set"
        ),
        "scoring": "blockwise; no all-pair candidate feature table materialized",
    }

    mapping_path = run_dir / "seed_to_prpn_mapping.tsv"
    full_pairs_path = run_dir / "prpn_rc_path_pairs_full.tsv"
    training_pairs_path = run_dir / "prpn_rc_path_pairs_training.tsv"
    abundance_matrix_path = run_dir / "preprocessed_abundance_matrix.tsv"
    training_features_path = run_dir / "training_features.tsv"
    preparation_summary_path = run_dir / "preparation_summary.json"
    mapping.to_csv(mapping_path, sep="\t", index=False, encoding="utf-8")
    full_pairs.to_csv(full_pairs_path, sep="\t", index=False, encoding="utf-8")
    training_pairs.to_csv(training_pairs_path, sep="\t", index=False, encoding="utf-8")
    abundance_frame = pd.DataFrame(matrix, columns=sample_names)
    abundance_frame.insert(0, "feature_id", feature_ids)
    abundance_frame.to_csv(
        abundance_matrix_path,
        sep="\t",
        index=False,
        encoding="utf-8",
    )
    preparation_summary = {
        "workflow_version": RELATIONAL_WORKFLOW_VERSION,
        "relational_profile_id": RELATIONAL_PROFILE_ID,
        "input_signature": input_signature,
        "abundance": abundance_summary,
        "seed_mapping": seed_summary,
        "prpn_knowledge_graph": {
            "reaction_types": list(PRPN_REACTION_TYPES),
            "nodes": int(len(adjacency)),
            "undirected_edges": int(graph_edge_count),
            "source": str(reaction_edge_path),
        },
        "path_labeling": labeling_summary,
        "correlation_network": correlation_summary,
        "sample_names": sample_names,
    }
    _json_write(preparation_summary_path, preparation_summary)

    rscript = _discover_rscript()
    runner_script = (
        Path(__file__).resolve().parents[1]
        / "tools"
        / "relational_ntd32_allpairs_train_screen.R"
    ).resolve()
    if not runner_script.is_file():
        raise RelationalNetworkError(
            f"The packaged relational RF runner is missing: {runner_script}"
        )
    model_request_path = run_dir / "model_request.json"
    model_summary_path = run_dir / "model_summary.json"
    model_path = run_dir / "relational_rf_model.rds"
    network_path = run_dir / "ml_abundance_network.tsv"
    prediction_path = run_dir / "candidate_edge_predictions.tsv"
    threshold_passing_path = run_dir / "threshold_passing_edges.tsv"
    config_audit_path = run_dir / "relational_config_audit.json"
    model_request = {
        "abundance_matrix_path": str(abundance_matrix_path),
        "training_pairs_path": str(training_pairs_path),
        "output_dir": str(run_dir),
        "model_path": str(model_path),
        "model_summary_path": str(model_summary_path),
        "network_path": str(network_path),
        "prediction_path": str(prediction_path),
        "threshold_passing_path": str(threshold_passing_path),
        "config_audit_path": str(config_audit_path),
        "num_threads": max(1, int(config.get("NUM_PROCESSES", 4) or 4)),
        "block_rows": 180,
        "write_all_predictions": False,
    }
    _json_write(model_request_path, model_request)
    environment = _r_environment_for(rscript)
    r_user_dir = run_dir / ".r-user"
    r_user_dir.mkdir(parents=True, exist_ok=True)
    environment["R_USER"] = str(r_user_dir)
    process = subprocess.run(
        [rscript, "--vanilla", str(runner_script), str(model_request_path)],
        cwd=run_dir,
        env=environment,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
    )
    (run_dir / "relational_rf_stdout.log").write_text(
        process.stdout or "", encoding="utf-8"
    )
    (run_dir / "relational_rf_stderr.log").write_text(
        process.stderr or "", encoding="utf-8"
    )
    if process.returncode != 0:
        message = (process.stderr or process.stdout or "").strip()
        raise RelationalNetworkError(
            f"Relational abundance RF training failed (R exit code {process.returncode}): "
            f"{message[-3000:]}"
        )
    if (
        not model_summary_path.is_file()
        or not network_path.is_file()
        or not config_audit_path.is_file()
        or not training_features_path.is_file()
    ):
        raise RelationalNetworkError(
            "Relational RF training completed without all required model, "
            "network, training-feature, and configuration-audit outputs."
        )
    model_summary = json.loads(model_summary_path.read_text(encoding="utf-8"))
    config_audit = json.loads(config_audit_path.read_text(encoding="utf-8"))
    if (
        model_summary.get("relational_profile_id") != RELATIONAL_PROFILE_ID
        or config_audit.get("profile_id") != RELATIONAL_PROFILE_ID
        or config_audit.get("scientific_parameters_locked") is not True
    ):
        raise RelationalNetworkError(
            "The packaged Relational runner did not report the locked "
            f"{RELATIONAL_PROFILE_ID} scientific profile."
        )
    network = pd.read_csv(network_path, sep="\t", dtype={"signal_a": str, "signal_b": str})
    required_network_columns = {
        "signal_a",
        "signal_b",
        "edge_score",
        "network_type",
        "n_matched_peaks",
    }
    if not required_network_columns.issubset(network.columns):
        raise RelationalNetworkError(
            "The relational RF network output does not satisfy the molecular-network edge contract."
        )
    if not network.empty and not network["network_type"].eq("abundance_ml").all():
        raise RelationalNetworkError(
            "The relational RF network output contains an invalid network_type."
        )

    manifest = {
        "ok": True,
        "created_at": datetime.now(timezone.utc).isoformat(),
        "workflow_version": RELATIONAL_WORKFLOW_VERSION,
        "relational_profile_id": RELATIONAL_PROFILE_ID,
        "input_signature": input_signature,
        "network_path": str(network_path),
        "network_edge_count": int(len(network)),
        "prediction_path": str(prediction_path),
        "model_summary_path": str(model_summary_path),
        "preparation_summary_path": str(preparation_summary_path),
        "seed_mapping_path": str(mapping_path),
        "training_pairs_path": str(training_pairs_path),
        "abundance_matrix_path": str(abundance_matrix_path),
        "training_features_path": str(training_features_path),
        "threshold_passing_path": str(threshold_passing_path),
        "relational_config_audit_path": str(config_audit_path),
        "runner_script": str(runner_script),
        "r_runtime": {
            "rscript": rscript,
            "r_home": str(_r_home_from_rscript(rscript) or ""),
            "invocation_mode": "--vanilla",
            "library_path": str(environment.get("R_LIBS_USER") or ""),
        },
        "model": model_summary,
        "relational_config_audit": config_audit,
        "preparation": preparation_summary,
        "reused": False,
    }
    _json_write(manifest_path, manifest)
    return manifest
