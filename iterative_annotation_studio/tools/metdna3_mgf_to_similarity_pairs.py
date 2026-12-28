#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
MetDNA3-style MS2 similarity pair generation from an MGF file.

What this script reproduces from the MetDNA / MetDNA3 publications:
1) intensity scaling to relative intensity (base peak = 1)
2) precursor-aware truncation used in MetDNA when comparing two spectra:
   the spectrum with the larger precursor has fragment ions above the smaller
   precursor removed; equivalently both spectra are compared only up to
   min(precursor_mz_a, precursor_mz_b)
3) modified dot-product / cosine similarity on fragment intensities
4) retention of pairs with dot-product >= user threshold (default 0.5)

Important limitation:
MetDNA3 does NOT build the data-layer feature network from MGF alone.
In the paper, MS2 similarity is calculated only for feature pairs already linked
through the knowledge layer (metabolite-feature pre-mapping + reaction-paired
neighbors + RT/m/z constraints). Therefore:
- if you provide --candidate-pairs, the script behaves closer to MetDNA3
- if you do not provide --candidate-pairs, the script computes all-vs-all pairs,
  which is a practical approximation from MGF only

Output:
CSV/TSV table with one row per retained similar pair.

Usage examples:
python metdna3_mgf_to_similarity_pairs.py \
  --mgf input.mgf \
  --out similarity_pairs.tsv

python metdna3_mgf_to_similarity_pairs.py \
  --mgf input.mgf \
  --candidate-pairs candidate_pairs.tsv \
  --out similarity_pairs.tsv \
  --frag-tol 0.01 \
  --min-dp 0.5
"""

from __future__ import annotations

import argparse
import csv
import itertools
import math
import multiprocessing as mp
import os
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

try:
    from iterative_annotation_studio.feature_ids import (
        FeatureIdCollisionError,
        migrate_feature_id,
        require_feature_id,
    )
except ModuleNotFoundError:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from iterative_annotation_studio.feature_ids import (
        FeatureIdCollisionError,
        migrate_feature_id,
        require_feature_id,
    )


@dataclass
class Spectrum:
    index: int
    spec_id: str
    title: str
    scan: str
    pepmass: float
    rt_seconds: Optional[float]
    charge: str
    peaks: np.ndarray  # shape (n, 2): mz, intensity


# -----------------------------
# Parsing and preprocessing
# -----------------------------

def _parse_pepmass(value: str) -> Optional[float]:
    if value is None:
        return None
    value = value.strip()
    if not value:
        return None
    first = value.split()[0].split(",")[0]
    try:
        return float(first)
    except ValueError:
        return None


def _parse_float(value: Optional[str]) -> Optional[float]:
    if value is None:
        return None
    value = value.strip()
    if not value:
        return None
    try:
        return float(value)
    except ValueError:
        return None


def parse_mgf(path: str) -> List[Spectrum]:
    spectra: List[Spectrum] = []
    source_by_canonical: Dict[str, str] = {}
    in_block = False
    meta: Dict[str, str] = {}
    peaks: List[Tuple[float, float]] = []
    idx = 0

    with open(path, "r", encoding="utf-8", errors="ignore") as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line:
                continue

            upper = line.upper()
            if upper == "BEGIN IONS":
                in_block = True
                meta = {}
                peaks = []
                continue

            if upper == "END IONS":
                if not in_block:
                    continue
                pepmass = _parse_pepmass(meta.get("PEPMASS"))
                if pepmass is None:
                    # Skip malformed block because MetDNA-style comparison requires precursor.
                    in_block = False
                    continue

                source_feature_id = meta.get("TITLE") or meta.get("SCANS")
                feature_id = migrate_feature_id(
                    source_feature_id,
                    context=f"MGF Feature ID at spectrum {idx}",
                )
                source = str(source_feature_id).strip()
                previous = source_by_canonical.get(feature_id)
                if previous is not None:
                    if previous != source:
                        raise FeatureIdCollisionError(
                            f"MGF Feature IDs contain conflicting identifiers {previous!r} and "
                            f"{source!r}; both resolve to {feature_id!r}."
                        )
                    raise FeatureIdCollisionError(
                        f"MGF Feature IDs contain the duplicate identifier {source!r}."
                    )
                source_by_canonical[feature_id] = source
                title = feature_id
                scan = meta.get("SCANS", str(idx))
                spec_id = feature_id
                rt_seconds = _parse_float(meta.get("RTINSECONDS"))
                charge = meta.get("CHARGE", "")

                arr = np.array(peaks, dtype=float) if peaks else np.empty((0, 2), dtype=float)
                spectra.append(
                    Spectrum(
                        index=idx,
                        spec_id=spec_id,
                        title=title,
                        scan=scan,
                        pepmass=float(pepmass),
                        rt_seconds=rt_seconds,
                        charge=charge,
                        peaks=arr,
                    )
                )
                idx += 1
                in_block = False
                continue

            if not in_block:
                continue

            if "=" in line:
                key, value = line.split("=", 1)
                meta[key.strip().upper()] = value.strip()
            else:
                parts = line.split()
                if len(parts) < 2:
                    continue
                try:
                    mz = float(parts[0])
                    intensity = float(parts[1])
                except ValueError:
                    continue
                if mz > 0 and intensity > 0:
                    peaks.append((mz, intensity))

    return spectra


def preprocess_spectrum(
    spec: Spectrum,
    top_k_peaks: Optional[int],
    min_rel_intensity: float,
) -> Spectrum:
    peaks = spec.peaks
    if peaks.size == 0:
        return spec

    # Remove peaks above precursor. Product ions above precursor are typically not informative here.
    peaks = peaks[peaks[:, 0] <= spec.pepmass]
    if peaks.size == 0:
        return Spectrum(**{**spec.__dict__, "peaks": np.empty((0, 2), dtype=float)})

    # Relative-intensity scaling (base peak = 1), consistent with MetDNA description.
    intens = peaks[:, 1]
    max_int = intens.max()
    if max_int <= 0:
        return Spectrum(**{**spec.__dict__, "peaks": np.empty((0, 2), dtype=float)})
    rel = intens / max_int
    peaks = np.column_stack([peaks[:, 0], rel])

    # Optional low-intensity pruning.
    if min_rel_intensity > 0:
        peaks = peaks[peaks[:, 1] >= min_rel_intensity]
        if peaks.size == 0:
            return Spectrum(**{**spec.__dict__, "peaks": np.empty((0, 2), dtype=float)})

    # Optional top-K by intensity.
    if top_k_peaks is not None and top_k_peaks > 0 and len(peaks) > top_k_peaks:
        order = np.argsort(peaks[:, 1])[::-1][:top_k_peaks]
        peaks = peaks[order]

    # Sort by m/z for fast matching.
    peaks = peaks[np.argsort(peaks[:, 0])]

    return Spectrum(**{**spec.__dict__, "peaks": peaks})


# -----------------------------
# Similarity computation
# -----------------------------

def _mz_tolerance_da(mz_a: float, mz_b: float, frag_tol: float, frag_tol_mode: str) -> float:
    if frag_tol_mode == "da":
        return frag_tol
    # ppm mode: use mean m/z of candidate pair
    mean_mz = (mz_a + mz_b) / 2.0
    return mean_mz * frag_tol * 1e-6


def truncate_by_precursor(spec_a: Spectrum, spec_b: Spectrum) -> Tuple[np.ndarray, np.ndarray, float]:
    cutoff = min(spec_a.pepmass, spec_b.pepmass)
    peaks_a = spec_a.peaks[spec_a.peaks[:, 0] <= cutoff] if spec_a.peaks.size else spec_a.peaks
    peaks_b = spec_b.peaks[spec_b.peaks[:, 0] <= cutoff] if spec_b.peaks.size else spec_b.peaks
    return peaks_a, peaks_b, cutoff


def greedy_align_dot_product(
    peaks_a: np.ndarray,
    peaks_b: np.ndarray,
    frag_tol: float,
    frag_tol_mode: str = "da",
) -> Tuple[float, int]:
    """
    Compute a cosine-like modified dot product after mz alignment.
    Each peak can be matched at most once.
    Greedy local matching is used because spectra are centroided and tolerance is small.
    """
    if peaks_a.size == 0 or peaks_b.size == 0:
        return 0.0, 0

    ia = peaks_a[:, 1]
    ib = peaks_b[:, 1]
    norm_a = float(np.linalg.norm(ia))
    norm_b = float(np.linalg.norm(ib))
    if norm_a == 0 or norm_b == 0:
        return 0.0, 0

    i = 0
    j = 0
    dot = 0.0
    n_match = 0
    len_a = len(peaks_a)
    len_b = len(peaks_b)

    while i < len_a and j < len_b:
        mz_a, int_a = float(peaks_a[i, 0]), float(peaks_a[i, 1])
        mz_b, int_b = float(peaks_b[j, 0]), float(peaks_b[j, 1])
        tol = _mz_tolerance_da(mz_a, mz_b, frag_tol, frag_tol_mode)
        delta = mz_a - mz_b

        if abs(delta) <= tol:
            # Small local look-ahead to prefer the closest feasible match.
            best_choice = (abs(delta), i, j)
            if i + 1 < len_a:
                mz_a2 = float(peaks_a[i + 1, 0])
                tol2 = _mz_tolerance_da(mz_a2, mz_b, frag_tol, frag_tol_mode)
                d2 = abs(mz_a2 - mz_b)
                if d2 <= tol2 and d2 < best_choice[0]:
                    best_choice = (d2, i + 1, j)
            if j + 1 < len_b:
                mz_b2 = float(peaks_b[j + 1, 0])
                tol3 = _mz_tolerance_da(mz_a, mz_b2, frag_tol, frag_tol_mode)
                d3 = abs(mz_a - mz_b2)
                if d3 <= tol3 and d3 < best_choice[0]:
                    best_choice = (d3, i, j + 1)

            _, ii, jj = best_choice
            dot += float(peaks_a[ii, 1] * peaks_b[jj, 1])
            n_match += 1
            i = ii + 1
            j = jj + 1
        elif delta < 0:
            i += 1
        else:
            j += 1

    score = dot / (norm_a * norm_b)
    return float(score), int(n_match)


def compare_spectra(
    spec_a: Spectrum,
    spec_b: Spectrum,
    frag_tol: float,
    frag_tol_mode: str,
) -> Tuple[float, int, int, int, float]:
    peaks_a, peaks_b, cutoff = truncate_by_precursor(spec_a, spec_b)
    dp, n_match = greedy_align_dot_product(peaks_a, peaks_b, frag_tol, frag_tol_mode)
    return dp, n_match, len(peaks_a), len(peaks_b), cutoff


# -----------------------------
# Pair generation
# -----------------------------


@dataclass
class PairStreamStats:
    """Counters populated while a candidate-pair file is streamed."""

    input_rows: int = 0
    unique_pairs: int = 0
    unresolved_rows: int = 0
    self_pairs: int = 0
    duplicate_rows: int = 0


def _candidate_pair_columns(columns: Sequence[str]) -> Tuple[int, int]:
    if len(columns) < 2:
        raise ValueError("candidate pair file must contain at least two columns")

    preferred = [
        ("spec_id_a", "spec_id_b"),
        ("id_a", "id_b"),
        ("source", "target"),
        ("from", "to"),
        ("a", "b"),
    ]
    for ca, cb in preferred:
        if ca in columns and cb in columns:
            return columns.index(ca), columns.index(cb)
    return 0, 1


def _candidate_dialect(path: str) -> csv.Dialect:
    with open(path, "r", encoding="utf-8-sig", errors="ignore", newline="") as fh:
        sample = fh.read(65536)
    try:
        return csv.Sniffer().sniff(sample, delimiters=",\t;|")
    except csv.Error:
        # Candidate files produced by the XP-UT wrapper are comma-delimited even
        # though their historical filename uses a .tsv suffix.
        class _CommaDialect(csv.excel):
            delimiter = ","

        return _CommaDialect()


def _pair_bit_index(ia: int, ib: int, n_spectra: int) -> int:
    """Return the compact upper-triangle bit index for ia < ib."""
    return ia * (2 * n_spectra - ia - 1) // 2 + (ib - ia - 1)


def _migrate_pair_endpoint(
    value: object,
    *,
    context: str,
) -> str:
    return migrate_feature_id(value, context=context)


def iter_candidate_pair_chunks(
    path: str,
    id_to_idx: Dict[str, int],
    n_spectra: int,
    chunk_size: int,
    stats: PairStreamStats,
) -> Iterator[List[Tuple[int, int]]]:
    """
    Resolve and de-duplicate candidate pairs without materialising the input.

    A triangular bitset gives exact, order-preserving de-duplication with one
    bit per possible spectrum pair.  For the XP-UT dataset (12,694 usable
    spectra) this is about 9.6 MiB, compared with roughly 1.9 GiB for the old
    pandas/list/set representation of 7.5 million rows.
    """
    if chunk_size < 1:
        raise ValueError("pair chunk size must be at least 1")

    possible_pairs = n_spectra * (n_spectra - 1) // 2
    seen = bytearray((possible_pairs + 7) // 8)
    dialect = _candidate_dialect(path)
    chunk: List[Tuple[int, int]] = []

    with open(path, "r", encoding="utf-8-sig", errors="ignore", newline="") as fh:
        reader = csv.reader(fh, dialect)
        try:
            columns = next(reader)
        except StopIteration:
            raise ValueError("candidate pair file is empty")
        col_a, col_b = _candidate_pair_columns(columns)
        required_col = max(col_a, col_b)

        for row in reader:
            if not row or len(row) <= required_col:
                continue
            stats.input_rows += 1
            a = _migrate_pair_endpoint(
                row[col_a],
                context=f"Candidate-pair Feature ID at row {stats.input_rows}, endpoint A",
            )
            b = _migrate_pair_endpoint(
                row[col_b],
                context=f"Candidate-pair Feature ID at row {stats.input_rows}, endpoint B",
            )
            ia = id_to_idx.get(a)
            ib = id_to_idx.get(b)
            if ia is None or ib is None:
                stats.unresolved_rows += 1
                continue
            if ia == ib:
                stats.self_pairs += 1
                continue
            if ia > ib:
                ia, ib = ib, ia

            bit_index = _pair_bit_index(ia, ib, n_spectra)
            byte_index, bit_offset = divmod(bit_index, 8)
            bit_mask = 1 << bit_offset
            if seen[byte_index] & bit_mask:
                stats.duplicate_rows += 1
                continue
            seen[byte_index] |= bit_mask
            stats.unique_pairs += 1
            chunk.append((ia, ib))
            if len(chunk) >= chunk_size:
                yield chunk
                chunk = []

    if chunk:
        yield chunk


def iter_pair_chunks(
    pairs: Iterable[Tuple[int, int]],
    chunk_size: int,
) -> Iterator[List[Tuple[int, int]]]:
    chunk: List[Tuple[int, int]] = []
    for pair in pairs:
        chunk.append(pair)
        if len(chunk) >= chunk_size:
            yield chunk
            chunk = []
    if chunk:
        yield chunk

def load_candidate_pairs(path: str) -> List[Tuple[str, str]]:
    """Compatibility helper; the command-line workflow uses the streaming reader."""
    df = pd.read_csv(path, sep=None, engine="python", dtype=object)
    cols = list(df.columns)
    if len(cols) < 2:
        raise ValueError("candidate pair file must contain at least two columns")

    preferred = [
        ("spec_id_a", "spec_id_b"),
        ("id_a", "id_b"),
        ("source", "target"),
        ("from", "to"),
        ("a", "b"),
    ]
    raw_pairs: List[Tuple[object, object]]
    for ca, cb in preferred:
        if ca in cols and cb in cols:
            raw_pairs = list(df[[ca, cb]].itertuples(index=False, name=None))
            break
    else:
        raw_pairs = list(df.iloc[:, :2].itertuples(index=False, name=None))

    return [
        (
            _migrate_pair_endpoint(
                a,
                context=f"Candidate-pair Feature ID at row {index + 1}, endpoint A",
            ),
            _migrate_pair_endpoint(
                b,
                context=f"Candidate-pair Feature ID at row {index + 1}, endpoint B",
            ),
        )
        for index, (a, b) in enumerate(raw_pairs)
    ]


def generate_all_pairs(n: int) -> Iterator[Tuple[int, int]]:
    return itertools.combinations(range(n), 2)


_WORKER_SPECTRA: Sequence[Spectrum] = ()
_WORKER_FRAG_TOL = 0.01
_WORKER_FRAG_TOL_MODE = "da"
_WORKER_MIN_DP = 0.5
_WORKER_MIN_MATCHED_PEAKS = 1


def _init_score_worker(
    spectra: Sequence[Spectrum],
    frag_tol: float,
    frag_tol_mode: str,
    min_dp: float,
    min_matched_peaks: int,
) -> None:
    global _WORKER_SPECTRA
    global _WORKER_FRAG_TOL
    global _WORKER_FRAG_TOL_MODE
    global _WORKER_MIN_DP
    global _WORKER_MIN_MATCHED_PEAKS
    _WORKER_SPECTRA = spectra
    _WORKER_FRAG_TOL = frag_tol
    _WORKER_FRAG_TOL_MODE = frag_tol_mode
    _WORKER_MIN_DP = min_dp
    _WORKER_MIN_MATCHED_PEAKS = min_matched_peaks


def _score_pair_chunk(pair_indices: Sequence[Tuple[int, int]]) -> List[Dict[str, object]]:
    rows: List[Dict[str, object]] = []
    for ia, ib in pair_indices:
        sa = _WORKER_SPECTRA[ia]
        sb = _WORKER_SPECTRA[ib]
        dp, n_match, n_used_a, n_used_b, cutoff = compare_spectra(
            sa,
            sb,
            frag_tol=_WORKER_FRAG_TOL,
            frag_tol_mode=_WORKER_FRAG_TOL_MODE,
        )
        if dp < _WORKER_MIN_DP or n_match < _WORKER_MIN_MATCHED_PEAKS:
            continue
        rows.append(
            {
                "spec_id_a": sa.spec_id,
                "spec_id_b": sb.spec_id,
                "title_a": sa.title,
                "title_b": sb.title,
                "scan_a": sa.scan,
                "scan_b": sb.scan,
                "pepmass_a": sa.pepmass,
                "pepmass_b": sb.pepmass,
                "rt_seconds_a": sa.rt_seconds,
                "rt_seconds_b": sb.rt_seconds,
                "n_peaks_used_a": n_used_a,
                "n_peaks_used_b": n_used_b,
                "precursor_cutoff_used": cutoff,
                "n_matched_peaks": n_match,
                "dot_product": dp,
            }
        )
    return rows


# -----------------------------
# Main
# -----------------------------

def build_argparser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Generate MetDNA3-style MS2 similarity pairs from an MGF file."
    )
    p.add_argument("--mgf", required=True, help="Input MGF file")
    p.add_argument("--out", required=True, help="Output CSV/TSV file")
    p.add_argument(
        "--candidate-pairs",
        default=None,
        help="Optional candidate pair file. If omitted, all-vs-all comparison is performed.",
    )
    p.add_argument(
        "--min-dp",
        type=float,
        default=0.5,
        help="Minimum modified dot-product to retain a pair. Default: 0.5",
    )
    p.add_argument(
        "--min-matched-peaks",
        type=int,
        default=1,
        help="Minimum matched fragment count to retain a pair. Default: 1",
    )
    p.add_argument(
        "--frag-tol",
        type=float,
        default=0.01,
        help="Fragment m/z tolerance. Default: 0.01",
    )
    p.add_argument(
        "--frag-tol-mode",
        choices=["da", "ppm"],
        default="da",
        help="Interpret fragment tolerance as Da or ppm. Default: da",
    )
    p.add_argument(
        "--top-k-peaks",
        type=int,
        default=100,
        help="Keep top K peaks by relative intensity per spectrum after filtering. Default: 100",
    )
    p.add_argument(
        "--min-rel-intensity",
        type=float,
        default=0.01,
        help="Remove peaks with relative intensity below this value. Default: 0.01",
    )
    p.add_argument(
        "--topk-per-spectrum",
        type=int,
        default=0,
        help="After scoring, keep only top K neighbors per spectrum. 0 means keep all retained pairs.",
    )
    p.add_argument(
        "--num-processes",
        type=int,
        default=1,
        help="Number of scoring worker processes. Default: 1",
    )
    p.add_argument(
        "--pair-chunk-size",
        type=int,
        default=20000,
        help="Candidate pairs processed per task. Default: 20000",
    )
    return p


def main() -> None:
    args = build_argparser().parse_args()

    spectra = parse_mgf(args.mgf)
    if not spectra:
        raise SystemExit("No valid spectra were parsed from the MGF file.")

    spectra = [
        preprocess_spectrum(
            s,
            top_k_peaks=args.top_k_peaks if args.top_k_peaks > 0 else None,
            min_rel_intensity=args.min_rel_intensity,
        )
        for s in spectra
    ]
    spectra = [s for s in spectra if s.peaks.size > 0]
    if len(spectra) < 2:
        raise SystemExit("Fewer than 2 usable spectra remain after preprocessing.")

    id_to_idx = {s.spec_id: i for i, s in enumerate(spectra)}

    pair_stats: Optional[PairStreamStats] = None
    if args.candidate_pairs:
        pair_stats = PairStreamStats()
        pair_chunks: Iterable[List[Tuple[int, int]]] = iter_candidate_pair_chunks(
            args.candidate_pairs,
            id_to_idx,
            len(spectra),
            args.pair_chunk_size,
            pair_stats,
        )
    else:
        pair_count = len(spectra) * (len(spectra) - 1) // 2
        pair_chunks = iter_pair_chunks(generate_all_pairs(len(spectra)), args.pair_chunk_size)
        print(f"All-vs-all mode: {pair_count} pair(s) will be compared.")

    worker_count = max(1, min(int(args.num_processes), os.cpu_count() or 1))
    rows: List[Dict[str, object]] = []
    worker_args = (
        spectra,
        args.frag_tol,
        args.frag_tol_mode,
        args.min_dp,
        args.min_matched_peaks,
    )
    if worker_count == 1:
        _init_score_worker(*worker_args)
        for chunk in pair_chunks:
            rows.extend(_score_pair_chunk(chunk))
    else:
        # imap preserves input task order, so 1-process and multi-process output
        # are byte-for-byte deterministic before and after the stable sort below.
        with mp.get_context("spawn").Pool(
            processes=worker_count,
            initializer=_init_score_worker,
            initargs=worker_args,
        ) as pool:
            for chunk_rows in pool.imap(_score_pair_chunk, pair_chunks, chunksize=1):
                rows.extend(chunk_rows)

    if pair_stats is not None:
        print(
            f"Loaded {pair_stats.unique_pairs} candidate pairs "
            f"({pair_stats.unresolved_rows} unresolved, "
            f"{pair_stats.self_pairs} self-pairs, and "
            f"{pair_stats.duplicate_rows} duplicate rows skipped)."
        )

    if not rows:
        out_df = pd.DataFrame(
            columns=[
                "spec_id_a",
                "spec_id_b",
                "title_a",
                "title_b",
                "scan_a",
                "scan_b",
                "pepmass_a",
                "pepmass_b",
                "rt_seconds_a",
                "rt_seconds_b",
                "n_peaks_used_a",
                "n_peaks_used_b",
                "precursor_cutoff_used",
                "n_matched_peaks",
                "dot_product",
            ]
        )
    else:
        out_df = pd.DataFrame(rows)
        out_df = out_df.sort_values(
            ["dot_product", "n_matched_peaks"],
            ascending=[False, False],
            kind="mergesort",
        )

        if args.topk_per_spectrum and args.topk_per_spectrum > 0:
            keep_indices = set()
            tmp = out_df.reset_index(drop=True)
            for col in ["spec_id_a", "spec_id_b"]:
                grp = tmp.groupby(col, sort=False)
                for _, g in grp:
                    keep_indices.update(g.head(args.topk_per_spectrum).index.tolist())
            out_df = tmp.loc[sorted(keep_indices)].copy()
            out_df = out_df.sort_values(
                ["dot_product", "n_matched_peaks"],
                ascending=[False, False],
                kind="mergesort",
            )

    for column in ("spec_id_a", "spec_id_b", "title_a", "title_b"):
        out_df[column] = [
            require_feature_id(value, context=f"Similarity-pair output {column}[{index}]")
            for index, value in enumerate(out_df[column].tolist())
        ]

    sep = "\t" if args.out.lower().endswith((".tsv", ".txt")) else ","
    out_df.to_csv(args.out, sep=sep, index=False)

    print(f"Input spectra retained: {len(spectra)}")
    print(f"Retained similarity pairs: {len(out_df)}")
    print(f"Output written to: {args.out}")


if __name__ == "__main__":
    main()
