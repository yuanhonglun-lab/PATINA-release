from __future__ import annotations

import copy
import hashlib
import importlib
import json
import math
import subprocess
import sys
import time
from dataclasses import asdict, fields, is_dataclass
from pathlib import Path
from typing import TYPE_CHECKING, Any, Dict, Iterable, List, Optional, Tuple

import networkx as nx
import pandas as pd

from ..models.network_models import EdgeData, NodeData
from ..feature_ids import (
    DEFAULT_SPECTRUM_KEY,
    FeatureIdCollisionError,
    FeatureIdError,
    build_feature_id_remap,
    migrate_feature_id,
    optional_migrate_feature_id,
    replace_legacy_feature_id_tokens,
    require_feature_id,
    try_migrate_feature_id,
)
from ..backend_contract import (
    BackendContractError,
    LATEST_DETAILED_RESULTS_FILENAME,
    validate_result_contract,
    write_result_contract_manifest,
)
from ..state import DEFAULT_PROJECT_CONFIG, FEATURE_ID_POLICY, normalize_project_config
from .relational_network import (
    RELATIONAL_WORKFLOW_VERSION,
    RelationalNetworkError,
    build_relational_abundance_network,
    file_sha256,
)

if TYPE_CHECKING:
    from ..state import AppState


BASE_DEFAULT_CONFIG: Dict[str, Any] = dict(DEFAULT_PROJECT_CONFIG)


def _empty_spectrum_bundle() -> Dict[str, List[Tuple[float, float]]]:
    return {'query': [], 'simulated': [], 'seed': []}


class PipelineRunner:
    MAX_PREVIEW_NODES = 0
    MAX_PREVIEW_EDGES = 24000
    MAX_PREVIEW_PEAKS_PER_SPECTRUM = 60
    DETAILED_RESULTS_STREAM_THRESHOLD_BYTES = 64 * 1024 * 1024
    DETAILED_RESULTS_STREAM_CHUNKSIZE = 5000

    def __init__(self) -> None:
        self.backend = None
        self.runtime_query_spectra: Dict[str, List[Tuple[float, float]]] = {}
        self.runtime_library_spectra: Dict[str, List[Tuple[float, float]]] = {}
        self.runtime_annotation_lookup: Dict[str, Dict[str, str]] = {}
        self.runtime_seed_ids: set[str] = set()
        self.runtime_seed_rows: Dict[str, Dict[str, Any]] = {}
        self.runtime_smiles_lookup: Dict[str, str] = {}

    # ------------------------------------------------------------------
    # backend loading / config
    # ------------------------------------------------------------------
    def _load_backend(self):
        if self.backend is not None:
            return self.backend
        try:
            self.backend = importlib.import_module('iterative_annotation_studio.backends.gork_pipeline_backend')
            return self.backend
        except Exception as exc:
            raise RuntimeError(
                'The backend module could not be loaded. Verify the configured Python environment and RDKit installation before running the workflow.\n'
                f'Original error: {exc}'
            ) from exc

    def default_config(self) -> Dict[str, Any]:
        return normalize_project_config(BASE_DEFAULT_CONFIG)

    def ensure_backend_importable(self) -> None:
        self._load_backend()

    def backend_python(self, config: Dict[str, Any] | None = None) -> str:
        config = config or {}
        return str(config.get('BACKEND_PYTHON') or sys.executable)

    def _resolve_network_builder_script(self, config: Dict[str, Any] | None = None, project_dir: Path | None = None) -> Path:
        config = config or {}
        candidate = str(config.get('NETWORK_BUILDER_SCRIPT') or '').strip()
        search_paths = []
        if candidate:
            search_paths.append(Path(candidate))
        package_tool = Path(__file__).resolve().parents[1] / 'tools' / 'metdna3_mgf_to_similarity_pairs.py'
        search_paths.append(package_tool)
        if project_dir is not None:
            search_paths.append(project_dir / 'metdna3_mgf_to_similarity_pairs.py')
        for path in search_paths:
            if path.exists():
                return path.resolve()
        raise FileNotFoundError('The molecular-network builder metdna3_mgf_to_similarity_pairs.py was not found.')

    def _generated_network_output_path(self, config: Dict[str, Any], project_dir: Path | None = None) -> Path:
        mgf_path = Path(str(config.get('MGF_PATH') or 'input.mgf'))
        output_dir_raw = str(config.get('OUTPUT_DIR') or 'results_gui_run')
        output_dir = Path(output_dir_raw)
        if project_dir is not None and not output_dir.is_absolute():
            output_dir = project_dir / output_dir
        network_dir = output_dir / 'generated_networks'
        network_dir.mkdir(parents=True, exist_ok=True)
        return network_dir / f"{mgf_path.stem}__metdna3_similarity_pairs.tsv"

    def _fused_network_output_path(self, config: Dict[str, Any], project_dir: Path | None = None) -> Path:
        mgf_path = Path(str(config.get('MGF_PATH') or 'input.mgf'))
        output_dir_raw = str(config.get('OUTPUT_DIR') or 'results_gui_run')
        output_dir = Path(output_dir_raw)
        if project_dir is not None and not output_dir.is_absolute():
            output_dir = project_dir / output_dir
        network_dir = output_dir / 'generated_networks'
        network_dir.mkdir(parents=True, exist_ok=True)
        return network_dir / f"{mgf_path.stem}__fused_network_union.tsv"

    def _network_build_manifest_output_path(
        self,
        config: Dict[str, Any],
        project_dir: Path | None = None,
    ) -> Path:
        mgf_path = Path(str(config.get('MGF_PATH') or 'input.mgf'))
        output_dir_raw = str(config.get('OUTPUT_DIR') or 'results_gui_run')
        output_dir = Path(output_dir_raw)
        if project_dir is not None and not output_dir.is_absolute():
            output_dir = project_dir / output_dir
        network_dir = output_dir / 'generated_networks'
        network_dir.mkdir(parents=True, exist_ok=True)
        return network_dir / f'{mgf_path.stem}__network_build_manifest.json'

    def _relational_network_output_dir(
        self,
        config: Dict[str, Any],
        signature: str,
        project_dir: Path | None = None,
    ) -> Path:
        abundance_path = Path(str(config.get('ABUNDANCE_MATRIX_PATH') or 'abundance'))
        output_dir_raw = str(config.get('OUTPUT_DIR') or 'results_gui_run')
        output_dir = Path(output_dir_raw)
        if project_dir is not None and not output_dir.is_absolute():
            output_dir = project_dir / output_dir
        return (
            output_dir
            / 'generated_networks'
            / 'relational_abundance'
            / f'{abundance_path.stem}__prpn_rc_rf__{signature[:12]}'
        )

    @staticmethod
    def _write_json_atomic(path: Path, payload: Dict[str, Any]) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        temporary = path.with_suffix(path.suffix + '.tmp')
        temporary.write_text(
            json.dumps(payload, indent=2, ensure_ascii=False),
            encoding='utf-8',
        )
        temporary.replace(path)

    def _network_build_fingerprint(
        self,
        config: Dict[str, Any],
        project_dir: Path | None = None,
    ) -> Tuple[str, Dict[str, Any]]:
        """Hash every scientific input that controls the fused network."""
        abundance_enabled = bool(config.get('ABUNDANCE_NETWORK_ENABLED', False))
        source_paths: Dict[str, Path] = {}
        for key in ('MGF_PATH', 'NETWORK_PATH'):
            resolved = self._resolve_existing_path(config.get(key), project_dir)
            if resolved is not None and resolved.is_file():
                source_paths[key] = resolved
        builder_script = self._resolve_network_builder_script(config, project_dir)
        source_paths['NETWORK_BUILDER_SCRIPT'] = builder_script
        if abundance_enabled:
            for key in ('SEED_PATH', 'ABUNDANCE_MATRIX_PATH'):
                resolved = self._resolve_existing_path(config.get(key), project_dir)
                if resolved is None or not resolved.is_file():
                    raise RelationalNetworkError(
                        f'{key} is required when the ML-filtered abundance network is enabled.'
                    )
                source_paths[key] = resolved
            pmd_dir = self._resolve_existing_path(config.get('PMD_DB_DIR'), project_dir)
            reaction_edge = pmd_dir / 'reaction_edge.tsv' if pmd_dir is not None else None
            if reaction_edge is None or not reaction_edge.is_file():
                raise RelationalNetworkError(
                    'The selected PRPN release must contain reaction_edge.tsv when the '
                    'ML-filtered abundance network is enabled.'
                )
            source_paths['PRPN_REACTION_EDGE'] = reaction_edge.resolve()
            for name in (
                'compound_master.tsv',
                'compound_identifier.tsv',
                'inchikey14_to_compound_id_mapping.tsv',
            ):
                alias_source = pmd_dir / name
                if alias_source.is_file():
                    source_paths[f'PRPN_{name.upper().replace(".", "_")}'] = (
                        alias_source.resolve()
                    )
            for key in ('PMD_COMPOUND_ID_MAP_PATH', 'PUBCHEM_MAP_PATH'):
                resolved = self._resolve_existing_path(config.get(key), project_dir)
                if resolved is not None and resolved.is_file():
                    source_paths[key] = resolved
            relational_script = (
                Path(__file__).resolve().parents[1]
                / 'tools'
                / 'relational_ntd32_allpairs_train_screen.R'
            )
            if not relational_script.is_file():
                raise RelationalNetworkError(
                    f'The packaged relational RF runner is missing: {relational_script}'
                )
            source_paths['RELATIONAL_RF_RUNNER'] = relational_script.resolve()
            source_paths['RELATIONAL_PYTHON_SERVICE'] = (
                Path(__file__).resolve().with_name('relational_network.py')
            )
            source_paths['RELATIONAL_LOCKED_PROFILE'] = (
                Path(__file__).resolve().parents[1] / 'relational_profile.py'
            )
            source_paths['RELATIONAL_WORKFLOW_MANIFEST'] = (
                Path(__file__).resolve().parents[1]
                / 'resources'
                / 'relational_workflow'
                / 'manifest.json'
            )
            source_paths['SEED_LOADER_BACKEND'] = (
                Path(__file__).resolve().parents[1]
                / 'backends'
                / 'gork_pipeline_backend.py'
            )

        files = {
            key: {
                'path': str(path),
                'size': int(path.stat().st_size),
                'sha256': file_sha256(path),
            }
            for key, path in sorted(source_paths.items())
        }
        setting_keys = (
            'NETWORK_BUILDER_MIN_DP',
            'NETWORK_BUILDER_MIN_MATCHED_PEAKS',
            'NETWORK_BUILDER_FRAG_TOL',
            'NETWORK_BUILDER_TOPK_PER_SPECTRUM',
            'ABUNDANCE_NETWORK_ENABLED',
            'ABUNDANCE_MATRIX_SHEET',
            'ABUNDANCE_FEATURE_ID_COLUMN',
            'ABUNDANCE_SAMPLE_INCLUDE_REGEX',
            'ABUNDANCE_SAMPLE_EXCLUDE_REGEX',
            'ABUNDANCE_SAMPLE_EXCLUDE_COLUMNS',
            'ABUNDANCE_MAX_FEATURE_MISSING',
            'ABUNDANCE_MAX_SAMPLE_MISSING',
            'ABUNDANCE_CORRELATION_MIN_ABS_R',
            'ABUNDANCE_CORRELATION_SHRINKAGE',
            'ABUNDANCE_CORRELATION_FDR',
            'ABUNDANCE_CANDIDATE_TOPK_PER_FEATURE',
            'ABUNDANCE_POST_MODEL_TOPK_PER_FEATURE',
            'ABUNDANCE_RF_NEGATIVE_RATIO',
            'ABUNDANCE_RF_TOP_FEATURES',
            'ABUNDANCE_RF_TREES',
            'ABUNDANCE_RF_FINAL_TREES',
            'ABUNDANCE_RF_CV_FOLDS',
            'ABUNDANCE_RF_CV_REPEATS',
            'ABUNDANCE_RF_CV_STRATEGY',
            'ABUNDANCE_RF_THRESHOLD_RULE',
            'ABUNDANCE_RF_RANDOM_SEED',
            'RELATIONAL_PROFILE_ID',
        )
        payload = {
            'schema_version': 1,
            'relational_workflow_version': (
                RELATIONAL_WORKFLOW_VERSION if abundance_enabled else ''
            ),
            'files': files,
            'settings': {key: config.get(key) for key in setting_keys},
        }
        canonical = json.dumps(
            payload,
            ensure_ascii=False,
            sort_keys=True,
            separators=(',', ':'),
        ).encode('utf-8')
        return hashlib.sha256(canonical).hexdigest(), payload

    def _resolve_existing_path(self, value: Any, project_dir: Path | None = None) -> Optional[Path]:
        text = str(value or '').strip()
        if not text:
            return None
        raw_path = Path(text)
        candidates = [raw_path]
        if project_dir is not None and not raw_path.is_absolute():
            candidates.insert(0, project_dir / raw_path)
        for candidate in candidates:
            if candidate.exists():
                return candidate.resolve()
        return None

    def _result_file(self, value: Any) -> Optional[Path]:
        text = str(value or '').strip()
        if not text:
            return None
        path = Path(text)
        return path if path.is_file() else None

    @staticmethod
    def _canonicalize_feature_frame(frame: pd.DataFrame, column: str, *, context: str) -> pd.DataFrame:
        if column not in frame.columns:
            if frame.empty:
                fixed = frame.copy()
                fixed[column] = pd.Series(dtype='object')
                return fixed
            raise FeatureIdError(f'{context} is missing the required {column!r} column.')
        fixed = frame.copy()
        values = fixed[column].tolist()
        raw_values = [str(value).strip() for value in values]
        # Exact duplicate rows are handled by their owning data contract.  The
        # identity boundary is concerned with distinct spellings collapsing to
        # the same Feature ID.
        unique_by_source = {str(value).strip(): value for value in values}
        remap = build_feature_id_remap(unique_by_source.values(), context=context)
        fixed[column] = [remap[raw] for raw in raw_values]
        return fixed

    @staticmethod
    def _latest_detailed_iteration_mask(frame: pd.DataFrame, signal_col: str) -> pd.Series:
        """Select the maximum usable iteration for every Feature, preserving row order."""
        if frame.empty or 'iteration' not in frame.columns:
            return pd.Series(True, index=frame.index, dtype=bool)
        iteration = pd.to_numeric(frame['iteration'], errors='coerce')
        latest = iteration.groupby(frame[signal_col], sort=False, dropna=False).transform('max')
        # Legacy tables without any usable iteration value are already a
        # latest-only view, so their rows remain visible.
        return latest.isna() | iteration.eq(latest)

    @classmethod
    def _validate_latest_detailed_frame(cls, frame: pd.DataFrame, signal_col: str, *, context: str) -> None:
        if frame.empty or 'iteration' not in frame.columns:
            return
        iteration = pd.to_numeric(frame['iteration'], errors='coerce')
        latest = iteration.groupby(frame[signal_col], sort=False, dropna=False).transform('max')
        invalid = latest.notna() & (iteration.isna() | ~iteration.eq(latest))
        if invalid.any():
            examples = frame.loc[invalid, signal_col].astype(str).drop_duplicates().head(5).tolist()
            raise BackendContractError(
                f'{context} is not latest-only; multiple or missing iterations were found for '
                f'Feature IDs {examples}.'
            )

    def _read_detailed_results_frame(
        self,
        path: Path,
        *,
        require_latest_only: bool = False,
        stream_threshold_bytes: int | None = None,
        chunksize: int | None = None,
    ) -> tuple[pd.DataFrame, str, bool]:
        """Read detailed candidates with a bounded-memory two-pass large-file path."""
        threshold = int(
            self.DETAILED_RESULTS_STREAM_THRESHOLD_BYTES
            if stream_threshold_bytes is None
            else stream_threshold_bytes
        )
        chunk_rows = max(1, int(self.DETAILED_RESULTS_STREAM_CHUNKSIZE if chunksize is None else chunksize))
        context = 'Latest detailed-result sidecar' if require_latest_only else 'Detailed result Feature IDs'

        if path.stat().st_size <= threshold:
            frame = pd.read_csv(path, dtype=object)
            signal_col = self._first_existing_column(frame, ['unknown_id', 'signal_id'])
            if signal_col is None:
                raise FeatureIdError(f'{context} is missing an unknown_id or signal_id column.')
            frame = self._canonicalize_feature_frame(frame, signal_col, context=context)
            if require_latest_only:
                self._validate_latest_detailed_frame(frame, signal_col, context=context)
            else:
                frame = frame.loc[self._latest_detailed_iteration_mask(frame, signal_col)].copy()
            return frame.reset_index(drop=True), signal_col, False

        header = pd.read_csv(path, nrows=0, dtype=object)
        signal_col = self._first_existing_column(header, ['unknown_id', 'signal_id'])
        if signal_col is None:
            raise FeatureIdError(f'{context} is missing an unknown_id or signal_id column.')
        has_iteration = 'iteration' in header.columns
        projected_columns = [signal_col] + (['iteration'] if has_iteration else [])
        unique_values: Dict[str, Any] = {}
        iteration_ranges: Dict[str, List[Any]] = {}

        for chunk in pd.read_csv(
            path,
            usecols=projected_columns,
            chunksize=chunk_rows,
            dtype=object,
        ):
            raw_ids = [str(value).strip() for value in chunk[signal_col].tolist()]
            for raw, value in zip(raw_ids, chunk[signal_col].tolist()):
                unique_values.setdefault(raw, value)
            if not has_iteration:
                continue
            numeric_iterations = pd.to_numeric(chunk['iteration'], errors='coerce')
            for raw, iteration_value in zip(raw_ids, numeric_iterations.tolist()):
                stats = iteration_ranges.setdefault(raw, [None, None, False])
                if pd.isna(iteration_value):
                    stats[2] = True
                    continue
                value = float(iteration_value)
                stats[0] = value if stats[0] is None else min(float(stats[0]), value)
                stats[1] = value if stats[1] is None else max(float(stats[1]), value)

        remap = build_feature_id_remap(unique_values.values(), context=context)
        if require_latest_only and has_iteration:
            invalid_raw_ids = [
                raw
                for raw, (minimum, maximum, has_missing) in iteration_ranges.items()
                if minimum is not None and (minimum != maximum or has_missing)
            ]
            if invalid_raw_ids:
                raise BackendContractError(
                    f'{context} is not latest-only; multiple or missing iterations were found for '
                    f'Feature IDs {invalid_raw_ids[:5]}.'
                )

        latest_by_canonical = {
            remap[raw]: float(stats[1])
            for raw, stats in iteration_ranges.items()
            if stats[1] is not None
        }
        selected_chunks: List[pd.DataFrame] = []
        for chunk in pd.read_csv(path, chunksize=chunk_rows, dtype=object):
            raw_ids = [str(value).strip() for value in chunk[signal_col].tolist()]
            try:
                canonical_ids = [remap[raw] for raw in raw_ids]
            except KeyError as exc:
                raise FeatureIdError(
                    f'{context} changed Feature-ID types between streaming passes: {exc.args[0]!r}.'
                ) from exc
            chunk = chunk.copy()
            chunk[signal_col] = canonical_ids
            if not require_latest_only and has_iteration:
                numeric_iterations = pd.to_numeric(chunk['iteration'], errors='coerce')
                targets = chunk[signal_col].map(latest_by_canonical)
                keep = targets.isna() | numeric_iterations.eq(targets)
                chunk = chunk.loc[keep].copy()
            if not chunk.empty:
                selected_chunks.append(chunk)

        if not selected_chunks:
            empty = header.copy()
            empty[signal_col] = pd.Series(dtype='object')
            return empty, signal_col, True
        return pd.concat(selected_chunks, ignore_index=True), signal_col, True

    @staticmethod
    def _canonicalize_network_frame(frame: pd.DataFrame, *, context: str) -> pd.DataFrame:
        fixed = frame.copy()
        for column in ('signal_a', 'signal_b'):
            if column not in fixed.columns:
                raise FeatureIdError(f'{context} is missing the required {column!r} column.')
        for column in ('signal_a', 'signal_b'):
            fixed[column] = [
                migrate_feature_id(value, context=f'{context} {column}[{index}]')
                for index, value in enumerate(fixed[column].tolist())
            ]
        fixed = fixed[fixed['signal_a'] != fixed['signal_b']].copy()
        return fixed

    @staticmethod
    def _canonicalize_spectra_mapping(spectra: Dict[Any, Any], *, context: str) -> Dict[str, Any]:
        remap = build_feature_id_remap(spectra.keys(), context=context)
        return {remap[str(raw_key).strip()]: spectrum for raw_key, spectrum in spectra.items()}

    def _apply_pmd_release_config(self, backend: Any, cfg: Any) -> Any:
        pmd_dir = backend.DataLoader.resolve_pmd_db_dir(
            getattr(cfg, 'PMD_DB_DIR', ''),
            getattr(cfg, 'PMD_COMPOUND_ID_MAP_PATH', ''),
            getattr(cfg, 'PATHWAY_PATH', ''),
            getattr(cfg, 'MSP_PATH', ''),
        )
        if pmd_dir:
            cfg.PMD_DB_DIR = pmd_dir
            reaction_edge_path = Path(pmd_dir) / 'reaction_edge.tsv'
            pathway_text = str(getattr(cfg, 'PATHWAY_PATH', '') or '').strip()
            use_release_reaction_edge = bool(getattr(cfg, 'PMD_AUTO_USE_RELEASE_REACTION_EDGE', False))
            if pathway_text:
                try:
                    use_release_reaction_edge = use_release_reaction_edge or Path(pathway_text).resolve() == Path(pmd_dir).resolve()
                except Exception:
                    pass
            else:
                use_release_reaction_edge = True
            if use_release_reaction_edge and reaction_edge_path.is_file():
                cfg.PATHWAY_PATH = str(reaction_edge_path)
            if str(getattr(cfg, 'AUTO_ACCEPT_MARGIN_GROUP_BY', '') or '').strip().lower() == 'inchikey14':
                cfg.AUTO_ACCEPT_MARGIN_GROUP_BY = 'compound_id'
            if str(getattr(cfg, 'RERANKER_GROUP_BY', '') or '').strip().lower() == 'inchikey14':
                cfg.RERANKER_GROUP_BY = 'compound_id'
        return cfg

    def _apply_species_prior_contract(self, merged: Dict[str, Any]) -> Dict[str, Any]:
        """Translate desktop biological-context fields into the backend contract."""
        adapted = dict(merged)
        strategy = str(adapted.get('SPECIES_PRIOR_STRATEGY', '') or '').strip().lower()
        if strategy:
            if strategy == 'plant_target_soft':
                adapted['TAXONOMY_PRIOR_ENABLED'] = True
                adapted['TAXONOMY_PRIOR_MODE'] = 'plant_plus_species'
            elif strategy == 'plant_wide_soft':
                adapted['TAXONOMY_PRIOR_ENABLED'] = True
                adapted['TAXONOMY_PRIOR_MODE'] = 'plant'
            else:
                adapted['TAXONOMY_PRIOR_ENABLED'] = False
                adapted['TAXONOMY_PRIOR_MODE'] = 'none'
            adapted['TAXONOMY_PRIOR_SELECTED_ACCEPTED_NAME'] = str(
                adapted.get('SPECIES_PRIOR_TARGET_NAME', '') or ''
            ).strip()
            adapted['TAXONOMY_PRIOR_SELECTED_TAXON_ID'] = str(
                adapted.get('SPECIES_PRIOR_TARGET_TAXON_ID', '') or ''
            ).strip()

        if bool(adapted.get('TAXONOMY_PRIOR_ENABLED', False)) and not str(
            adapted.get('TAXONOMY_PRIOR_DB_PATH', '') or ''
        ).strip():
            packaged_db = (
                Path(__file__).resolve().parents[1]
                / 'resources'
                / 'species_prior'
                / 'plant_occurrence_prior.sqlite'
            )
            adapted['TAXONOMY_PRIOR_DB_PATH'] = str(packaged_db)

        # These invariants are deliberately not exposed as desktop controls.
        adapted['TAXONOMY_PRIOR_HARD_FILTER'] = False
        adapted['TAXONOMY_PRIOR_CREATES_CANDIDATES'] = False
        return adapted

    def _load_normalized_network_frame(
        self,
        network_path: Path,
        config: Dict[str, Any],
        project_dir: Path | None = None,
    ) -> pd.DataFrame:
        backend = self._load_backend()
        backend_cfg = self._build_backend_config(
            {**config, 'NETWORK_PATH': str(network_path), 'RESOLVED_NETWORK_PATH': ''},
            project_dir,
        )
        frame = backend.DataLoader.load_network_data(str(network_path), backend_cfg)
        if frame is None or frame.empty:
            return pd.DataFrame(columns=['signal_a', 'signal_b', 'edge_score', 'network_type', 'n_matched_peaks'])
        normalized = frame.copy()
        normalized['signal_a'] = normalized['signal_a'].astype(str).str.strip()
        normalized['signal_b'] = normalized['signal_b'].astype(str).str.strip()
        if 'edge_score' in normalized.columns:
            normalized['edge_score'] = pd.to_numeric(normalized['edge_score'], errors='coerce').fillna(0.0).astype(float)
        else:
            normalized['edge_score'] = 0.0
        if 'network_type' in normalized.columns:
            normalized['network_type'] = normalized['network_type'].astype(str).str.strip().replace('', 'correlation')
        else:
            normalized['network_type'] = 'correlation'
        if 'n_matched_peaks' in normalized.columns:
            normalized['n_matched_peaks'] = pd.to_numeric(normalized['n_matched_peaks'], errors='coerce').fillna(0).astype(int)
        else:
            normalized['n_matched_peaks'] = 0
        return normalized[['signal_a', 'signal_b', 'edge_score', 'network_type', 'n_matched_peaks']].copy()

    def _merge_network_frames(self, *frames: pd.DataFrame) -> pd.DataFrame:
        valid_frames = [
            self._canonicalize_network_frame(frame, context='Fused-network input')
            for frame in frames
            if frame is not None and not frame.empty
        ]
        if not valid_frames:
            return pd.DataFrame(columns=['signal_a', 'signal_b', 'edge_score', 'network_type', 'n_matched_peaks'])
        merged = pd.concat(valid_frames, ignore_index=True)
        merged['signal_a'] = merged['signal_a'].astype(str).str.strip()
        merged['signal_b'] = merged['signal_b'].astype(str).str.strip()
        left = merged[['signal_a', 'signal_b']].min(axis=1)
        right = merged[['signal_a', 'signal_b']].max(axis=1)
        merged['signal_a'] = left
        merged['signal_b'] = right
        merged['edge_score'] = pd.to_numeric(merged['edge_score'], errors='coerce').fillna(0.0).astype(float)
        merged['n_matched_peaks'] = pd.to_numeric(merged['n_matched_peaks'], errors='coerce').fillna(0).astype(int)
        merged['network_type'] = merged['network_type'].astype(str).str.strip().replace('', 'correlation')
        merged = merged[(merged['signal_a'] != '') & (merged['signal_b'] != '') & (merged['signal_a'] != merged['signal_b'])].copy()
        merged['_type_priority'] = merged['network_type'].str.lower().eq('ms2_similarity').map(lambda flag: 0 if flag else 1)
        merged = merged.sort_values(
            ['_type_priority', 'edge_score', 'n_matched_peaks', 'signal_a', 'signal_b'],
            ascending=[True, False, False, True, True],
        )
        merged = merged.drop_duplicates(subset=['signal_a', 'signal_b', 'network_type'], keep='first')
        merged = merged.drop(columns=['_type_priority'])
        for column in ('signal_a', 'signal_b'):
            merged[column] = [
                require_feature_id(value, context=f'Fused-network output {column}[{index}]')
                for index, value in enumerate(merged[column].tolist())
            ]
        return merged.reset_index(drop=True)

    def _resolved_network_info(self, merged: Dict[str, Any], project_dir: Path | None = None) -> Optional[Dict[str, Any]]:
        resolved_network = self._resolve_existing_path(merged.get('RESOLVED_NETWORK_PATH'), project_dir)
        if resolved_network is None:
            return None
        manifest_path = self._resolve_existing_path(
            merged.get('NETWORK_BUILD_MANIFEST_PATH'),
            project_dir,
        )
        manifest: Dict[str, Any] = {}
        if manifest_path is not None and manifest_path.is_file():
            try:
                manifest = json.loads(manifest_path.read_text(encoding='utf-8'))
                current_signature, _ = self._network_build_fingerprint(merged, project_dir)
            except Exception:
                return None
            if (
                manifest.get('ok') is not True
                or str(manifest.get('input_signature') or '') != current_signature
                or str(merged.get('NETWORK_BUILD_INPUT_SIGNATURE') or current_signature)
                != current_signature
            ):
                return None
            manifest_network = self._resolve_existing_path(
                manifest.get('resolved_network_path'),
                project_dir,
            )
            if manifest_network is None or manifest_network != resolved_network:
                return None
        elif bool(merged.get('ABUNDANCE_NETWORK_ENABLED', False)):
            # The abundance model is data-trained, so a legacy path without a
            # reproducibility manifest must never be silently reused.
            return None
        generated_network = self._resolve_existing_path(merged.get('GENERATED_NETWORK_PATH'), project_dir)
        abundance_network = self._resolve_existing_path(
            merged.get('GENERATED_ABUNDANCE_NETWORK_PATH'),
            project_dir,
        )
        source_network = self._resolve_existing_path(merged.get('NETWORK_PATH'), project_dir)
        merged = dict(merged)
        merged['RESOLVED_NETWORK_PATH'] = str(resolved_network)
        if manifest_path is not None:
            merged['NETWORK_BUILD_MANIFEST_PATH'] = str(manifest_path)
            merged['NETWORK_BUILD_INPUT_SIGNATURE'] = str(
                manifest.get('input_signature') or ''
            )
        if generated_network is not None:
            merged['GENERATED_NETWORK_PATH'] = str(generated_network)
        if abundance_network is not None:
            merged['GENERATED_ABUNDANCE_NETWORK_PATH'] = str(abundance_network)
        if source_network is not None:
            merged['NETWORK_PATH'] = str(source_network)
        source_count = int(
            manifest.get('source_network_count')
            or (
                1
                + int(source_network is not None and source_network != resolved_network)
                + int(abundance_network is not None)
            )
        )
        return {
            'config': merged,
            'generated': False,
            'reused_resolved_network': True,
            'merged_network': bool(
                manifest.get('merged_network')
                if manifest
                else source_network is not None and source_network != resolved_network
            ),
            'source_network_count': source_count,
            'network_path': str(resolved_network),
            'generated_network_path': str(generated_network) if generated_network is not None else '',
            'abundance_network_path': str(abundance_network) if abundance_network is not None else '',
            'relational_run_manifest_path': str(
                merged.get('RELATIONAL_RUN_MANIFEST_PATH') or ''
            ),
            'network_build_manifest_path': str(manifest_path) if manifest_path is not None else '',
            'source_network_path': str(source_network) if source_network is not None else '',
            'message': f'Reused the existing fused network: {resolved_network.name}',
            'stdout': '',
        }

    def ensure_network_file(self, project_dir: Path | None = None, config: Dict[str, Any] | None = None) -> Dict[str, Any]:
        merged = self.default_config()
        if config:
            merged = normalize_project_config({**merged, **{k: v for k, v in config.items() if v is not None}})
        for key in (
            'MGF_PATH',
            'SEED_PATH',
            'NETWORK_PATH',
            'ABUNDANCE_MATRIX_PATH',
        ):
            resolved = self._resolve_existing_path(merged.get(key), project_dir)
            if resolved is not None:
                merged[key] = str(resolved)
        pmd_dir = self._resolve_existing_path(merged.get('PMD_DB_DIR'), project_dir)
        if pmd_dir is not None:
            merged['PMD_DB_DIR'] = str(pmd_dir)
        reused = self._resolved_network_info(merged, project_dir)
        if reused is not None:
            return reused
        mgf_path = str(merged.get('MGF_PATH') or '').strip()
        if not mgf_path:
            raise RuntimeError('MGF_PATH is required to build a molecular network automatically.')
        if not Path(mgf_path).is_file():
            raise RuntimeError(f'The measured spectra file does not exist: {mgf_path}')
        input_signature, fingerprint = self._network_build_fingerprint(merged, project_dir)
        script_path = self._resolve_network_builder_script(merged, project_dir)
        out_path = self._generated_network_output_path(merged, project_dir)
        python_exec = self.backend_python(merged)
        cmd = [
            python_exec,
            str(script_path),
            '--mgf', mgf_path,
            '--out', str(out_path),
            '--min-dp', str(float(merged.get('NETWORK_BUILDER_MIN_DP', 0.50) or 0.50)),
            '--min-matched-peaks', str(int(merged.get('NETWORK_BUILDER_MIN_MATCHED_PEAKS', 1) or 1)),
            '--frag-tol', str(float(merged.get('NETWORK_BUILDER_FRAG_TOL', 0.01) or 0.01)),
        ]
        topk = int(merged.get('NETWORK_BUILDER_TOPK_PER_SPECTRUM', 0) or 0)
        if topk > 0:
            cmd.extend(['--topk-per-spectrum', str(topk)])
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            stderr = (proc.stderr or proc.stdout or '').strip()
            raise RuntimeError(f'Automatic molecular-network construction failed: {stderr}')
        generated_path = out_path.resolve()
        merged['GENERATED_NETWORK_PATH'] = str(generated_path)
        external_network = self._resolve_existing_path(merged.get('NETWORK_PATH'), project_dir)
        if external_network is not None:
            merged['NETWORK_PATH'] = str(external_network)

        source_frames = [
            self._load_normalized_network_frame(generated_path, merged, project_dir)
        ]
        source_paths = [str(generated_path)]
        relational_result: Dict[str, Any] = {}
        abundance_network: Optional[Path] = None
        if bool(merged.get('ABUNDANCE_NETWORK_ENABLED', False)):
            relational_result = build_relational_abundance_network(
                merged,
                run_dir=self._relational_network_output_dir(
                    merged,
                    input_signature,
                    project_dir,
                ),
                input_signature=input_signature,
            )
            abundance_network = Path(
                str(relational_result.get('network_path') or '')
            ).resolve()
            if not abundance_network.is_file():
                raise RelationalNetworkError(
                    'The relational workflow did not produce its abundance network.'
                )
            merged['GENERATED_ABUNDANCE_NETWORK_PATH'] = str(abundance_network)
            relational_manifest = abundance_network.parent / 'relational_run_manifest.json'
            merged['RELATIONAL_RUN_MANIFEST_PATH'] = str(relational_manifest)
            source_frames.append(
                self._load_normalized_network_frame(
                    abundance_network,
                    merged,
                    project_dir,
                )
            )
            source_paths.append(str(abundance_network))

        if external_network is not None and external_network not in {
            generated_path,
            abundance_network,
        }:
            source_frames.append(
                self._load_normalized_network_frame(
                    external_network,
                    merged,
                    project_dir,
                )
            )
            source_paths.append(str(external_network))

        source_count = len(source_frames)
        merged_network = source_count > 1
        resolved_path = generated_path
        if merged_network:
            fused_df = self._merge_network_frames(*source_frames)
            resolved_path = self._fused_network_output_path(merged, project_dir).resolve()
            fused_df.to_csv(resolved_path, sep='\t', index=False, encoding='utf-8')
        merged['RESOLVED_NETWORK_PATH'] = str(resolved_path)
        manifest_path = self._network_build_manifest_output_path(
            merged,
            project_dir,
        ).resolve()
        manifest = {
            'ok': True,
            'schema_version': 1,
            'input_signature': input_signature,
            'fingerprint': fingerprint,
            'resolved_network_path': str(resolved_path),
            'generated_ms2_network_path': str(generated_path),
            'generated_abundance_network_path': (
                str(abundance_network) if abundance_network is not None else ''
            ),
            'external_network_path': (
                str(external_network) if external_network is not None else ''
            ),
            'source_network_paths': source_paths,
            'source_network_count': source_count,
            'merged_network': merged_network,
            'relational_run_manifest_path': str(
                merged.get('RELATIONAL_RUN_MANIFEST_PATH') or ''
            ),
            'relational_edge_count': int(
                relational_result.get('network_edge_count') or 0
            ),
        }
        self._write_json_atomic(manifest_path, manifest)
        merged['NETWORK_BUILD_MANIFEST_PATH'] = str(manifest_path)
        merged['NETWORK_BUILD_INPUT_SIGNATURE'] = input_signature
        relational_stdout = ''
        if relational_result:
            relational_stdout = (
                f"Relational abundance RF retained "
                f"{int(relational_result.get('network_edge_count') or 0):,} edges."
            )
        return {
            'config': merged,
            'generated': True,
            'merged_network': merged_network,
            'source_network_count': source_count,
            'network_path': str(resolved_path),
            'generated_network_path': str(generated_path),
            'abundance_network_path': (
                str(abundance_network) if abundance_network is not None else ''
            ),
            'relational_run_manifest_path': str(
                merged.get('RELATIONAL_RUN_MANIFEST_PATH') or ''
            ),
            'network_build_manifest_path': str(manifest_path),
            'source_network_path': str(external_network) if external_network is not None else '',
            'message': (
                f'Generated and fused {source_count} molecular-network evidence source(s): '
                f'{resolved_path.name}'
            ),
            'stdout': '\n'.join(
                part
                for part in ((proc.stdout or '').strip(), relational_stdout)
                if part
            ),
        }

    def _build_backend_config(self, config: Dict[str, Any] | None = None, project_dir: Path | None = None):
        backend = self._load_backend()
        merged = self.default_config()
        if config:
            merged = normalize_project_config({**merged, **{k: v for k, v in config.items() if v is not None}})
        merged = self._apply_species_prior_contract(merged)
        merged.pop('BACKEND_PYTHON', None)
        if project_dir is not None and merged.get('OUTPUT_DIR') and not Path(str(merged['OUTPUT_DIR'])).is_absolute():
            merged['OUTPUT_DIR'] = str(project_dir / str(merged['OUTPUT_DIR']))

        # Runtime configuration files are commonly portable and therefore keep
        # their input paths relative to the project/workspace root. Resolve every
        # backend input here, not only the network path, before handing the
        # configuration to FileValidator or DataLoader. This keeps GUI launches
        # independent of the process working directory.
        for path_key in (
            'MGF_PATH',
            'SEED_PATH',
            'PUBCHEM_MAP_PATH',
            'PATHWAY_PATH',
            'MSP_PATH',
            'NETWORK_BUILDER_SCRIPT',
            'RERANKER_MODEL_PATH',
            'TAXONOMY_PRIOR_DB_PATH',
            'PRPN_D_CANDIDATE_EDGE_PATH',
            'EVAL_UNKNOWN_IDS_PATH',
        ):
            resolved_path = self._resolve_existing_path(merged.get(path_key), project_dir)
            if resolved_path is not None:
                merged[path_key] = str(resolved_path)
        resolved_network_path = self._resolve_existing_path(merged.get('RESOLVED_NETWORK_PATH'), project_dir)
        if resolved_network_path is not None:
            merged['NETWORK_PATH'] = str(resolved_network_path)
        else:
            network_path = self._resolve_existing_path(merged.get('NETWORK_PATH'), project_dir)
            if network_path is not None:
                merged['NETWORK_PATH'] = str(network_path)
        pmd_dir = self._resolve_existing_path(merged.get('PMD_DB_DIR'), project_dir)
        if pmd_dir is not None:
            merged['PMD_DB_DIR'] = str(pmd_dir)
        pmd_map_path = self._resolve_existing_path(merged.get('PMD_COMPOUND_ID_MAP_PATH'), project_dir)
        if pmd_map_path is not None:
            merged['PMD_COMPOUND_ID_MAP_PATH'] = str(pmd_map_path)
        for path_key in ['FLASH_INDEX_PATH', 'FLASH_METADATA_HDF5_PATH']:
            resolved_path = self._resolve_existing_path(merged.get(path_key), project_dir)
            if resolved_path is not None:
                merged[path_key] = str(resolved_path)
        group_index_path = str(merged.get('FLASH_GROUP_INDEX_PATH') or '').strip()
        if group_index_path and project_dir is not None and not Path(group_index_path).is_absolute():
            merged['FLASH_GROUP_INDEX_PATH'] = str(project_dir / group_index_path)
        if not merged.get('FLASH_INDEX_PATH'):
            merged['USE_FLASH_HDF5_LIBRARY'] = False
        cfg_fields = {f.name for f in fields(backend.Config)}
        filtered = {k: v for k, v in merged.items() if k in cfg_fields}
        cfg = backend.Config(**filtered)
        return self._apply_pmd_release_config(backend, cfg)

    def _strict_result_binding(self, config: Dict[str, Any] | None = None) -> bool:
        raw = True if config is None else config.get('STRICT_RESULT_BINDING', True)
        if isinstance(raw, str):
            return raw.strip().lower() not in {'0', 'false', 'no', 'off'}
        return bool(raw)

    # ------------------------------------------------------------------
    # runtime cache helpers
    # ------------------------------------------------------------------
    def _copy_peaks(self, mz, intensity) -> List[Tuple[float, float]]:
        if mz is None or intensity is None:
            return []
        try:
            return [(float(a), float(b)) for a, b in zip(list(mz), list(intensity))]
        except Exception:
            return []

    def _preview_peaks(self, peaks: List[Tuple[float, float]]) -> List[Tuple[float, float]]:
        """Return a compact set of real measured peaks for interactive drawing.

        Qualification always reads the complete MGF.  Limiting only the UI
        transport avoids handing a hundred-megabyte JSON document back to the
        main thread while retaining the most informative measured peaks.
        """
        limit = int(self.MAX_PREVIEW_PEAKS_PER_SPECTRUM)
        if limit > 0 and len(peaks) > limit:
            peaks = sorted(peaks, key=lambda item: (-float(item[1]), float(item[0])))[:limit]
            peaks = sorted(peaks, key=lambda item: float(item[0]))
        return [(round(float(mz), 6), round(float(intensity), 6)) for mz, intensity in peaks]

    def _safe_json_loads(self, raw: Any, default: Any) -> Any:
        if raw is None:
            return default
        if isinstance(raw, (list, dict)):
            return raw
        try:
            text = str(raw).strip()
            if not text or text.lower() == 'nan':
                return default
            return json.loads(text)
        except Exception:
            return default

    def _clean_text(self, value: Any) -> str:
        if value is None:
            return ''
        try:
            if pd.isna(value):
                return ''
        except Exception:
            pass
        text = str(value).strip()
        if not text:
            return ''
        if text.lower() in {'nan', 'none', 'null', '<na>', 'n/a'}:
            return ''
        return text

    def _coalesce_text(self, *values: Any, default: str = '') -> str:
        for value in values:
            text = self._clean_text(value)
            if text:
                return text
        return default

    def _safe_float(self, value: Any) -> Optional[float]:
        if value is None:
            return None
        try:
            if pd.isna(value):
                return None
        except Exception:
            pass
        text = self._clean_text(value)
        if not text:
            return None
        try:
            return float(text)
        except Exception:
            return None

    def _safe_bool(self, value: Any) -> bool:
        if isinstance(value, bool):
            return value
        if value is None:
            return False
        try:
            if pd.isna(value):
                return False
        except Exception:
            pass
        return str(value).strip().lower() in {'1', 'true', 'yes', 'on', 'accepted', 'pass', 'passed'}

    def _first_float(self, *values: Any) -> Optional[float]:
        for value in values:
            numeric = self._safe_float(value)
            if numeric is not None:
                return numeric
        return None

    def _signed_ppm_diff(self, observed_mz: Any, reference_mz: Any) -> Optional[float]:
        observed = self._safe_float(observed_mz)
        reference = self._safe_float(reference_mz)
        if observed is None or reference is None or reference == 0:
            return None
        return (observed - reference) / reference * 1e6

    def _annotation_meta_for_keys(self, *keys: Any) -> Dict[str, Any]:
        for key in keys:
            key_text = self._clean_text(key)
            if not key_text:
                continue
            meta = self.runtime_annotation_lookup.get(key_text) or self.runtime_annotation_lookup.get(key_text.upper())
            if isinstance(meta, dict) and meta:
                return dict(meta)
        return {}

    def _library_peaks_for_keys(self, *keys: Any) -> List[Tuple[float, float]]:
        for key in keys:
            key_text = self._clean_text(key)
            if not key_text:
                continue
            peaks = self.runtime_library_spectra.get(key_text) or self.runtime_library_spectra.get(key_text.upper())
            if peaks:
                return self._normalize_profile_peaks(peaks)
        return []

    def _merge_smiles_entry(self, key: Any, smiles: Any) -> None:
        key_text = self._clean_text(key)
        smiles_text = self._clean_text(smiles)
        if not key_text or not smiles_text:
            return
        self.runtime_smiles_lookup.setdefault(key_text, smiles_text)
        self.runtime_smiles_lookup.setdefault(key_text.upper(), smiles_text)

    def _ingest_smiles_from_seed_frame(self, frame: pd.DataFrame) -> None:
        if frame is None or frame.empty:
            return
        smiles_col = next((c for c in ['smiles', 'SMILES', 'canonical_smiles', 'CanonicalSMILES', 'isomeric_smiles'] if c in frame.columns), None)
        if not smiles_col:
            return
        for _, row in frame.iterrows():
            smiles = row.get(smiles_col, '')
            for key_col in ['pmd_compound_id', 'annotation_pmd_compound_id', 'annotation_primary_id', 'internal_id', 'PMS_ID', 'inchikey', 'annotation_inchikey', 'inchikey14', 'annotation_inchikey14', 'PubChem CID', 'compound_id']:
                if key_col in row.index:
                    self._merge_smiles_entry(row.get(key_col, ''), smiles)

    def _ingest_smiles_from_annotation_lookup(self, annotation_lookup: Dict[str, Dict[str, Any]] | None) -> None:
        for meta in (annotation_lookup or {}).values():
            if not isinstance(meta, dict):
                continue
            smiles = self._coalesce_text(
                meta.get('canonical_smiles', ''),
                meta.get('isomeric_smiles', ''),
                meta.get('smiles', ''),
            )
            if not smiles:
                continue
            for key in ['pmd_compound_id', 'annotation_pmd_compound_id', 'annotation_primary_id', 'primary_id', 'inchikey', 'inchikey14', 'pubchem_cid', 'internal_id', 'compound_name', 'name', 'title', 'display_name']:
                self._merge_smiles_entry(meta.get(key, ''), smiles)

    def _best_smiles_for_candidate(self, *keys: Any) -> str:
        for key in keys:
            key_text = self._clean_text(key)
            if not key_text:
                continue
            if key_text in self.runtime_smiles_lookup:
                return self.runtime_smiles_lookup[key_text]
            if key_text.upper() in self.runtime_smiles_lookup:
                return self.runtime_smiles_lookup[key_text.upper()]
        return ''

    def _first_existing_column(self, frame: pd.DataFrame, candidates: List[str]) -> Optional[str]:
        for col in candidates:
            if col in frame.columns:
                return col
        return None

    def _intensity_for_preview(self, peaks: List[Tuple[float, float]]) -> float:
        if not peaks:
            return 40.0
        vals = [max(float(i), 0.0) for _, i in peaks]
        if not vals:
            return 40.0
        total = sum(vals)
        return max(35.0, min(100.0, 18.0 + (total ** 0.5) / 8.0))

    def _choose_preview_subset(self, node_ids: List[str], edge_rows: pd.DataFrame) -> tuple[list[str], pd.DataFrame]:
        node_limit = int(self.MAX_PREVIEW_NODES or 0)
        edge_limit = int(self.MAX_PREVIEW_EDGES or 0)
        if node_limit <= 0 and edge_limit <= 0:
            return node_ids, edge_rows
        if (node_limit <= 0 or len(node_ids) <= node_limit) and (edge_limit <= 0 or len(edge_rows) <= edge_limit):
            return node_ids, edge_rows
        if node_limit <= 0:
            sorted_edges = edge_rows.sort_values(['edge_score', 'n_matched_peaks'], ascending=[False, False]).copy()
            per_node_cap = max(2, min(8, math.ceil(max(edge_limit, 1) * 2 / max(len(node_ids), 1))))
            counts: Dict[str, int] = {}
            keep_rows: List[int] = []
            for row in sorted_edges.itertuples():
                source = str(row.signal_a)
                target = str(row.signal_b)
                src_count = int(counts.get(source, 0))
                tgt_count = int(counts.get(target, 0))
                if src_count >= per_node_cap and tgt_count >= per_node_cap:
                    continue
                keep_rows.append(int(row.Index))
                counts[source] = src_count + 1
                counts[target] = tgt_count + 1
                if len(keep_rows) >= edge_limit:
                    break
            if not keep_rows:
                keep_rows = list(sorted_edges.head(edge_limit).index)
            return node_ids, edge_rows.loc[sorted(keep_rows)].copy()
        graph = nx.Graph()
        for row in edge_rows.itertuples(index=False):
            graph.add_edge(str(row.signal_a), str(row.signal_b))
        seed_ids = set(self.runtime_seed_ids)
        selected = list(seed_ids & set(node_ids))
        degree_rank = sorted(graph.degree(), key=lambda x: x[1], reverse=True)
        for nid, _ in degree_rank:
            if nid not in selected:
                selected.append(nid)
            if len(selected) >= node_limit:
                break
        if len(selected) < node_limit:
            for nid in node_ids:
                if nid not in selected:
                    selected.append(nid)
                if len(selected) >= node_limit:
                    break
        keep = set(selected)
        edge_rows = edge_rows[
            edge_rows['signal_a'].astype(str).isin(keep) & edge_rows['signal_b'].astype(str).isin(keep)
        ].copy()
        if edge_limit > 0 and len(edge_rows) > edge_limit:
            edge_rows = edge_rows.sort_values('edge_score', ascending=False).head(edge_limit).copy()
        return selected, edge_rows

    def _fast_component_layout(self, graph: nx.Graph) -> Dict[str, Tuple[float, float]]:
        if graph.number_of_nodes() == 0:
            return {}
        components = [graph.subgraph(c).copy() for c in nx.connected_components(graph)]
        components.sort(key=lambda item: item.number_of_nodes(), reverse=True)
        cols = max(1, math.ceil(math.sqrt(len(components))))
        placed: Dict[str, Tuple[float, float]] = {}
        for idx, component in enumerate(components):
            members = list(component.nodes())
            if not members:
                continue
            if len(members) == 1:
                local = {members[0]: (0.5, 0.5)}
            else:
                roots = [nid for nid in members if nid in self.runtime_seed_ids]
                if roots:
                    root = sorted(roots)[0]
                else:
                    root = max(component.degree, key=lambda item: (item[1], str(item[0])))[0]
                try:
                    distances = dict(nx.single_source_shortest_path_length(component, root))
                except Exception:
                    distances = {str(nid): 0 for nid in members}
                max_level = max(distances.values()) if distances else 0
                levels: Dict[int, List[str]] = {}
                for nid in members:
                    level = int(distances.get(nid, max_level + 1))
                    levels.setdefault(level, []).append(str(nid))
                local = {}
                for level, level_nodes in sorted(levels.items()):
                    level_nodes = sorted(level_nodes, key=lambda nid: (-component.degree[nid], nid))
                    count = len(level_nodes)
                    if level == 0:
                        if count == 1:
                            local[level_nodes[0]] = (0.5, 0.5)
                        else:
                            radius = 0.08
                            for pos, nid in enumerate(level_nodes):
                                angle = 2.0 * math.pi * pos / count
                                local[nid] = (
                                    0.5 + radius * math.cos(angle),
                                    0.5 + radius * math.sin(angle),
                                )
                        continue
                    radius = 0.14 + 0.32 * (level / max(max_level, 1))
                    angle_offset = idx * 0.37 + level * 0.19
                    for pos, nid in enumerate(level_nodes):
                        angle = angle_offset + (2.0 * math.pi * pos / max(count, 1))
                        local[nid] = (
                            0.5 + radius * math.cos(angle),
                            0.5 + radius * math.sin(angle),
                        )
            row, col = divmod(idx, cols)
            base_x = col * 1.6
            base_y = row * 1.6
            for nid, (x, y) in local.items():
                placed[str(nid)] = (base_x + float(x), base_y + float(y))
        return placed

    def _layout_positions(self, node_ids: List[str], edge_rows: pd.DataFrame) -> Dict[str, Tuple[float, float]]:
        graph = nx.Graph()
        graph.add_nodes_from(node_ids)
        for row in edge_rows.itertuples(index=False):
            graph.add_edge(str(row.signal_a), str(row.signal_b), weight=float(getattr(row, 'edge_score', 1.0) or 1.0))
        if graph.number_of_nodes() == 0:
            return {}

        # Real projects often contain one informative molecular-network
        # component plus seed-only features with no retained edge. A single
        # spring layout lets those isolated nodes determine the bounding box and
        # visually collapses the useful component into a tiny dot. Give the
        # dominant component the canvas and pack the remaining components into
        # a compact side band. The feature list still contains every feature.
        components = sorted(nx.connected_components(graph), key=len, reverse=True)
        if (
            len(components) > 1
            and len(components[0]) >= 8
            and len(components[0]) >= int(graph.number_of_nodes() * 0.40)
        ):
            dominant = graph.subgraph(components[0]).copy()
            try:
                if dominant.number_of_nodes() > 1600 or dominant.number_of_edges() > 35000:
                    dominant_pos = self._fast_component_layout(dominant)
                else:
                    dominant_pos = nx.spring_layout(dominant, seed=7, k=None, iterations=80, weight='weight')
            except Exception:
                dominant_pos = nx.circular_layout(dominant)

            def normalize_box(
                positions: Dict[str, Any],
                left: float,
                top: float,
                right: float,
                bottom: float,
            ) -> Dict[str, Tuple[float, float]]:
                if not positions:
                    return {}
                xs = [float(value[0]) for value in positions.values()]
                ys = [float(value[1]) for value in positions.values()]
                if len(xs) >= 20:
                    min_x = float(pd.Series(xs).quantile(0.08))
                    max_x = float(pd.Series(xs).quantile(0.92))
                    min_y = float(pd.Series(ys).quantile(0.08))
                    max_y = float(pd.Series(ys).quantile(0.92))
                else:
                    min_x, max_x = min(xs), max(xs)
                    min_y, max_y = min(ys), max(ys)
                span_x = max(max_x - min_x, 1e-6)
                span_y = max(max_y - min_y, 1e-6)
                return {
                    str(node_id): (
                        left + (min(max(float(value[0]), min_x), max_x) - min_x) / span_x * (right - left),
                        top + (min(max(float(value[1]), min_y), max_y) - min_y) / span_y * (bottom - top),
                    )
                    for node_id, value in positions.items()
                }

            out = normalize_box(dominant_pos, 130.0, 85.0, 850.0, 415.0)
            secondary = components[1:]
            frame_left, frame_top = 55.0, 35.0
            frame_right, frame_bottom = 925.0, 465.0
            frame_width = frame_right - frame_left
            frame_height = frame_bottom - frame_top
            frame_perimeter = 2.0 * (frame_width + frame_height)

            def perimeter_point(distance: float) -> Tuple[float, float]:
                distance %= frame_perimeter
                if distance <= frame_width:
                    return frame_left + distance, frame_top
                distance -= frame_width
                if distance <= frame_height:
                    return frame_right, frame_top + distance
                distance -= frame_height
                if distance <= frame_width:
                    return frame_right - distance, frame_bottom
                distance -= frame_width
                return frame_left, frame_bottom - distance

            for index, component_nodes in enumerate(secondary):
                center_x, center_y = perimeter_point(
                    (index + 0.5) / max(len(secondary), 1) * frame_perimeter
                )
                ordered = sorted(str(node_id) for node_id in component_nodes)
                if len(ordered) == 1:
                    out[ordered[0]] = (center_x, center_y)
                    continue
                radius = min(15.0, 7.0 + len(ordered) * 1.2)
                for position, node_id in enumerate(ordered):
                    angle = -math.pi / 2.0 + 2.0 * math.pi * position / len(ordered)
                    out[node_id] = (
                        center_x + radius * math.cos(angle),
                        center_y + radius * math.sin(angle),
                    )
            return out
        try:
            if graph.number_of_nodes() > 1600 or graph.number_of_edges() > 35000:
                pos = self._fast_component_layout(graph)
            else:
                pos = nx.spring_layout(graph, seed=7, k=None, iterations=80)
        except Exception:
            pos = {nid: (idx, 0.0) for idx, nid in enumerate(graph.nodes())}
        xs = [float(v[0]) for v in pos.values()]
        ys = [float(v[1]) for v in pos.values()]
        min_x, max_x = min(xs or [0.0]), max(xs or [1.0])
        min_y, max_y = min(ys or [0.0]), max(ys or [1.0])
        span_x = max(max_x - min_x, 1e-6)
        span_y = max(max_y - min_y, 1e-6)
        out: Dict[str, Tuple[float, float]] = {}
        for nid, (x, y) in pos.items():
            px = 80 + (float(x) - min_x) / span_x * 800
            py = 80 + (float(y) - min_y) / span_y * 400
            out[str(nid)] = (px, py)
        return out

    def _build_spectrum_library(self, node_ids: Iterable[str], node_to_annotation_id: Dict[str, str] | None = None) -> Dict[str, Dict[str, List[Tuple[float, float]]]]:
        spectrum_library: Dict[str, Dict[str, List[Tuple[float, float]]]] = {
            DEFAULT_SPECTRUM_KEY: {'query': [], 'simulated': [], 'seed': []}
        }
        node_to_annotation_id = node_to_annotation_id or {}
        for nid in node_ids:
            query = list(self.runtime_query_spectra.get(nid, []))
            seed_reference: List[Tuple[float, float]] = []
            ann_id = node_to_annotation_id.get(nid, '')
            if ann_id and ann_id in self.runtime_library_spectra:
                simulated = list(self.runtime_library_spectra[ann_id])
            else:
                simulated = []
            if nid in self.runtime_seed_ids:
                seed_reference = list(query)
            spectrum_library[nid] = {'query': query, 'simulated': simulated, 'seed': seed_reference}
        return spectrum_library

    def _load_msp_predictions_compat(
        self,
        backend: Any,
        msp_path: str,
        *,
        ce_target: float,
        pmd_db_dir: str = '',
        pmd_map_path: str = '',
    ) -> tuple[Dict[str, float], Dict[str, Any], Dict[str, Any]]:
        try:
            loaded = backend.DataLoader.load_msp_predictions(
                msp_path,
                ce_target=ce_target,
                pmd_db_dir=pmd_db_dir,
                pmd_map_path=pmd_map_path,
            )
        except TypeError:
            loaded = backend.DataLoader.load_msp_predictions(msp_path, ce_target=ce_target)
        if not isinstance(loaded, tuple):
            raise RuntimeError('load_msp_predictions returned a non-tuple result')
        if len(loaded) == 2:
            cid_to_rt, cid_to_peaks = loaded
            return cid_to_rt, cid_to_peaks, {}
        if len(loaded) >= 3:
            cid_to_rt, cid_to_peaks, cid_to_library_entries = loaded[:3]
            return cid_to_rt, cid_to_peaks, cid_to_library_entries
        raise RuntimeError(f'load_msp_predictions returned an unexpected tuple length: {len(loaded)}')

    # ------------------------------------------------------------------
    # preview / run
    # ------------------------------------------------------------------
    def prepare_network_preview(
        self,
        project_dir: Path | None = None,
        config: Dict[str, Any] | None = None,
        network_info: Dict[str, Any] | None = None,
    ) -> Dict[str, Any]:
        resolved_info = network_info or self.ensure_network_file(project_dir, config)
        backend = self._load_backend()
        cfg = self._build_backend_config(resolved_info['config'], project_dir)
        backend.FileValidator.validate_all_files(cfg)
        spectra = self._canonicalize_spectra_mapping(
            backend.DataLoader.load_mgf(cfg.MGF_PATH),
            context='MGF Feature IDs',
        )
        network_df = self._canonicalize_network_frame(
            backend.DataLoader.load_network_data(cfg.NETWORK_PATH, cfg),
            context='Network Feature IDs',
        )
        preview_config = resolved_info.get('config', {})
        cached_seed_path = self._resolve_existing_path(preview_config.get('PREVIEW_SEED_PATH'), project_dir)
        cached_unknown_path = self._resolve_existing_path(preview_config.get('PREVIEW_UNKNOWN_PATH'), project_dir)
        source_seed_path = Path(cfg.SEED_PATH)
        cache_is_fresh = bool(
            cached_seed_path is not None
            and cached_unknown_path is not None
            and cached_seed_path.stat().st_mtime >= source_seed_path.stat().st_mtime
            and cached_unknown_path.stat().st_mtime >= source_seed_path.stat().st_mtime
        )
        if cache_is_fresh:
            seeds = backend.DataLoader._read_table_auto(str(cached_seed_path))
            unknowns = backend.DataLoader._read_table_auto(str(cached_unknown_path))
        else:
            preview_pmd_dir = getattr(cfg, 'PMD_DB_DIR', '')
            preview_pmd_map = getattr(cfg, 'PMD_COMPOUND_ID_MAP_PATH', '')
            try:
                raw_seed = backend.DataLoader._read_table_auto(cfg.SEED_PATH)
                pmd_col = next((col for col in ('pmd_compound_id', 'PMD_COMPOUND_ID', 'annotation_pmd_compound_id') if col in raw_seed.columns), None)
                legacy_cols = [col for col in ('annotation_primary_id', 'annotation_internal_id', 'PMS_ID', 'inchikey14', 'PubChem CID') if col in raw_seed.columns]
                if pmd_col and legacy_cols and not raw_seed.empty:
                    pmd_ready = raw_seed[pmd_col].astype(str).str.strip().str.upper().str.match(r'^(?:PRPN|PMD)\d+$')
                    legacy_ready = raw_seed[legacy_cols].fillna('').astype(str).apply(
                        lambda row: any(value.strip() and value.strip().upper() not in {'NAN', 'NONE', 'NULL', '<NA>'} for value in row),
                        axis=1,
                    )
                    if bool((pmd_ready & legacy_ready).all()):
                        preview_pmd_dir = ''
                        preview_pmd_map = ''
            except Exception:
                pass
            seeds, unknowns = backend.DataLoader.load_seed_data(
                cfg.SEED_PATH,
                cfg.PUBCHEM_MAP_PATH,
                preview_pmd_dir,
                preview_pmd_map,
            )

        seeds = self._canonicalize_feature_frame(seeds, 'compound_id', context='Seed Feature IDs')
        unknowns = self._canonicalize_feature_frame(unknowns, 'compound_id', context='Unknown Feature IDs')

        # Preview only needs query spectra and the seed labels already present
        # in the seed table. Full pathway and spectral-library hydration is not
        # part of drawing a network and can involve multi-gigabyte resources.
        self.runtime_annotation_lookup = {}
        self.runtime_library_spectra = {}
        self.runtime_smiles_lookup = {}
        self._ingest_smiles_from_seed_frame(seeds)
        self._ingest_smiles_from_seed_frame(unknowns)
        if cfg.USE_ALL_MGF_SIGNALS_AS_UNKNOWN_UNIVERSE:
            unknowns = backend.IterativeMetabolitePipeline._expand_unknowns_from_mgf(spectra, seeds, unknowns)
            unknowns = self._canonicalize_feature_frame(unknowns, 'compound_id', context='Expanded unknown Feature IDs')

        self.runtime_seed_ids = set(seeds['compound_id'].astype(str).tolist()) if 'compound_id' in seeds.columns else set()
        self.runtime_seed_rows = {str(row['compound_id']): row.to_dict() for _, row in seeds.iterrows()} if not seeds.empty else {}
        self.runtime_query_spectra = {
            str(signal_id): self._preview_peaks(self._copy_peaks(spec.ms2_mz, spec.ms2_intensity))
            for signal_id, spec in spectra.items()
        }

        edge_rows = network_df[['signal_a', 'signal_b', 'edge_score', 'network_type', 'n_matched_peaks']].copy()
        unknown_ids = set(unknowns['compound_id'].astype(str).tolist()) if 'compound_id' in unknowns.columns else set()
        node_ids = sorted(
            (
                set(edge_rows['signal_a'].astype(str))
                | set(edge_rows['signal_b'].astype(str))
                | set(self.runtime_seed_ids)
                | unknown_ids
            )
        )
        node_ids = [nid for nid in node_ids if nid in spectra or nid in self.runtime_seed_ids]
        node_ids, edge_rows = self._choose_preview_subset(node_ids, edge_rows)
        positions = self._layout_positions(node_ids, edge_rows)
        preview_degree: Dict[str, int] = {}
        if not edge_rows.empty:
            endpoint_counts = pd.concat(
                [edge_rows['signal_a'].astype(str), edge_rows['signal_b'].astype(str)],
                ignore_index=True,
            ).value_counts()
            preview_degree = {str(node_id): int(count) for node_id, count in endpoint_counts.items()}

        nodes: List[NodeData] = []
        for nid in node_ids:
            spec = spectra.get(nid)
            query = self.runtime_query_spectra.get(nid, [])
            seed_row = self.runtime_seed_rows.get(nid, {})
            annotation = 'Unassigned'
            status = 'unknown'
            kind = 'unknown'
            if nid in self.runtime_seed_ids:
                status = 'confirmed'
                kind = 'seed'
                annotation = str(
                    seed_row.get('compound_name') or
                    seed_row.get('pmd_compound_id') or
                    seed_row.get('PubChem CID') or
                    seed_row.get('inchikey14') or
                    nid
                )
            elif preview_degree.get(nid, 0) > 0:
                kind = 'bridge' if preview_degree[nid] >= 3 else 'unknown'
            pos = positions.get(nid, (80.0, 80.0))
            mz = float(spec.precursor_mz) if spec is not None else 0.0
            rt = float(spec.rt) if spec is not None else 0.0
            intensity = self._intensity_for_preview(query)
            nodes.append(
                NodeData(
                    node_id=nid,
                    label=nid,
                    mz=mz,
                    rt=rt,
                    intensity=intensity,
                    formula=str(seed_row.get('pubchem_formula') or seed_row.get('formula') or ''),
                    status=status,
                    annotation=annotation,
                    x=float(pos[0]),
                    y=float(pos[1]),
                    score=0.95 if status == 'confirmed' else 0.25,
                    kind=kind,
                )
            )

        edges: List[EdgeData] = []
        for idx, row in enumerate(edge_rows.itertuples(index=False), 1):
            edges.append(
                EdgeData(
                    edge_id=f'E{idx}',
                    source=str(row.signal_a),
                    target=str(row.signal_b),
                    similarity=float(max(0.0, min(1.0, float(getattr(row, 'edge_score', 0.0) or 0.0)))),
                    label=str(getattr(row, 'network_type', 'edge')),
                    matched=int(getattr(row, 'n_matched_peaks', 0) or 0),
                )
            )
        spectrum_library = self._build_spectrum_library(node_ids)
        return {
            'ok': True,
            'message': f'Loaded the backend network preview: {len(nodes)} features and {len(edges)} edges.',
            'nodes': nodes,
            'edges': edges,
            'spectrum_library': spectrum_library,
            'summary': {
                'node_count': len(nodes),
                'edge_count': len(edges),
                'seed_count': len(self.runtime_seed_ids),
                'unknown_count': len([n for n in nodes if n.kind != 'seed']),
            },
        }

    def build_network(self, project_dir: Path | None = None, config: Dict[str, Any] | None = None) -> Dict[str, Any]:
        network_info = self.ensure_network_file(project_dir, config)
        preview = self.prepare_network_preview(project_dir, network_info['config'], network_info=network_info)
        preview['resolved_config'] = network_info['config']
        preview['generated_network'] = bool(network_info.get('generated', False))
        preview['generated_network_path'] = str(network_info.get('generated_network_path') or network_info.get('network_path', ''))
        preview['abundance_network_path'] = str(network_info.get('abundance_network_path') or '')
        preview['relational_run_manifest_path'] = str(network_info.get('relational_run_manifest_path') or '')
        preview['network_build_manifest_path'] = str(network_info.get('network_build_manifest_path') or '')
        preview['resolved_network_path'] = str(network_info.get('network_path', ''))
        preview['source_network_path'] = str(network_info.get('source_network_path', ''))
        preview['merged_network'] = bool(network_info.get('merged_network', False))
        prefix = 'Reused the existing fused network and loaded its preview.' if network_info.get('reused_resolved_network') else ('Built the molecular network automatically and loaded its preview.' if network_info.get('generated') else 'Loaded the existing molecular network preview.')
        if network_info.get('merged_network') and not network_info.get('reused_resolved_network'):
            if network_info.get('abundance_network_path'):
                prefix = (
                    'Loaded fused network preview (MS/MS union ML-filtered abundance network'
                    + (' union external network).' if network_info.get('source_network_path') else ').')
                )
            else:
                prefix = 'Loaded fused network preview (auto-built MS/MS network union external network).'
        extra = network_info.get('stdout', '')
        preview['message'] = f"{prefix} {preview.get('message', '')}".strip()
        if extra:
            preview['builder_stdout'] = extra
        return preview

    def run_iteration(self, project_dir: Path | None = None, config: Dict[str, Any] | None = None) -> Dict[str, Any]:
        network_info = self.ensure_network_file(project_dir, config)
        backend = self._load_backend()
        cfg = self._build_backend_config(network_info['config'], project_dir)
        pipeline = backend.IterativeMetabolitePipeline(cfg)
        run_started_at = time.time()
        pipeline.run()
        output_dir = Path(cfg.OUTPUT_DIR)
        contract_report = validate_result_contract(output_dir, run_started_at=run_started_at)
        manifest_path = write_result_contract_manifest(output_dir, contract_report)
        if not contract_report.get('contract_ok', False):
            issues = '; '.join(str(item) for item in contract_report.get('issues', []))
            raise BackendContractError(f'Backend result contract validation failed: {issues}')
        artifacts = contract_report.get('artifacts', {})
        summary_path = Path(str(artifacts.get('summary', {}).get('path', '') or ''))
        summary = {}
        if summary_path.is_file():
            summary = json.loads(summary_path.read_text(encoding='utf-8'))
        return {
            'ok': True,
            'message': f'Iterative qualification completed. Results were written to {output_dir}.',
            'output_dir': str(output_dir),
            'resolved_config': network_info['config'],
            'resolved_network_path': str(network_info.get('network_path', '')),
            'generated_network_path': str(network_info.get('generated_network_path') or ''),
            'abundance_network_path': str(network_info.get('abundance_network_path') or ''),
            'relational_run_manifest_path': str(network_info.get('relational_run_manifest_path') or ''),
            'network_build_manifest_path': str(network_info.get('network_build_manifest_path') or ''),
            'source_network_path': str(network_info.get('source_network_path') or ''),
            'merged_network': bool(network_info.get('merged_network', False)),
            'summary': summary,
            'mapping_path': str(artifacts.get('mapping', {}).get('path', '') or ''),
            'history_path': str(artifacts.get('history', {}).get('path', '') or ''),
            'detailed_path': str(artifacts.get('detailed', {}).get('path', '') or ''),
            'detailed_latest_path': str(artifacts.get('detailed_latest', {}).get('path', '') or ''),
            'support_records_path': str(artifacts.get('support_records', {}).get('path', '') or ''),
            'propagation_edges_path': str(artifacts.get('propagation_edges', {}).get('path', '') or ''),
            'provenance_statistics_path': str(artifacts.get('provenance_statistics', {}).get('path', '') or ''),
            'contract_manifest_path': str(manifest_path),
            'contract': contract_report,
        }

    def search_library(self, project_dir: Path | None = None, config: Dict[str, Any] | None = None) -> Dict[str, Any]:
        backend = self._load_backend()
        cfg = self._build_backend_config(config, project_dir)
        annotation_lookup = backend.DataLoader.build_annotation_lookup(
            cfg.SEED_PATH,
            cfg.PUBCHEM_MAP_PATH,
            cfg.MSP_PATH,
            getattr(cfg, 'PMD_DB_DIR', ''),
            getattr(cfg, 'PMD_COMPOUND_ID_MAP_PATH', ''),
        )
        _, cid_to_peaks, _ = self._load_msp_predictions_compat(
            backend,
            cfg.MSP_PATH,
            ce_target=cfg.PRED_LIB_CE_TARGET,
            pmd_db_dir=getattr(cfg, 'PMD_DB_DIR', ''),
            pmd_map_path=getattr(cfg, 'PMD_COMPOUND_ID_MAP_PATH', ''),
        )
        self.runtime_annotation_lookup = annotation_lookup
        self._ingest_smiles_from_annotation_lookup(annotation_lookup)
        self.runtime_library_spectra = {
            str(cid): self._copy_peaks(peaks[:, 0], peaks[:, 1])
            for cid, peaks in cid_to_peaks.items()
            if getattr(peaks, 'shape', (0, 0))[0] > 0
        }
        return {
            'ok': True,
            'message': f'Loaded {len(annotation_lookup)} annotation records and {len(self.runtime_library_spectra)} library spectra.',
            'summary': {
                'annotation_count': len(annotation_lookup),
                'library_spectrum_count': len(self.runtime_library_spectra),
                'smiles_count': len(self.runtime_smiles_lookup),
            },
        }

    # ------------------------------------------------------------------
    # result binding
    # ------------------------------------------------------------------
    def _signal_aliases(self, value: Any, *, strict: bool = True) -> List[str]:
        canonical = try_migrate_feature_id(value)
        return [canonical] if canonical else []

    def _numeric_signal_key(self, value: Any) -> str:
        return try_migrate_feature_id(value)

    def _candidate_aliases(self, *values: Any) -> List[str]:
        aliases: List[str] = []
        def add(v: Any):
            s = str(v or '').strip()
            if s and s.lower() != 'nan' and s not in aliases:
                aliases.append(s)
                aliases.append(s.upper()) if s.upper() not in aliases else None
        for value in values:
            if isinstance(value, dict):
                for vv in value.values():
                    add(vv)
            else:
                add(value)
        return aliases

    def _normalize_profile_peaks(self, peaks: List[Tuple[float, float]]) -> List[Tuple[float, float]]:
        if not peaks:
            return []
        try:
            max_i = max(float(i) for _, i in peaks)
        except Exception:
            return []
        if max_i <= 0:
            return []
        return [(float(mz), float(i) / max_i * 100.0) for mz, i in peaks]

    def _node_alias_map(self, state: 'AppState', *, strict: bool = True) -> Dict[str, str]:
        mapping: Dict[str, str] = {}
        for nid in state.nodes.keys():
            canonical = migrate_feature_id(nid, context='Network node ID')
            if canonical in mapping and mapping[canonical] != nid:
                raise FeatureIdCollisionError(
                    f'Network nodes {mapping[canonical]!r} and {nid!r} resolve to the same Feature ID {canonical!r}.'
                )
            mapping[canonical] = canonical
        return mapping

    def _node_numeric_map(self, state: 'AppState') -> Dict[str, set[str]]:
        mapping: Dict[str, set[str]] = {}
        for nid in state.nodes.keys():
            numeric_key = migrate_feature_id(nid, context='Network node ID')
            mapping.setdefault(numeric_key, set()).add(numeric_key)
        return mapping

    def _resolve_signal_id(
        self,
        raw_signal_id: Any,
        alias_map: Dict[str, str],
        *,
        strict: bool = True,
        numeric_map: Dict[str, set[str]] | None = None,
    ) -> str:
        canonical = optional_migrate_feature_id(raw_signal_id, context='Result Feature ID')
        if not canonical:
            return ''
        candidates = sorted((numeric_map or {}).get(canonical, set()))
        if len(candidates) > 1:
            raise FeatureIdCollisionError(
                f'Result Feature ID {raw_signal_id!r} resolves ambiguously to {candidates!r}.'
            )
        return alias_map.get(canonical) or (candidates[0] if candidates else canonical)

    def _canonicalize_result_feature_references(
        self,
        value: Any,
        alias_map: Dict[str, str],
        *,
        strict: bool,
        numeric_map: Dict[str, set[str]],
        context: str,
    ) -> Any:
        scalar_fields = {
            'feature_id', 'feature_id_a', 'feature_id_b', 'signal_id', 'signal_a', 'signal_b',
            'unknown_id', 'target_signal_id', 'source_seed_id', 'source_signal_id', 'bridge_id',
            'query_signal_id', 'source_root_id',
        }
        collection_fields = {'support_seed_ids_all', 'support_bridges_all', 'feature_ids'}
        delimited_fields = {'root_seed_ids', 'source_root_ids', 'nam_fallback_seed_ids'}
        json_fields = {
            'candidate_support_trace_json', 'winning_support_records_json',
            'support_seed_ids_all_json', 'support_bridges_all_json',
        }

        if isinstance(value, dict):
            output: Dict[Any, Any] = {}
            for key, item in value.items():
                key_text = str(key)
                item_context = f'{context}.{key_text}'
                if key_text in scalar_fields:
                    output[key] = self._resolve_signal_id(
                        item,
                        alias_map,
                        strict=strict,
                        numeric_map=numeric_map,
                    )
                elif key_text in collection_fields and isinstance(item, (list, tuple, set)):
                    resolved = [
                        self._resolve_signal_id(
                            entry,
                            alias_map,
                            strict=strict,
                            numeric_map=numeric_map,
                        )
                        for entry in item
                    ]
                    output[key] = [entry for entry in resolved if entry]
                elif key_text in delimited_fields:
                    if isinstance(item, (list, tuple, set)):
                        entries = list(item)
                    elif item is None or str(item).strip().lower() in {'', 'nan', 'none', 'null', '<na>'}:
                        entries = []
                    elif not isinstance(item, str):
                        entries = [item]
                    else:
                        entries = [entry.strip() for entry in str(item).split(';') if entry.strip()]
                    resolved_entries: List[str] = []
                    for entry in entries:
                        if key_text == 'nam_fallback_seed_ids':
                            canonical = try_migrate_feature_id(entry)
                            if not canonical or (canonical not in numeric_map and canonical not in alias_map):
                                continue
                        resolved = self._resolve_signal_id(
                            entry,
                            alias_map,
                            strict=strict,
                            numeric_map=numeric_map,
                        )
                        if resolved:
                            resolved_entries.append(resolved)
                    output[key] = ';'.join(resolved_entries)
                elif key_text in {'seed_cluster', 'neighbor_group_key', 'pathway_branch'}:
                    output[key] = replace_legacy_feature_id_tokens(item)
                elif key_text in json_fields and isinstance(item, str):
                    text = item.strip()
                    if not text or text.lower() in {'nan', 'none', 'null', '<na>'}:
                        parsed: Any = []
                    else:
                        try:
                            parsed = json.loads(text)
                        except Exception as exc:
                            raise FeatureIdError(f'{item_context} must contain valid JSON.') from exc
                    if key_text in {'support_seed_ids_all_json', 'support_bridges_all_json'}:
                        collection_key = key_text[:-5]
                        normalized = self._canonicalize_result_feature_references(
                            {collection_key: parsed},
                            alias_map,
                            strict=strict,
                            numeric_map=numeric_map,
                            context=item_context,
                        )[collection_key]
                    else:
                        normalized = self._canonicalize_result_feature_references(
                            parsed,
                            alias_map,
                            strict=strict,
                            numeric_map=numeric_map,
                            context=item_context,
                        )
                    output[key] = json.dumps(normalized, ensure_ascii=False, separators=(',', ':'))
                else:
                    output[key] = self._canonicalize_result_feature_references(
                        item,
                        alias_map,
                        strict=strict,
                        numeric_map=numeric_map,
                        context=item_context,
                    )
            return output
        if isinstance(value, list):
            return [
                self._canonicalize_result_feature_references(
                    item,
                    alias_map,
                    strict=strict,
                    numeric_map=numeric_map,
                    context=f'{context}[{index}]',
                )
                for index, item in enumerate(value)
            ]
        if isinstance(value, tuple):
            return tuple(
                self._canonicalize_result_feature_references(
                    item,
                    alias_map,
                    strict=strict,
                    numeric_map=numeric_map,
                    context=f'{context}[{index}]',
                )
                for index, item in enumerate(value)
            )
        return value

    def _ensure_node_exists(self, state: 'AppState', node_id: str, kind: str = 'bridge', annotation: str = '') -> None:
        node_id = optional_migrate_feature_id(node_id, context='Result Feature ID')
        if not node_id or node_id in state.nodes:
            return
        existing_nodes = list(state.nodes.values())
        if existing_nodes:
            anchor_x = max(float(node.x) for node in existing_nodes) + 70.0
            ordered_y = sorted(float(node.y) for node in existing_nodes)
            anchor_y = ordered_y[len(ordered_y) // 2] + ((len(existing_nodes) % 7) - 3) * 34.0
        else:
            anchor_x, anchor_y = 80.0, 80.0
        state.nodes[node_id] = NodeData(
            node_id=node_id,
            label=node_id,
            mz=0.0,
            rt=0.0,
            intensity=35.0,
            formula='',
            status='unknown' if kind != 'seed' else 'confirmed',
            annotation=annotation or node_id,
            x=anchor_x,
            y=anchor_y,
            score=0.15 if kind != 'seed' else 0.95,
            kind=kind,
        )
        state.register_signal_alias(node_id, self._signal_aliases(node_id, strict=True))

    def _ensure_runtime_from_config(self, state: 'AppState') -> bool:
        cfg = state.project_config or {}
        try:
            backend = self._load_backend()
            bcfg = self._build_backend_config(cfg)
            if not self.runtime_annotation_lookup:
                self.runtime_annotation_lookup = backend.DataLoader.build_annotation_lookup(
                    bcfg.SEED_PATH,
                    bcfg.PUBCHEM_MAP_PATH,
                    bcfg.MSP_PATH,
                    getattr(bcfg, 'PMD_DB_DIR', ''),
                    getattr(bcfg, 'PMD_COMPOUND_ID_MAP_PATH', ''),
                )
                self._ingest_smiles_from_annotation_lookup(self.runtime_annotation_lookup)
            if not self.runtime_library_spectra:
                _, cid_to_peaks, _ = self._load_msp_predictions_compat(
                    backend,
                    bcfg.MSP_PATH,
                    ce_target=bcfg.PRED_LIB_CE_TARGET,
                    pmd_db_dir=getattr(bcfg, 'PMD_DB_DIR', ''),
                    pmd_map_path=getattr(bcfg, 'PMD_COMPOUND_ID_MAP_PATH', ''),
                )
                self.runtime_library_spectra = {str(cid): self._copy_peaks(peaks[:, 0], peaks[:, 1]) for cid, peaks in cid_to_peaks.items() if getattr(peaks, 'shape', (0, 0))[0] > 0}
            if not self.runtime_seed_rows:
                seeds, unknowns = backend.DataLoader.load_seed_data(
                    bcfg.SEED_PATH,
                    bcfg.PUBCHEM_MAP_PATH,
                    getattr(bcfg, 'PMD_DB_DIR', ''),
                    getattr(bcfg, 'PMD_COMPOUND_ID_MAP_PATH', ''),
                )
                self.runtime_seed_ids = set(seeds['compound_id'].astype(str).tolist()) if 'compound_id' in seeds.columns else set()
                self.runtime_seed_rows = {str(row['compound_id']): row.to_dict() for _, row in seeds.iterrows()} if not seeds.empty else {}
                self._ingest_smiles_from_seed_frame(seeds)
                self._ingest_smiles_from_seed_frame(unknowns)
            if not self.runtime_query_spectra and str(getattr(bcfg, 'MGF_PATH', '') or '').strip():
                try:
                    spectra = backend.DataLoader.load_mgf(bcfg.MGF_PATH)
                    self.runtime_query_spectra = {str(signal_id): self._copy_peaks(spec.ms2_mz, spec.ms2_intensity) for signal_id, spec in spectra.items()}
                except Exception as exc:
                    state.log(f'[WARN] Unable to load the MGF query-spectrum cache: {exc}')
            self._ingest_smiles_from_annotation_lookup(self.runtime_annotation_lookup)
        except Exception as exc:
            state.log(f'[WARN] Unable to rebuild the runtime library cache: {exc}')
            return False
        return True

    def _register_candidate_meta(self, state: 'AppState', candidate_id: str, meta: Dict[str, Any]) -> str:
        canonical = self._clean_text(state.resolve_candidate_id(candidate_id) if state.candidate_alias_map else candidate_id)
        if not canonical:
            canonical = self._clean_text(candidate_id)
        aliases = self._candidate_aliases(
            canonical,
            meta.get('annotation_key', ''),
            meta.get('primary_id', ''),
            meta.get('annotation_primary_id', ''),
            meta.get('cid', ''),
            meta.get('pubchem_cid', ''),
            meta.get('candidate_pubchem_cid', ''),
            meta.get('internal_id', ''),
            meta.get('candidate_internal_id', ''),
            meta.get('inchikey', ''),
            meta.get('candidate_inchikey', ''),
            meta.get('inchikey14', ''),
            meta.get('candidate_inchikey14', ''),
            meta.get('display_name', ''),
            meta.get('name', ''),
            meta.get('title', ''),
        )
        state.register_candidate_alias(canonical, aliases)
        canonical = state.resolve_candidate_id(canonical)
        merged = dict(state.candidate_meta_by_id.get(canonical, {}))
        for k, v in meta.items():
            if isinstance(v, str):
                v = self._clean_text(v)
                if not v:
                    continue
            elif v in (None, [], {}):
                continue
            merged[k] = v
        state.candidate_meta_by_id[canonical] = merged
        smiles = self._clean_text(merged.get('smiles', ''))
        if smiles:
            self._merge_smiles_entry(canonical, smiles)
            self._merge_smiles_entry(merged.get('primary_id', ''), smiles)
            self._merge_smiles_entry(merged.get('pubchem_cid', ''), smiles)
            self._merge_smiles_entry(merged.get('inchikey', ''), smiles)
            self._merge_smiles_entry(merged.get('inchikey14', ''), smiles)
            self._merge_smiles_entry(merged.get('internal_id', ''), smiles)
            self._merge_smiles_entry(merged.get('title', ''), smiles)
        return canonical

    def _refresh_existing_candidate_data(self, state: 'AppState') -> None:
        if not state.candidate_profiles_by_signal:
            return
        for signal_id, profiles in state.candidate_profiles_by_signal.items():
            for profile in profiles:
                raw_row = profile.get('raw_row', {}) or {}
                primary_id = self._coalesce_text(
                    profile.get('primary_id', ''),
                    raw_row.get('candidate_primary_id', ''),
                    raw_row.get('annotation_primary_id', ''),
                    raw_row.get('final_mapping_primary_id', ''),
                )
                internal_id = self._coalesce_text(
                    primary_id,
                    profile.get('internal_id', ''),
                    raw_row.get('candidate_internal_id', ''),
                    raw_row.get('annotation_internal_id', ''),
                    raw_row.get('final_mapping_internal_id', ''),
                )
                pubchem_cid = self._coalesce_text(
                    profile.get('cid', ''),
                    raw_row.get('candidate_pubchem_cid', ''),
                    raw_row.get('annotation_pubchem_cid', ''),
                    raw_row.get('final_mapping_pubchem_cid', ''),
                )
                inchikey = self._coalesce_text(
                    profile.get('inchikey', ''),
                    raw_row.get('candidate_inchikey', ''),
                    raw_row.get('annotation_inchikey', ''),
                    raw_row.get('final_mapping_inchikey', ''),
                )
                inchikey14 = self._coalesce_text(
                    profile.get('inchikey14', ''),
                    raw_row.get('candidate_inchikey14', ''),
                    raw_row.get('annotation_inchikey14', ''),
                    raw_row.get('final_mapping_inchikey14', ''),
                )
                raw_meta = self._annotation_meta_for_keys(
                    profile.get('candidate_id', ''),
                    primary_id,
                    internal_id,
                    inchikey,
                    pubchem_cid,
                    inchikey14,
                    raw_row.get('candidate_display_name', ''),
                    raw_row.get('annotation_display_name', ''),
                    raw_row.get('final_mapping_display_name', ''),
                    raw_row.get('candidate_name', ''),
                    raw_row.get('annotation_name', ''),
                    raw_row.get('final_mapping_name', ''),
                )
                display_name = self._coalesce_text(
                    profile.get('display_name', ''),
                    raw_row.get('candidate_display_name', ''),
                    raw_row.get('annotation_display_name', ''),
                    raw_row.get('final_mapping_display_name', ''),
                    profile.get('title', ''),
                    raw_meta.get('compound_name', ''),
                    raw_meta.get('name', ''),
                    profile.get('name', ''),
                    raw_row.get('candidate_name', ''),
                    raw_row.get('annotation_name', ''),
                    raw_row.get('final_mapping_name', ''),
                    internal_id,
                    pubchem_cid,
                )
                smiles = self._coalesce_text(
                    profile.get('smiles', ''),
                    raw_meta.get('canonical_smiles', ''),
                    raw_meta.get('isomeric_smiles', ''),
                    raw_meta.get('smiles', ''),
                    self._best_smiles_for_candidate(inchikey, inchikey14, pubchem_cid, primary_id, internal_id, display_name),
                )
                formula = self._coalesce_text(
                    profile.get('formula', ''),
                    raw_meta.get('pubchem_formula', ''),
                    raw_meta.get('formula', ''),
                    raw_row.get('candidate_formula', ''),
                    raw_row.get('annotation_formula', ''),
                    raw_row.get('final_mapping_formula', ''),
                )
                title = self._coalesce_text(raw_meta.get('compound_name', ''), raw_meta.get('name', ''), display_name)
                candidate_rt = self._first_float(
                    profile.get('candidate_rt', None),
                    profile.get('candidate_rt_calibrated', None),
                    raw_row.get('annotation_rt_used', None),
                    raw_row.get('candidate_rt_calibrated', None),
                    raw_row.get('annotation_rt_calibrated', None),
                    raw_row.get('candidate_rt', None),
                    raw_row.get('annotation_rt', None),
                    raw_row.get('candidate_rt_raw', None),
                )
                predicted_precursor_mz = self._first_float(
                    profile.get('predicted_precursor_mz', None),
                    raw_row.get('annotation_precursor_mz', None),
                    raw_row.get('candidate_precursor_mz', None),
                    raw_row.get('predicted_precursor_mz', None),
                )
                candidate_id = self._coalesce_text(profile.get('candidate_id', ''), primary_id, internal_id, inchikey, inchikey14, pubchem_cid, title, display_name)
                meta = {
                    'primary_id': primary_id or internal_id,
                    'internal_id': internal_id,
                    'inchikey': inchikey,
                    'inchikey14': inchikey14,
                    'pubchem_cid': pubchem_cid,
                    'display_name': display_name,
                    'name': display_name,
                    'title': title,
                    'smiles': smiles,
                    'formula': formula,
                    'rt': candidate_rt,
                    'precursor_mz': predicted_precursor_mz,
                }
                canonical_candidate_id = self._register_candidate_meta(state, candidate_id, meta)
                predicted = self._normalize_profile_peaks(profile.get('predicted', []) or profile.get('simulated', []))
                if not predicted:
                    predicted = self._library_peaks_for_keys(
                        canonical_candidate_id,
                        pubchem_cid,
                        primary_id,
                        internal_id,
                        inchikey,
                        inchikey14,
                        title,
                        display_name,
                    )
                query = self._normalize_profile_peaks(profile.get('query', []))
                seed = self._normalize_profile_peaks(profile.get('seed', []))
                profile['candidate_id'] = canonical_candidate_id
                profile['cid'] = pubchem_cid or primary_id or internal_id or canonical_candidate_id
                profile['primary_id'] = primary_id or internal_id
                profile['internal_id'] = internal_id
                profile['inchikey'] = inchikey
                profile['inchikey14'] = inchikey14
                profile['display_name'] = display_name
                profile['name'] = title or display_name or canonical_candidate_id
                profile['title'] = title or display_name or canonical_candidate_id
                profile['smiles'] = smiles
                profile['formula'] = formula
                if candidate_rt is not None:
                    profile['candidate_rt'] = candidate_rt
                    if self._safe_float(profile.get('candidate_rt_calibrated', None)) is None:
                        profile['candidate_rt_calibrated'] = candidate_rt
                if predicted_precursor_mz is not None:
                    profile['predicted_precursor_mz'] = predicted_precursor_mz
                profile['predicted'] = predicted
                profile['simulated'] = predicted
                profile['query'] = query
                profile['seed'] = seed
                if self._safe_float(profile.get('delta_rt', None)) is None:
                    query_rt = self._safe_float(profile.get('query_rt', None))
                    candidate_rt = self._safe_float(profile.get('candidate_rt', None))
                    if query_rt is not None and candidate_rt is not None:
                        profile['delta_rt'] = query_rt - candidate_rt
                if self._safe_float(profile.get('ms1_ppm_diff', None)) is None:
                    profile['ms1_ppm_diff'] = self._signed_ppm_diff(
                        profile.get('query_precursor_mz', None),
                        profile.get('predicted_precursor_mz', None),
                    )
                state.candidate_spectra_by_id[canonical_candidate_id] = {
                    'predicted': predicted,
                    'query': query,
                    'seed': seed,
                    'candidate_rt': profile.get('candidate_rt', None),
                    'predicted_precursor_mz': profile.get('predicted_precursor_mz', None),
                }
            if profiles:
                best = profiles[0]
                node = state.nodes.get(signal_id)
                if node is not None:
                    best_delta_rt = self._safe_float(best.get('delta_rt', None))
                    best_ms1_ppm_diff = self._safe_float(best.get('ms1_ppm_diff', None))
                    if best_delta_rt is not None:
                        node.delta_rt = best_delta_rt
                    if best_ms1_ppm_diff is not None:
                        node.ms1_ppm_diff = best_ms1_ppm_diff
                state.spectrum_library.setdefault(signal_id, _empty_spectrum_bundle())
                if best.get('query'):
                    state.spectrum_library[signal_id]['query'] = best.get('query', [])
                if best.get('predicted'):
                    state.spectrum_library[signal_id]['simulated'] = best.get('predicted', [])
                if best.get('seed'):
                    state.spectrum_library[signal_id]['seed'] = best.get('seed', [])

    def apply_search_results_to_state(self, state: 'AppState', run_result: Dict[str, Any]) -> None:
        state.runtime_annotation_lookup = copy.deepcopy(self.runtime_annotation_lookup)
        state.runtime_smiles_lookup = copy.deepcopy(self.runtime_smiles_lookup)
        self._refresh_existing_candidate_data(state)
        state.runtime_smiles_lookup = copy.deepcopy(self.runtime_smiles_lookup)

    def apply_results_to_state(
        self,
        state: 'AppState',
        run_result: Dict[str, Any],
        *,
        hydrate_runtime: bool = True,
    ) -> None:
        initial_node_ids = set(state.nodes)
        initial_layout_ready = bool(initial_node_ids) and any(
            abs(float(node.x)) > 1e-6 or abs(float(node.y)) > 1e-6
            for node in state.nodes.values()
        )
        runtime_ready = self._ensure_runtime_from_config(state) if hydrate_runtime else True
        mapping_path = self._result_file(run_result.get('mapping_path', ''))
        detailed_path = self._result_file(run_result.get('detailed_path', ''))
        detailed_latest_path = self._result_file(run_result.get('detailed_latest_path', ''))
        if (
            detailed_latest_path is None
            and 'detailed_latest_path' not in run_result
            and detailed_path is not None
        ):
            sibling_latest = detailed_path.parent / LATEST_DETAILED_RESULTS_FILENAME
            detailed_latest_path = sibling_latest if sibling_latest.is_file() else None
        using_latest_sidecar = detailed_latest_path is not None
        if detailed_latest_path is not None:
            detailed_path = detailed_latest_path
        support_records_path = self._result_file(run_result.get('support_records_path', ''))
        propagation_edges_path = self._result_file(run_result.get('propagation_edges_path', ''))

        if mapping_path is None:
            state.log('[WARN] enhanced_mapping_table.csv was not found; annotation results were not applied.')
            state.last_output_dir = str(run_result.get('output_dir', '') or '')
            return

        state.candidate_profiles_by_signal = {}
        state.support_records_by_signal = {}
        state.propagation_edges_by_signal = {}
        state.structure_meta_by_signal = {}
        state.candidate_meta_by_id = {}
        state.candidate_spectra_by_id = {}
        state.runtime_annotation_lookup = copy.deepcopy(self.runtime_annotation_lookup)
        state.runtime_smiles_lookup = copy.deepcopy(self.runtime_smiles_lookup)
        state.signal_alias_map = {}
        state.candidate_alias_map = {}
        strict_binding = self._strict_result_binding(state.project_config)
        for nid in state.nodes.keys():
            state.register_signal_alias(nid, self._signal_aliases(nid))

        mapping_df = self._canonicalize_feature_frame(
            pd.read_csv(mapping_path, dtype=object),
            'signal_id',
            context='Mapping result Feature IDs',
        )
        alias_map = self._node_alias_map(state, strict=strict_binding)
        numeric_map = self._node_numeric_map(state)
        node_to_annotation_id: Dict[str, str] = {}

        if not mapping_df.empty:
            for _, row in mapping_df.iterrows():
                raw_signal = row.get('signal_id', '')
                signal_id = self._resolve_signal_id(raw_signal, alias_map, strict=strict_binding, numeric_map=numeric_map)
                if signal_id not in state.nodes:
                    self._ensure_node_exists(state, signal_id, kind='unknown', annotation=str(raw_signal or signal_id))
                    alias_map = self._node_alias_map(state, strict=strict_binding)
                    numeric_map = self._node_numeric_map(state)
                node = state.nodes.get(signal_id)
                if node is None:
                    continue
                state.register_signal_alias(signal_id, self._signal_aliases(raw_signal, strict=strict_binding))
                annotation_primary_id = self._coalesce_text(
                    row.get('annotation_primary_id', ''),
                    row.get('annotation_internal_id', ''),
                    row.get('final_mapping_primary_id', ''),
                    row.get('final_mapping_internal_id', ''),
                )
                annotation_internal_id = self._clean_text(row.get('annotation_internal_id', '')) or annotation_primary_id
                annotation_pubchem_cid = self._clean_text(row.get('annotation_pubchem_cid', ''))
                annotation_inchikey = self._clean_text(row.get('annotation_inchikey', ''))
                annotation_inchikey14 = self._clean_text(row.get('annotation_inchikey14', ''))
                raw_meta = self._annotation_meta_for_keys(
                    annotation_primary_id,
                    annotation_inchikey,
                    annotation_inchikey14,
                    annotation_pubchem_cid,
                    annotation_internal_id,
                    row.get('annotation_display_name', ''),
                    row.get('annotation_name', ''),
                )
                annotation_name = self._coalesce_text(
                    row.get('annotation_display_name', ''),
                    row.get('annotation_name', ''),
                    row.get('final_mapping_display_name', ''),
                    row.get('final_mapping_name', ''),
                    raw_meta.get('compound_name', ''),
                    raw_meta.get('name', ''),
                    annotation_primary_id,
                    annotation_internal_id,
                    annotation_pubchem_cid,
                    default='Unassigned',
                )
                confidence = str(row.get('confidence_level', '') or '').lower()
                node.annotation = annotation_name
                node.confidence_level = confidence
                try:
                    node.score = float(row.get('final_score', node.score) or node.score)
                except Exception:
                    pass
                row_delta_rt = self._safe_float(row.get('delta_rt', None))
                row_ms1_ppm_diff = self._safe_float(row.get('ms1_ppm_diff', None))
                if row_delta_rt is not None:
                    node.delta_rt = row_delta_rt
                if row_ms1_ppm_diff is not None:
                    node.ms1_ppm_diff = row_ms1_ppm_diff
                if node.kind == 'seed':
                    node.status = 'confirmed'
                elif confidence in {'high', 'medium', 'low'}:
                    node.status = 'preliminary'
                else:
                    # Any row that made it into the mapping table is treated as an
                    # initial match in the UI, even when confidence text is absent.
                    node.status = 'preliminary'
                try:
                    node.formula = self._coalesce_text(
                        row.get('annotation_formula', ''),
                        row.get('final_mapping_formula', ''),
                        raw_meta.get('pubchem_formula', ''),
                        raw_meta.get('formula', ''),
                        node.formula,
                    )
                except Exception:
                    pass
                annotation_id = self._coalesce_text(annotation_primary_id, annotation_inchikey, annotation_inchikey14, annotation_internal_id, annotation_pubchem_cid)
                if annotation_id:
                    node_to_annotation_id[signal_id] = annotation_id
                source_seed_id = self._resolve_signal_id(row.get('source_seed_id', ''), alias_map, strict=strict_binding, numeric_map=numeric_map)
                if source_seed_id and source_seed_id in state.spectrum_library:
                    state.spectrum_library.setdefault(signal_id, {}).setdefault('seed', list(state.spectrum_library[source_seed_id].get('query', [])))
                meta = {
                    'primary_id': annotation_primary_id or annotation_internal_id or annotation_id,
                    'internal_id': annotation_internal_id or annotation_primary_id or annotation_id,
                    'inchikey': annotation_inchikey,
                    'inchikey14': annotation_inchikey14,
                    'pubchem_cid': annotation_pubchem_cid,
                    'display_name': annotation_name,
                    'name': annotation_name,
                    'title': self._coalesce_text(raw_meta.get('compound_name', ''), raw_meta.get('name', ''), annotation_name),
                    'smiles': self._coalesce_text(raw_meta.get('canonical_smiles', ''), raw_meta.get('isomeric_smiles', ''), raw_meta.get('smiles', '')),
                    'formula': self._coalesce_text(raw_meta.get('pubchem_formula', ''), raw_meta.get('formula', ''), node.formula),
                    'rt': self._first_float(
                        row.get('annotation_rt_used', None),
                        row.get('annotation_rt_calibrated', None),
                        row.get('annotation_rt', None),
                        row.get('candidate_rt_calibrated', None),
                        row.get('candidate_rt', None),
                        raw_meta.get('rt', None),
                    ),
                    'precursor_mz': self._safe_float(row.get('annotation_precursor_mz', None)),
                }
                self._register_candidate_meta(state, annotation_id or annotation_name, meta)

        if support_records_path is not None:
            support_df = pd.read_csv(support_records_path, dtype=object)
            target_col = self._first_existing_column(support_df, ['target_signal_id', 'unknown_id', 'signal_id'])
            if target_col:
                support_df = self._canonicalize_feature_frame(
                    support_df,
                    target_col,
                    context='Support-record Feature IDs',
                )
                for _, row in support_df.iterrows():
                    signal_id = self._resolve_signal_id(row.get(target_col, ''), alias_map, strict=strict_binding, numeric_map=numeric_map)
                    row_dict = row.fillna('').to_dict()
                    row_dict[target_col] = signal_id
                    row_dict['source_seed_id'] = self._resolve_signal_id(row_dict.get('source_seed_id', ''), alias_map, strict=strict_binding, numeric_map=numeric_map)
                    row_dict['bridge_id'] = self._resolve_signal_id(row_dict.get('bridge_id', ''), alias_map, strict=strict_binding, numeric_map=numeric_map)
                    state.support_records_by_signal.setdefault(signal_id, []).append(row_dict)

        propagation_result_edges: List[EdgeData] = []
        if propagation_edges_path is not None:
            prop_df = pd.read_csv(propagation_edges_path, dtype=object)
            target_col = self._first_existing_column(prop_df, ['target_signal_id', 'unknown_id', 'signal_id'])
            source_col = self._first_existing_column(prop_df, ['source_seed_id', 'source_signal_id', 'source'])
            if target_col and source_col:
                prop_df = self._canonicalize_feature_frame(
                    prop_df,
                    target_col,
                    context='Propagation target Feature IDs',
                )
                prop_df = self._canonicalize_feature_frame(
                    prop_df,
                    source_col,
                    context='Propagation source Feature IDs',
                )
                edge_idx = 1
                for _, row in prop_df.iterrows():
                    target_id = self._resolve_signal_id(row.get(target_col, ''), alias_map, strict=strict_binding, numeric_map=numeric_map)
                    source_id = self._resolve_signal_id(row.get(source_col, ''), alias_map, strict=strict_binding, numeric_map=numeric_map)
                    bridge_id = self._resolve_signal_id(row.get('bridge_id', ''), alias_map, strict=strict_binding, numeric_map=numeric_map)
                    mode = str(row.get('support_mode', '') or row.get('edge_type', '') or 'propagation')
                    score = float(row.get('edge_score_norm', row.get('final_score', 0.55)) or 0.55)
                    row_dict = row.fillna('').to_dict()
                    row_dict[target_col] = target_id
                    row_dict[source_col] = source_id
                    row_dict['bridge_id'] = bridge_id
                    state.propagation_edges_by_signal.setdefault(target_id, []).append(row_dict)

                    created_nodes = False
                    if source_id:
                        created_nodes = created_nodes or source_id not in state.nodes
                        self._ensure_node_exists(state, source_id, kind='seed', annotation=source_id)
                    if target_id:
                        created_nodes = created_nodes or target_id not in state.nodes
                        self._ensure_node_exists(state, target_id, kind='unknown', annotation=target_id)
                    if bridge_id:
                        created_nodes = created_nodes or bridge_id not in state.nodes
                        self._ensure_node_exists(state, bridge_id, kind='bridge', annotation=bridge_id)
                    if created_nodes:
                        alias_map = self._node_alias_map(state, strict=strict_binding)
                        numeric_map = self._node_numeric_map(state)

                    if source_id and target_id:
                        propagation_result_edges.append(EdgeData(edge_id=f'P{edge_idx}', source=source_id, target=target_id, similarity=max(0.01, min(1.0, score)), label=mode, matched=int(row.get('support_hop', 1) or 1)))
                        edge_idx += 1
                    if bridge_id and source_id:
                        propagation_result_edges.append(EdgeData(edge_id=f'P{edge_idx}', source=source_id, target=bridge_id, similarity=max(0.01, min(1.0, score * 0.85)), label='bridge', matched=1))
                        edge_idx += 1
                    if bridge_id and target_id:
                        propagation_result_edges.append(EdgeData(edge_id=f'P{edge_idx}', source=bridge_id, target=target_id, similarity=max(0.01, min(1.0, score * 0.85)), label='bridge', matched=1))
                        edge_idx += 1
        state.replace_result_edges(propagation_result_edges, layer='propagation')

        if detailed_path is not None:
            detailed_df, signal_col, streamed_detailed = self._read_detailed_results_frame(
                detailed_path,
                require_latest_only=using_latest_sidecar,
            )
            if using_latest_sidecar:
                state.log(f'[INFO] Loaded latest-candidate sidecar: {detailed_path.name}.')
            elif streamed_detailed:
                state.log('[INFO] Reduced the all-iterations candidate table with bounded-memory streaming.')
            if signal_col:
                detailed_df['_resolved_signal_id'] = detailed_df[signal_col].map(
                    lambda v: self._resolve_signal_id(v, alias_map, strict=strict_binding, numeric_map=numeric_map)
                )
                sort_cols = [c for c in ['iteration', 'rank', 'final_score', 'ms2_score'] if c in detailed_df.columns]
                if sort_cols:
                    ascending = [False if c == 'iteration' else (True if c == 'rank' else False) for c in sort_cols]
                    detailed_df = detailed_df.sort_values(sort_cols, ascending=ascending, kind='mergesort')

                for signal_id, group_all in detailed_df.groupby('_resolved_signal_id', sort=False):
                    signal_id = str(signal_id)
                    if signal_id not in state.nodes:
                        self._ensure_node_exists(state, signal_id, kind='unknown', annotation=signal_id)
                        alias_map = self._node_alias_map(state, strict=strict_binding)
                        numeric_map = self._node_numeric_map(state)
                    active_node = state.nodes.get(signal_id)
                    query = self._normalize_profile_peaks(
                        list(
                            state.spectrum_library.get(
                                signal_id,
                                state.spectrum_library.get(DEFAULT_SPECTRUM_KEY, {}),
                            ).get('query', [])
                        )
                    )
                    if not query:
                        query = self._normalize_profile_peaks(self.runtime_query_spectra.get(signal_id, []))

                    group = group_all.copy()

                    candidate_name_col = self._first_existing_column(group, ['candidate_display_name', 'annotation_display_name', 'final_mapping_display_name', 'candidate_name', 'annotation_name', 'final_mapping_name', 'annotation_title']) or 'candidate_name'
                    internal_col = self._first_existing_column(group, ['candidate_primary_id', 'annotation_primary_id', 'final_mapping_primary_id', 'candidate_internal_id', 'annotation_internal_id', 'final_mapping_internal_id']) or 'candidate_internal_id'
                    pubchem_col = self._first_existing_column(group, ['candidate_pubchem_cid', 'annotation_pubchem_cid', 'final_mapping_pubchem_cid']) or 'candidate_pubchem_cid'
                    ik_full_col = self._first_existing_column(group, ['candidate_inchikey', 'annotation_inchikey', 'final_mapping_inchikey'])
                    ik_col = self._first_existing_column(group, ['candidate_inchikey14', 'annotation_inchikey14', 'final_mapping_inchikey14']) or 'candidate_inchikey14'
                    smiles_col = self._first_existing_column(
                        group,
                        [
                            'candidate_canonical_smiles',
                            'candidate_smiles',
                            'annotation_canonical_smiles',
                            'annotation_smiles',
                            'final_mapping_canonical_smiles',
                            'final_mapping_smiles',
                            'canonical_smiles',
                            'isomeric_smiles',
                        ],
                    )
                    formula_col = self._first_existing_column(group, ['candidate_formula', 'annotation_formula', 'final_mapping_formula', 'formula'])
                    rt_col = self._first_existing_column(group, ['annotation_rt_used', 'candidate_rt_calibrated', 'annotation_rt_calibrated', 'candidate_rt', 'annotation_rt', 'candidate_rt_raw', 'predicted_rt', 'rt'])
                    precursor_col = self._first_existing_column(group, ['candidate_precursor_mz', 'predicted_precursor_mz', 'precursor_mz'])

                    seen_row_keys: set[tuple[str, int, str, str]] = set()
                    profiles: List[Dict[str, Any]] = []
                    for row_idx, (_, row) in enumerate(group.iterrows(), 1):
                        raw_meta = self._annotation_meta_for_keys(
                            row.get(internal_col, ''),
                            row.get(ik_full_col, '') if ik_full_col else '',
                            row.get(pubchem_col, ''),
                            row.get(ik_col, ''),
                            row.get(candidate_name_col, ''),
                            row.get('annotation_display_name', ''),
                            row.get('final_mapping_display_name', ''),
                            row.get('final_mapping_name', ''),
                        )
                        candidate_internal_id = self._coalesce_text(row.get(internal_col, ''), raw_meta.get('internal_id', ''))
                        candidate_inchikey = self._coalesce_text(row.get(ik_full_col, '') if ik_full_col else '', raw_meta.get('inchikey', ''))
                        candidate_inchikey14 = self._coalesce_text(row.get(ik_col, ''), raw_meta.get('inchikey14', ''))
                        candidate_pubchem_cid = self._coalesce_text(row.get(pubchem_col, ''), raw_meta.get('pubchem_cid', ''))
                        candidate_title = self._coalesce_text(raw_meta.get('compound_name', ''), raw_meta.get('name', ''))
                        candidate_name = self._coalesce_text(
                            row.get(candidate_name_col, ''),
                            row.get('annotation_display_name', ''),
                            row.get('final_mapping_display_name', ''),
                            row.get('final_mapping_name', ''),
                            candidate_title,
                            candidate_internal_id,
                            candidate_pubchem_cid,
                        )
                        candidate_meta = {
                            'internal_id': candidate_internal_id,
                            'primary_id': candidate_internal_id,
                            'inchikey': candidate_inchikey,
                            'inchikey14': candidate_inchikey14,
                            'pubchem_cid': candidate_pubchem_cid,
                            'display_name': candidate_name,
                            'name': candidate_name,
                            'title': candidate_title or candidate_name,
                            'smiles': self._coalesce_text(
                                row.get(smiles_col, '') if smiles_col else '',
                                raw_meta.get('canonical_smiles', ''),
                                raw_meta.get('isomeric_smiles', ''),
                                raw_meta.get('smiles', ''),
                                self._best_smiles_for_candidate(
                                    row.get(ik_full_col, '') if ik_full_col else '',
                                    row.get(ik_col, ''),
                                    row.get(pubchem_col, ''),
                                    row.get(internal_col, ''),
                                    raw_meta.get('inchikey', ''),
                                    raw_meta.get('inchikey14', ''),
                                    raw_meta.get('pubchem_cid', ''),
                                    raw_meta.get('internal_id', ''),
                                    candidate_name,
                                ),
                            ),
                            'formula': self._coalesce_text(
                                row.get(formula_col, '') if formula_col else '',
                                raw_meta.get('pubchem_formula', ''),
                                raw_meta.get('formula', ''),
                            ),
                            'rt': self._first_float(
                                row.get(rt_col, None) if rt_col else None,
                                raw_meta.get('rt', None),
                            ),
                            'precursor_mz': self._first_float(
                                row.get(precursor_col, None) if precursor_col else None,
                                raw_meta.get('precursor_mz', None),
                            ),
                        }
                        candidate_id = self._coalesce_text(
                            candidate_meta['primary_id'],
                            candidate_meta['inchikey'],
                            candidate_meta['inchikey14'],
                            candidate_meta['pubchem_cid'],
                            candidate_meta['internal_id'],
                            candidate_meta.get('title', ''),
                            candidate_meta['name'],
                            default=f'{signal_id}__rank{row.get("rank", row_idx)}',
                        )
                        canonical_candidate_id = self._register_candidate_meta(state, candidate_id, candidate_meta)
                        source_seed_id = self._resolve_signal_id(row.get('source_seed_id', ''), alias_map, strict=strict_binding, numeric_map=numeric_map)
                        row_key = (
                            canonical_candidate_id,
                            int(row.get('rank', row_idx) or row_idx),
                            str(source_seed_id or ''),
                            str(row.get('iteration', '')),
                        )
                        if row_key in seen_row_keys:
                            continue
                        seen_row_keys.add(row_key)

                        simulated = self._library_peaks_for_keys(
                            canonical_candidate_id,
                            candidate_meta.get('primary_id', ''),
                            candidate_meta.get('pubchem_cid', ''),
                            candidate_meta.get('internal_id', ''),
                            candidate_meta.get('inchikey', ''),
                            candidate_meta.get('inchikey14', ''),
                            candidate_meta.get('title', ''),
                            candidate_meta.get('name', ''),
                        )
                        seed_spec = self._normalize_profile_peaks(
                            list(
                                state.spectrum_library.get(
                                    source_seed_id,
                                    state.spectrum_library.get(
                                        signal_id,
                                        state.spectrum_library.get(DEFAULT_SPECTRUM_KEY, {}),
                                    ),
                                ).get('query', [])
                            )
                        )
                        if not seed_spec:
                            seed_spec = self._normalize_profile_peaks(self.runtime_query_spectra.get(source_seed_id, []))
                        support_trace = self._canonicalize_result_feature_references(
                            self._safe_json_loads(row.get('candidate_support_trace_json', '[]'), []),
                            alias_map,
                            strict=strict_binding,
                            numeric_map=numeric_map,
                            context='Detailed-result candidate support trace',
                        )
                        winning_support = self._canonicalize_result_feature_references(
                            self._safe_json_loads(row.get('winning_support_records_json', '[]'), []),
                            alias_map,
                            strict=strict_binding,
                            numeric_map=numeric_map,
                            context='Detailed-result winning support records',
                        )
                        support_modes_all = self._safe_json_loads(row.get('support_modes_all_json', '[]'), [])
                        support_collections = self._canonicalize_result_feature_references(
                            {
                                'support_seed_ids_all': self._safe_json_loads(row.get('support_seed_ids_all_json', '[]'), []),
                                'support_bridges_all': self._safe_json_loads(row.get('support_bridges_all_json', '[]'), []),
                            },
                            alias_map,
                            strict=strict_binding,
                            numeric_map=numeric_map,
                            context='Detailed-result support collections',
                        )
                        support_seed_ids_all = support_collections['support_seed_ids_all']
                        support_bridges_all = support_collections['support_bridges_all']
                        raw_row = self._canonicalize_result_feature_references(
                            row.fillna('').to_dict(),
                            alias_map,
                            strict=strict_binding,
                            numeric_map=numeric_map,
                            context='Detailed-result raw row',
                        )
                        nam_fallback_seed_ids = self._canonicalize_result_feature_references(
                            {'nam_fallback_seed_ids': row.get('nam_fallback_seed_ids', '')},
                            alias_map,
                            strict=strict_binding,
                            numeric_map=numeric_map,
                            context='Detailed-result NAM fallback',
                        )['nam_fallback_seed_ids']
                        seed_name = ''
                        seed_smiles = ''
                        seed_precursor = None
                        seed_rt = None
                        if source_seed_id:
                            seed_row = self.runtime_seed_rows.get(source_seed_id, {})
                            seed_name = str(seed_row.get('compound_name') or source_seed_id)
                            seed_smiles = self._best_smiles_for_candidate(seed_row.get('inchikey14', ''), seed_row.get('PubChem CID', ''), source_seed_id)
                            if source_seed_id in state.nodes:
                                seed_precursor = state.nodes[source_seed_id].mz
                                seed_rt = state.nodes[source_seed_id].rt
                        provenance_lines = [
                            f"Candidate: {candidate_meta.get('name', '--') or '--'}",
                            f"Rank: {int(row.get('rank', len(profiles) + 1) or len(profiles) + 1)}",
                            f"Support mode: {row.get('support_mode', '') or 'N/A'}",
                            f"Support hop: {row.get('support_hop', '')}",
                            f"Source seed: {source_seed_id or 'N/A'}",
                            f"Seed iteration/depth: {row.get('source_seed_iteration', '')} / {row.get('source_seed_depth', '')}",
                            f"Bridge: {self._resolve_signal_id(row.get('bridge_id', ''), alias_map, strict=strict_binding, numeric_map=numeric_map) or '—'}",
                            f"Pathway distance: {row.get('pathway_distance', '') or 'N/A'}",
                            f"Propagation depth: {row.get('propagation_depth', '')}",
                            f"Winning support count: {row.get('winning_support_count', '')}",
                        ]
                        profile = {
                            'rank': int(row.get('rank', len(profiles) + 1) or len(profiles) + 1),
                            'candidate_id': canonical_candidate_id,
                            'cid': candidate_meta.get('pubchem_cid') or candidate_meta.get('primary_id') or candidate_meta.get('internal_id') or canonical_candidate_id,
                            'primary_id': candidate_meta.get('primary_id', ''),
                            'name': candidate_meta.get('title') or candidate_meta.get('name') or canonical_candidate_id,
                            'display_name': candidate_meta.get('display_name', '') or candidate_meta.get('title') or candidate_meta.get('name') or canonical_candidate_id,
                            'title': candidate_meta.get('title') or candidate_meta.get('name') or canonical_candidate_id,
                            'final_score': float(row.get('final_score', 0.0) or 0.0),
                            'ms1': float(row.get('ms1_score', 0.0) or 0.0),
                            'ms2': float(row.get('ms2_score', 0.0) or 0.0),
                            'rt': float(row.get('rt_score', 0.0) or 0.0),
                            'neighbor': float(row.get('neighbor_score', 0.0) or 0.0),
                            'cosine': float(row.get('ms2_score', row.get('final_score', 0.0)) or 0.0),
                            'query': query,
                            'simulated': simulated,
                            'predicted': simulated,
                            'seed': seed_spec,
                            'smiles': candidate_meta.get('smiles', ''),
                            'formula': candidate_meta.get('formula', ''),
                            'inchikey': candidate_meta.get('inchikey', ''),
                            'inchikey14': candidate_meta.get('inchikey14', ''),
                            'internal_id': candidate_meta.get('internal_id', ''),
                            'support_mode': str(row.get('support_mode', '') or ''),
                            'support_hop': int(row.get('support_hop', 0) or 0),
                            'source_seed_id': source_seed_id,
                            'seed_name': seed_name,
                            'seed_smiles': seed_smiles,
                            'seed_precursor_mz': seed_precursor,
                            'seed_rt': seed_rt,
                            'candidate_rt_raw': self._safe_float(row.get('candidate_rt_raw', None)),
                            'candidate_rt': candidate_meta.get('rt', None),
                            'candidate_rt_calibrated': self._first_float(row.get('candidate_rt_calibrated', None), row.get('annotation_rt_used', None), candidate_meta.get('rt', None)),
                            'predicted_precursor_mz': candidate_meta.get('precursor_mz', None),
                            'query_precursor_mz': active_node.mz if active_node is not None else None,
                            'query_rt': active_node.rt if active_node is not None else None,
                            'delta_rt_raw': self._safe_float(row.get('delta_rt_raw', None)),
                            'delta_rt': self._safe_float(row.get('delta_rt', None)),
                            'abs_delta_rt': self._safe_float(row.get('abs_delta_rt', None)),
                            'rt_gate_status': self._coalesce_text(row.get('rt_gate_status', ''), default=''),
                            'rt_gate_factor': self._safe_float(row.get('rt_gate_factor', None)),
                            'rt_confidence_cap': self._coalesce_text(row.get('rt_confidence_cap', ''), default=''),
                            'ms1_ppm_diff': self._safe_float(row.get('ms1_ppm_diff', None)),
                            'ms1_mass_accuracy_score': self._safe_float(row.get('ms1_mass_accuracy_score', None)),
                            'adduct_prior': self._safe_float(row.get('adduct_prior', None)),
                            'adduct_prior_used_in_ms1': self._safe_bool(row.get('adduct_prior_used_in_ms1', False)),
                            'base_final_score': self._safe_float(row.get('base_final_score', None)),
                            'local_evidence_score': self._safe_float(row.get('local_evidence_score', None)),
                            'rerank_score': self._safe_float(row.get('rerank_score', None)),
                            'rerank_model_id': self._coalesce_text(row.get('rerank_model_id', ''), default=''),
                            'candidate_source_type': self._coalesce_text(row.get('candidate_source_type', ''), default=''),
                            'candidate_graph_degree': int(self._safe_float(row.get('candidate_graph_degree', 0)) or 0),
                            'candidate_degree_percentile': self._safe_float(row.get('candidate_degree_percentile', None)),
                            'hub_penalty': self._safe_float(row.get('hub_penalty', None)),
                            'hub_status': self._coalesce_text(row.get('hub_status', ''), default=''),
                            'seed_support_raw': self._safe_float(row.get('seed_support_raw', None)),
                            'seed_support_score': self._safe_float(row.get('seed_support_score', None)),
                            'downstream_reach_count': int(self._safe_float(row.get('downstream_reach_count', 0)) or 0),
                            'downstream_reach_weighted_count': self._safe_float(row.get('downstream_reach_weighted_count', None)),
                            'downstream_reach_score': self._safe_float(row.get('downstream_reach_score', None)),
                            'network_advantage_score': self._safe_float(row.get('network_advantage_score', None)),
                            'network_advantage_margin': self._safe_float(row.get('network_advantage_margin', None)),
                            'final_score_margin': self._safe_float(row.get('final_score_margin', None)),
                            'nam_gate_passed': self._safe_bool(row.get('nam_gate_passed', False)),
                            'auto_accept_path': self._coalesce_text(row.get('auto_accept_path', ''), default=''),
                            'auto_accept_reason': self._coalesce_text(row.get('auto_accept_reason', ''), default=''),
                            'nam_fallback_seed_count': int(self._safe_float(row.get('nam_fallback_seed_count', 0)) or 0),
                            'nam_fallback_seed_ids': nam_fallback_seed_ids,
                            'nam_support_fallback_used': self._safe_bool(row.get('nam_support_fallback_used', False)),
                            'neighbor_fusion_policy': self._coalesce_text(row.get('neighbor_fusion_policy', ''), default=''),
                            'neighbor_score_raw': self._safe_float(row.get('neighbor_score_raw', None)),
                            'neighbor_score_direct': self._safe_float(row.get('neighbor_score_direct', None)),
                            'neighbor_score_frontier': self._safe_float(row.get('neighbor_score_frontier', None)),
                            'neighbor_frontier_supplement': self._safe_float(row.get('neighbor_frontier_supplement', None)),
                            'signal_id': signal_id,
                            'provenance': '\n'.join(provenance_lines),
                            'winning_support_records': winning_support,
                            'candidate_support_trace': support_trace,
                            'support_seed_ids_all': support_seed_ids_all,
                            'support_bridges_all': support_bridges_all,
                            'support_modes_all': support_modes_all,
                            'raw_row': raw_row,
                        }
                        if profile['delta_rt'] is None:
                            query_rt = self._safe_float(profile.get('query_rt', None))
                            candidate_rt = self._safe_float(profile.get('candidate_rt', None))
                            if query_rt is not None and candidate_rt is not None:
                                profile['delta_rt'] = query_rt - candidate_rt
                        if profile['ms1_ppm_diff'] is None:
                            profile['ms1_ppm_diff'] = self._signed_ppm_diff(
                                profile.get('query_precursor_mz', None),
                                profile.get('predicted_precursor_mz', None),
                            )
                        profiles.append(profile)
                        state.candidate_spectra_by_id[canonical_candidate_id] = {
                            'predicted': simulated,
                            'query': query,
                            'seed': seed_spec,
                            'candidate_rt': self._first_float(candidate_meta.get('rt', None), row.get('annotation_rt_used', None)),
                            'predicted_precursor_mz': candidate_meta.get('precursor_mz', None),
                        }
                    profiles.sort(key=lambda x: (x.get('rank', 999999), -float(x.get('final_score', 0.0)), -float(x.get('ms2', 0.0))))
                    state.candidate_profiles_by_signal[signal_id] = profiles
                    if profiles and signal_id in state.nodes:
                        best_profile = profiles[0]
                        best_delta_rt = self._safe_float(best_profile.get('delta_rt', None))
                        best_ms1_ppm_diff = self._safe_float(best_profile.get('ms1_ppm_diff', None))
                        if best_delta_rt is not None:
                            state.nodes[signal_id].delta_rt = best_delta_rt
                        if best_ms1_ppm_diff is not None:
                            state.nodes[signal_id].ms1_ppm_diff = best_ms1_ppm_diff
        self._refresh_existing_candidate_data(state)
        # update spectrum library from best candidates
        for signal_id, profiles in state.candidate_profiles_by_signal.items():
            if not profiles:
                continue
            state.spectrum_library.setdefault(signal_id, _empty_spectrum_bundle())
            state.spectrum_library[signal_id]['query'] = profiles[0].get('query', state.spectrum_library[signal_id]['query'])
            state.spectrum_library[signal_id]['simulated'] = profiles[0].get('simulated', state.spectrum_library[signal_id]['simulated'])
            state.spectrum_library[signal_id]['seed'] = profiles[0].get('seed', state.spectrum_library[signal_id]['seed'])
        for signal_id in state.nodes.keys():
            state.spectrum_library.setdefault(signal_id, _empty_spectrum_bundle())

        state.last_output_dir = str(run_result.get('output_dir', '') or '')
        state.feature_id_policy = FEATURE_ID_POLICY
        state.runtime_smiles_lookup = copy.deepcopy(self.runtime_smiles_lookup)
        state.runtime_annotation_lookup = copy.deepcopy(self.runtime_annotation_lookup)
        state.validate_feature_id_contract()
        if set(state.nodes) != initial_node_ids and not initial_layout_ready:
            state.apply_layout(state.layout_name)
        summary = run_result.get('summary', {}) or {}
        pipeline_info = summary.get('pipeline_info', {}) if isinstance(summary, dict) else {}
        total_annotations = pipeline_info.get('total_annotations', mapping_df['signal_id'].nunique() if 'signal_id' in mapping_df.columns else len(state.candidate_profiles_by_signal))
        total_iterations = pipeline_info.get('total_iterations', '')
        state.log(f'[ACTION] Applied backend results for {total_annotations} features across {total_iterations} iterations, including candidate and provenance evidence.')
        if not hydrate_runtime:
            state.log('[INFO] Loaded self-describing result tables without scanning the full spectral library; missing reference spectra remain empty.')
        elif not runtime_ready:
            state.log('[WARN] Runtime library hydration was incomplete; some structures, spectra, or provenance evidence may be unavailable.')


# ---- helpers for CLI json serialization ----
def to_jsonable(obj: Any) -> Any:
    if is_dataclass(obj):
        return asdict(obj)
    if isinstance(obj, dict):
        return {str(k): to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, set)):
        return [to_jsonable(v) for v in obj]
    return obj
