from __future__ import annotations

import copy
import json
import math
from collections import defaultdict, deque
from dataclasses import asdict
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Set, Tuple

import networkx as nx

from .backend_contract import (
    BACKEND_CONTRACT_VERSION,
    PROJECT_CONFIG_SCHEMA_VERSION,
    RESULT_CONTRACT_VERSION,
    build_default_project_config,
)
from .relational_profile import (
    RELATIONAL_PROFILE_ID,
    apply_locked_relational_profile,
)
from .feature_ids import (
    DEFAULT_SPECTRUM_KEY,
    FEATURE_ID_POLICY,
    FeatureIdError,
    build_feature_id_remap,
    migrate_feature_id,
    migrate_feature_keyed_mapping,
    optional_migrate_feature_id,
    optional_require_feature_id,
    replace_legacy_feature_id_tokens,
    require_feature_id,
    try_migrate_feature_id,
)
from .models.network_models import EdgeData, INITIAL_EDGES, INITIAL_NODES, NodeData, SPECTRUM_LIBRARY
from .utils import next_status


_LEGACY_PROJECT_CONFIG_V1: Dict[str, Any] = {
    'MGF_PATH': '',
    'SEED_PATH': '',
    'PUBCHEM_MAP_PATH': '',
    'PMD_DB_DIR': '',
    'PMD_COMPOUND_ID_MAP_PATH': '',
    'NETWORK_PATH': '',
    'GENERATED_NETWORK_PATH': '',
    'RESOLVED_NETWORK_PATH': '',
    'PATHWAY_PATH': '',
    'MSP_PATH': '',
    'FLASH_INDEX_PATH': '',
    'FLASH_METADATA_HDF5_PATH': '',
    'FLASH_GROUP_INDEX_PATH': '',
    'OUTPUT_DIR': 'results_gui_run',
    'USE_FLASH_HDF5_LIBRARY': False,
    'PATHWAY_MAX_DISTANCE': 1,
    'PATHWAY_EXPANSION_MAX_INTERMEDIATE_DEGREE': 0,
    'PATHWAY_MAX_CANDIDATES_PER_SEED': 0,
    'MAX_ITERATIONS': 4,
    'AUTO_ACCEPT_SCORE_THRESHOLD': 0.50,
    'AUTO_ACCEPT_SCORE_MARGIN': 0.08,
    'AUTO_ACCEPT_MARGIN_GROUP_BY': 'compound_id',
    'AUTO_ACCEPT_DYNAMIC_MARGIN_MODE': 'source_evidence',
    'AUTO_ACCEPT_EVIDENCE_POLICY': 'direct_or_prpn_supported',
    'AUTO_ACCEPT_REQUIRE_UNPRUNED_TOP1': True,
    'AUTO_ACCEPT_STRONG_EVIDENCE_MARGIN': 0.02,
    'AUTO_ACCEPT_DEFAULT_MARGIN': 0.03,
    'AUTO_ACCEPT_GENERATED_CANDIDATE_MARGIN': 0.05,
    'AUTO_ACCEPT_STRONG_RT_ABS_DELTA': 1.0,
    'AUTO_ACCEPT_STRONG_MS2_SCORE': 0.50,
    'AUTO_ACCEPT_MIN_MS2_SCORE': 0.50,
    'NAM_ENABLED': True,
    'NAM_APPLY_MODE': 'tie_break_only',
    'AUTO_ACCEPT_CLEAR_FINAL_MARGIN': 0.08,
    'AUTO_ACCEPT_NEAR_TIE_MIN_MARGIN': 0.02,
    'NAM_MARGIN_THRESHOLD': 0.15,
    'NAM_MIN_FINAL_SCORE': 0.50,
    'NAM_MIN_MS2_SCORE': 0.50,
    'NAM_MIN_MS1_SCORE': 1e-6,
    'NAM_MIN_RT_SCORE': 0.10,
    'NAM_REQUIRE_DIRECT_SUPPORT': True,
    'NAM_REQUIRE_DIRECT_SUPPORT_FOR_TIEBREAK': True,
    'NAM_REQUIRE_DIRECT_SUPPORT_FOR_CLEAR_MARGIN': False,
    'NAM_ALLOW_PRPN_SUPPORTED_FOR_TIEBREAK': True,
    'NAM_ALLOW_FRONTIER_ONLY': False,
    'NAM_MIN_ROOT_SEED_COUNT': 2,
    'NAM_ALLOW_FLASH_ONLY': False,
    'NAM_ALLOW_MS1_FALLBACK_ONLY': False,
    'NAM_USE_ASSOCIATED_SEED_FALLBACK_FOR_GATE': False,
    'NAM_LOOKAHEAD_ENABLED': True,
    'NAM_LOOKAHEAD_MAX_DEPTH': 2,
    'NAM_LOOKAHEAD_EVALUATE_TOPN': 5,
    'NAM_LOOKAHEAD_DEPTH_DECAY': 0.5,
    'NAM_LOOKAHEAD_MIN_DOWNSTREAM_FINAL': 0.25,
    'NAM_LOOKAHEAD_MIN_DOWNSTREAM_MS2': 0.25,
    'NAM_LOOKAHEAD_MAX_UNKNOWN_CAP': 50,
    'NAM_HUB_PENALTY_ENABLED': True,
    'NAM_HUB_DEGREE_PERCENTILE': 95.0,
    'NAM_HUB_HARD_BLOCK_PERCENTILE': 99.0,
    'NAM_HUB_PENALTY_WEIGHT': 0.25,
    'NAM_BLOCK_ISOMERIC_AMBIGUITY': True,
    'NAM_ISOMER_FINAL_MARGIN_MAX': 0.03,
    'NAM_ISOMER_MS2_MARGIN_MAX': 0.05,
    'NAM_STRUCTURE_SIMILARITY_THRESHOLD': 0.85,
    'NAM_AMBIGUITY_MASS_DIFF_DA': 0.01,
    'MIN_NEW_EFFECTIVE_ANNOTATIONS': 1,
    'MIN_SCORE_THRESHOLD': 0.05,
    'NUM_PROCESSES': 4,
    'PARALLEL_BACKEND': 'processes',
    'TOP_N_RESULTS': 50,
    'FUSION_MODE': 'linear',
    'MS1_WEIGHT': 0.25,
    'MS2_WEIGHT': 0.55,
    'RT_WEIGHT': 0.10,
    'NEIGHBOR_WEIGHT': 0.10,
    'LOCAL_EVIDENCE_ENABLED': True,
    'LOCAL_MS1_WEIGHT': 0.25,
    'LOCAL_MS2_WEIGHT': 0.60,
    'LOCAL_RT_WEIGHT': 0.15,
    'LOCAL_EVIDENCE_MIN_SCORE': 0.50,
    'MS1_SCORE_MODE': 'gaussian',
    'MS2_SCORE_MODE': 'msdial-like',
    'MS2_WDP_MZ_POWER': 1.0,
    'MS2_WDP_INTENSITY_POWER': 0.5,
    'MS2_WDP_MATCHED_PEAK_PENALTY_N': 5,
    'MS2_WDP_MIN_RELATIVE_INTENSITY': 0.0,
    'MS2_WDP_TOP_N_PEAKS': 0,
    'MS2_WDP_TOLERANCE_PPM': 0.0,
    'RT_SCORE_MODE': 'gaussian',
    'MULTI_CE_AGGREGATION_MODE': 'noisy_or',
    'MULTI_CE_COVERAGE_WEIGHT': 0.0,
    'MULTI_CE_MIN_ACTIVE_FRACTION': 0.0,
    'MULTI_CE_MIN_ACTIVE_COUNT': 1,
    'NEIGHBOR_EVIDENCE_FUSION_POLICY': 'default',
    'NEIGHBOR_FRONTIER_SUPPLEMENT_CAP': 0.05,
    'NEIGHBOR_FRONTIER_NO_DIRECT_CAP': 0.0,
    'RT_UNCERTAINTY_CAP_ENABLED': True,
    'RT_UNCERTAINTY_CAP_MODE': 'dominant_top',
    'RT_UNCERTAINTY_CAP_VALUE': 0.70,
    'RT_DOMINANT_ADVANTAGE': 0.30,
    'RT_DOMINANT_MS2_ADVANTAGE_MAX': 0.05,
    'RT_UNCERTAINTY_REQUIRE_NO_DIRECT': True,
    'RT_UNCERTAINTY_WEAK_MS2_THRESHOLD': 0.50,
    'RERANKER_ENABLED': False,
    'RERANKER_MODEL_PATH': '',
    'RERANKER_APPLY_MODE': 'rank_only',
    'RERANKER_BLEND_WEIGHT': 0.50,
    'RERANKER_GROUP_BY': 'compound_id',
    'RERANKER_FAIL_OPEN': True,
    'RERANKER_AUTO_ACCEPT_MIN_SCORE': 0.0,
    'BACKEND_PYTHON': '',
    'NETWORK_BUILDER_SCRIPT': '',
    'NETWORK_BUILDER_MIN_DP': 0.50,
    'NETWORK_BUILDER_MIN_MATCHED_PEAKS': 1,
    'NETWORK_BUILDER_FRAG_TOL': 0.01,
    'NETWORK_BUILDER_TOPK_PER_SPECTRUM': 0,
    'NETWORK_DISPLAY_TOPK_PER_NODE': 6,
    'SHOW_CROSS_CLUSTER_BRIDGES': False,
    'STRICT_RESULT_BINDING': True,
    'DEMO_MODE': False,
}

# Algorithm defaults now come from the packaged backend Config source.  Keeping
# the v1 snapshot above documents old projects, while preventing those values
# from silently overriding the current qualitative workflow for new projects.
DEFAULT_PROJECT_CONFIG: Dict[str, Any] = build_default_project_config()

PROJECT_CONFIG_KEY_ALIASES: Dict[str, str] = {
    'PATHWAY_SEARCH_DEPTH': 'PATHWAY_MAX_DISTANCE',
    'AUTO_ANNOTATION_THRESHOLD': 'AUTO_ACCEPT_SCORE_THRESHOLD',
    'MIN_NEW_ANNOTATIONS': 'MIN_NEW_EFFECTIVE_ANNOTATIONS',
    'FLASH_REQUIRE_PATHWAY_INTERSECTION': 'FLASH_REQUIRE_PATHWAY_OVERLAP',
    'FLASH_ALLOW_NO_PATHWAY_CANDIDATES': 'FLASH_ALLOW_LIBRARY_ONLY_FALLBACK',
}


def normalize_project_config(config: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    incoming = dict(config or {})
    profile_migrated = bool(incoming) and (
        str(incoming.get('RELATIONAL_PROFILE_ID') or '') != RELATIONAL_PROFILE_ID
    )
    for legacy_key, canonical_key in PROJECT_CONFIG_KEY_ALIASES.items():
        if canonical_key not in incoming and legacy_key in incoming:
            incoming[canonical_key] = incoming[legacy_key]

    normalized = dict(DEFAULT_PROJECT_CONFIG)
    for key, value in incoming.items():
        if key in PROJECT_CONFIG_KEY_ALIASES:
            continue
        normalized[key] = value
    normalized = apply_locked_relational_profile(normalized)
    normalized['PROJECT_CONFIG_SCHEMA_VERSION'] = PROJECT_CONFIG_SCHEMA_VERSION
    normalized['BACKEND_CONTRACT_VERSION'] = BACKEND_CONTRACT_VERSION
    normalized['RESULT_CONTRACT_VERSION'] = RESULT_CONTRACT_VERSION
    if profile_migrated and (
        bool(normalized.get('ABUNDANCE_NETWORK_ENABLED'))
        or bool(str(normalized.get('GENERATED_ABUNDANCE_NETWORK_PATH') or '').strip())
    ):
        for key in (
            'GENERATED_NETWORK_PATH',
            'GENERATED_ABUNDANCE_NETWORK_PATH',
            'RESOLVED_NETWORK_PATH',
            'RELATIONAL_RUN_MANIFEST_PATH',
            'NETWORK_BUILD_MANIFEST_PATH',
            'NETWORK_BUILD_INPUT_SIGNATURE',
        ):
            normalized[key] = ''
    return normalized


DEFAULT_LAYOUT_NAME = 'Cytoscape'
LAYOUT_NAMES = (DEFAULT_LAYOUT_NAME, 'Force-directed', 'Circular', 'Hierarchical', 'Clustered')


def normalize_layout_name(value: Any) -> str:
    """Return the canonical English layout name, including for legacy projects."""
    text = str(value or '').strip()
    normalized = text.lower().replace('_', '-').replace(' ', '-')
    aliases = {
        'gnps': DEFAULT_LAYOUT_NAME,
        'gnps-style': DEFAULT_LAYOUT_NAME,
        'gnps-families': DEFAULT_LAYOUT_NAME,
        'spectral-families': DEFAULT_LAYOUT_NAME,
        'molecular-families': DEFAULT_LAYOUT_NAME,
        'molecular-family': DEFAULT_LAYOUT_NAME,
        'cytoscape': DEFAULT_LAYOUT_NAME,
        'cytoscape-layout': DEFAULT_LAYOUT_NAME,
        'force': 'Force-directed',
        'force-directed': 'Force-directed',
        'spring': 'Force-directed',
        '力导向': 'Force-directed',
        'circular': 'Circular',
        'circle': 'Circular',
        '圆形': 'Circular',
        'hierarchical': 'Hierarchical',
        'hierarchy': 'Hierarchical',
        '层次': 'Hierarchical',
        'clustered': 'Clustered',
        'cluster': 'Clustered',
        '聚类': 'Clustered',
    }
    if text in aliases:
        return aliases[text]
    if normalized in aliases:
        return aliases[normalized]
    # Unknown and mojibake values from early project files are folded into the
    # current default instead of becoming an invalid UI option.
    return DEFAULT_LAYOUT_NAME


EMPTY_SPECTRUM_LIBRARY: Dict[str, Dict[str, List[Tuple[float, float]]]] = {
    DEFAULT_SPECTRUM_KEY: {'query': [], 'simulated': [], 'seed': []}
}

_FEATURE_REFERENCE_FIELDS = {
    'feature_id',
    'feature_id_a',
    'feature_id_b',
    'signal_id',
    'signal_a',
    'signal_b',
    'unknown_id',
    'target_signal_id',
    'source_seed_id',
    'source_signal_id',
    'bridge_id',
    'query_signal_id',
}


class AppState:
    VIEWPORT_WIDTH = 2600.0
    VIEWPORT_HEIGHT = 1700.0
    VIEWPORT_MARGIN_X = 180.0
    VIEWPORT_MARGIN_Y = 160.0

    def __init__(self, *, with_demo_graph: bool = True, apply_default_layout: bool = True) -> None:
        self.nodes: Dict[str, NodeData] = {n.node_id: NodeData(**asdict(n)) for n in INITIAL_NODES} if with_demo_graph else {}
        self.edges: Dict[str, EdgeData] = {e.edge_id: EdgeData(**asdict(e)) for e in INITIAL_EDGES} if with_demo_graph else {}
        self.edge_layers: Dict[str, Dict[str, EdgeData]] = {'raw': self.edges, 'propagation': {}, 'highlight': {}}
        self.result_edges: Dict[str, EdgeData] = {}
        self.logs: List[str] = [
            '[INFO] Iteration 1 completed with 23 new annotations.',
            '[INFO] Iteration 2 completed with 14 new annotations.',
            '[INFO] Iteration 3 completed with 7 new annotations.',
        ] if with_demo_graph else []
        self.selected_nodes: Set[str] = set()
        self.selected_edges: Set[str] = set()
        self.active_node_id: Optional[str] = '1032' if with_demo_graph else None
        self.active_edge_id: Optional[str] = None
        self.subnetwork_node_ids: Optional[Set[str]] = None
        self.subnetwork_focus_node_ids: Set[str] = set()
        self.subnetwork_root_node_id: Optional[str] = None
        self.similarity_threshold: float = 0.65
        self.iteration_rounds: int = int(DEFAULT_PROJECT_CONFIG.get('MAX_ITERATIONS', 10) or 10)
        self.compare_mode: str = 'simulated'
        self.show_labels: bool = True
        self.layout_name: str = DEFAULT_LAYOUT_NAME
        self.edge_top_k_per_node: int = int(DEFAULT_PROJECT_CONFIG.get('NETWORK_DISPLAY_TOPK_PER_NODE', 10) or 10)
        self.show_cross_cluster_bridges: bool = bool(DEFAULT_PROJECT_CONFIG.get('SHOW_CROSS_CLUSTER_BRIDGES', True))
        self.show_isolated_nodes: bool = bool(DEFAULT_PROJECT_CONFIG.get('SHOW_ISOLATED_NODES', False))
        self.cross_cluster_edge_ids: Set[str] = set()
        # NetworkScene and the workbench request the same filtered snapshot
        # several times while reacting to a selection. Keep a small,
        # topology-keyed cache so a 10k+ feature project does not repeatedly
        # sort every incident edge for mutual Top-K filtering.
        self._visible_edge_split_cache: Dict[
            Tuple[Any, ...],
            Tuple[List[EdgeData], List[EdgeData], Set[str]],
        ] = {}
        self.project_config: Dict[str, Any] = normalize_project_config()
        self.spectrum_library: Dict[str, Dict[str, List[Tuple[float, float]]]] = copy.deepcopy(
            SPECTRUM_LIBRARY if with_demo_graph else EMPTY_SPECTRUM_LIBRARY
        )
        self.last_output_dir: str = ''
        # Empty production states become canonical as soon as a real network is
        # bound.  The built-in illustrative graph remains an internal fixture
        # and is never accepted by project save/export boundaries.
        self.feature_id_policy: str = 'illustrative_fixture' if with_demo_graph else 'unbound'

        # unified runtime caches
        self.signal_alias_map: Dict[str, str] = {}
        self.candidate_alias_map: Dict[str, str] = {}
        self.candidate_profiles_by_signal: Dict[str, List[Dict[str, Any]]] = {}
        self.support_records_by_signal: Dict[str, List[Dict[str, Any]]] = {}
        self.propagation_edges_by_signal: Dict[str, List[Dict[str, Any]]] = {}
        self.structure_meta_by_signal: Dict[str, Dict[str, Any]] = {}
        self.candidate_meta_by_id: Dict[str, Dict[str, Any]] = {}
        self.candidate_spectra_by_id: Dict[str, Dict[str, List[Tuple[float, float]]]] = {}
        self.runtime_annotation_lookup: Dict[str, Dict[str, Any]] = {}
        self.runtime_smiles_lookup: Dict[str, str] = {}

        if apply_default_layout and self.nodes:
            self.apply_layout(self.layout_name)

    def log(self, message: str) -> None:
        self.logs.insert(0, message)

    # ------------------------------------------------------------------
    # alias registry
    # ------------------------------------------------------------------
    def register_signal_alias(self, canonical_id: str, aliases: Iterable[str]) -> None:
        canonical = try_migrate_feature_id(canonical_id)
        if not canonical:
            return
        self.signal_alias_map.setdefault(canonical, canonical)
        for alias in aliases:
            alias_text = try_migrate_feature_id(alias)
            if not alias_text:
                continue
            self.signal_alias_map.setdefault(alias_text, canonical)

    def resolve_signal_id(self, raw_id: Any) -> str:
        text = try_migrate_feature_id(raw_id)
        if not text:
            return text
        return self.signal_alias_map.get(text) or text

    def register_candidate_alias(self, canonical_id: str, aliases: Iterable[str]) -> None:
        canonical = str(canonical_id or '').strip()
        if not canonical:
            return
        self.candidate_alias_map.setdefault(canonical, canonical)
        self.candidate_alias_map.setdefault(canonical.upper(), canonical)
        for alias in aliases:
            alias_text = str(alias or '').strip()
            if alias_text:
                self.candidate_alias_map.setdefault(alias_text, canonical)
                self.candidate_alias_map.setdefault(alias_text.upper(), canonical)

    def resolve_candidate_id(self, raw_id: Any) -> str:
        text = str(raw_id or '').strip()
        if not text:
            return text
        return self.candidate_alias_map.get(text) or self.candidate_alias_map.get(text.upper()) or text

    def _raw_visible_edges_no_topk(self) -> List[EdgeData]:
        output: List[EdgeData] = []
        for edge in self.edges.values():
            if edge.similarity < self.similarity_threshold:
                continue
            if self.subnetwork_node_ids is not None and (edge.source not in self.subnetwork_node_ids or edge.target not in self.subnetwork_node_ids):
                continue
            output.append(edge)
        return output

    def _result_visible_edges_no_topk(self, layer_names: Iterable[str] | None = None) -> List[EdgeData]:
        names = list(layer_names or ['propagation', 'highlight'])
        output: List[EdgeData] = []
        seen: Set[str] = set()
        for layer_name in names:
            for edge in self.edge_layers.get(layer_name, {}).values():
                if edge.edge_id in seen:
                    continue
                if self.subnetwork_node_ids is not None and (edge.source not in self.subnetwork_node_ids or edge.target not in self.subnetwork_node_ids):
                    continue
                seen.add(edge.edge_id)
                output.append(edge)
        return output

    def _edge_rank_for_node(self, edge: EdgeData, node_id: str) -> Tuple[float, int, str, str]:
        """Stable GNPS-style edge rank: score, matches, neighbor id, edge id."""
        other = edge.target if edge.source == node_id else edge.source
        return (
            -float(edge.similarity or 0.0),
            -int(getattr(edge, 'matched', 0) or 0),
            str(other),
            str(edge.edge_id),
        )

    def _bridge_focus_node_ids(self) -> Set[str]:
        focus: Set[str] = {nid for nid in self.selected_nodes if nid in self.nodes}
        if not focus and self.active_node_id and self.active_node_id in self.nodes:
            focus.add(self.active_node_id)
        return focus

    def _community_membership(self, edges: List[EdgeData]) -> Dict[str, int]:
        graph = nx.Graph()
        for edge in edges:
            if edge.source in self.nodes and edge.target in self.nodes:
                graph.add_edge(edge.source, edge.target, weight=max(float(edge.similarity or 0.0), 1e-3))
        if graph.number_of_nodes() == 0:
            return {}
        membership: Dict[str, int] = {}
        try:
            if graph.number_of_edges() > 0 and graph.number_of_nodes() <= 2500 and graph.number_of_edges() <= 12000:
                communities = list(nx.algorithms.community.greedy_modularity_communities(graph, weight='weight'))
            else:
                communities = [set(comp) for comp in nx.connected_components(graph)]
        except Exception:
            communities = [set(comp) for comp in nx.connected_components(graph)]
        for idx, comm in enumerate(communities):
            for nid in comm:
                membership[str(nid)] = idx
        return membership

    def _is_bridge_edge(self, edge: EdgeData, membership: Dict[str, int]) -> bool:
        label = str(getattr(edge, 'label', '') or '').lower()
        if any(tok in label for tok in ('bridge', 'frontier', 'hybrid')):
            return True
        src_group = membership.get(str(edge.source))
        tgt_group = membership.get(str(edge.target))
        if src_group is not None and tgt_group is not None and src_group != tgt_group:
            return True
        return False

    def _apply_bridge_visibility(self, raw_edges: List[EdgeData], result_edges: List[EdgeData]) -> Tuple[List[EdgeData], List[EdgeData]]:
        combined = list(raw_edges) + list(result_edges)
        large_component_mode = len(combined) > 12000
        if not large_component_mode:
            endpoint_ids = {
                node_id
                for edge in combined
                for node_id in (edge.source, edge.target)
                if node_id in self.nodes
            }
            large_component_mode = len(endpoint_ids) > 2500
        if large_component_mode:
            # _community_membership intentionally falls back to connected
            # components above these limits. Every graph edge is internal to
            # its own connected component, so only explicitly labelled bridge
            # edges can be classified as bridges. Avoid constructing the same
            # large NetworkX graph merely to prove that invariant.
            self.cross_cluster_edge_ids = {
                edge.edge_id
                for edge in combined
                if any(
                    token in str(getattr(edge, 'label', '') or '').lower()
                    for token in ('bridge', 'frontier', 'hybrid')
                )
            }
        else:
            membership = self._community_membership(combined)
            self.cross_cluster_edge_ids = {
                edge.edge_id
                for edge in combined
                if self._is_bridge_edge(edge, membership)
            }
        if self.show_cross_cluster_bridges or not self.cross_cluster_edge_ids:
            return raw_edges, result_edges
        focus_ids = self._bridge_focus_node_ids()
        if not focus_ids:
            raw_edges = [edge for edge in raw_edges if edge.edge_id not in self.cross_cluster_edge_ids]
            result_edges = [edge for edge in result_edges if edge.edge_id not in self.cross_cluster_edge_ids]
            return raw_edges, result_edges
        def keep_bridge(edge: EdgeData) -> bool:
            return edge.source in focus_ids or edge.target in focus_ids
        raw_edges = [edge for edge in raw_edges if edge.edge_id not in self.cross_cluster_edge_ids or keep_bridge(edge)]
        result_edges = [edge for edge in result_edges if edge.edge_id not in self.cross_cluster_edge_ids or keep_bridge(edge)]
        return raw_edges, result_edges

    def _visible_edge_split(self, layer_names: Iterable[str] | None = None) -> Tuple[List[EdgeData], List[EdgeData]]:
        names = tuple(layer_names or ['propagation', 'highlight'])
        subnetwork_key = (
            tuple(sorted(self.subnetwork_node_ids))
            if self.subnetwork_node_ids is not None
            else None
        )
        bridge_focus_key: Tuple[Any, ...] = ()
        if not self.show_cross_cluster_bridges:
            bridge_focus_key = (
                self.active_node_id,
                tuple(sorted(self.selected_nodes)),
            )
        layer_key = tuple(
            (
                name,
                id(self.edge_layers.get(name, {})),
                len(self.edge_layers.get(name, {})),
            )
            for name in names
        )
        cache_key: Tuple[Any, ...] = (
            id(self.nodes),
            len(self.nodes),
            id(self.edges),
            len(self.edges),
            layer_key,
            float(self.similarity_threshold),
            int(getattr(self, 'edge_top_k_per_node', 0) or 0),
            bool(self.show_cross_cluster_bridges),
            subnetwork_key,
            bridge_focus_key,
        )
        cached = self._visible_edge_split_cache.get(cache_key)
        if cached is not None:
            raw_cached, result_cached, bridge_ids = cached
            self.cross_cluster_edge_ids = set(bridge_ids)
            return raw_cached, result_cached

        raw_edges = self._raw_visible_edges_no_topk()
        result_edges = self._result_visible_edges_no_topk(names)
        raw_edges, result_edges = self._apply_bridge_visibility(raw_edges, result_edges)
        topk = int(getattr(self, 'edge_top_k_per_node', 0) or 0)
        if topk <= 0:
            if len(self._visible_edge_split_cache) >= 16:
                self._visible_edge_split_cache.clear()
            self._visible_edge_split_cache[cache_key] = (
                raw_edges,
                result_edges,
                set(self.cross_cluster_edge_ids),
            )
            return raw_edges, result_edges
        combined = raw_edges + result_edges
        if len(combined) <= topk:
            if len(self._visible_edge_split_cache) >= 16:
                self._visible_edge_split_cache.clear()
            self._visible_edge_split_cache[cache_key] = (
                raw_edges,
                result_edges,
                set(self.cross_cluster_edge_ids),
            )
            return raw_edges, result_edges

        edge_lookup: Dict[str, EdgeData] = {}
        for edge in combined:
            edge_lookup[edge.edge_id] = edge

        incident: Dict[str, List[Tuple[Tuple[float, int, str, str], str]]] = defaultdict(list)
        for edge in combined:
            incident[edge.source].append((self._edge_rank_for_node(edge, edge.source), edge.edge_id))
            incident[edge.target].append((self._edge_rank_for_node(edge, edge.target), edge.edge_id))

        top_by_node: Dict[str, Set[str]] = {}
        for node_id, items in incident.items():
            items.sort(key=lambda x: x[0])
            top_by_node[node_id] = {edge_id for _, edge_id in items[:topk]}

        mutual_keep: Set[str] = set()
        for node_id, edge_ids in top_by_node.items():
            for edge_id in edge_ids:
                edge = edge_lookup.get(edge_id)
                if edge is None:
                    continue
                other = edge.target if edge.source == node_id else edge.source
                if edge_id in top_by_node.get(other, set()):
                    mutual_keep.add(edge_id)

        raw_filtered = [edge for edge in raw_edges if edge.edge_id in mutual_keep]
        result_filtered = [edge for edge in result_edges if edge.edge_id in mutual_keep]
        if len(self._visible_edge_split_cache) >= 16:
            self._visible_edge_split_cache.clear()
        self._visible_edge_split_cache[cache_key] = (
            raw_filtered,
            result_filtered,
            set(self.cross_cluster_edge_ids),
        )
        return raw_filtered, result_filtered

    def visible_edges(self) -> List[EdgeData]:
        raw_edges, _ = self._visible_edge_split(['propagation', 'highlight'])
        return raw_edges

    def visible_result_edges(self, layer_names: Iterable[str] | None = None) -> List[EdgeData]:
        _, result_edges = self._visible_edge_split(layer_names or ['propagation', 'highlight'])
        return result_edges

    def _subnetwork_focus_ids(self) -> Set[str]:
        focus = {nid for nid in self.subnetwork_focus_node_ids if nid in self.nodes}
        if focus:
            return focus
        if self.active_node_id and self.active_node_id in self.nodes:
            return {self.active_node_id}
        return set()

    def _connected_subnetwork_node_ids(self, raw_edges: List[EdgeData], result_edges: List[EdgeData]) -> Set[str]:
        if self.subnetwork_node_ids is None:
            return set()
        combined = [
            edge for edge in list(raw_edges) + list(result_edges)
            if edge.source in self.subnetwork_node_ids and edge.target in self.subnetwork_node_ids
        ]
        if not combined:
            # An explicitly focused singleton is a valid one-feature
            # subnetwork even though it has no qualifying edges.
            return self._subnetwork_focus_ids() & set(self.subnetwork_node_ids)
        graph = nx.Graph()
        for edge in combined:
            graph.add_edge(edge.source, edge.target)
        graph.add_nodes_from(self._subnetwork_focus_ids() & set(self.subnetwork_node_ids))
        if graph.number_of_nodes() == 0:
            return set()
        if self.subnetwork_root_node_id and self.subnetwork_root_node_id in graph:
            return set(nx.node_connected_component(graph, self.subnetwork_root_node_id))
        for nid in sorted(self._subnetwork_focus_ids()):
            if nid in graph:
                return set(nx.node_connected_component(graph, nid))
        try:
            return set(max(nx.connected_components(graph), key=len))
        except ValueError:
            return set()

    def sync_subnetwork_view_state(self, layer_names: Iterable[str] | None = None) -> None:
        if self.subnetwork_node_ids is None:
            return
        raw_edges, result_edges = self._visible_edge_split(layer_names or ['propagation', 'highlight'])
        keep_ids = self._connected_subnetwork_node_ids(raw_edges, result_edges)
        visible_edge_ids = {
            edge.edge_id for edge in list(raw_edges) + list(result_edges)
            if edge.source in keep_ids and edge.target in keep_ids
        }
        self.selected_nodes &= keep_ids
        self.selected_edges &= visible_edge_ids
        if self.active_node_id not in keep_ids:
            self.active_node_id = self.subnetwork_root_node_id if self.subnetwork_root_node_id in keep_ids else next(iter(sorted(keep_ids)), None)
        if self.active_edge_id not in visible_edge_ids:
            self.active_edge_id = next(iter(sorted(visible_edge_ids)), None)

    def visible_graph_snapshot(self, layer_names: Iterable[str] | None = None) -> Tuple[Dict[str, NodeData], List[EdgeData], List[EdgeData]]:
        raw_edges, result_edges = self._visible_edge_split(layer_names or ['propagation', 'highlight'])
        if self.subnetwork_node_ids is not None:
            keep_ids = self._connected_subnetwork_node_ids(raw_edges, result_edges)
            raw_edges = [edge for edge in raw_edges if edge.source in keep_ids and edge.target in keep_ids]
            result_edges = [edge for edge in result_edges if edge.source in keep_ids and edge.target in keep_ids]
            visible_nodes = {nid: self.nodes[nid] for nid in keep_ids if nid in self.nodes}
            return visible_nodes, raw_edges, result_edges
        edge_node_ids: Set[str] = set()
        for edge in list(raw_edges) + list(result_edges):
            if edge.source in self.nodes:
                edge_node_ids.add(edge.source)
            if edge.target in self.nodes:
                edge_node_ids.add(edge.target)
        ids: Set[str] = set(self.nodes) if self.show_isolated_nodes else edge_node_ids
        # The left feature list always retains every feature.  Explicitly
        # selecting an otherwise hidden singleton temporarily reveals it for
        # inspection without adding it to the molecular-family layout.
        ids.update(nid for nid in self.selected_nodes if nid in self.nodes)
        visible_nodes = {nid: self.nodes[nid] for nid in ids if nid in self.nodes}
        return visible_nodes, raw_edges, result_edges

    def visible_nodes(self) -> List[NodeData]:
        visible_nodes, _, _ = self.visible_graph_snapshot()
        return list(visible_nodes.values())

    def active_node(self) -> Optional[NodeData]:
        if self.active_node_id and self.active_node_id in self.nodes:
            return self.nodes[self.active_node_id]
        return next(iter(self.nodes.values()), None)

    def active_edge(self) -> Optional[EdgeData]:
        if self.active_edge_id and self.active_edge_id in self.edges:
            return self.edges[self.active_edge_id]
        for layer in ['propagation', 'highlight']:
            if self.active_edge_id and self.active_edge_id in self.edge_layers.get(layer, {}):
                return self.edge_layers[layer][self.active_edge_id]
        return None

    def _graph_for_layout(self) -> Tuple[nx.Graph, List[str]]:
        graph = nx.Graph()
        # Molecular-family layout follows the analytical raw + propagation
        # topology.  Temporary highlight overlays stay visual-only and must not
        # move families when a user inspects an edge.
        raw_edges, result_edges = self._visible_edge_split(['propagation'])
        edge_node_ids = {
            node_id
            for edge in list(raw_edges) + list(result_edges)
            for node_id in (edge.source, edge.target)
            if node_id in self.nodes
        }
        if self.subnetwork_node_ids is not None:
            keep_ids = self._connected_subnetwork_node_ids(raw_edges, result_edges)
            node_ids = sorted(keep_ids)
        elif self.show_isolated_nodes:
            node_ids = sorted(self.nodes)
        else:
            node_ids = sorted(edge_node_ids)
        graph.add_nodes_from(node_ids)
        for edge in list(raw_edges) + list(result_edges):
            if edge.source not in graph or edge.target not in graph:
                continue
            graph.add_edge(edge.source, edge.target, weight=max(float(edge.similarity or 0.0), 1e-3))
        return graph, node_ids

    @staticmethod
    def _sorted_connected_components(graph: nx.Graph) -> List[nx.Graph]:
        """Return molecular families in a deterministic largest-first order."""
        components = [graph.subgraph(members).copy() for members in nx.connected_components(graph)]
        components.sort(
            key=lambda component: (
                -component.number_of_nodes(),
                min((str(node_id) for node_id in component.nodes()), default=''),
            )
        )
        return components

    def visible_family_sizes(self) -> List[int]:
        """Sizes of the currently displayed connected components, largest first."""
        graph, _ = self._graph_for_layout()
        return [component.number_of_nodes() for component in self._sorted_connected_components(graph)]

    def _molecular_family_layout(self, graph: nx.Graph, node_ids: List[str]) -> Dict[str, Tuple[float, float]]:
        """Lay out Top-K molecular families and pack them in reading order.

        GNPS defines a molecular family by connectivity after mutual Top-K
        filtering.  The shelf packing is a desktop presentation choice: large
        families appear first, left-to-right and then top-to-bottom.
        """
        if not node_ids:
            return {}
        components = self._sorted_connected_components(graph)
        if not components:
            return {}

        specs: List[Dict[str, Any]] = []
        for family_index, component in enumerate(components):
            members = sorted(str(node_id) for node_id in component.nodes())
            count = len(members)
            if count == 1:
                local: Dict[str, Tuple[float, float]] = {members[0]: (0.5, 0.5)}
            elif count == 2:
                local = {members[0]: (0.14, 0.5), members[1]: (0.86, 0.5)}
            else:
                try:
                    if count > 650:
                        local = self._force_large_component_layout(component, seed_offset=71 + family_index)
                    else:
                        spring = nx.spring_layout(
                            component,
                            seed=71 + family_index,
                            weight='weight',
                            iterations=190 if count > 220 else 300,
                            k=max(2.05 / math.sqrt(max(count, 2)), 0.14),
                            scale=1.0,
                        )
                        local = self._positions_to_unit_box(
                            {str(node_id): (float(x), float(y)) for node_id, (x, y) in spring.items()},
                            inset=0.10,
                        )
                except Exception:
                    local = self._organic_component_layout(component, seed_offset=71 + family_index)
                local = self._min_distance_relax(
                    local,
                    min_dist=max(0.052, 0.17 / math.sqrt(max(count, 2))),
                    iterations=52,
                )

            xs = [float(x) for x, _ in local.values()]
            ys = [float(y) for _, y in local.values()]
            span_x = max(max(xs) - min(xs), 1e-6)
            span_y = max(max(ys) - min(ys), 1e-6)
            aspect = max(0.68, min(span_x / span_y, 1.55))
            if count == 1:
                width = height = 0.22
            elif count == 2:
                width, height = 0.58, 0.26
            else:
                base = 0.42 + 0.18 * math.sqrt(float(count))
                width = max(0.58, base * math.sqrt(aspect))
                height = max(0.52, base / math.sqrt(aspect))
            local_left, local_right = min(xs), max(xs)
            local_top, local_bottom = min(ys), max(ys)
            local_span_x = max(local_right - local_left, 1e-9)
            local_span_y = max(local_bottom - local_top, 1e-9)
            boxed_local = {
                node_id: (
                    0.08 + 0.84 * (float(x) - local_left) / local_span_x if local_span_x > 1e-8 else 0.5,
                    0.08 + 0.84 * (float(y) - local_top) / local_span_y if local_span_y > 1e-8 else 0.5,
                )
                for node_id, (x, y) in local.items()
            }
            specs.append(
                {
                    'members': members,
                    # Width/height already preserve the organic aspect ratio;
                    # filling each axis here aligns family boxes cleanly on a
                    # shelf without stretching their final pixel geometry.
                    'local': boxed_local,
                    'width': width,
                    'height': height,
                    'area': width * height,
                }
            )

        # A shelf target close to the viewport aspect keeps the sequence easy
        # to scan while leaving enough whitespace between adjacent families.
        gap_x = 0.26
        gap_y = 0.30
        viewport_aspect = self.VIEWPORT_WIDTH / max(self.VIEWPORT_HEIGHT, 1.0)
        widest = max(float(spec['width']) for spec in specs)

        def shelf_extents(limit: float) -> Tuple[float, float]:
            x = 0.0
            y = 0.0
            row = 0.0
            right = 0.0
            for item in specs:
                item_width = float(item['width'])
                item_height = float(item['height'])
                if x > 0.0 and x + item_width > limit:
                    x = 0.0
                    y += row + gap_y
                    row = 0.0
                right = max(right, x + item_width)
                x += item_width + gap_x
                row = max(row, item_height)
            return max(right, widest), max(y + row, 1e-6)

        # Gaps dominate when a network contains many singleton families, so
        # include them in the packing-area estimate and probe nearby shelf
        # widths.  This fills the available landscape viewport instead of
        # collapsing singleton rows into a narrow vertical strip.
        effective_area = sum(
            (float(spec['width']) + gap_x) * (float(spec['height']) + gap_y)
            for spec in specs
        )
        base_width = max(widest, math.sqrt(max(effective_area, 1e-6) * viewport_aspect))
        candidates = [max(widest, base_width * (0.62 + 0.06 * idx)) for idx in range(23)]
        target_width = min(
            candidates,
            key=lambda limit: abs(
                math.log(max(shelf_extents(limit)[0] / shelf_extents(limit)[1], 1e-6) / viewport_aspect)
            ),
        )

        placed: Dict[str, Tuple[float, float]] = {}
        cursor_x = 0.0
        cursor_y = 0.0
        row_height = 0.0
        for spec in specs:
            width = float(spec['width'])
            height = float(spec['height'])
            if cursor_x > 0.0 and cursor_x + width > target_width:
                cursor_x = 0.0
                cursor_y += row_height + gap_y
                row_height = 0.0
            for node_id, (x, y) in spec['local'].items():
                placed[str(node_id)] = (
                    cursor_x + width * float(x),
                    cursor_y + height * float(y),
                )
            cursor_x += width + gap_x
            row_height = max(row_height, height)
        return placed

    def _pack_components(self, graph: nx.Graph, component_positions: List[Dict[str, Tuple[float, float]]], gap_x: float = 0.34, gap_y: float = 0.42) -> Dict[str, Tuple[float, float]]:
        comps = [graph.subgraph(c).copy() for c in nx.connected_components(graph)] if graph.number_of_nodes() else []
        if not comps:
            return {}
        comps.sort(key=lambda g: g.number_of_nodes(), reverse=True)

        specs: List[Dict[str, Any]] = []
        for idx, comp in enumerate(comps):
            local = component_positions[idx] if idx < len(component_positions) else {nid: (0.5, 0.5) for nid in comp.nodes()}
            if not local:
                continue
            xs = [float(x) for x, _ in local.values()]
            ys = [float(y) for _, y in local.values()]
            min_x, max_x = min(xs), max(xs)
            min_y, max_y = min(ys), max(ys)
            span_x = max(max_x - min_x, 1e-6)
            span_y = max(max_y - min_y, 1e-6)
            rel = self._positions_to_unit_box(local, inset=0.08)
            n = comp.number_of_nodes()
            aspect = max(0.38, min(span_x / max(span_y, 1e-6), 2.8))
            if n == 1:
                width = height = 0.16
            elif n == 2:
                width = 0.28 * math.sqrt(aspect)
                height = 0.28 / math.sqrt(aspect)
            elif n <= 4:
                base = 0.30 + 0.08 * math.sqrt(float(n))
                width = base * math.sqrt(aspect)
                height = base / math.sqrt(aspect)
            else:
                base = 0.48 + 0.26 * math.sqrt(float(n))
                width = max(0.92, base * math.sqrt(aspect))
                height = max(0.84, base / math.sqrt(aspect))
            specs.append({
                'nodes': list(comp.nodes()),
                'local': rel,
                'width': width,
                'height': height,
                'n': n,
                'area': width * height,
                'radius': 0.5 * math.hypot(width, height),
            })
        if not specs:
            return {}

        ordered = sorted(specs, key=lambda spec: (spec['area'], spec['n']), reverse=True)
        anchors: Dict[int, Tuple[float, float]] = {}
        max_dim = max(max(float(spec['width']), float(spec['height'])) for spec in ordered)
        spiral_step = max(max_dim + max(gap_x, gap_y), 0.45)
        golden_angle = math.pi * (3.0 - math.sqrt(5.0))
        for idx, _spec in enumerate(ordered):
            if idx == 0:
                anchors[idx] = (0.0, 0.0)
                continue
            radius = math.sqrt(float(idx)) * spiral_step
            angle = idx * golden_angle
            anchors[idx] = (math.cos(angle) * radius, math.sin(angle) * radius)

        resolved_centers = self._resolve_anchor_circles(
            anchors,
            {idx: float(spec['radius']) for idx, spec in enumerate(ordered)},
            gap=max(0.18, 0.45 * max(gap_x, gap_y)),
            iterations=180,
            pull=0.09,
        )

        min_left = min(resolved_centers[idx][0] - float(spec['width']) / 2.0 for idx, spec in enumerate(ordered))
        min_top = min(resolved_centers[idx][1] - float(spec['height']) / 2.0 for idx, spec in enumerate(ordered))
        placed: Dict[str, Tuple[float, float]] = {}
        for idx, spec in enumerate(ordered):
            center_x, center_y = resolved_centers[idx]
            width = float(spec['width'])
            height = float(spec['height'])
            base_x = center_x - width / 2.0 - min_left
            base_y = center_y - height / 2.0 - min_top
            for nid, (x, y) in spec['local'].items():
                placed[nid] = (
                    base_x + width * float(x),
                    base_y + height * float(y),
                )
        return placed

    def _min_distance_relax(self, pos: Dict[str, Tuple[float, float]], min_dist: float = 0.08, iterations: int = 40) -> Dict[str, Tuple[float, float]]:
        if len(pos) <= 1:
            return pos
        keys = list(pos.keys())
        arr = {k: [float(pos[k][0]), float(pos[k][1])] for k in keys}
        for _ in range(iterations):
            moved = False
            for i, a in enumerate(keys):
                ax, ay = arr[a]
                for b in keys[i+1:]:
                    bx, by = arr[b]
                    dx = bx - ax
                    dy = by - ay
                    dist = math.hypot(dx, dy)
                    if dist <= 1e-9:
                        dx, dy, dist = 1e-3, 0.0, 1e-3
                    if dist < min_dist:
                        push = (min_dist - dist) / 2.0
                        ux, uy = dx / dist, dy / dist
                        arr[a][0] -= ux * push
                        arr[a][1] -= uy * push
                        arr[b][0] += ux * push
                        arr[b][1] += uy * push
                        moved = True
            if not moved:
                break
        return {k: (v[0], v[1]) for k, v in arr.items()}

    def _organic_component_layout(self, component: nx.Graph, *, seed_offset: int = 0) -> Dict[str, Tuple[float, float]]:
        members = [str(nid) for nid in component.nodes()]
        if not members:
            return {}
        if len(members) == 1:
            return {members[0]: (0.5, 0.5)}
        seed_nodes = [nid for nid in members if self.nodes.get(nid) and self.nodes[nid].kind == 'seed']
        if seed_nodes:
            root = sorted(seed_nodes, key=lambda nid: (-component.degree[nid], nid))[0]
        else:
            root = max(component.degree, key=lambda item: (item[1], str(item[0])))[0]
        try:
            distances = dict(nx.single_source_shortest_path_length(component, root))
        except Exception:
            distances = {str(nid): 0 for nid in members}
        max_level = max(distances.values()) if distances else 0
        levels: Dict[int, List[str]] = defaultdict(list)
        for nid in members:
            levels[int(distances.get(nid, max_level + 1))].append(str(nid))

        golden = math.pi * (3.0 - math.sqrt(5.0))
        anchors: Dict[str, Tuple[float, float]] = {}
        for level, level_nodes in sorted(levels.items()):
            ordered = sorted(level_nodes, key=lambda nid: (-component.degree[nid], -float(self.nodes[nid].score), nid))
            if level == 0:
                for idx, nid in enumerate(ordered):
                    angle = seed_offset * 0.31 + idx * golden
                    anchors[nid] = (0.08 * math.cos(angle), 0.08 * math.sin(angle))
                continue
            radius = 0.24 + 0.86 * (level / max(max_level, 1))
            offset = seed_offset * 0.37 + level * 0.23
            count = max(len(ordered), 1)
            for idx, nid in enumerate(ordered):
                angle = offset + (2.0 * math.pi * idx / count)
                anchors[nid] = (
                    radius * math.cos(angle),
                    radius * math.sin(angle),
                )

        coords = {nid: [float(x), float(y)] for nid, (x, y) in anchors.items()}
        for _ in range(28):
            updated: Dict[str, Tuple[float, float]] = {}
            for nid in members:
                neighbors = [str(nb) for nb in component.neighbors(nid)]
                cur_x, cur_y = coords[nid]
                if not neighbors:
                    updated[nid] = (cur_x, cur_y)
                    continue
                avg_x = sum(coords[nb][0] for nb in neighbors) / len(neighbors)
                avg_y = sum(coords[nb][1] for nb in neighbors) / len(neighbors)
                anchor_x, anchor_y = anchors[nid]
                updated[nid] = (
                    0.50 * cur_x + 0.32 * avg_x + 0.18 * anchor_x,
                    0.50 * cur_y + 0.32 * avg_y + 0.18 * anchor_y,
                )
            for nid, (x, y) in updated.items():
                coords[nid][0] = x
                coords[nid][1] = y
        rel = self._positions_to_unit_box({nid: (xy[0], xy[1]) for nid, xy in coords.items()}, inset=0.10)
        return self._min_distance_relax(rel, min_dist=max(0.045, 0.16 / math.sqrt(max(len(members), 2))), iterations=42)

    def _force_large_component_layout(self, component: nx.Graph, *, seed_offset: int = 0) -> Dict[str, Tuple[float, float]]:
        members = [str(nid) for nid in component.nodes()]
        if not members:
            return {}
        if len(members) == 1:
            return {members[0]: (0.5, 0.5)}

        communities: List[Set[str]] = []
        try:
            communities = [set(map(str, c)) for c in nx.algorithms.community.asyn_lpa_communities(component, weight='weight', seed=13 + seed_offset)]
        except Exception:
            communities = []
        if not communities:
            try:
                communities = [set(map(str, c)) for c in nx.algorithms.community.greedy_modularity_communities(component, weight='weight')]
            except Exception:
                communities = []
        communities = [c for c in communities if c]
        if len(communities) <= 1:
            return self._organic_component_layout(component, seed_offset=seed_offset)

        communities.sort(key=len, reverse=True)
        max_blocks = max(28, min(72, int(math.sqrt(len(members)) * 1.25)))
        if len(communities) > max_blocks:
            base = [set(c) for c in communities[:max_blocks]]
            tail = communities[max_blocks:]
            node_to_base: Dict[str, int] = {}
            for idx, community in enumerate(base):
                for nid in community:
                    node_to_base[str(nid)] = idx
            for community in tail:
                scores = [0.0] * len(base)
                for nid in community:
                    for nb, edge_data in component[str(nid)].items():
                        base_idx = node_to_base.get(str(nb))
                        if base_idx is None:
                            continue
                        scores[base_idx] += float(edge_data.get('weight', 1.0) or 1.0)
                if any(score > 0 for score in scores):
                    chosen = max(range(len(base)), key=lambda idx: (scores[idx], -len(base[idx])))
                else:
                    chosen = min(range(len(base)), key=lambda idx: len(base[idx]))
                base[chosen].update(community)
                for nid in community:
                    node_to_base[str(nid)] = chosen
            communities = base

        community_index: Dict[str, int] = {}
        meta_graph = nx.Graph()
        for idx, community in enumerate(communities):
            meta_graph.add_node(idx, size=len(community))
            for nid in community:
                community_index[str(nid)] = idx

        for source, target, data in component.edges(data=True):
            src_idx = community_index.get(str(source))
            dst_idx = community_index.get(str(target))
            if src_idx is None or dst_idx is None or src_idx == dst_idx:
                continue
            weight = float(data.get('weight', 1.0) or 1.0)
            if meta_graph.has_edge(src_idx, dst_idx):
                meta_graph[src_idx][dst_idx]['weight'] += weight
            else:
                meta_graph.add_edge(src_idx, dst_idx, weight=weight)

        if meta_graph.number_of_nodes() == 1:
            center_pos = {0: (0.0, 0.0)}
        elif meta_graph.number_of_edges() > 0:
            center_pos = nx.spring_layout(
                meta_graph,
                seed=41 + seed_offset,
                weight='weight',
                iterations=220,
                k=max(4.8 / math.sqrt(max(meta_graph.number_of_nodes(), 2)), 1.08),
                scale=1.0,
            )
        else:
            center_pos = {
                idx: (
                    math.cos(idx * (2.0 * math.pi / max(len(communities), 1))),
                    math.sin(idx * (2.0 * math.pi / max(len(communities), 1))),
                )
                for idx in range(len(communities))
            }
        center_pos = {
            idx: ((float(x) - 0.5) * 20.0, (float(y) - 0.5) * 20.0)
            for idx, (x, y) in self._positions_to_unit_box(center_pos, inset=0.10).items()
        }
        community_radii = {
            idx: max(0.34, 0.11 * math.sqrt(float(len(community))))
            for idx, community in enumerate(communities)
        }
        center_pos = self._resolve_anchor_circles(center_pos, community_radii, gap=1.55, iterations=320, pull=0.012)

        placed: Dict[str, Tuple[float, float]] = {}
        for idx, community in enumerate(communities):
            sub = component.subgraph(sorted(community)).copy()
            n = sub.number_of_nodes()
            if n == 1:
                local = {next(iter(sub.nodes())): (0.5, 0.5)}
            elif n > 80:
                local = self._organic_component_layout(sub, seed_offset=seed_offset + idx * 17)
            else:
                try:
                    init = nx.spectral_layout(sub, weight='weight', scale=1.0) if n > 80 else None
                    local = nx.spring_layout(
                        sub,
                        pos=init,
                        seed=53 + seed_offset + idx,
                        weight='weight',
                        iterations=110 if n > 160 else 170,
                        k=max(2.15 / math.sqrt(max(n, 2)), 0.14),
                        scale=1.0,
                    )
                except Exception:
                    local = self._organic_component_layout(sub, seed_offset=seed_offset + idx * 17)
                if n <= 260:
                    local = self._positions_to_unit_box({str(nid): (float(x), float(y)) for nid, (x, y) in local.items()}, inset=0.10)
            center_x, center_y = center_pos[idx]
            radius = community_radii[idx] * (1.18 if n > 30 else 1.10)
            for nid, (x, y) in local.items():
                placed[str(nid)] = (
                    center_x + (float(x) - 0.5) * 2.0 * radius,
                    center_y + (float(y) - 0.5) * 2.0 * radius,
                )

        rel = self._positions_to_unit_box(placed, inset=0.03)
        if len(members) > 320:
            rel = self._apply_radial_density_relief(rel, strength=0.82)
        return self._min_distance_relax(rel, min_dist=max(0.035, 0.11 / math.sqrt(max(len(members), 2))), iterations=28)

    def _layout_canvas_size(self, node_ids: Optional[Iterable[str]] = None) -> Tuple[float, float]:
        ids = list(node_ids) if node_ids is not None else list(self.nodes.keys())
        count = max(1, len(ids))
        radii = [self._estimated_node_radius(nid, population=count) for nid in ids] if ids else [8.0]
        mean_radius = sum(radii) / max(len(radii), 1)
        target_spacing = max(18.0, mean_radius * 2.05)
        packing_fill = 0.52
        aspect = self.VIEWPORT_WIDTH / max(self.VIEWPORT_HEIGHT, 1.0)
        required_inner_area = count * (target_spacing ** 2) / packing_fill
        inner_w = math.sqrt(required_inner_area * aspect)
        inner_h = math.sqrt(required_inner_area / aspect)
        width = max(self.VIEWPORT_WIDTH, inner_w + 2 * self.VIEWPORT_MARGIN_X)
        height = max(self.VIEWPORT_HEIGHT, inner_h + 2 * self.VIEWPORT_MARGIN_Y)
        return width, height

    def _positions_to_unit_box(
        self,
        pos: Dict[str, Tuple[float, float]],
        *,
        inset: float = 0.06,
    ) -> Dict[str, Tuple[float, float]]:
        if not pos:
            return {}
        if len(pos) == 1:
            node_id = next(iter(pos))
            return {node_id: (0.5, 0.5)}
        inset = min(max(float(inset), 0.0), 0.45)
        inner_left = inset
        inner_top = inset
        inner_width = max(1e-6, 1.0 - 2.0 * inset)
        inner_height = max(1e-6, 1.0 - 2.0 * inset)
        xs = [float(v[0]) for v in pos.values()]
        ys = [float(v[1]) for v in pos.values()]
        min_x, max_x = min(xs), max(xs)
        min_y, max_y = min(ys), max(ys)
        span_x = max(max_x - min_x, 1e-9)
        span_y = max(max_y - min_y, 1e-9)
        scale_x = inner_width / span_x if span_x > 1e-9 else float('inf')
        scale_y = inner_height / span_y if span_y > 1e-9 else float('inf')
        scale = min(scale_x, scale_y)
        if not math.isfinite(scale):
            scale = 1.0
        used_width = span_x * scale if span_x > 1e-9 else 0.0
        used_height = span_y * scale if span_y > 1e-9 else 0.0
        offset_x = inner_left + max(0.0, (inner_width - used_width) / 2.0)
        offset_y = inner_top + max(0.0, (inner_height - used_height) / 2.0)
        out: Dict[str, Tuple[float, float]] = {}
        for nid, (x, y) in pos.items():
            px = offset_x + (float(x) - min_x) * scale if span_x > 1e-9 else 0.5
            py = offset_y + (float(y) - min_y) * scale if span_y > 1e-9 else 0.5
            out[nid] = (px, py)
        return out

    def _apply_radial_density_relief(
        self,
        pos: Dict[str, Tuple[float, float]],
        *,
        strength: float = 0.75,
    ) -> Dict[str, Tuple[float, float]]:
        if not pos:
            return {}
        if len(pos) <= 8:
            return dict(pos)
        strength = min(max(float(strength), 0.0), 1.4)
        center_x = sum(float(x) for x, _ in pos.values()) / len(pos)
        center_y = sum(float(y) for _, y in pos.values()) / len(pos)
        radii = [math.hypot(float(x) - center_x, float(y) - center_y) for x, y in pos.values()]
        max_r = max(radii) if radii else 0.0
        if max_r <= 1e-9:
            return dict(pos)
        expanded: Dict[str, Tuple[float, float]] = {}
        for idx, (nid, (x, y)) in enumerate(sorted(pos.items(), key=lambda item: item[0])):
            dx = float(x) - center_x
            dy = float(y) - center_y
            r = math.hypot(dx, dy)
            if r <= 1e-9:
                angle = idx * 2.399963229728653
                dx = math.cos(angle) * 1e-3
                dy = math.sin(angle) * 1e-3
                r = math.hypot(dx, dy)
            r_norm = min(r / max_r, 1.0)
            scale = 1.0 + strength * ((1.0 - r_norm) ** 2)
            expanded[nid] = (center_x + dx * scale, center_y + dy * scale)
        return self._positions_to_unit_box(expanded, inset=0.03)

    def _normalize_positions(
        self,
        pos: Dict[str, Tuple[float, float]],
        canvas_width: Optional[float] = None,
        canvas_height: Optional[float] = None,
    ) -> Dict[str, Tuple[float, float]]:
        if not pos:
            return {}
        width, height = (
            (float(canvas_width), float(canvas_height))
            if canvas_width is not None and canvas_height is not None
            else self._layout_canvas_size(pos.keys())
        )
        xs = [float(v[0]) for v in pos.values()]
        ys = [float(v[1]) for v in pos.values()]
        min_x, max_x = min(xs), max(xs)
        min_y, max_y = min(ys), max(ys)
        span_x = max(max_x - min_x, 1e-9)
        span_y = max(max_y - min_y, 1e-9)
        inner_width = max(1e-6, width - 2 * self.VIEWPORT_MARGIN_X)
        inner_height = max(1e-6, height - 2 * self.VIEWPORT_MARGIN_Y)
        scale_x = inner_width / span_x if span_x > 1e-9 else float('inf')
        scale_y = inner_height / span_y if span_y > 1e-9 else float('inf')
        scale = min(scale_x, scale_y)
        if not math.isfinite(scale):
            scale = 1.0
        used_width = span_x * scale if span_x > 1e-9 else 0.0
        used_height = span_y * scale if span_y > 1e-9 else 0.0
        offset_x = self.VIEWPORT_MARGIN_X + max(0.0, (inner_width - used_width) / 2.0)
        offset_y = self.VIEWPORT_MARGIN_Y + max(0.0, (inner_height - used_height) / 2.0)
        out: Dict[str, Tuple[float, float]] = {}
        for nid, (x, y) in pos.items():
            px = offset_x + (float(x) - min_x) * scale if span_x > 1e-9 else width / 2.0
            py = offset_y + (float(y) - min_y) * scale if span_y > 1e-9 else height / 2.0
            out[str(nid)] = (px, py)
        return out

    def _resolve_anchor_circles(
        self,
        pos: Dict[Any, Tuple[float, float]],
        radii: Dict[Any, float],
        *,
        gap: float = 0.3,
        iterations: int = 120,
        pull: float = 0.08,
    ) -> Dict[Any, Tuple[float, float]]:
        if not pos:
            return {}
        if len(pos) == 1:
            key = next(iter(pos))
            return {key: (float(pos[key][0]), float(pos[key][1]))}
        keys = list(pos.keys())
        coords = {k: [float(pos[k][0]), float(pos[k][1])] for k in keys}
        anchors = {k: (float(pos[k][0]), float(pos[k][1])) for k in keys}
        for _ in range(iterations):
            moved = False
            for i, a in enumerate(keys):
                ra = float(radii.get(a, 0.0))
                for b in keys[i + 1:]:
                    rb = float(radii.get(b, 0.0))
                    dx = coords[b][0] - coords[a][0]
                    dy = coords[b][1] - coords[a][1]
                    dist = math.hypot(dx, dy)
                    min_allowed = ra + rb + gap
                    if dist <= 1e-9:
                        dx = 0.001 * (1 + (i % 7))
                        dy = 0.001 * (1 + ((i + 3) % 5))
                        dist = math.hypot(dx, dy)
                    if dist < min_allowed:
                        push = (min_allowed - dist) / 2.0
                        ux, uy = dx / dist, dy / dist
                        coords[a][0] -= ux * push
                        coords[a][1] -= uy * push
                        coords[b][0] += ux * push
                        coords[b][1] += uy * push
                        moved = True
            for key in keys:
                coords[key][0] = (1.0 - pull) * coords[key][0] + pull * anchors[key][0]
                coords[key][1] = (1.0 - pull) * coords[key][1] + pull * anchors[key][1]
            if not moved:
                break
        return {key: (coords[key][0], coords[key][1]) for key in keys}

    def node_visual_radius(self, node_id: str, *, population: Optional[int] = None) -> float:
        node = self.nodes.get(node_id)
        intensity = float(getattr(node, 'intensity', 40.0) or 40.0)
        count = max(1, int(population or len(self.nodes) or 1))
        # A logarithmic visual scale keeps real MS intensities legible without
        # letting high-abundance features turn into oversized bubbles. This is
        # also closer to the restrained node treatment used by current MS tools.
        base = 3.6 + math.log10(max(intensity, 1.0) + 1.0) * 2.2
        if count > 3500:
            scale = 0.32
            min_radius = 2.8
        elif count > 2200:
            scale = 0.38
            min_radius = 3.2
        elif count > 1200:
            scale = 0.46
            min_radius = 3.8
        elif count > 600:
            scale = 0.58
            min_radius = 4.4
        else:
            scale = 1.0
            min_radius = 6.0
        return max(min_radius, base * scale)

    def _estimated_node_radius(self, node_id: str, *, population: Optional[int] = None) -> float:
        return self.node_visual_radius(node_id, population=population)

    def _resolve_overlaps_pixels(
        self,
        pos: Dict[str, Tuple[float, float]],
        *,
        canvas_width: Optional[float] = None,
        canvas_height: Optional[float] = None,
        iterations: int = 80,
        pad_scale: float = 0.20,
        anchor_pull: Optional[float] = None,
        cleanup_gap_scale: float = 0.0,
    ) -> Dict[str, Tuple[float, float]]:
        """Keep the layout shape from the selected algorithm, but iteratively push nodes apart
        in pixel space so node circles do not overlap. Unlike grid snapping, this preserves the
        visual differences between force/shell/hierarchical/cluster layouts.
        """
        if not pos:
            return {}
        if len(pos) == 1:
            return pos
        keys = list(pos.keys())
        coords = {k: [float(pos[k][0]), float(pos[k][1])] for k in keys}
        radii = {k: self._estimated_node_radius(k, population=len(keys)) for k in keys}
        width, height = (
            (float(canvas_width), float(canvas_height))
            if canvas_width is not None and canvas_height is not None
            else self._layout_canvas_size(keys)
        )
        mean_radius = sum(radii.values()) / max(len(radii), 1)
        pad = max(1.0, mean_radius * max(0.0, float(pad_scale)))
        left = self.VIEWPORT_MARGIN_X
        right = width - self.VIEWPORT_MARGIN_X
        top = self.VIEWPORT_MARGIN_Y
        bottom = height - self.VIEWPORT_MARGIN_Y

        # light attraction toward original positions so the chosen layout remains recognizable
        anchors = {k: (float(pos[k][0]), float(pos[k][1])) for k in keys}
        cell_size = max(26.0, mean_radius * 2.35 + pad)

        for _ in range(iterations):
            moved = False
            buckets: Dict[Tuple[int, int], List[int]] = defaultdict(list)
            for idx, key in enumerate(keys):
                x, y = coords[key]
                cell = (
                    int((x - left) // cell_size),
                    int((y - top) // cell_size),
                )
                buckets[cell].append(idx)
            for i, a in enumerate(keys):
                ra = radii[a]
                ax, ay = coords[a]
                cell = (
                    int((ax - left) // cell_size),
                    int((ay - top) // cell_size),
                )
                for cell_x in range(cell[0] - 1, cell[0] + 2):
                    for cell_y in range(cell[1] - 1, cell[1] + 2):
                        for j in buckets.get((cell_x, cell_y), []):
                            if j <= i:
                                continue
                            b = keys[j]
                            ax, ay = coords[a]
                            bx, by = coords[b]
                            rb = radii[b]
                            dx = bx - ax
                            dy = by - ay
                            dist = math.hypot(dx, dy)
                            min_allowed = ra + rb + pad
                            if dist <= 1e-9:
                                dx = 0.001 * (1 + (i % 7))
                                dy = 0.001 * (1 + ((i + 3) % 5))
                                dist = math.hypot(dx, dy)
                            if dist < min_allowed:
                                push = (min_allowed - dist) / 2.0
                                ux, uy = dx / dist, dy / dist
                                coords[a][0] -= ux * push
                                coords[a][1] -= uy * push
                                coords[b][0] += ux * push
                                coords[b][1] += uy * push
                                moved = True

            # weak spring back to anchors so layout style is preserved
            current_pull = anchor_pull if anchor_pull is not None else (0.015 if len(keys) > 2200 else 0.035)
            for k in keys:
                coords[k][0] = (1.0 - current_pull) * coords[k][0] + current_pull * anchors[k][0]
                coords[k][1] = (1.0 - current_pull) * coords[k][1] + current_pull * anchors[k][1]

            # clamp to viewport
            for k in keys:
                r = radii[k]
                coords[k][0] = min(max(coords[k][0], left + r), right - r)
                coords[k][1] = min(max(coords[k][1], top + r), bottom - r)

            if not moved:
                break

        # final cleanup pass: remove any residual overlaps without pulling back to anchors
        for _ in range(max(12, iterations // 3)):
            moved = False
            buckets: Dict[Tuple[int, int], List[int]] = defaultdict(list)
            for idx, key in enumerate(keys):
                x, y = coords[key]
                cell = (
                    int((x - left) // cell_size),
                    int((y - top) // cell_size),
                )
                buckets[cell].append(idx)
            for i, a in enumerate(keys):
                ra = radii[a]
                ax, ay = coords[a]
                cell = (
                    int((ax - left) // cell_size),
                    int((ay - top) // cell_size),
                )
                for cell_x in range(cell[0] - 1, cell[0] + 2):
                    for cell_y in range(cell[1] - 1, cell[1] + 2):
                        for j in buckets.get((cell_x, cell_y), []):
                            if j <= i:
                                continue
                            b = keys[j]
                            ax, ay = coords[a]
                            bx, by = coords[b]
                            rb = radii[b]
                            dx = bx - ax
                            dy = by - ay
                            dist = math.hypot(dx, dy)
                            min_allowed = ra + rb + pad * max(0.0, float(cleanup_gap_scale))
                            if dist <= 1e-9:
                                dx = 0.001 * (1 + (i % 7))
                                dy = 0.001 * (1 + ((i + 3) % 5))
                                dist = math.hypot(dx, dy)
                            if dist < min_allowed:
                                push = (min_allowed - dist) / 2.0
                                ux, uy = dx / dist, dy / dist
                                coords[a][0] -= ux * push
                                coords[a][1] -= uy * push
                                coords[b][0] += ux * push
                                coords[b][1] += uy * push
                                moved = True
            for k in keys:
                r = radii[k]
                coords[k][0] = min(max(coords[k][0], left + r), right - r)
                coords[k][1] = min(max(coords[k][1], top + r), bottom - r)
            if not moved:
                break

        return {k: (v[0], v[1]) for k, v in coords.items()}

    def _count_pixel_overlaps(self, pos: Dict[str, Tuple[float, float]]) -> int:
        if len(pos) <= 1:
            return 0
        keys = list(pos.keys())
        radii = {k: self._estimated_node_radius(k, population=len(keys)) for k in keys}
        mean_radius = sum(radii.values()) / max(len(radii), 1)
        cell_size = max(32.0, mean_radius * 2.8 + 8.0)
        buckets: Dict[Tuple[int, int], List[int]] = defaultdict(list)
        for idx, key in enumerate(keys):
            x, y = pos[key]
            cell = (
                int((float(x) - self.VIEWPORT_MARGIN_X) // cell_size),
                int((float(y) - self.VIEWPORT_MARGIN_Y) // cell_size),
            )
            buckets[cell].append(idx)
        conflicts = 0
        for i, a in enumerate(keys):
            ax, ay = pos[a]
            ra = radii[a]
            cell = (
                int((float(ax) - self.VIEWPORT_MARGIN_X) // cell_size),
                int((float(ay) - self.VIEWPORT_MARGIN_Y) // cell_size),
            )
            for cell_x in range(cell[0] - 1, cell[0] + 2):
                for cell_y in range(cell[1] - 1, cell[1] + 2):
                    for j in buckets.get((cell_x, cell_y), []):
                        if j <= i:
                            continue
                        b = keys[j]
                        bx, by = pos[b]
                        rb = radii[b]
                        if math.hypot(float(bx) - float(ax), float(by) - float(ay)) + 1e-6 < (ra + rb):
                            conflicts += 1
        return conflicts

    def _resolve_overlaps_pixels_greedy(
        self,
        pos: Dict[str, Tuple[float, float]],
        *,
        canvas_width: float,
        canvas_height: float,
        pad: float = 2.0,
    ) -> Dict[str, Tuple[float, float]]:
        if not pos:
            return {}
        keys = list(pos.keys())
        radii = {k: self._estimated_node_radius(k, population=len(keys)) for k in keys}
        left = self.VIEWPORT_MARGIN_X
        right = float(canvas_width) - self.VIEWPORT_MARGIN_X
        top = self.VIEWPORT_MARGIN_Y
        bottom = float(canvas_height) - self.VIEWPORT_MARGIN_Y
        max_radius = max(radii.values(), default=8.0)
        cell_size = max(24.0, max_radius * 2.0 + pad)
        inner_w = max(1.0, right - left)
        inner_h = max(1.0, bottom - top)
        cols = max(1, int(inner_w // cell_size))
        rows = max(1, int(inner_h // cell_size))
        while cols * rows < len(keys) and cell_size > max_radius * 2.0:
            cell_size = max(max_radius * 2.0, cell_size * 0.94)
            cols = max(1, int(inner_w // cell_size))
            rows = max(1, int(inner_h // cell_size))

        anchors: Dict[str, Dict[str, float]] = {}
        for node_id in keys:
            radius = radii[node_id]
            anchor_x = min(max(float(pos[node_id][0]), left + radius), right - radius)
            anchor_y = min(max(float(pos[node_id][1]), top + radius), bottom - radius)
            desired_col = (anchor_x - left) / max(cell_size, 1e-6)
            desired_row = int(round((anchor_y - top) / max(cell_size, 1e-6)))
            desired_row = min(max(desired_row, 0), rows - 1)
            base_col = math.floor(desired_col)
            base_row = math.floor((anchor_y - top) / max(cell_size, 1e-6))
            frac_x = desired_col - base_col
            frac_y = ((anchor_y - top) / max(cell_size, 1e-6)) - base_row
            anchors[node_id] = {
                'x': anchor_x,
                'y': anchor_y,
                'desired_col': desired_col,
                'desired_row': float(desired_row),
                'frac_x': frac_x,
                'frac_y': frac_y,
            }

        row_bins: List[List[str]] = [[] for _ in range(rows)]
        remaining = [cols for _ in range(rows)]
        ordered = sorted(
            keys,
            key=lambda nid: (
                int(anchors[nid]['desired_row']),
                anchors[nid]['y'],
                anchors[nid]['x'],
                -radii[nid],
            ),
        )
        for node_id in ordered:
            desired_row = int(anchors[node_id]['desired_row'])
            chosen_row = desired_row
            if remaining[desired_row] <= 0:
                for offset in range(1, rows):
                    upper = desired_row - offset
                    lower = desired_row + offset
                    upper_free = upper >= 0 and remaining[upper] > 0
                    lower_free = lower < rows and remaining[lower] > 0
                    if upper_free and lower_free:
                        upper_load = len(row_bins[upper])
                        lower_load = len(row_bins[lower])
                        chosen_row = upper if upper_load <= lower_load else lower
                        break
                    if upper_free:
                        chosen_row = upper
                        break
                    if lower_free:
                        chosen_row = lower
                        break
            row_bins[chosen_row].append(node_id)
            remaining[chosen_row] -= 1

        placed: Dict[str, Tuple[float, float]] = {}
        min_pad = max(1.0, pad * 0.5)
        for row_idx, node_ids in enumerate(row_bins):
            if not node_ids:
                continue
            node_ids.sort(key=lambda nid: (anchors[nid]['desired_col'], anchors[nid]['x'], -radii[nid]))
            count = len(node_ids)
            desired_cols = [max(0.0, min(float(cols - 1), anchors[nid]['desired_col'])) for nid in node_ids]
            assigned_cols = [0] * count
            for idx, col in enumerate(desired_cols):
                min_col = idx
                max_col = cols - (count - idx)
                candidate = int(round(col))
                if idx > 0:
                    candidate = max(candidate, assigned_cols[idx - 1] + 1)
                assigned_cols[idx] = min(max(candidate, min_col), max_col)
            for idx in range(count - 2, -1, -1):
                assigned_cols[idx] = min(assigned_cols[idx], assigned_cols[idx + 1] - 1)
                assigned_cols[idx] = max(assigned_cols[idx], idx)

            for idx, node_id in enumerate(node_ids):
                radius = radii[node_id]
                base_x = left + assigned_cols[idx] * cell_size
                base_y = top + row_idx * cell_size
                offset_x = anchors[node_id]['frac_x'] * cell_size
                offset_y = anchors[node_id]['frac_y'] * cell_size
                offset_x = min(max(offset_x, radius + min_pad), cell_size - radius - min_pad)
                offset_y = min(max(offset_y, radius + min_pad), cell_size - radius - min_pad)
                placed[node_id] = (
                    min(max(base_x + offset_x, left + radius), right - radius),
                    min(max(base_y + offset_y, top + radius), bottom - radius),
                )

        def bucket_key(x: float, y: float) -> Tuple[int, int]:
            return (
                int((x - left) // cell_size),
                int((y - top) // cell_size),
            )

        def build_buckets(points: Dict[str, List[float]]) -> Dict[Tuple[int, int], Set[str]]:
            bucket_map: Dict[Tuple[int, int], Set[str]] = defaultdict(set)
            for nid, (x, y) in points.items():
                bucket_map[bucket_key(float(x), float(y))].add(nid)
            return bucket_map

        def conflicts_at(node_id: str, x: float, y: float, points: Dict[str, List[float]], bucket_map: Dict[Tuple[int, int], Set[str]]) -> bool:
            radius = radii[node_id]
            reach = max(1, int(math.ceil((radius + max_radius + pad) / max(cell_size, 1e-6))))
            cell_x, cell_y = bucket_key(x, y)
            for bx in range(cell_x - reach, cell_x + reach + 1):
                for by in range(cell_y - reach, cell_y + reach + 1):
                    for other_id in bucket_map.get((bx, by), set()):
                        if other_id == node_id:
                            continue
                        ox, oy = points[other_id]
                        min_allowed = radius + radii[other_id] + pad
                        if math.hypot(float(ox) - x, float(oy) - y) + 1e-6 < min_allowed:
                            return True
            return False

        coords = {nid: [float(x), float(y)] for nid, (x, y) in placed.items()}
        bucket_map = build_buckets(coords)
        drift_order = sorted(
            keys,
            key=lambda nid: (
                abs(anchors[nid]['x'] - coords[nid][0]) + abs(anchors[nid]['y'] - coords[nid][1]),
                -radii[nid],
            ),
            reverse=True,
        )
        for _ in range(8):
            moved = False
            for node_id in drift_order:
                radius = radii[node_id]
                cur_x, cur_y = coords[node_id]
                anchor_x = anchors[node_id]['x']
                anchor_y = anchors[node_id]['y']
                move_x = (anchor_x - cur_x) * 0.34
                move_y = (anchor_y - cur_y) * 0.34
                dist = math.hypot(move_x, move_y)
                if dist < 0.35:
                    continue
                max_step = cell_size * 0.38
                step_scale = min(1.0, max_step / max(dist, 1e-6))
                move_x *= step_scale
                move_y *= step_scale
                unit_x = move_x / max(math.hypot(move_x, move_y), 1e-6)
                unit_y = move_y / max(math.hypot(move_x, move_y), 1e-6)
                perp_x = -unit_y
                perp_y = unit_x
                side_step = min(cell_size * 0.22, max(2.0, dist * 0.45))
                candidates = [
                    (cur_x + move_x, cur_y + move_y),
                    (cur_x + move_x * 0.68, cur_y + move_y * 0.68),
                    (cur_x + move_x * 0.52 + perp_x * side_step, cur_y + move_y * 0.52 + perp_y * side_step),
                    (cur_x + move_x * 0.52 - perp_x * side_step, cur_y + move_y * 0.52 - perp_y * side_step),
                    (cur_x + move_x * 0.30, cur_y + move_y * 0.30),
                ]
                old_cell = bucket_key(cur_x, cur_y)
                for cand_x, cand_y in candidates:
                    cand_x = min(max(cand_x, left + radius), right - radius)
                    cand_y = min(max(cand_y, top + radius), bottom - radius)
                    if conflicts_at(node_id, cand_x, cand_y, coords, bucket_map):
                        continue
                    if abs(cand_x - cur_x) <= 1e-3 and abs(cand_y - cur_y) <= 1e-3:
                        continue
                    coords[node_id][0] = cand_x
                    coords[node_id][1] = cand_y
                    new_cell = bucket_key(cand_x, cand_y)
                    bucket_map[old_cell].discard(node_id)
                    bucket_map[new_cell].add(node_id)
                    moved = True
                    break
            if not moved:
                break

        return {nid: (xy[0], xy[1]) for nid, xy in coords.items()}

    def _postprocess_layout_positions(
        self,
        pos: Dict[str, Tuple[float, float]],
        *,
        iterations: int = 80,
    ) -> Dict[str, Tuple[float, float]]:
        if not pos:
            return {}
        width, height = self._layout_canvas_size(pos.keys())
        raw = {nid: (float(x), float(y)) for nid, (x, y) in pos.items()}
        resolved: Dict[str, Tuple[float, float]] = {}
        large_graph = len(raw) > 2200
        max_attempts = 5 if large_graph else 10
        base_iterations = min(iterations, 56) if large_graph else iterations
        for attempt in range(max_attempts):
            normalized = self._normalize_positions(raw, width, height)
            resolved = self._resolve_overlaps_pixels(
                normalized,
                canvas_width=width,
                canvas_height=height,
                iterations=base_iterations + attempt * (8 if large_graph else 16),
            )
            overlap_count = self._count_pixel_overlaps(resolved)
            if overlap_count == 0:
                return resolved
            if large_graph and overlap_count <= max(6, len(raw) // 320):
                return resolved
            density_pressure = min(0.42, overlap_count / max(len(raw), 1) * 0.07)
            growth = 1.16 + density_pressure if large_graph else 1.22 + density_pressure
            width *= growth
            height *= growth
        return resolved

    def _stabilize_saved_layout(self, node_ids: Optional[Iterable[str]] = None, *, iterations: int = 80) -> None:
        ids = [nid for nid in (node_ids or self.nodes.keys()) if nid in self.nodes]
        if not ids:
            return
        graph, _ = self._graph_for_layout()
        target_ids = [nid for nid in ids if nid in graph]
        if not target_ids:
            return
        subgraph = graph.subgraph(target_ids).copy()
        comps = [subgraph.subgraph(c).copy() for c in nx.connected_components(subgraph)] if subgraph.number_of_nodes() else []
        comps.sort(key=lambda g: g.number_of_nodes(), reverse=True)
        component_positions: List[Dict[str, Tuple[float, float]]] = []
        for comp in comps:
            comp_ids = list(comp.nodes())
            raw_local = {nid: (float(self.nodes[nid].x), float(self.nodes[nid].y)) for nid in comp_ids}
            if len(comp_ids) == 1:
                component_positions.append({comp_ids[0]: (0.5, 0.5)})
                continue
            if len(comp_ids) <= 4:
                xs = [float(x) for x, _ in raw_local.values()]
                ys = [float(y) for _, y in raw_local.values()]
                span_x = max(max(xs) - min(xs), 1e-6)
                span_y = max(max(ys) - min(ys), 1e-6)
                if len(comp_ids) == 2:
                    horizontal = span_x >= span_y
                    component_positions.append({
                        comp_ids[0]: (0.30, 0.50) if horizontal else (0.50, 0.30),
                        comp_ids[1]: (0.70, 0.50) if horizontal else (0.50, 0.70),
                    })
                    continue
                if len(comp_ids) == 3:
                    horizontal = span_x >= span_y
                    component_positions.append({
                        comp_ids[0]: (0.24, 0.68) if horizontal else (0.68, 0.24),
                        comp_ids[1]: (0.50, 0.28) if horizontal else (0.28, 0.50),
                        comp_ids[2]: (0.76, 0.68) if horizontal else (0.68, 0.76),
                    })
                    continue
                component_positions.append({
                    comp_ids[0]: (0.30, 0.30),
                    comp_ids[1]: (0.70, 0.30),
                    comp_ids[2]: (0.30, 0.70),
                    comp_ids[3]: (0.70, 0.70),
                })
                continue
            local = raw_local
            xs = [float(x) for x, _ in local.values()]
            ys = [float(y) for _, y in local.values()]
            min_x, max_x = min(xs), max(xs)
            min_y, max_y = min(ys), max(ys)
            span_x = max(max_x - min_x, 1e-6)
            span_y = max(max_y - min_y, 1e-6)
            component_positions.append({
                nid: (
                    (float(x) - min_x) / span_x if span_x > 1e-6 else 0.5,
                    (float(y) - min_y) / span_y if span_y > 1e-6 else 0.5,
                )
                for nid, (x, y) in local.items()
            })
        packed = self._pack_components(subgraph, component_positions)
        stabilized = self._postprocess_layout_positions(packed, iterations=18)
        for nid, (x, y) in stabilized.items():
            self.nodes[nid].x = x
            self.nodes[nid].y = y

    def _hierarchical_layout(self, graph: nx.Graph, node_ids: List[str]) -> Dict[str, Tuple[float, float]]:
        if not node_ids:
            return {}
        roots = [nid for nid in node_ids if self.nodes.get(nid) and self.nodes[nid].kind == 'seed']
        if not roots:
            roots = [max(graph.degree, key=lambda x: x[1])[0]] if graph.number_of_nodes() else [node_ids[0]]
        dist: Dict[str, int] = {}
        queue = deque((root, 0) for root in roots)
        seen = set(roots)
        while queue:
            nid, d = queue.popleft()
            dist[nid] = min(d, dist.get(nid, d))
            for nb in graph.neighbors(nid):
                if nb not in seen:
                    seen.add(nb)
                    queue.append((nb, d + 1))
        current_max = (max(dist.values()) if dist else 0) + 1
        for nid in node_ids:
            dist.setdefault(nid, current_max)
        levels: Dict[int, List[str]] = defaultdict(list)
        for nid, d in dist.items():
            levels[d].append(nid)
        pos: Dict[str, Tuple[float, float]] = {}
        max_level = max(levels.keys()) if levels else 0
        for level, members in sorted(levels.items()):
            members = sorted(members, key=lambda nid: (self.nodes[nid].kind != 'seed', -graph.degree[nid], -self.nodes[nid].score))
            count = max(len(members), 1)
            for idx, nid in enumerate(members):
                x = idx / max(count - 1, 1) if count > 1 else 0.5
                y = level / max(max_level, 1)
                pos[nid] = (x, y)
        return pos

    def _shell_layout(self, graph: nx.Graph, node_ids: List[str]) -> Dict[str, Tuple[float, float]]:
        if not node_ids:
            return {}
        seeds = [nid for nid in node_ids if self.nodes.get(nid) and self.nodes[nid].kind == 'seed']
        degree_rank = sorted(node_ids, key=lambda nid: graph.degree[nid], reverse=True)
        hub_target = max(10, min(max(18, int(math.sqrt(len(node_ids)) * 1.8)), max(10, int(len(node_ids) * 0.06))))
        hubs = [nid for nid in degree_rank if nid not in seeds][:hub_target]
        outer = [nid for nid in degree_rank if nid not in seeds and nid not in hubs]

        shells: List[List[str]] = []
        if seeds:
            shells.append(list(seeds))
        if hubs:
            hub_shell_size = max(10, min(len(hubs), max(14, int(math.sqrt(len(node_ids)) * 1.4))))
            shells.append(hubs[:hub_shell_size])
            outer = hubs[hub_shell_size:] + outer
        if not shells:
            shells.append(list(node_ids[: min(len(node_ids), 12)]))
            outer = [nid for nid in degree_rank if nid not in shells[0]]

        ring_idx = len(shells)
        remaining = list(outer)
        while remaining:
            ring_radius = 0.34 + 0.28 * ring_idx
            circumference = 2.0 * math.pi * max(ring_radius, 0.2)
            capacity = max(20, int(circumference / 0.13))
            take = min(len(remaining), capacity)
            shells.append(remaining[:take])
            remaining = remaining[take:]
            ring_idx += 1

        placed: Dict[str, Tuple[float, float]] = {}
        for shell_idx, shell in enumerate(shells):
            if not shell:
                continue
            radius = 0.16 + 0.26 * shell_idx
            if shell_idx == 0 and len(shell) == 1:
                placed[str(shell[0])] = (0.0, 0.0)
                continue
            count = len(shell)
            angle_offset = shell_idx * 0.31
            for idx, nid in enumerate(shell):
                angle = angle_offset + 2.0 * math.pi * idx / max(count, 1)
                jitter = 0.012 * ((idx % 5) - 2)
                placed[str(nid)] = (
                    (radius + jitter) * math.cos(angle),
                    (radius + jitter) * math.sin(angle),
                )
        return placed

    def _cluster_layout(self, graph: nx.Graph, node_ids: List[str]) -> Dict[str, Tuple[float, float]]:
        if not node_ids:
            return {}
        try:
            communities = list(nx.algorithms.community.greedy_modularity_communities(graph, weight='weight')) if graph.number_of_edges() else []
        except Exception:
            communities = []
        if not communities:
            communities = [set(c) for c in nx.connected_components(graph)] if graph.number_of_edges() else [{nid} for nid in node_ids]
        communities = [set(c) for c in communities]
        communities.sort(key=len, reverse=True)
        community_index: Dict[str, int] = {}
        meta_graph = nx.Graph()
        for idx, members in enumerate(communities):
            meta_graph.add_node(idx, size=len(members))
            for nid in members:
                community_index[str(nid)] = idx
        for source, target, data in graph.edges(data=True):
            src_idx = community_index.get(str(source))
            dst_idx = community_index.get(str(target))
            if src_idx is None or dst_idx is None or src_idx == dst_idx:
                continue
            weight = float(data.get('weight', 1.0) or 1.0)
            if meta_graph.has_edge(src_idx, dst_idx):
                meta_graph[src_idx][dst_idx]['weight'] += weight
            else:
                meta_graph.add_edge(src_idx, dst_idx, weight=weight)
        if meta_graph.number_of_nodes() == 1:
            center_pos = {0: (0.0, 0.0)}
        elif meta_graph.number_of_edges() > 0:
            center_pos = nx.spring_layout(
                meta_graph,
                seed=31,
                weight='weight',
                iterations=260,
                k=max(1.8 / math.sqrt(max(meta_graph.number_of_nodes(), 2)), 0.46),
                scale=1.0,
            )
        else:
            center_pos = {
                idx: (
                    math.cos(idx * (2.0 * math.pi / max(len(communities), 1))),
                    math.sin(idx * (2.0 * math.pi / max(len(communities), 1))),
                )
                for idx in range(len(communities))
            }
        center_pos = {idx: ((float(x) - 0.5) * 8.0, (float(y) - 0.5) * 8.0) for idx, (x, y) in self._positions_to_unit_box(center_pos, inset=0.12).items()}
        community_radii = {idx: max(0.42, 0.18 * math.sqrt(float(len(members)))) for idx, members in enumerate(communities)}
        center_pos = self._resolve_anchor_circles(center_pos, community_radii, gap=0.38, iterations=160, pull=0.07)
        placed: Dict[str, Tuple[float, float]] = {}
        for idx, members in enumerate(communities):
            sub = graph.subgraph(members).copy()
            if sub.number_of_nodes() == 1:
                local = {next(iter(sub.nodes())): (0.5, 0.5)}
            else:
                n = sub.number_of_nodes()
                if n > 400:
                    local = self._organic_component_layout(sub, seed_offset=19 + idx)
                else:
                    local = nx.spring_layout(
                        sub,
                        seed=19 + idx,
                        k=max(2.1 / math.sqrt(max(n, 2)), 0.20),
                        iterations=160 if n > 180 else 260,
                        weight='weight',
                        scale=1.0,
                    )
                    local = self._positions_to_unit_box({str(nid): (float(x), float(y)) for nid, (x, y) in local.items()}, inset=0.12)
            center_x, center_y = center_pos[idx]
            radius = community_radii[idx] * 1.55
            for nid, (x, y) in local.items():
                placed[nid] = (
                    center_x + (float(x) - 0.5) * 2.0 * radius,
                    center_y + (float(y) - 0.5) * 2.0 * radius,
                )
        return placed

    def _force_layout(self, graph: nx.Graph, node_ids: List[str]) -> Dict[str, Tuple[float, float]]:
        if not node_ids:
            return {}
        if graph.number_of_nodes() <= 2:
            return {nid: (idx * 0.8, 0.0) for idx, nid in enumerate(node_ids)}
        if graph.number_of_edges() == 0:
            return self._shell_layout(graph, node_ids)
        comps = [graph.subgraph(c).copy() for c in nx.connected_components(graph)]
        comps.sort(key=lambda g: g.number_of_nodes(), reverse=True)
        component_positions: List[Dict[str, Tuple[float, float]]] = []
        for idx, comp in enumerate(comps):
            if comp.number_of_nodes() == 1:
                component_positions.append({next(iter(comp.nodes())): (0.5, 0.5)})
                continue
            n = comp.number_of_nodes()
            try:
                if n > 650:
                    rel = self._force_large_component_layout(comp, seed_offset=17 + idx)
                    component_positions.append(rel)
                    continue
                else:
                    local = nx.spring_layout(
                        comp,
                        seed=17 + idx,
                        weight='weight',
                        iterations=200 if n > 250 else 360,
                        k=max(2.05 / math.sqrt(max(n, 2)), 0.12),
                        scale=1.0,
                    )
            except Exception:
                local = {nid: (i / max(n - 1, 1), 0.5) for i, nid in enumerate(comp.nodes())}
            rel = self._positions_to_unit_box({str(nid): (float(x), float(y)) for nid, (x, y) in local.items()}, inset=0.08)
            rel = self._min_distance_relax(rel, min_dist=max(0.06, 0.18 / math.sqrt(max(n, 2))), iterations=60)
            component_positions.append(rel)
        return self._pack_components(graph, component_positions, gap_x=1.2, gap_y=1.1)

    def _postprocess_circular_layout_positions(self, pos: Dict[str, Tuple[float, float]]) -> Dict[str, Tuple[float, float]]:
        if not pos:
            return {}
        width, height = self._layout_canvas_size(pos.keys())
        side = max(width, height) * 1.12
        raw = {nid: (float(x), float(y)) for nid, (x, y) in pos.items()}
        resolved: Dict[str, Tuple[float, float]] = {}
        large_graph = len(raw) > 2200
        for attempt in range(6 if large_graph else 9):
            normalized = self._normalize_positions(raw, side, side)
            resolved = self._resolve_overlaps_pixels(
                normalized,
                canvas_width=side,
                canvas_height=side,
                iterations=(36 if large_graph else 64) + attempt * 10,
                pad_scale=0.08,
                anchor_pull=0.045 if large_graph else 0.075,
                cleanup_gap_scale=0.10,
            )
            overlap_count = self._count_pixel_overlaps(resolved)
            if overlap_count == 0:
                return resolved
            if large_graph and overlap_count <= max(4, len(raw) // 520):
                return resolved
            side *= 1.12 if large_graph else 1.18
        return resolved

    def _postprocess_cluster_layout_positions(self, pos: Dict[str, Tuple[float, float]]) -> Dict[str, Tuple[float, float]]:
        if not pos:
            return {}
        width, height = self._layout_canvas_size(pos.keys())
        width *= 1.10
        height *= 1.10
        raw = {nid: (float(x), float(y)) for nid, (x, y) in pos.items()}
        resolved: Dict[str, Tuple[float, float]] = {}
        large_graph = len(raw) > 2200
        for attempt in range(6 if large_graph else 9):
            normalized = self._normalize_positions(raw, width, height)
            resolved = self._resolve_overlaps_pixels(
                normalized,
                canvas_width=width,
                canvas_height=height,
                iterations=(44 if large_graph else 72) + attempt * 12,
                pad_scale=0.10,
                anchor_pull=0.030 if large_graph else 0.050,
                cleanup_gap_scale=0.08,
            )
            overlap_count = self._count_pixel_overlaps(resolved)
            if overlap_count == 0:
                return resolved
            if large_graph and overlap_count <= max(8, len(raw) // 360):
                return resolved
            width *= 1.14 if large_graph else 1.20
            height *= 1.14 if large_graph else 1.20
        return resolved

    def _postprocess_force_layout_positions(self, pos: Dict[str, Tuple[float, float]]) -> Dict[str, Tuple[float, float]]:
        if not pos:
            return {}
        width, height = self._layout_canvas_size(pos.keys())
        width *= 1.22
        height *= 1.22
        raw = {nid: (float(x), float(y)) for nid, (x, y) in pos.items()}
        resolved: Dict[str, Tuple[float, float]] = {}
        large_graph = len(raw) > 2200
        if large_graph:
            width *= 1.14
            height *= 1.14
            for attempt in range(3):
                normalized = self._normalize_positions(raw, width, height)
                resolved = self._resolve_overlaps_pixels(
                    normalized,
                    canvas_width=width,
                    canvas_height=height,
                    iterations=18 + attempt * 6,
                    pad_scale=0.10,
                    anchor_pull=0.003,
                    cleanup_gap_scale=0.04,
                )
                if self._count_pixel_overlaps(resolved) <= max(14, len(raw) // 260):
                    return resolved
                width *= 1.18
                height *= 1.18
            return resolved
        for attempt in range(6 if large_graph else 8):
            normalized = self._normalize_positions(raw, width, height)
            resolved = self._resolve_overlaps_pixels(
                normalized,
                canvas_width=width,
                canvas_height=height,
                iterations=(28 if large_graph else 56) + attempt * 10,
                pad_scale=0.09,
                anchor_pull=0.004 if large_graph else 0.014,
                cleanup_gap_scale=0.05,
            )
            overlap_count = self._count_pixel_overlaps(resolved)
            if overlap_count == 0:
                return resolved
            if large_graph and overlap_count <= max(8, len(raw) // 420):
                return resolved
            width *= 1.16 if large_graph else 1.18
            height *= 1.16 if large_graph else 1.18
        return resolved

    def suggested_label_nodes(self, visible_node_ids: Optional[Set[str]] = None, max_labels: int = 26) -> Set[str]:
        visible_node_ids = visible_node_ids or set(self.nodes.keys())
        graph, _ = self._graph_for_layout()
        selected = set(nid for nid in self.selected_nodes if nid in visible_node_ids)
        if self.active_node_id and self.active_node_id in visible_node_ids:
            selected.add(self.active_node_id)
        seeds = [nid for nid in visible_node_ids if self.nodes.get(nid) and self.nodes[nid].kind == 'seed']
        ranked = sorted(
            visible_node_ids,
            key=lambda nid: (
                nid not in selected,
                self.nodes[nid].kind != 'seed',
                -float(self.nodes[nid].score),
                -float(self.nodes[nid].intensity),
                -graph.degree[nid] if nid in graph else 0,
            ),
        )
        out = set(selected)
        out.update(seeds[: min(8, len(seeds))])
        for nid in ranked:
            if len(out) >= max_labels:
                break
            out.add(nid)
        return out

    def apply_layout(self, layout_name: Optional[str] = None) -> None:
        layout = normalize_layout_name(layout_name or self.layout_name)
        graph, node_ids = self._graph_for_layout()
        if not node_ids:
            self.layout_name = layout
            return
        if len(node_ids) == 1:
            node = self.nodes[node_ids[0]]
            node.x = self.VIEWPORT_WIDTH / 2
            node.y = self.VIEWPORT_HEIGHT / 2
            self.layout_name = layout
            return
        try:
            if layout == DEFAULT_LAYOUT_NAME:
                pos = self._molecular_family_layout(graph, node_ids)
            elif layout == 'Circular':
                pos = self._shell_layout(graph, node_ids)
            elif layout == 'Hierarchical':
                pos = self._hierarchical_layout(graph, node_ids)
            elif layout == 'Clustered':
                pos = self._cluster_layout(graph, node_ids)
            else:
                pos = self._force_layout(graph, node_ids)
        except Exception:
            pos = {nid: (idx, 0.0) for idx, nid in enumerate(node_ids)}
        raw_pos = {nid: (float(x), float(y)) for nid, (x, y) in pos.items()}
        if layout == DEFAULT_LAYOUT_NAME:
            normalized = self._postprocess_cluster_layout_positions(raw_pos)
        elif layout == 'Circular':
            normalized = self._postprocess_circular_layout_positions(raw_pos)
        elif layout == 'Clustered':
            normalized = self._postprocess_cluster_layout_positions(raw_pos)
        elif layout == 'Force-directed':
            normalized = self._postprocess_force_layout_positions(raw_pos)
        else:
            normalized = self._postprocess_layout_positions(raw_pos)
        for nid, (x, y) in normalized.items():
            if nid in self.nodes:
                self.nodes[nid].x = x
                self.nodes[nid].y = y
        self.layout_name = layout

    def copy_for_layout(self) -> 'AppState':
        """Return a lightweight, isolated state for background layout work.

        Candidate tables, spectra, provenance rows, and runtime lookups can be
        several gigabytes in a real project, but layout algorithms never read
        or mutate them.  A full ``deepcopy`` therefore made every layout
        interaction copy the entire qualification result.  This snapshot
        clones only graph objects that layout can mutate and shares the
        read-only analytical payload.
        """
        working = copy.copy(self)
        working.nodes = {node_id: copy.copy(node) for node_id, node in self.nodes.items()}
        working.edges = dict(self.edges)
        working.edge_layers = {
            str(layer_name): (working.edges if layer_name == 'raw' else dict(layer))
            for layer_name, layer in self.edge_layers.items()
        }
        working.edge_layers.setdefault('raw', working.edges)
        working.edge_layers.setdefault('propagation', {})
        working.edge_layers.setdefault('highlight', {})
        working.result_edges = working.edge_layers.get('propagation', {})
        working.selected_nodes = set(self.selected_nodes)
        working.selected_edges = set(self.selected_edges)
        working.subnetwork_node_ids = set(self.subnetwork_node_ids) if self.subnetwork_node_ids is not None else None
        working.subnetwork_focus_node_ids = set(self.subnetwork_focus_node_ids)
        working.cross_cluster_edge_ids = set(self.cross_cluster_edge_ids)
        working._visible_edge_split_cache = {}
        return working

    # ------------------------------------------------------------------
    # graph replacement
    # ------------------------------------------------------------------
    @staticmethod
    def _canonicalize_graph_input(
        nodes: List[NodeData],
        edges: List[EdgeData],
        spectrum_library: Optional[Dict[str, Dict[str, List[Tuple[float, float]]]]],
    ) -> Tuple[
        List[NodeData],
        List[EdgeData],
        Optional[Dict[str, Dict[str, List[Tuple[float, float]]]]],
        bool,
    ]:
        raw_ids = [str(node.node_id).strip() for node in nodes]
        if not raw_ids:
            return nodes, edges, spectrum_library, True

        remap = build_feature_id_remap(raw_ids, context='Network Feature IDs')
        canonical_ids = set(remap.values())

        canonical_nodes: List[NodeData] = []
        for node in nodes:
            row = asdict(node)
            raw_id = str(node.node_id).strip()
            row['node_id'] = remap[raw_id]
            row['label'] = replace_legacy_feature_id_tokens(str(row.get('label', '') or row['node_id']))
            if try_migrate_feature_id(row['label']):
                row['label'] = try_migrate_feature_id(row['label'])
            canonical_nodes.append(NodeData(**row))

        def endpoint(value: Any, context: str) -> str:
            raw = str(value).strip()
            canonical = remap.get(raw) or migrate_feature_id(value, context=context)
            if canonical not in canonical_ids:
                raise FeatureIdError(f'{context} {raw!r} does not reference a network node.')
            return canonical

        canonical_edges: List[EdgeData] = []
        for edge in edges:
            row = asdict(edge)
            row['source'] = endpoint(edge.source, f'Edge {edge.edge_id} source')
            row['target'] = endpoint(edge.target, f'Edge {edge.edge_id} target')
            canonical_edges.append(EdgeData(**row))

        canonical_spectra = spectrum_library
        if spectrum_library is not None:
            raw_spectra = dict(spectrum_library)
            if (
                'default' in raw_spectra
                and 'default' not in canonical_ids
                and DEFAULT_SPECTRUM_KEY not in raw_spectra
            ):
                raw_spectra[DEFAULT_SPECTRUM_KEY] = raw_spectra.pop('default')
            canonical_spectra, _ = migrate_feature_keyed_mapping(
                raw_spectra,
                context='Spectrum library',
                passthrough_keys=(DEFAULT_SPECTRUM_KEY,),
            )
            canonical_spectra.setdefault(
                DEFAULT_SPECTRUM_KEY,
                copy.deepcopy(EMPTY_SPECTRUM_LIBRARY[DEFAULT_SPECTRUM_KEY]),
            )
        return canonical_nodes, canonical_edges, canonical_spectra, True

    def replace_graph(
        self,
        nodes: List[NodeData],
        edges: List[EdgeData],
        spectrum_library: Optional[Dict[str, Dict[str, List[Tuple[float, float]]]]] = None,
        *,
        defer_layout: bool = False,
    ) -> None:
        nodes, edges, spectrum_library, canonical_product_graph = self._canonicalize_graph_input(
            nodes,
            edges,
            spectrum_library,
        )
        self.nodes = {n.node_id: n for n in nodes}
        self.edges = {e.edge_id: e for e in edges}
        self.edge_layers = {'raw': self.edges, 'propagation': {}, 'highlight': {}}
        self._visible_edge_split_cache.clear()
        self.result_edges = {}
        self.selected_nodes.clear()
        self.selected_edges.clear()
        self.subnetwork_node_ids = None
        self.active_edge_id = None
        self.active_node_id = nodes[0].node_id if nodes else None
        if spectrum_library is not None:
            self.spectrum_library = spectrum_library
        self.candidate_profiles_by_signal = {}
        self.support_records_by_signal = {}
        self.propagation_edges_by_signal = {}
        self.structure_meta_by_signal = {}
        self.candidate_meta_by_id = {}
        self.candidate_spectra_by_id = {}
        self.signal_alias_map = {}
        self.candidate_alias_map = {}
        self.runtime_annotation_lookup = {}
        self.runtime_smiles_lookup = {}
        self.feature_id_policy = FEATURE_ID_POLICY if canonical_product_graph else 'illustrative_fixture'
        for nid in self.nodes:
            self.register_signal_alias(nid, [nid])
        if len(nodes) > 100:
            self.show_labels = False
        self.layout_name = DEFAULT_LAYOUT_NAME
        if self.nodes and not defer_layout:
            self.apply_layout(self.layout_name)

    def replace_result_edges(self, edges: List[EdgeData], layer: str = 'propagation') -> None:
        if self.feature_id_policy == FEATURE_ID_POLICY:
            normalized: List[EdgeData] = []
            for edge in edges:
                row = asdict(edge)
                row['source'] = require_feature_id(edge.source, context=f'Result edge {edge.edge_id} source')
                row['target'] = require_feature_id(edge.target, context=f'Result edge {edge.edge_id} target')
                if row['source'] not in self.nodes or row['target'] not in self.nodes:
                    raise FeatureIdError(f'Result edge {edge.edge_id} references a missing Feature ID.')
                normalized.append(EdgeData(**row))
            edges = normalized
        layer_map = {e.edge_id: e for e in edges}
        self.edge_layers[layer] = layer_map
        self._visible_edge_split_cache.clear()
        if layer == 'propagation':
            self.result_edges = layer_map

    # ------------------------------------------------------------------
    # node/edge actions
    # ------------------------------------------------------------------
    def delete_nodes(self, node_ids: Set[str]) -> None:
        if not node_ids:
            return
        removed_edge_ids = [eid for eid, edge in self.edges.items() if edge.source in node_ids or edge.target in node_ids]
        removed_result_ids = [eid for eid, edge in self.result_edges.items() if edge.source in node_ids or edge.target in node_ids]
        for nid in list(node_ids):
            self.nodes.pop(nid, None)
        for eid in removed_edge_ids:
            self.edges.pop(eid, None)
        for eid in removed_result_ids:
            self.result_edges.pop(eid, None)
            self.edge_layers['propagation'].pop(eid, None)
        self._visible_edge_split_cache.clear()
        self.selected_nodes -= node_ids
        self.selected_edges -= set(removed_edge_ids) | set(removed_result_ids)
        if self.active_node_id in node_ids:
            self.active_node_id = next(iter(self.nodes.keys()), None)
        if self.subnetwork_node_ids is not None:
            self.subnetwork_node_ids -= node_ids
            if not self.subnetwork_node_ids:
                self.subnetwork_node_ids = None
        self.log(f'[ACTION] Deleted nodes {", ".join(sorted(node_ids))} and removed {len(removed_edge_ids) + len(removed_result_ids)} connected edges.')
        self.apply_layout(self.layout_name)

    def delete_edges(self, edge_ids: Set[str]) -> None:
        if not edge_ids:
            return
        for eid in list(edge_ids):
            self.edges.pop(eid, None)
            self.result_edges.pop(eid, None)
            self.edge_layers['propagation'].pop(eid, None)
            self.edge_layers['highlight'].pop(eid, None)
        self._visible_edge_split_cache.clear()
        self.selected_edges -= edge_ids
        if self.active_edge_id in edge_ids:
            self.active_edge_id = None
        self.log(f'[ACTION] Deleted edges {", ".join(sorted(edge_ids))}.')
        self.apply_layout(self.layout_name)

    def extract_subnetwork(self, seed_node_ids: Set[str]) -> None:
        if not seed_node_ids:
            return
        focus_ids = {nid for nid in seed_node_ids if nid in self.nodes}
        if not focus_ids:
            return
        keep = set(focus_ids)
        for edge in list(self.edges.values()) + list(self.result_edges.values()):
            if edge.source in keep or edge.target in keep:
                keep.add(edge.source)
                keep.add(edge.target)
        self.subnetwork_node_ids = keep
        self.subnetwork_focus_node_ids = set(focus_ids)
        self.subnetwork_root_node_id = self.active_node_id if self.active_node_id in focus_ids else sorted(focus_ids)[0]
        self.selected_nodes = set(focus_ids)
        self.selected_edges = set()
        self.sync_subnetwork_view_state(['propagation', 'highlight'])
        visible_nodes, _, _ = self.visible_graph_snapshot(['propagation', 'highlight'])
        self.log(f'[ACTION] extract_subnetwork: focus={len(focus_ids)}, scope={len(keep)}, visible_connected={len(visible_nodes)}')
        self.log(f'[ACTION] Extracted a subnetwork from {len(seed_node_ids)} focus features; {len(keep)} features retained.')
        self.apply_layout(self.layout_name)

    def clear_subnetwork(self) -> None:
        self.subnetwork_node_ids = None
        self.subnetwork_focus_node_ids = set()
        self.subnetwork_root_node_id = None
        self.log('[ACTION] Restored the full network view.')
        self.apply_layout(self.layout_name)

    def batch_iterate(self, node_ids: Set[str]) -> None:
        if not node_ids:
            return
        for nid in node_ids:
            node = self.nodes.get(nid)
            if node is None:
                continue
            node.status = next_status(node.status)
            if node.annotation == 'Unassigned':
                node.annotation = 'Seed-guided propagated candidate'
            node.score = min(0.99, round(node.score + (0.14 if node.status == 'preliminary' else 0.09), 2))
        self.log(f'[ACTION] Completed one annotation-propagation pass for {len(node_ids)} features.')

    def confirm_node(self, node_id: str) -> None:
        node = self.nodes.get(node_id)
        if node is None:
            return
        node.status = 'confirmed'
        if node.annotation == 'Unassigned':
            node.annotation = f'Manually accepted feature {node_id}'
        self.log(f'[REVIEW] Feature {node_id} was accepted without altering its analytical score.')

    def reject_node(self, node_id: str) -> None:
        node = self.nodes.get(node_id)
        if node is None:
            return
        node.status = 'conflict'
        self.log(f'[REVIEW] The current annotation for feature {node_id} was rejected without altering its analytical score.')

    def propagate_from_node(self, node_id: str) -> None:
        linked = [e for e in list(self.edges.values()) + list(self.result_edges.values()) if e.source == node_id or e.target == node_id]
        linked = [e for e in linked if e.similarity >= max(self.similarity_threshold, 0.5)]
        targets = []
        for edge in linked:
            target_id = edge.target if edge.source == node_id else edge.source
            if target_id != node_id and target_id in self.nodes:
                targets.append(target_id)
        targets = sorted(set(targets))
        if not targets:
            self.log(f'[ACTION] Feature {node_id} has no similar neighbors above the propagation threshold.')
            return
        for tid in targets:
            node = self.nodes[tid]
            node.status = next_status(node.status)
            if node.annotation == 'Unassigned':
                node.annotation = f'{node_id} propagated hit'
            node.score = min(0.99, round(node.score + 0.08, 2))
        target_set = set(targets)
        self.selected_nodes = target_set
        self.selected_edges = {e.edge_id for e in list(self.edges.values()) + list(self.result_edges.values()) if e.source in target_set | {node_id} and e.target in target_set | {node_id}}
        self.log(f'[ACTION] Propagated from feature {node_id} to {len(targets)} similar features: {", ".join(targets)}.')

    def export_selection_summary(self) -> str:
        return f'Exported the current selection: {len(self.selected_nodes)} features and {len(self.selected_edges)} edges.'

    @staticmethod
    def _migrate_nested_feature_references(value: Any) -> Any:
        if isinstance(value, dict):
            output: Dict[Any, Any] = {}
            for key, item in value.items():
                key_text = str(key)
                if key_text in _FEATURE_REFERENCE_FIELDS:
                    output[key] = optional_migrate_feature_id(item, context=key_text)
                elif key_text in {'support_seed_ids_all', 'support_bridges_all', 'feature_ids'} and isinstance(item, (list, tuple, set)):
                    output[key] = [migrate_feature_id(entry, context=key_text) for entry in item]
                else:
                    output[key] = AppState._migrate_nested_feature_references(item)
            return output
        if isinstance(value, list):
            return [AppState._migrate_nested_feature_references(item) for item in value]
        if isinstance(value, tuple):
            return tuple(AppState._migrate_nested_feature_references(item) for item in value)
        if isinstance(value, set):
            return {AppState._migrate_nested_feature_references(item) for item in value}
        return replace_legacy_feature_id_tokens(value)

    @staticmethod
    def _validate_nested_feature_references(value: Any, *, context: str) -> None:
        if isinstance(value, dict):
            for key, item in value.items():
                key_text = str(key)
                item_context = f'{context}.{key_text}'
                if key_text in _FEATURE_REFERENCE_FIELDS:
                    canonical = optional_require_feature_id(item, context=item_context)
                    if canonical and canonical != str(item).strip():
                        raise FeatureIdError(f'{item_context} is not canonical: {item!r}.')
                elif key_text in {'support_seed_ids_all', 'support_bridges_all', 'feature_ids'} and isinstance(item, (list, tuple, set)):
                    for index, entry in enumerate(item):
                        canonical = require_feature_id(entry, context=f'{item_context}[{index}]')
                        if canonical != str(entry).strip():
                            raise FeatureIdError(f'{item_context}[{index}] is not canonical: {entry!r}.')
                else:
                    AppState._validate_nested_feature_references(item, context=item_context)
        elif isinstance(value, (list, tuple, set)):
            for index, item in enumerate(value):
                AppState._validate_nested_feature_references(item, context=f'{context}[{index}]')

    @staticmethod
    def _canonical_output_feature_id(value: Any, *, context: str) -> str:
        canonical = require_feature_id(value, context=context)
        if canonical != str(value).strip():
            raise FeatureIdError(f'{context} is not canonical: {value!r}.')
        return canonical

    def validate_feature_id_contract(self) -> None:
        """Validate every active product-side Feature-ID location."""
        canonical_nodes: Set[str] = set()
        for key, node in self.nodes.items():
            canonical_key = self._canonical_output_feature_id(key, context='Node mapping key')
            canonical_node = self._canonical_output_feature_id(node.node_id, context=f'Node {key} ID')
            if canonical_key != canonical_node:
                raise FeatureIdError(f'Node mapping key {key!r} does not match node ID {node.node_id!r}.')
            if canonical_key in canonical_nodes:
                raise FeatureIdError(f'Duplicate Feature ID {canonical_key!r}.')
            canonical_nodes.add(canonical_key)

        for layer_name, layer in self.edge_layers.items():
            for edge in layer.values():
                source = self._canonical_output_feature_id(edge.source, context=f'{layer_name} edge {edge.edge_id} source')
                target = self._canonical_output_feature_id(edge.target, context=f'{layer_name} edge {edge.edge_id} target')
                if source not in canonical_nodes or target not in canonical_nodes:
                    raise FeatureIdError(f'{layer_name} edge {edge.edge_id} references a missing Feature ID.')

        for context, values in (
            ('Selected Feature IDs', self.selected_nodes),
            ('Subnetwork Feature IDs', self.subnetwork_node_ids or set()),
            ('Subnetwork focus Feature IDs', self.subnetwork_focus_node_ids),
        ):
            for value in values:
                canonical = self._canonical_output_feature_id(value, context=context)
                if canonical not in canonical_nodes:
                    raise FeatureIdError(f'{context} references a missing Feature ID: {canonical!r}.')
        for context, value in (
            ('Active Feature ID', self.active_node_id),
            ('Subnetwork root Feature ID', self.subnetwork_root_node_id),
        ):
            canonical = optional_require_feature_id(value, context=context)
            if canonical and canonical != str(value).strip():
                raise FeatureIdError(f'{context} is not canonical: {value!r}.')
            if canonical and canonical not in canonical_nodes:
                raise FeatureIdError(f'{context} references a missing Feature ID: {canonical!r}.')

        for context, mapping in (
            ('Candidate profiles', self.candidate_profiles_by_signal),
            ('Support records', self.support_records_by_signal),
            ('Propagation records', self.propagation_edges_by_signal),
            ('Structure metadata', self.structure_meta_by_signal),
        ):
            for key in mapping:
                self._canonical_output_feature_id(key, context=f'{context} key')
            self._validate_nested_feature_references(mapping, context=context)

        for key in self.spectrum_library:
            if key != DEFAULT_SPECTRUM_KEY:
                self._canonical_output_feature_id(key, context='Spectrum library key')
        for alias, canonical in self.signal_alias_map.items():
            self._canonical_output_feature_id(alias, context='Signal alias key')
            self._canonical_output_feature_id(canonical, context='Signal alias value')

    @classmethod
    def _migrate_project_payload(
        cls,
        payload: Dict[str, Any],
        *,
        enforce_feature_ids: bool,
        take_payload_ownership: bool,
    ) -> Tuple[Dict[str, Any], bool, int]:
        source = payload or {}
        source_node_rows = list(source.get('nodes', []) or [])
        source_raw_ids = [str(row.get('node_id', '')).strip() for row in source_node_rows]
        source_is_current_contract = (
            str(source.get('feature_id_policy', '') or '') == FEATURE_ID_POLICY
            and bool(source_raw_ids)
            and all(require_feature_id(value, context='Project Feature ID') == value for value in source_raw_ids)
        )
        # Public payload conversion retains nested isolation.  Archive readers
        # may explicitly transfer ownership of a freshly decoded payload to
        # avoid duplicating multi-gigabyte candidate/provenance caches.
        migrated = (
            dict(source)
            if source_is_current_contract and take_payload_ownership
            else copy.deepcopy(source)
        )
        node_rows = [dict(row) for row in (migrated.get('nodes', []) or [])]
        raw_ids = [str(row.get('node_id', '')).strip() for row in node_rows]
        use_feature_id_contract = enforce_feature_ids or (
            bool(raw_ids) and all(try_migrate_feature_id(value) for value in raw_ids)
        )
        if not use_feature_id_contract:
            return migrated, False, 0

        remap = build_feature_id_remap(raw_ids, context='Project Feature IDs') if raw_ids else {}
        canonical_nodes = set(remap.values())
        migration_count = sum(1 for old, new in remap.items() if old != new)

        def reference(value: Any, *, context: str, optional: bool = False, require_node: bool = False) -> str:
            if optional and (value is None or str(value).strip().lower() in {'', 'nan', 'none', 'null', '<na>'}):
                return ''
            raw = str(value).strip()
            canonical = remap.get(raw) or migrate_feature_id(value, context=context)
            if require_node and canonical not in canonical_nodes:
                raise FeatureIdError(f'{context} {raw!r} does not reference a project node.')
            return canonical

        for row in node_rows:
            raw = str(row.get('node_id', '')).strip()
            row['node_id'] = remap[raw]
            row['label'] = replace_legacy_feature_id_tokens(str(row.get('label', '') or row['node_id']))
            label_feature_id = try_migrate_feature_id(row['label'])
            if label_feature_id:
                row['label'] = label_feature_id

        def migrate_edges(rows: Iterable[Dict[str, Any]], *, context: str) -> List[Dict[str, Any]]:
            output = []
            seen_edge_ids: Set[str] = set()
            for row in rows or []:
                fixed = dict(row)
                edge_id = str(fixed.get('edge_id', '')).strip()
                if edge_id in seen_edge_ids:
                    raise FeatureIdError(f'{context} contains duplicate edge ID {edge_id!r}.')
                seen_edge_ids.add(edge_id)
                fixed['source'] = reference(fixed.get('source'), context=f'{context} {edge_id} source', require_node=True)
                fixed['target'] = reference(fixed.get('target'), context=f'{context} {edge_id} target', require_node=True)
                output.append(fixed)
            return output

        migrated['nodes'] = node_rows
        migrated['edges'] = migrate_edges(migrated.get('edges', []) or [], context='Project edges')
        migrated_layers: Dict[str, List[Dict[str, Any]]] = {}
        for layer_name, rows in (migrated.get('edge_layers', {}) or {}).items():
            migrated_layers[str(layer_name)] = migrate_edges(rows or [], context=f'Project {layer_name} edges')
        migrated['edge_layers'] = migrated_layers

        for key in ('selected_nodes', 'subnetwork_node_ids', 'subnetwork_focus_node_ids'):
            values = migrated.get(key)
            if values:
                migrated[key] = sorted({reference(value, context=key, require_node=True) for value in values})
        for key in ('active_node_id', 'subnetwork_root_node_id'):
            migrated[key] = reference(migrated.get(key), context=key, optional=True, require_node=True) or None

        raw_spectra = dict(migrated.get('spectrum_library', {}) or {})
        if (
            'default' in raw_spectra
            and 'default' not in canonical_nodes
            and DEFAULT_SPECTRUM_KEY not in raw_spectra
        ):
            raw_spectra[DEFAULT_SPECTRUM_KEY] = raw_spectra.pop('default')
        spectra, spectrum_collisions = migrate_feature_keyed_mapping(
            raw_spectra,
            context='Project spectrum library',
            passthrough_keys=(DEFAULT_SPECTRUM_KEY,),
        )
        migrated['spectrum_library'] = spectra
        migration_count += len(spectrum_collisions)

        for key in (
            'candidate_profiles_by_signal',
            'support_records_by_signal',
            'propagation_edges_by_signal',
            'structure_meta_by_signal',
        ):
            original = migrated.get(key, {}) or {}
            if source_is_current_contract:
                transformed = {}
                for raw_key, value in original.items():
                    canonical_key = require_feature_id(raw_key, context=f'Project {key} key')
                    if canonical_key != str(raw_key).strip():
                        raise FeatureIdError(f'Project {key} key is not canonical: {raw_key!r}.')
                    cls._validate_nested_feature_references(value, context=f'Project {key}.{canonical_key}')
                    transformed[canonical_key] = value
            else:
                transformed = {
                    raw_key: cls._migrate_nested_feature_references(value)
                    for raw_key, value in original.items()
                }
            fixed, collisions = migrate_feature_keyed_mapping(transformed, context=f'Project {key}')
            migrated[key] = fixed
            migration_count += len(collisions)

        migrated['logs'] = [replace_legacy_feature_id_tokens(str(message)) for message in migrated.get('logs', []) or []]
        # Legacy aliases are accepted only while reading.  Rebuilding them from
        # canonical nodes prevents old spellings from surviving in state.
        migrated['signal_alias_map'] = {node_id: node_id for node_id in sorted(canonical_nodes)}
        project_config = dict(migrated.get('project_config', {}) or {})
        project_config['FEATURE_ID_POLICY'] = FEATURE_ID_POLICY
        migrated['project_config'] = project_config
        migrated['feature_id_policy'] = FEATURE_ID_POLICY
        return migrated, True, migration_count

    def _normalize_spectrum_library(self, payload: Dict[str, Any]) -> Dict[str, Dict[str, List[Tuple[float, float]]]]:
        output: Dict[str, Dict[str, List[Tuple[float, float]]]] = {}
        for node_id, bundle in (payload or {}).items():
            if not isinstance(bundle, dict):
                continue
            fixed: Dict[str, List[Tuple[float, float]]] = {}
            for mode in ['query', 'simulated', 'seed']:
                peaks = bundle.get(mode, [])
                fixed[mode] = [(float(a), float(b)) for a, b in peaks] if peaks else []
            output[str(node_id)] = fixed
        if DEFAULT_SPECTRUM_KEY not in output:
            output[DEFAULT_SPECTRUM_KEY] = copy.deepcopy(
                EMPTY_SPECTRUM_LIBRARY[DEFAULT_SPECTRUM_KEY]
            )
        return output

    @staticmethod
    def _has_saved_layout(nodes: Dict[str, NodeData]) -> bool:
        if not nodes:
            return False
        coords: List[Tuple[float, float]] = []
        for node in nodes.values():
            try:
                x = float(node.x)
                y = float(node.y)
            except Exception:
                return False
            if not math.isfinite(x) or not math.isfinite(y):
                return False
            coords.append((round(x, 3), round(y, 3)))
        return len(nodes) <= 1 or len(set(coords)) > 1

    def to_payload(self, *, enforce_feature_ids: bool = False) -> Dict[str, Any]:
        if enforce_feature_ids or self.feature_id_policy == FEATURE_ID_POLICY:
            self.validate_feature_id_contract()
        project_config = dict(self.project_config)
        project_config['FEATURE_ID_POLICY'] = FEATURE_ID_POLICY
        return {
            'nodes': [asdict(n) for n in self.nodes.values()],
            'edges': [asdict(e) for e in self.edges.values()],
            'edge_layers': {name: [asdict(e) for e in layer.values()] for name, layer in self.edge_layers.items()},
            'logs': self.logs,
            'selected_nodes': sorted(self.selected_nodes),
            'selected_edges': sorted(self.selected_edges),
            'active_node_id': self.active_node_id,
            'active_edge_id': self.active_edge_id,
            'subnetwork_node_ids': sorted(self.subnetwork_node_ids) if self.subnetwork_node_ids else None,
            'subnetwork_focus_node_ids': sorted(self.subnetwork_focus_node_ids),
            'subnetwork_root_node_id': self.subnetwork_root_node_id,
            'similarity_threshold': self.similarity_threshold,
            'iteration_rounds': self.iteration_rounds,
            'compare_mode': self.compare_mode,
            'show_labels': self.show_labels,
            'layout_name': self.layout_name,
            'edge_top_k_per_node': self.edge_top_k_per_node,
            'show_cross_cluster_bridges': self.show_cross_cluster_bridges,
            'show_isolated_nodes': self.show_isolated_nodes,
            'project_config': project_config,
            'spectrum_library': self.spectrum_library,
            'last_output_dir': self.last_output_dir,
            'feature_id_policy': self.feature_id_policy,
            'signal_alias_map': self.signal_alias_map,
            'candidate_alias_map': self.candidate_alias_map,
            'candidate_profiles_by_signal': self.candidate_profiles_by_signal,
            'support_records_by_signal': self.support_records_by_signal,
            'propagation_edges_by_signal': self.propagation_edges_by_signal,
            'structure_meta_by_signal': self.structure_meta_by_signal,
            'candidate_meta_by_id': self.candidate_meta_by_id,
            'candidate_spectra_by_id': self.candidate_spectra_by_id,
            'runtime_annotation_lookup': self.runtime_annotation_lookup,
            'runtime_smiles_lookup': self.runtime_smiles_lookup,
        }

    @classmethod
    def from_payload(
        cls,
        payload: Dict[str, Any],
        *,
        recompute_layout: bool = False,
        enforce_feature_ids: bool = False,
        take_payload_ownership: bool = False,
    ) -> 'AppState':
        """Create state from a payload.

        The default isolates all nested mutable data from ``payload``.  Readers
        that have just decoded a private payload may opt into ownership
        transfer to avoid a second multi-gigabyte copy.
        """
        payload, feature_id_contract, migration_count = cls._migrate_project_payload(
            payload,
            enforce_feature_ids=enforce_feature_ids,
            take_payload_ownership=take_payload_ownership,
        )
        state = cls(with_demo_graph=False, apply_default_layout=False)
        state.nodes = {n['node_id']: NodeData(**n) for n in payload.get('nodes', [])}
        state.edges = {e['edge_id']: EdgeData(**e) for e in payload.get('edges', [])}
        state.edge_layers = {'raw': state.edges, 'propagation': {}, 'highlight': {}}
        for layer_name, items in (payload.get('edge_layers', {}) or {}).items():
            if layer_name == 'raw':
                continue
            state.edge_layers[layer_name] = {e['edge_id']: EdgeData(**e) for e in items}
        state.result_edges = state.edge_layers.get('propagation', {})
        state.logs = payload.get('logs', [])
        state.selected_nodes = set(payload.get('selected_nodes', []))
        state.selected_edges = set(payload.get('selected_edges', []))
        state.active_node_id = payload.get('active_node_id')
        state.active_edge_id = payload.get('active_edge_id')
        subnet = payload.get('subnetwork_node_ids')
        state.subnetwork_node_ids = set(subnet) if subnet else None
        state.subnetwork_focus_node_ids = set(payload.get('subnetwork_focus_node_ids', []) or [])
        state.subnetwork_root_node_id = payload.get('subnetwork_root_node_id')
        if state.subnetwork_node_ids and not state.subnetwork_focus_node_ids and state.active_node_id in state.subnetwork_node_ids:
            state.subnetwork_focus_node_ids = {state.active_node_id}
        if state.subnetwork_node_ids and state.subnetwork_root_node_id not in state.subnetwork_node_ids:
            state.subnetwork_root_node_id = next(iter(sorted(state.subnetwork_focus_node_ids)), None)
        state.similarity_threshold = float(payload.get('similarity_threshold', 0.65))
        state.iteration_rounds = int(payload.get('iteration_rounds', 4))
        state.compare_mode = payload.get('compare_mode', 'simulated')
        state.show_labels = bool(payload.get('show_labels', True))
        state.layout_name = normalize_layout_name(payload.get('layout_name', DEFAULT_LAYOUT_NAME))
        state.project_config = normalize_project_config(payload.get('project_config', {}) or {})
        state.edge_top_k_per_node = int(
            payload.get(
                'edge_top_k_per_node',
                state.project_config.get('NETWORK_DISPLAY_TOPK_PER_NODE', 10),
            )
            or 0
        )
        state.show_cross_cluster_bridges = bool(
            payload.get(
                'show_cross_cluster_bridges',
                state.project_config.get('SHOW_CROSS_CLUSTER_BRIDGES', True),
            )
        )
        state.show_isolated_nodes = bool(
            payload.get(
                'show_isolated_nodes',
                state.project_config.get('SHOW_ISOLATED_NODES', False),
            )
        )
        state.project_config['NETWORK_DISPLAY_TOPK_PER_NODE'] = state.edge_top_k_per_node
        state.project_config['SHOW_CROSS_CLUSTER_BRIDGES'] = state.show_cross_cluster_bridges
        state.project_config['SHOW_ISOLATED_NODES'] = state.show_isolated_nodes
        state.spectrum_library = state._normalize_spectrum_library(payload.get('spectrum_library', {}))
        state.last_output_dir = str(payload.get('last_output_dir', '') or '')
        state.feature_id_policy = FEATURE_ID_POLICY if feature_id_contract else str(
            payload.get('feature_id_policy', 'illustrative_fixture') or 'illustrative_fixture'
        )
        state.signal_alias_map = {str(k): str(v) for k, v in (payload.get('signal_alias_map', {}) or {}).items()}
        state.candidate_alias_map = {str(k): str(v) for k, v in (payload.get('candidate_alias_map', {}) or {}).items()}
        state.candidate_profiles_by_signal = payload.get('candidate_profiles_by_signal', {}) or {}
        state.support_records_by_signal = payload.get('support_records_by_signal', {}) or {}
        state.propagation_edges_by_signal = payload.get('propagation_edges_by_signal', {}) or {}
        state.structure_meta_by_signal = payload.get('structure_meta_by_signal', {}) or {}
        state.candidate_meta_by_id = payload.get('candidate_meta_by_id', {}) or {}
        state.candidate_spectra_by_id = payload.get('candidate_spectra_by_id', {}) or {}
        state.runtime_annotation_lookup = payload.get('runtime_annotation_lookup', {}) or {}
        state.runtime_smiles_lookup = payload.get('runtime_smiles_lookup', {}) or {}
        if feature_id_contract:
            state.signal_alias_map = {}
            for nid in state.nodes:
                state.register_signal_alias(nid, [nid])
            if migration_count:
                state.log(f'[INFO] Normalized {migration_count} Feature-ID reference(s) without changing identity.')
        elif not state.signal_alias_map:
            for nid in state.nodes:
                state.register_signal_alias(nid, [nid])
        if state.nodes and recompute_layout:
            state.apply_layout(state.layout_name)
        elif state.nodes and cls._has_saved_layout(state.nodes):
            # A project archive stores presentation coordinates explicitly.
            # Preserve them exactly; re-stabilizing a valid saved layout made
            # reopening a large project perform a second full layout pass.
            pass
        elif state.nodes:
            state.apply_layout(state.layout_name)
        return state

    def save_project(self, path: Path) -> None:
        path.write_text(json.dumps(self.to_payload(enforce_feature_ids=True), ensure_ascii=False, indent=2), encoding='utf-8')

    @classmethod
    def load_project(cls, path: Path) -> 'AppState':
        payload = json.loads(path.read_text(encoding='utf-8'))
        return cls.from_payload(payload, enforce_feature_ids=True, take_payload_ownership=True)
