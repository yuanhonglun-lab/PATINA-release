from __future__ import annotations

import copy
import math
import unittest
from typing import Dict, Iterable, List, Sequence, Set, Tuple

import networkx as nx

from iterative_annotation_studio.models.network_models import EdgeData, NodeData
from iterative_annotation_studio.state import AppState, DEFAULT_LAYOUT_NAME, LAYOUT_NAMES


def _node(node_id: str, *, x: float = 0.0, y: float = 0.0) -> NodeData:
    return NodeData(
        node_id=node_id,
        label=node_id,
        mz=100.0,
        rt=1.0,
        intensity=1.0,
        formula='',
        status='unknown',
        annotation='Unassigned',
        x=x,
        y=y,
        score=0.0,
        kind='unknown',
    )


def _edge(
    edge_id: str,
    source: str,
    target: str,
    similarity: float,
    *,
    matched: int = 5,
    label: str = 'cosine',
) -> EdgeData:
    return EdgeData(edge_id, source, target, similarity, label, matched)


def _endpoint(edge: EdgeData) -> frozenset[str]:
    return frozenset((edge.source, edge.target))


def _component_box(state: AppState, members: Iterable[str]) -> Tuple[float, float, float, float]:
    points = [(state.nodes[node_id].x, state.nodes[node_id].y) for node_id in members]
    return (
        min(point[0] for point in points),
        min(point[1] for point in points),
        max(point[0] for point in points),
        max(point[1] for point in points),
    )


def _boxes_overlap(
    first: Tuple[float, float, float, float],
    second: Tuple[float, float, float, float],
    *,
    tolerance: float = 1e-6,
) -> bool:
    return (
        min(first[2], second[2]) - max(first[0], second[0]) > tolerance
        and min(first[3], second[3]) - max(first[1], second[1]) > tolerance
    )


def _row_major_component_order(
    component_boxes: Sequence[Tuple[Set[str], Tuple[float, float, float, float]]],
) -> List[Set[str]]:
    """Recover the visual shelf order without assuming equal family heights."""
    remaining = sorted(component_boxes, key=lambda item: (item[1][1], item[1][0], sorted(item[0])))
    overall_top = min(item[1][1] for item in remaining)
    overall_bottom = max(item[1][3] for item in remaining)
    # Pixel overlap relaxation can shift a singleton or a two-node horizontal
    # family by a handful of pixels.  Treat those small shifts as one shelf row,
    # while keeping the much larger inter-row gap distinct.
    row_tolerance = max(1.0, (overall_bottom - overall_top) * 0.08)
    rows: List[List[Tuple[Set[str], Tuple[float, float, float, float]]]] = []
    while remaining:
        first = remaining.pop(0)
        row = [first]
        row_top = first[1][1]
        deferred: List[Tuple[Set[str], Tuple[float, float, float, float]]] = []
        for item in remaining:
            box = item[1]
            if abs(box[1] - row_top) <= row_tolerance:
                row.append(item)
                row_top = min(row_top, box[1])
            else:
                deferred.append(item)
        row.sort(key=lambda item: (item[1][0], item[1][1], sorted(item[0])))
        rows.append(row)
        remaining = deferred
    return [members for row in rows for members, _box in row]


def _family_fixture() -> Tuple[List[NodeData], List[EdgeData], List[Set[str]]]:
    families = [
        {f'A{index}' for index in range(9)},
        {f'B{index}' for index in range(4)},
        {f'C{index}' for index in range(2)},
        {'D0'},
    ]
    nodes = [_node(node_id) for family in families for node_id in sorted(family)]
    edges: List[EdgeData] = []
    edge_index = 0
    for family in families:
        ordered = sorted(family)
        for source, target in zip(ordered, ordered[1:]):
            edge_index += 1
            edges.append(_edge(f'family-{edge_index}', source, target, 0.91))
    return nodes, edges, families


class NetworkLayoutContractTests(unittest.TestCase):
    def test_new_project_uses_molecular_family_mutual_topk_defaults(self) -> None:
        state = AppState(with_demo_graph=False, apply_default_layout=False)
        self.assertEqual(state.layout_name, DEFAULT_LAYOUT_NAME)
        self.assertEqual(DEFAULT_LAYOUT_NAME, 'Cytoscape')
        self.assertEqual(state.edge_top_k_per_node, 10)
        self.assertTrue(state.show_cross_cluster_bridges)
        self.assertFalse(state.show_isolated_nodes)
        self.assertEqual(state.project_config['NETWORK_DISPLAY_TOPK_PER_NODE'], 10)
        self.assertTrue(state.project_config['SHOW_CROSS_CLUSTER_BRIDGES'])
        self.assertFalse(state.project_config['SHOW_ISOLATED_NODES'])

    def test_mutual_topk_is_degree_capped_and_independent_of_active_node(self) -> None:
        nodes = [_node(f'N{index}') for index in range(7)]
        edges: List[EdgeData] = []
        edge_index = 0
        for left in range(len(nodes)):
            for right in range(left + 1, len(nodes)):
                edge_index += 1
                # Unique scores make every endpoint's ranking deterministic.
                similarity = 0.99 - edge_index * 0.01
                edges.append(_edge(f'E{edge_index:02d}', f'N{left}', f'N{right}', similarity, matched=20 - edge_index))

        state = AppState(with_demo_graph=False, apply_default_layout=False)
        state.nodes = {node.node_id: node for node in nodes}
        state.edges = {edge.edge_id: edge for edge in edges}
        state.edge_layers = {'raw': state.edges, 'propagation': {}, 'highlight': {}}
        state.similarity_threshold = 0.0
        state.edge_top_k_per_node = 2
        state.show_cross_cluster_bridges = True

        state.active_node_id = 'N0'
        first_ids = {edge.edge_id for edge in state.visible_edges()}
        state.active_node_id = 'N6'
        second_ids = {edge.edge_id for edge in state.visible_edges()}

        self.assertEqual(first_ids, second_ids)
        displayed = nx.Graph()
        displayed.add_nodes_from(state.nodes)
        displayed.add_edges_from((edge.source, edge.target) for edge in state.visible_edges())
        self.assertLessEqual(max(dict(displayed.degree()).values()), 2)
        self.assertTrue(first_ids, 'The deterministic dense fixture should retain at least one mutual edge.')

    def test_visible_edge_cache_reuses_topk_result_and_tracks_filter_changes(self) -> None:
        nodes = [_node(f'N{index}') for index in range(7)]
        edges = [
            _edge(f'E{left}-{right}', f'N{left}', f'N{right}', 0.99 - (left * 7 + right) * 0.01)
            for left in range(7)
            for right in range(left + 1, 7)
        ]
        state = AppState(with_demo_graph=False, apply_default_layout=False)
        state.nodes = {node.node_id: node for node in nodes}
        state.edges = {edge.edge_id: edge for edge in edges}
        state.edge_layers = {'raw': state.edges, 'propagation': {}, 'highlight': {}}
        state.similarity_threshold = 0.0
        state.edge_top_k_per_node = 2
        state.show_cross_cluster_bridges = True

        first_raw, first_result = state._visible_edge_split(['propagation', 'highlight'])
        second_raw, second_result = state._visible_edge_split(['propagation', 'highlight'])
        self.assertIs(first_raw, second_raw)
        self.assertIs(first_result, second_result)
        self.assertEqual(len(state._visible_edge_split_cache), 1)

        state.similarity_threshold = 0.94
        filtered_raw, _ = state._visible_edge_split(['propagation', 'highlight'])
        self.assertLess(len(filtered_raw), len(first_raw))
        self.assertEqual(len(state._visible_edge_split_cache), 2)

        state.replace_result_edges([_edge('prop', 'N0', 'N1', 0.98, label='propagation')])
        self.assertEqual(state._visible_edge_split_cache, {})

    def test_layout_graph_exactly_uses_visible_raw_and_propagation_edges(self) -> None:
        nodes = [_node(node_id) for node_id in ('A', 'B', 'C', 'D', 'E')]
        raw_edges = [
            _edge('raw-visible', 'A', 'B', 0.91),
            _edge('raw-below-threshold', 'B', 'C', 0.40),
            _edge('raw-visible-2', 'C', 'D', 0.82),
        ]
        propagation_edges = [_edge('prop-visible', 'B', 'D', 0.77, label='propagation')]
        highlight_edges = [_edge('highlight-only', 'D', 'E', 0.99, label='highlight')]

        state = AppState(with_demo_graph=False, apply_default_layout=False)
        state.nodes = {node.node_id: node for node in nodes}
        state.edges = {edge.edge_id: edge for edge in raw_edges}
        state.edge_layers = {
            'raw': state.edges,
            'propagation': {edge.edge_id: edge for edge in propagation_edges},
            'highlight': {edge.edge_id: edge for edge in highlight_edges},
        }
        state.result_edges = state.edge_layers['propagation']
        state.similarity_threshold = 0.65
        state.edge_top_k_per_node = 0
        state.show_cross_cluster_bridges = True

        visible_raw, visible_propagation = state._visible_edge_split(['propagation'])
        graph, node_ids = state._graph_for_layout()

        expected_endpoints = {_endpoint(edge) for edge in visible_raw + visible_propagation}
        actual_endpoints = {frozenset((source, target)) for source, target in graph.edges()}
        self.assertEqual(actual_endpoints, expected_endpoints)
        self.assertEqual(set(node_ids), {'A', 'B', 'C', 'D'})
        visible_nodes, _, _ = state.visible_graph_snapshot(['propagation', 'highlight'])
        # The highlight overlay can temporarily reveal E in the scene, but it
        # remains visual-only and cannot alter the analytical family layout.
        self.assertEqual(set(visible_nodes), set(state.nodes))
        self.assertNotIn(frozenset(('B', 'C')), actual_endpoints)
        self.assertNotIn(frozenset(('D', 'E')), actual_endpoints)

    def test_molecular_family_layout_hides_singletons_and_packs_connected_families_by_size(self) -> None:
        nodes, edges, families = _family_fixture()
        connected_families = families[:-1]
        isolated_id = next(iter(families[-1]))
        first = AppState(with_demo_graph=False, apply_default_layout=False)
        first.similarity_threshold = 0.0
        first.edge_top_k_per_node = 10
        first.show_cross_cluster_bridges = True
        first.replace_graph(nodes, edges, defer_layout=False)

        reverse_nodes = [_node(node.node_id) for node in reversed(nodes)]
        reverse_edges = list(reversed(edges))
        second = AppState(with_demo_graph=False, apply_default_layout=False)
        second.similarity_threshold = 0.0
        second.edge_top_k_per_node = 10
        second.show_cross_cluster_bridges = True
        second.replace_graph(reverse_nodes, reverse_edges, defer_layout=False)

        self.assertEqual(first.layout_name, DEFAULT_LAYOUT_NAME)
        self.assertEqual(DEFAULT_LAYOUT_NAME, 'Cytoscape')
        first_graph, first_layout_ids = first._graph_for_layout()
        visible_nodes, _, _ = first.visible_graph_snapshot()
        self.assertNotIn(isolated_id, first_layout_ids)
        self.assertNotIn(isolated_id, first_graph)
        self.assertNotIn(isolated_id, visible_nodes)
        self.assertEqual(first.visible_family_sizes(), [9, 4, 2])
        for family in connected_families:
            for node_id in family:
                self.assertTrue(math.isfinite(first.nodes[node_id].x))
                self.assertTrue(math.isfinite(first.nodes[node_id].y))
                self.assertAlmostEqual(first.nodes[node_id].x, second.nodes[node_id].x, places=6)
                self.assertAlmostEqual(first.nodes[node_id].y, second.nodes[node_id].y, places=6)

        # Hiding the singleton is presentation-only; its feature record remains
        # available to the left-side feature list and project data.
        self.assertIn(isolated_id, first.nodes)
        self.assertEqual((first.nodes[isolated_id].x, first.nodes[isolated_id].y), (0.0, 0.0))

        component_boxes = [(family, _component_box(first, family)) for family in connected_families]
        for index, (_members, box) in enumerate(component_boxes):
            for _other_members, other_box in component_boxes[index + 1 :]:
                self.assertFalse(_boxes_overlap(box, other_box), (box, other_box))

        visual_order = _row_major_component_order(component_boxes)
        self.assertEqual([len(family) for family in visual_order], [9, 4, 2])

    def test_selected_singleton_is_temporarily_visible_but_not_added_to_layout_families(self) -> None:
        nodes, edges, families = _family_fixture()
        isolated_id = next(iter(families[-1]))
        state = AppState(with_demo_graph=False, apply_default_layout=False)
        state.similarity_threshold = 0.0
        state.replace_graph(nodes, edges, defer_layout=False)

        state.selected_nodes = {isolated_id}
        visible_nodes, _, _ = state.visible_graph_snapshot()
        layout_graph, layout_ids = state._graph_for_layout()

        self.assertIn(isolated_id, visible_nodes)
        self.assertNotIn(isolated_id, layout_graph)
        self.assertNotIn(isolated_id, layout_ids)
        self.assertEqual(state.visible_family_sizes(), [9, 4, 2])

    def test_explicitly_focusing_a_singleton_creates_a_real_one_feature_subnetwork(self) -> None:
        nodes, edges, families = _family_fixture()
        isolated_id = next(iter(families[-1]))
        state = AppState(with_demo_graph=False, apply_default_layout=False)
        state.similarity_threshold = 0.0
        state.replace_graph(nodes, edges, defer_layout=False)

        state.extract_subnetwork({isolated_id})
        visible_nodes, raw_edges, result_edges = state.visible_graph_snapshot()
        layout_graph, layout_ids = state._graph_for_layout()

        self.assertEqual(state.subnetwork_node_ids, {isolated_id})
        self.assertEqual(set(visible_nodes), {isolated_id})
        self.assertEqual(raw_edges + result_edges, [])
        self.assertEqual(set(layout_ids), {isolated_id})
        self.assertEqual(set(layout_graph), {isolated_id})
        self.assertEqual(state.visible_family_sizes(), [1])

    def test_focused_singleton_wins_over_unrelated_edges_in_the_same_scope(self) -> None:
        state = AppState(with_demo_graph=False, apply_default_layout=False)
        state.nodes = {node_id: _node(node_id) for node_id in ('FOCUS', 'A', 'B')}
        edge = _edge('A-B', 'A', 'B', 0.9)
        state.edges = {edge.edge_id: edge}
        state.edge_layers = {'raw': state.edges, 'propagation': {}, 'highlight': {}}
        state.similarity_threshold = 0.0
        state.subnetwork_node_ids = {'FOCUS', 'A', 'B'}
        state.subnetwork_focus_node_ids = {'FOCUS'}
        state.subnetwork_root_node_id = 'FOCUS'
        state.active_node_id = 'FOCUS'

        visible_nodes, raw_edges, result_edges = state.visible_graph_snapshot()

        self.assertEqual(set(visible_nodes), {'FOCUS'})
        self.assertEqual(raw_edges + result_edges, [])

    def test_layout_topk_and_isolate_visibility_persist_with_legacy_layout_aliases(self) -> None:
        nodes, edges, _families = _family_fixture()
        state = AppState(with_demo_graph=False, apply_default_layout=False)
        state.similarity_threshold = 0.0
        state.edge_top_k_per_node = 3
        state.show_cross_cluster_bridges = True
        state.show_isolated_nodes = False
        state.project_config['SHOW_ISOLATED_NODES'] = False
        state.replace_graph(nodes, edges, defer_layout=False)

        restored = AppState.from_payload(state.to_payload())
        self.assertEqual(restored.layout_name, DEFAULT_LAYOUT_NAME)
        self.assertEqual(restored.edge_top_k_per_node, 3)
        self.assertFalse(restored.show_isolated_nodes)
        self.assertFalse(restored.project_config['SHOW_ISOLATED_NODES'])
        self.assertEqual(restored.project_config['NETWORK_DISPLAY_TOPK_PER_NODE'], 3)

        visible_payload = state.to_payload()
        visible_payload['show_isolated_nodes'] = True
        visible_payload['project_config']['SHOW_ISOLATED_NODES'] = True
        visible = AppState.from_payload(visible_payload)
        self.assertTrue(visible.show_isolated_nodes)
        self.assertTrue(visible.project_config['SHOW_ISOLATED_NODES'])

        legacy_payload = state.to_payload()
        legacy_payload['layout_name'] = 'GNPS-style'
        legacy_payload['edge_top_k_per_node'] = 6
        legacy = AppState.from_payload(legacy_payload)
        self.assertEqual(legacy.layout_name, 'Cytoscape')
        self.assertEqual(legacy.edge_top_k_per_node, 6)

        force_payload = state.to_payload()
        force_payload['layout_name'] = 'Force-directed'
        force = AppState.from_payload(force_payload)
        self.assertEqual(force.layout_name, 'Force-directed')

    def test_every_exposed_layout_mode_is_functional(self) -> None:
        nodes, edges, _families = _family_fixture()
        state = AppState(with_demo_graph=False, apply_default_layout=False)
        state.similarity_threshold = 0.0
        state.edge_top_k_per_node = 10
        state.show_cross_cluster_bridges = True
        state.replace_graph(nodes, edges, defer_layout=True)

        layouts: Dict[str, Dict[str, Tuple[float, float]]] = {}
        for layout_name in LAYOUT_NAMES:
            state.apply_layout(layout_name)
            self.assertEqual(state.layout_name, layout_name)
            layouts[layout_name] = {
                node_id: (node.x, node.y)
                for node_id, node in state.nodes.items()
            }
            self.assertTrue(
                all(math.isfinite(x) and math.isfinite(y) for x, y in layouts[layout_name].values())
            )
        self.assertNotEqual(layouts[DEFAULT_LAYOUT_NAME], layouts['Circular'])

    def test_layout_copy_clones_graph_only_and_preserves_layout_results(self) -> None:
        nodes, edges, _families = _family_fixture()
        state = AppState(with_demo_graph=False, apply_default_layout=False)
        state.similarity_threshold = 0.0
        state.edge_top_k_per_node = 10
        state.replace_graph(nodes, edges, defer_layout=True)
        state.candidate_profiles_by_signal = {
            'A0': [{'candidate_id': 'candidate-1', 'large_read_only_payload': ['x'] * 50}]
        }

        expected = copy.deepcopy(state)
        expected.apply_layout('Circular')
        working = state.copy_for_layout()
        working.apply_layout('Circular')

        self.assertIs(working.candidate_profiles_by_signal, state.candidate_profiles_by_signal)
        self.assertIsNot(working.nodes['A0'], state.nodes['A0'])
        self.assertIsNot(working.selected_nodes, state.selected_nodes)
        self.assertEqual(
            {node_id: (node.x, node.y) for node_id, node in working.nodes.items()},
            {node_id: (node.x, node.y) for node_id, node in expected.nodes.items()},
        )
        self.assertTrue(all(node.x == 0.0 and node.y == 0.0 for node in state.nodes.values()))

    def test_current_project_reopen_preserves_saved_coordinates_exactly(self) -> None:
        state = AppState(with_demo_graph=False, apply_default_layout=False)
        state.replace_graph(
            [_node('101', x=123.25, y=456.75), _node('102', x=789.5, y=234.125)],
            [_edge('E1', '101', '102', 0.9)],
            defer_layout=True,
        )
        original = {node_id: (node.x, node.y) for node_id, node in state.nodes.items()}

        restored = AppState.from_payload(state.to_payload(enforce_feature_ids=True), enforce_feature_ids=True)

        self.assertEqual(
            {node_id: (node.x, node.y) for node_id, node in restored.nodes.items()},
            original,
        )


if __name__ == '__main__':
    unittest.main()
