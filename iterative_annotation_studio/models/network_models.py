from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

from ..feature_ids import DEFAULT_SPECTRUM_KEY


@dataclass
class NodeData:
    node_id: str
    label: str
    mz: float
    rt: float
    intensity: float
    formula: str
    status: str
    annotation: str
    x: float
    y: float
    score: float
    kind: str
    confidence_level: str = ''
    delta_rt: Optional[float] = None
    ms1_ppm_diff: Optional[float] = None


@dataclass
class EdgeData:
    edge_id: str
    source: str
    target: str
    similarity: float
    label: str
    matched: int


INITIAL_NODES: List[NodeData] = [
    NodeData('82', 'Apigenin seed', 433.11, 8.42, 96, 'C21H20O10', 'confirmed', 'Apigenin-7-O-glucoside', 130, 175, 0.96, 'seed'),
    NodeData('114', 'Kaempferol seed', 447.09, 7.88, 78, 'C21H20O11', 'confirmed', 'Kaempferol glycoside', 285, 112, 0.91, 'seed'),
    NodeData('172', 'Bridge node', 579.14, 8.71, 62, 'C27H30O14', 'preliminary', 'Bridge candidate', 442, 174, 0.72, 'bridge'),
    NodeData('1032', 'Unknown Feature 1032', 595.17, 8.94, 88, 'C27H30O15', 'confirmed', 'Apigenin derivative', 650, 154, 0.91, 'unknown'),
    NodeData('2044', 'Unknown Feature 2044', 611.16, 9.11, 70, 'C28H32O15', 'preliminary', 'Kaempferol derivative', 610, 328, 0.78, 'unknown'),
    NodeData('518', 'Unknown Feature 518', 463.12, 6.98, 54, 'C22H22O11', 'unknown', 'Unassigned', 328, 372, 0.58, 'unknown'),
    NodeData('3901', 'Unknown Feature 3901', 741.22, 10.24, 44, 'C33H42O19', 'unknown', 'Unassigned', 796, 286, 0.43, 'unknown'),
    NodeData('2788', 'Unknown Feature 2788', 725.20, 10.82, 49, 'C33H40O18', 'preliminary', 'Putative flavonoid glycoside', 760, 124, 0.67, 'unknown'),
]

INITIAL_EDGES: List[EdgeData] = [
    EdgeData('E1', '82', '1032', 0.84, 'direct', 9),
    EdgeData('E2', '114', '172', 0.73, 'first_hop', 7),
    EdgeData('E3', '172', '2044', 0.69, 'second_hop', 6),
    EdgeData('E4', '114', '518', 0.51, 'frontier_2hop', 4),
    EdgeData('E5', '1032', '3901', 0.41, 'weak_link', 3),
    EdgeData('E6', '1032', '2788', 0.62, 'cluster_link', 5),
    EdgeData('E7', '172', '2788', 0.58, 'hybrid', 5),
]

PROJECT_TREE = [
    {'title': 'Current Project', 'children': ['Feature Table', 'Molecular Network', 'Iteration Runs', 'Qualification Results', 'Exports']},
    {'title': 'Data Inputs', 'children': ['MGF', 'Seed Table', 'Network File', 'Pathway', 'Library', 'Flash Index']},
    {'title': 'Analysis Workflow', 'children': ['Step 1 Seed Evidence', 'Step 2 Annotation Propagation', 'Step 3 Low-confidence Review']},
]

SPECTRUM_LIBRARY: Dict[str, Dict[str, List[Tuple[float, float]]]] = {
    '1032': {
        'query': [(80, 12), (121, 22), (151, 34), (179, 74), (271, 58), (433, 100), (595, 44)],
        'simulated': [(80, 9), (121, 20), (151, 30), (179, 69), (271, 61), (433, 97), (595, 41)],
        'seed': [(80, 8), (121, 18), (153, 28), (179, 62), (271, 76), (433, 95)],
    },
    '2044': {
        'query': [(95, 10), (153, 26), (181, 48), (285, 82), (447, 64), (611, 39)],
        'simulated': [(95, 8), (153, 22), (181, 43), (285, 79), (447, 68), (611, 35)],
        'seed': [(95, 7), (153, 25), (181, 35), (285, 70), (447, 92)],
    },
    DEFAULT_SPECTRUM_KEY: {
        'query': [(90, 14), (133, 22), (177, 37), (301, 58), (463, 84)],
        'simulated': [(90, 11), (133, 17), (177, 32), (301, 55), (463, 72)],
        'seed': [(90, 9), (133, 15), (177, 28), (301, 62)],
    },
}
