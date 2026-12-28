from __future__ import annotations

from typing import Dict, List, Optional, Set, Tuple

from PySide6.QtCore import QPoint, QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QColor, QBrush, QPainter, QPen, QFont
from PySide6.QtWidgets import (
    QGraphicsEllipseItem,
    QGraphicsItem,
    QGraphicsLineItem,
    QGraphicsRectItem,
    QGraphicsScene,
    QGraphicsSimpleTextItem,
    QGraphicsView,
)

from ..models.network_models import EdgeData, NodeData
from ..state import AppState
from ..utils import status_colors


class NodeItem(QGraphicsEllipseItem):
    def __init__(self, node: NodeData, radius: float) -> None:
        super().__init__(-radius, -radius, radius * 2, radius * 2)
        self.node_id = node.node_id
        self.radius = radius
        self.setFlag(QGraphicsItem.ItemIsSelectable, True)
        self.setAcceptHoverEvents(True)
        self.setPos(node.x, node.y)
        self.setZValue(3)


class EdgeItem(QGraphicsLineItem):
    def __init__(self, edge: EdgeData, p1: QPointF, p2: QPointF, layer: str = 'raw') -> None:
        super().__init__(p1.x(), p1.y(), p2.x(), p2.y())
        self.edge_id = edge.edge_id
        self.source = edge.source
        self.target = edge.target
        self.layer = layer
        self.setFlag(QGraphicsItem.ItemIsSelectable, True)
        self.setAcceptHoverEvents(True)
        self.setZValue(1 if layer == 'raw' else 2)


class NetworkScene(QGraphicsScene):
    nodeActivated = Signal(str)
    edgeActivated = Signal(str)
    nodeContextRequested = Signal(str, QPoint)
    edgeContextRequested = Signal(str, QPoint)
    batchContextRequested = Signal(QPoint)
    selectionFinished = Signal(list, list)
    hoverMessage = Signal(str)

    def __init__(self, state: AppState) -> None:
        super().__init__(0, 0, 1600, 980)
        self.state = state
        self.node_items: Dict[str, NodeItem] = {}
        self.edge_items: Dict[str, EdgeItem] = {}
        self.label_items: List[QGraphicsSimpleTextItem] = []
        self.node_label_items: Dict[str, List[QGraphicsSimpleTextItem]] = {}
        self.transient_node_ids: Set[str] = set()
        self.selection_rect_item = None
        self.drag_origin: Optional[QPointF] = None
        self.setBackgroundBrush(QBrush(QColor('#f8fafc')))
        self.refresh()

    def _label_candidates(self, visible_nodes: Dict[str, NodeData]) -> Set[str]:
        if not self.state.show_labels:
            return set()
        node_ids = set(visible_nodes.keys())
        if len(node_ids) <= 40:
            return node_ids
        if len(node_ids) <= 120:
            return self.state.suggested_label_nodes(node_ids, max_labels=22)
        return self.state.suggested_label_nodes(node_ids, max_labels=12)

    def _raw_pen(self, edge: EdgeData, dense_graph: bool = False) -> QPen:
        is_bridge = edge.edge_id in getattr(self.state, 'cross_cluster_edge_ids', set())
        if is_bridge:
            edge_color = QColor('#F59E0B')
            edge_color.setAlpha(165)
            pen = QPen(edge_color, max(1.1, 0.7 + edge.similarity * 1.8))
        else:
            edge_color = QColor('#94a3b8')
            edge_color.setAlpha(82 if dense_graph else 105)
            pen = QPen(edge_color, max(0.55, 0.40 + edge.similarity * 1.35))
        if edge.edge_id in self.state.selected_edges or edge.edge_id == self.state.active_edge_id:
            active = QColor('#0f172a'); active.setAlpha(190)
            pen.setColor(active); pen.setWidthF(max(1.5, 0.8 + edge.similarity * 2.0))
        return pen

    def _result_pen(self, edge: EdgeData) -> QPen:
        label = (edge.label or '').lower()
        if 'frontier' in label:
            color = QColor('#14B8A6')
            style = Qt.DashLine
        elif 'bridge' in label:
            color = QColor('#6366F1')
            style = Qt.DotLine
        else:
            color = QColor('#0EA5E9')
            style = Qt.SolidLine
        color.setAlpha(170)
        pen = QPen(color, max(1.2, 0.9 + edge.similarity * 2.4))
        pen.setStyle(style)
        if edge.edge_id in self.state.selected_edges or edge.edge_id == self.state.active_edge_id:
            pen.setWidthF(max(2.0, 1.1 + edge.similarity * 2.8))
            active = QColor('#F59E0B'); active.setAlpha(220)
            pen.setColor(active)
        return pen

    def refresh(self, graph_snapshot=None) -> None:
        self.clear()
        self.node_items.clear()
        self.edge_items.clear()
        self.label_items.clear()
        self.node_label_items.clear()
        self.transient_node_ids.clear()
        if graph_snapshot is None:
            graph_snapshot = self.state.visible_graph_snapshot(['propagation', 'highlight'])
        visible_nodes, raw_edges, result_edges = graph_snapshot
        dense_graph = len(visible_nodes) > 100
        label_nodes = self._label_candidates(visible_nodes)

        # raw network edges
        for edge in raw_edges:
            if edge.source not in visible_nodes or edge.target not in visible_nodes:
                continue
            p1 = QPointF(visible_nodes[edge.source].x, visible_nodes[edge.source].y)
            p2 = QPointF(visible_nodes[edge.target].x, visible_nodes[edge.target].y)
            item = EdgeItem(edge, p1, p2, layer='raw')
            item.setPen(self._raw_pen(edge, dense_graph=dense_graph))
            self.addItem(item)
            self.edge_items[edge.edge_id] = item

        # result/provenance edges on top
        for edge in result_edges:
            if edge.source not in visible_nodes or edge.target not in visible_nodes:
                continue
            p1 = QPointF(visible_nodes[edge.source].x, visible_nodes[edge.source].y)
            p2 = QPointF(visible_nodes[edge.target].x, visible_nodes[edge.target].y)
            item = EdgeItem(edge, p1, p2, layer='result')
            item.setPen(self._result_pen(edge))
            self.addItem(item)
            self.edge_items[edge.edge_id] = item

        occupied: List[Tuple[float, float, float, float]] = []
        font = QFont(); font.setPointSizeF(8.0)
        meta_font = QFont(); meta_font.setPointSizeF(7.0)
        visible_count = len(visible_nodes)
        for node in visible_nodes.values():
            radius = self.state.node_visual_radius(node.node_id, population=visible_count)
            item = NodeItem(node, radius)
            fill, stroke = status_colors(node.status)
            pen = QPen(stroke, 1.2)
            if node.node_id in self.state.selected_nodes or node.node_id == self.state.active_node_id:
                pen = QPen(QColor('#0f172a'), 2.0)
            item.setBrush(QBrush(fill))
            item.setPen(pen)
            self.addItem(item)
            self.node_items[node.node_id] = item
            if node.node_id in label_nodes:
                label_y = node.y + radius + 8
                label_x = node.x - 18
                box_w = 96
                box_h = 30
                tries = 0
                while tries < 8:
                    collides = any(not (label_x + box_w < ox or ox + ow < label_x or label_y + box_h < oy or oy + oh < label_y) for ox, oy, ow, oh in occupied)
                    if not collides:
                        break
                    label_y += 14
                    tries += 1
                occupied.append((label_x, label_y, box_w, box_h))
                label = QGraphicsSimpleTextItem(node.node_id)
                label.setBrush(QBrush(QColor('#0f172a')))
                label.setFont(font)
                label.setPos(label_x, label_y)
                label.setZValue(4)
                self.addItem(label)
                self.label_items.append(label)
                self.node_label_items.setdefault(node.node_id, []).append(label)
                if len(visible_nodes) <= 80:
                    meta = QGraphicsSimpleTextItem(f'{node.mz:.2f} / {node.rt:.2f}')
                    meta.setBrush(QBrush(QColor('#64748b')))
                    meta.setFont(meta_font)
                    meta.setPos(label_x, label_y + 12)
                    meta.setZValue(4)
                    self.addItem(meta)
                    self.label_items.append(meta)
                    self.node_label_items.setdefault(node.node_id, []).append(meta)
        incident_node_ids = {
            node_id
            for edge_item in self.edge_items.values()
            for node_id in (edge_item.source, edge_item.target)
        }
        if not self.state.show_isolated_nodes:
            self.transient_node_ids = set(visible_nodes) - incident_node_ids
        rect = self.itemsBoundingRect()
        self.setSceneRect(rect.adjusted(-140, -140, 140, 140))

    def sync_selected_isolated_nodes(self) -> Set[str]:
        """Incrementally sync selected isolates and return changed node IDs."""
        if self.state.show_isolated_nodes:
            self.transient_node_ids.clear()
            return set()
        incident_node_ids = {
            node_id
            for edge_item in self.edge_items.values()
            for node_id in (edge_item.source, edge_item.target)
        }
        target_ids = {
            node_id
            for node_id in self.state.selected_nodes
            if node_id in self.state.nodes and node_id not in incident_node_ids
        }
        removed = self.transient_node_ids - target_ids
        for node_id in sorted(removed):
            item = self.node_items.pop(node_id, None)
            if item is not None:
                self.removeItem(item)
            for label_item in self.node_label_items.pop(node_id, []):
                self.removeItem(label_item)
                if label_item in self.label_items:
                    self.label_items.remove(label_item)

        added: Set[str] = set()
        population = max(1, len(self.node_items) + len(target_ids - self.transient_node_ids))
        for node_id in sorted(target_ids - self.transient_node_ids):
            node = self.state.nodes[node_id]
            radius = self.state.node_visual_radius(node_id, population=population)
            item = NodeItem(node, radius)
            fill, _stroke = status_colors(node.status)
            item.setBrush(QBrush(fill))
            item.setPen(QPen(QColor('#0f172a'), 2.0))
            self.addItem(item)
            self.node_items[node_id] = item
            if self.state.show_labels:
                label = QGraphicsSimpleTextItem(node_id)
                label_font = QFont(); label_font.setPointSizeF(8.0)
                label.setFont(label_font)
                label.setBrush(QBrush(QColor('#0f172a')))
                label.setPos(node.x + radius + 6.0, node.y - radius)
                label.setZValue(4)
                self.addItem(label)
                self.label_items.append(label)
                self.node_label_items[node_id] = [label]
            added.add(node_id)
        self.transient_node_ids = target_ids
        rect = self.itemsBoundingRect()
        self.setSceneRect(rect.adjusted(-140, -140, 140, 140))
        return added | removed

    def update_node_styles(self, node_ids: Optional[Set[str]] = None) -> None:
        """Update selection/review styling without rebuilding the full scene."""
        targets = set(self.node_items) if node_ids is None else set(node_ids)
        for node_id in targets:
            item = self.node_items.get(node_id)
            node = self.state.nodes.get(node_id)
            if item is None or node is None:
                continue
            fill, stroke = status_colors(node.status)
            pen = QPen(stroke, 1.2)
            if node_id in self.state.selected_nodes or node_id == self.state.active_node_id:
                pen = QPen(QColor('#0f172a'), 2.0)
            item.setBrush(QBrush(fill))
            item.setPen(pen)

    def mousePressEvent(self, event):
        view_transform = self.views()[0].transform() if self.views() else None
        if event.button() == Qt.RightButton:
            item = self.itemAt(event.scenePos(), view_transform)
            if isinstance(item, NodeItem):
                self.nodeContextRequested.emit(item.node_id, event.screenPos())
                event.accept(); return
            if isinstance(item, EdgeItem):
                self.edgeContextRequested.emit(item.edge_id, event.screenPos())
                event.accept(); return
            if self.state.selected_nodes:
                self.batchContextRequested.emit(event.screenPos())
                event.accept(); return
        if event.modifiers() & Qt.ShiftModifier:
            self.drag_origin = event.scenePos()
            self.selection_rect_item = self.addRect(QRectF(self.drag_origin, self.drag_origin), QPen(QColor('#2563eb'), 1.2, Qt.DashLine), QBrush(QColor(37, 99, 235, 28)))
            self.selection_rect_item.setZValue(10)
            event.accept(); return
        super().mousePressEvent(event)

    def mouseMoveEvent(self, event):
        view_transform = self.views()[0].transform() if self.views() else None
        item = self.itemAt(event.scenePos(), view_transform)
        if isinstance(item, NodeItem):
            node = self.state.nodes[item.node_id]
            self.hoverMessage.emit(f'{node.node_id} | m/z {node.mz:.4f} | RT {node.rt:.2f} | {node.annotation}')
        elif isinstance(item, EdgeItem):
            edge = self.state.active_edge() if item.edge_id == self.state.active_edge_id else None
            if edge is None:
                edge = self.state.edges.get(item.edge_id) or self.state.result_edges.get(item.edge_id)
            if edge is not None:
                self.hoverMessage.emit(f'{edge.edge_id} | {edge.source} -> {edge.target} | {edge.label} | sim {edge.similarity:.3f}')
        else:
            self.hoverMessage.emit('')
        if self.selection_rect_item is not None and self.drag_origin is not None:
            rect = QRectF(self.drag_origin, event.scenePos()).normalized()
            self.selection_rect_item.setRect(rect)
            event.accept(); return
        super().mouseMoveEvent(event)

    def mouseReleaseEvent(self, event):
        if self.selection_rect_item is not None and self.drag_origin is not None:
            rect = self.selection_rect_item.rect()
            self.removeItem(self.selection_rect_item)
            self.selection_rect_item = None
            self.drag_origin = None
            selected_nodes = [nid for nid, item in self.node_items.items() if rect.intersects(item.sceneBoundingRect())]
            selected_edges = [eid for eid, item in self.edge_items.items() if rect.intersects(item.sceneBoundingRect())]
            self.selectionFinished.emit(selected_nodes, selected_edges)
            event.accept(); return
        view_transform = self.views()[0].transform() if self.views() else None
        item = self.itemAt(event.scenePos(), view_transform)
        if isinstance(item, NodeItem):
            self.nodeActivated.emit(item.node_id)
        elif isinstance(item, EdgeItem):
            self.edgeActivated.emit(item.edge_id)
        super().mouseReleaseEvent(event)

class NetworkView(QGraphicsView):
    zoomChanged = Signal(float)

    def __init__(self, scene: NetworkScene):
        super().__init__(scene)
        self.setRenderHints(QPainter.Antialiasing | QPainter.TextAntialiasing)
        self.setDragMode(QGraphicsView.NoDrag)
        self.setViewportUpdateMode(QGraphicsView.BoundingRectViewportUpdate)
        self.setOptimizationFlag(QGraphicsView.DontSavePainterState, True)
        self.setOptimizationFlag(QGraphicsView.DontAdjustForAntialiasing, True)
        self.setCacheMode(QGraphicsView.CacheBackground)
        self.setFrameShape(QGraphicsView.NoFrame)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.setTransformationAnchor(QGraphicsView.AnchorUnderMouse)
        self.setResizeAnchor(QGraphicsView.AnchorViewCenter)
        self._panning = False
        self._last_pan = QPoint()

    def wheelEvent(self, event):
        factor = 1.13 if event.angleDelta().y() > 0 else 1 / 1.13
        self.scale(factor, factor)
        self.zoomChanged.emit(self.transform().m11())

    def mousePressEvent(self, event):
        event_position = event.position().toPoint() if hasattr(event, 'position') else event.pos()
        item = self.itemAt(event_position)
        if event.button() == Qt.LeftButton and item is None and not (event.modifiers() & Qt.ShiftModifier):
            self._panning = True
            self._last_pan = event_position
            self.setCursor(Qt.ClosedHandCursor)
            event.accept(); return
        if event.button() == Qt.MiddleButton:
            self._panning = True
            self._last_pan = event_position
            self.setCursor(Qt.ClosedHandCursor)
            event.accept(); return
        super().mousePressEvent(event)

    def mouseMoveEvent(self, event):
        if self._panning:
            event_position = event.position().toPoint() if hasattr(event, 'position') else event.pos()
            delta = self.mapToScene(self._last_pan) - self.mapToScene(event_position)
            self._last_pan = event_position
            self.translate(delta.x(), delta.y())
            event.accept(); return
        super().mouseMoveEvent(event)

    def mouseReleaseEvent(self, event):
        if self._panning and event.button() in (Qt.LeftButton, Qt.MiddleButton):
            self._panning = False
            self.setCursor(Qt.ArrowCursor)
            event.accept(); return
        super().mouseReleaseEvent(event)

    def fit_graph(self) -> None:
        rect = self.scene().itemsBoundingRect()
        if rect.isValid() and not rect.isNull():
            self.fitInView(rect.adjusted(-80, -80, 80, 80), Qt.KeepAspectRatio)
            self.zoomChanged.emit(self.transform().m11())
