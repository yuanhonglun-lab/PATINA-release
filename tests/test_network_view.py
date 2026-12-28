from __future__ import annotations

import os
import unittest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

from iterative_annotation_studio.native_runtime import prepare_native_runtime

prepare_native_runtime(preload_rdkit=True)

from PySide6.QtCore import QPoint, QPointF, Qt
from PySide6.QtGui import QWheelEvent
from PySide6.QtTest import QSignalSpy, QTest
from PySide6.QtWidgets import QApplication

from iterative_annotation_studio.state import AppState
from iterative_annotation_studio.widgets.network_view import NetworkScene, NetworkView


class NetworkViewGestureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self) -> None:
        self.scene = NetworkScene(AppState())
        self.view = NetworkView(self.scene)
        self.view.resize(640, 420)
        self.view.show()
        self.app.processEvents()

    def tearDown(self) -> None:
        self.view.close()
        self.view.deleteLater()
        self.scene.deleteLater()
        self.app.processEvents()

    def _send_wheel(self, delta: int) -> None:
        viewport = self.view.viewport()
        position = viewport.rect().center()
        event = QWheelEvent(
            QPointF(position),
            QPointF(viewport.mapToGlobal(position)),
            QPoint(0, 0),
            QPoint(0, delta),
            Qt.NoButton,
            Qt.NoModifier,
            Qt.ScrollUpdate,
            False,
        )
        QApplication.sendEvent(viewport, event)
        self.app.processEvents()

    def test_resize_then_wheel_zoom_updates_the_real_view(self) -> None:
        self.view.resize(920, 560)
        self.app.processEvents()
        self.assertEqual(self.view.size().width(), 920)
        self.assertEqual(self.view.size().height(), 560)

        zoom_spy = QSignalSpy(self.view.zoomChanged)
        before = float(self.view.transform().m11())
        self._send_wheel(120)

        self.assertGreater(float(self.view.transform().m11()), before)
        self.assertEqual(zoom_spy.count(), 1)

    def test_middle_button_pan_after_resize_updates_and_releases_the_view(self) -> None:
        self.view.resize(920, 560)
        self.app.processEvents()
        viewport = self.view.viewport()
        start = viewport.rect().center()
        finish = start - QPoint(32, 24)
        before = (
            float(self.view.transform().dx()),
            float(self.view.transform().dy()),
        )

        QTest.mousePress(viewport, Qt.MiddleButton, pos=start)
        QTest.mouseMove(viewport, finish)
        QTest.mouseRelease(viewport, Qt.MiddleButton, pos=finish)
        self.app.processEvents()

        after = (
            float(self.view.transform().dx()),
            float(self.view.transform().dy()),
        )
        self.assertNotEqual(after, before)
        self.assertFalse(self.view._panning)
        self.assertEqual(self.view.cursor().shape(), Qt.ArrowCursor)


if __name__ == '__main__':
    unittest.main()
