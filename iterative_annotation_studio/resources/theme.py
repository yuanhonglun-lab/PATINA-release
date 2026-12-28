from __future__ import annotations

from pathlib import Path

from PySide6.QtGui import QColor, QFont, QFontDatabase, QPalette
from PySide6.QtWidgets import QApplication, QStyleFactory


def apply_release_theme(app: QApplication) -> None:
    app.setStyle(QStyleFactory.create('Fusion'))
    family = 'Segoe UI'
    # The offscreen Qt platform does not discover Windows fonts automatically.
    # Registering the system font also makes automated UI captures faithful.
    for font_path in (
        Path(r'C:\Windows\Fonts\segoeui.ttf'),
        Path(r'C:\Windows\Fonts\segoeuib.ttf'),
    ):
        if not font_path.is_file():
            continue
        font_id = QFontDatabase.addApplicationFont(str(font_path))
        families = QFontDatabase.applicationFontFamilies(font_id) if font_id >= 0 else []
        if families:
            family = families[0]
    app.setFont(QFont(family, 9))

    palette = QPalette()
    palette.setColor(QPalette.Window, QColor('#F8FAFC'))
    palette.setColor(QPalette.WindowText, QColor('#0F172A'))
    palette.setColor(QPalette.Base, QColor('#FFFFFF'))
    palette.setColor(QPalette.AlternateBase, QColor('#F8FAFC'))
    palette.setColor(QPalette.ToolTipBase, QColor('#FFFFFF'))
    palette.setColor(QPalette.ToolTipText, QColor('#0F172A'))
    palette.setColor(QPalette.Text, QColor('#0F172A'))
    palette.setColor(QPalette.Button, QColor('#FFFFFF'))
    palette.setColor(QPalette.ButtonText, QColor('#0F172A'))
    palette.setColor(QPalette.BrightText, QColor('#FFFFFF'))
    palette.setColor(QPalette.Highlight, QColor('#14B8A6'))
    palette.setColor(QPalette.HighlightedText, QColor('#FFFFFF'))
    app.setPalette(palette)

    qss_path = Path(__file__).with_name('release.qss')
    if qss_path.exists():
        app.setStyleSheet(qss_path.read_text(encoding='utf-8'))
