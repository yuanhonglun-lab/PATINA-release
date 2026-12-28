from __future__ import annotations

from functools import lru_cache
from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtGui import QColor, QIcon, QPainter
from PySide6.QtWidgets import QApplication, QStyle


_ICON_DIR = Path(__file__).with_name('bootstrap-icons')
_BRAND_ICON_PATHS = (
    Path(__file__).with_name('molnet_qualifier.ico'),
    Path(__file__).with_name('molnet_qualifier.png'),
)
_BRAND_FALLBACK_ASSET = 'share'

# Bootstrap Icons are MIT licensed. The original license is bundled beside the
# SVG assets. Keeping a single restrained icon family prevents platform-native
# pictograms from changing style between Windows installations.
_LIBRARY_ASSETS = {
    'new': 'file-earmark-plus',
    'open': 'folder2-open',
    'save': 'floppy',
    'import': 'folder2-open',
    'export': 'file-earmark-arrow-down',
    # Three connected circular nodes read immediately as a molecular/network
    # graph while retaining the restrained Bootstrap line-icon treatment.
    'network': 'share',
    'run': 'play',
    'search': 'search',
    'delete': 'trash3',
    'clear': 'x-circle',
    'subnetwork': 'bounding-box-circles',
    'confirm': 'check-lg',
    'reject': 'x-lg',
    'propagate': 'arrow-right',
    'home': 'bounding-box-circles',
    'table': 'table',
    'results': 'box-arrow-up-right',
    'configure': 'sliders',
    'restore': 'arrows-fullscreen',
    'help': 'question-circle',
    'candidate': 'list-ul',
    'focus': 'arrows-fullscreen',
    'info': 'info-circle',
    'complete': 'check-circle',
    'busy': 'hourglass-split',
    'dropdown': 'chevron-down',
}

_STYLE_FALLBACKS = {
    'new': QStyle.SP_FileIcon,
    'open': QStyle.SP_DialogOpenButton,
    'save': QStyle.SP_DialogSaveButton,
    'import': QStyle.SP_DialogOpenButton,
    'export': QStyle.SP_DialogSaveButton,
    'network': QStyle.SP_DriveNetIcon,
    'run': QStyle.SP_MediaPlay,
    'search': QStyle.SP_FileDialogContentsView,
    'delete': QStyle.SP_TrashIcon,
    'clear': QStyle.SP_DialogResetButton,
    'subnetwork': QStyle.SP_DirOpenIcon,
    'confirm': QStyle.SP_DialogApplyButton,
    'reject': QStyle.SP_DialogCancelButton,
    'propagate': QStyle.SP_ArrowForward,
    'home': QStyle.SP_DirHomeIcon,
    'table': QStyle.SP_FileDialogDetailedView,
    'results': QStyle.SP_FileDialogDetailedView,
    'configure': QStyle.SP_FileDialogDetailedView,
    'restore': QStyle.SP_BrowserReload,
    'help': QStyle.SP_MessageBoxInformation,
    'candidate': QStyle.SP_FileDialogListView,
    'focus': QStyle.SP_TitleBarMaxButton,
    'info': QStyle.SP_MessageBoxInformation,
    'complete': QStyle.SP_DialogApplyButton,
    'busy': QStyle.SP_BrowserReload,
    'dropdown': QStyle.SP_ArrowDown,
}


@lru_cache(maxsize=128)
def _bootstrap_icon(asset_name: str, color: str) -> QIcon:
    path = _ICON_DIR / f'{asset_name}.svg'
    if not path.is_file():
        return QIcon()
    source = QIcon(str(path))
    if source.isNull():
        return QIcon()

    tinted = QIcon()
    for size in (16, 18, 20, 22, 24, 28, 32, 40, 48, 64):
        pixmap = source.pixmap(size, size)
        if pixmap.isNull():
            continue
        painter = QPainter(pixmap)
        painter.setCompositionMode(QPainter.CompositionMode_SourceIn)
        painter.fillRect(pixmap.rect(), QColor(color))
        painter.end()
        tinted.addPixmap(pixmap)
    return tinted


def brand_icon(size: int = 64) -> QIcon:
    del size
    # Prefer the multi-resolution Windows brand asset and retain the transparent
    # PNG for Qt platforms without ICO support.  The Build Network workflow
    # deliberately keeps its separate restrained Bootstrap line icon.
    for path in _BRAND_ICON_PATHS:
        if not path.is_file():
            continue
        branded = QIcon(str(path))
        if not branded.isNull():
            return branded

    branded = _bootstrap_icon(_BRAND_FALLBACK_ASSET, '#168C80')
    if not branded.isNull():
        return branded
    app = QApplication.instance()
    return app.style().standardIcon(QStyle.SP_DriveNetIcon) if app is not None else QIcon()


def icon(name: str, widget=None, color: str | None = None) -> QIcon:
    asset_name = _LIBRARY_ASSETS.get(name)
    if asset_name:
        library_icon = _bootstrap_icon(asset_name, color or '#244762')
        if not library_icon.isNull():
            return library_icon

    app = QApplication.instance()
    style = widget.style() if widget is not None else (app.style() if app is not None else None)
    fallback = _STYLE_FALLBACKS.get(name, QStyle.SP_FileIcon)
    return style.standardIcon(fallback) if style is not None else QIcon()
