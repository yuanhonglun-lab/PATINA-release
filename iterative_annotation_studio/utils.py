from __future__ import annotations

from PySide6.QtGui import QColor


def status_label(status: str) -> str:
    return {
        'unknown': 'Unreviewed',
        'preliminary': 'Provisional',
        'confirmed': 'Accepted',
        'conflict': 'Rejected / conflict',
    }.get(status, status)


def status_colors(status: str) -> tuple[QColor, QColor]:
    if status == 'confirmed':
        return QColor('#14B8A6'), QColor('#0F766E')
    if status == 'preliminary':
        return QColor('#67E8F9'), QColor('#0891B2')
    if status == 'conflict':
        return QColor('#F59E0B'), QColor('#B45309')
    return QColor('#E2E8F0'), QColor('#94A3B8')


def next_status(status: str) -> str:
    if status == 'unknown':
        return 'preliminary'
    if status == 'preliminary':
        return 'confirmed'
    return 'confirmed'
