from __future__ import annotations

import ast
import compileall
import importlib
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PKG = ROOT / 'iterative_annotation_studio'
COMPILE_TARGETS = (
    ROOT / 'app.py',
    ROOT / 'audit_project.py',
    PKG,
    ROOT / 'tests',
    ROOT / 'team_demo_assets' / 'demo_launcher.py',
)


def compile_audit() -> bool:
    ok = True
    for target in COMPILE_TARGETS:
        if target.is_dir():
            target_ok = compileall.compile_dir(str(target), force=True, quiet=1)
        else:
            target_ok = compileall.compile_file(str(target), force=True, quiet=1)
        ok = ok and target_ok
    print('[audit] compile:', 'passed' if ok else 'failed')
    return ok


def qtwidgets_import_audit() -> bool:
    suspect = {'QGroupBox', 'QSplitter', 'QProgressDialog', 'QTreeWidget', 'QTreeWidgetItem'}
    ok = True
    for py in PKG.rglob('*.py'):
        tree = ast.parse(py.read_text(encoding='utf-8'), filename=str(py))
        imported = set()
        used = set()
        for node in ast.walk(tree):
            if isinstance(node, ast.ImportFrom) and node.module == 'PySide6.QtWidgets':
                imported.update(alias.name for alias in node.names)
            elif isinstance(node, ast.Name) and node.id in suspect:
                used.add(node.id)
        missing = sorted(x for x in used if x not in imported)
        if missing:
            ok = False
            print(f'[audit] missing QtWidgets imports in {py.relative_to(ROOT)}: {missing}')
    if ok:
        print('[audit] QtWidgets import audit: passed')
    return ok


def appstate_api_audit() -> bool:
    sys.path.insert(0, str(ROOT))
    try:
        mod = importlib.import_module('iterative_annotation_studio.state')
    except ModuleNotFoundError as exc:
        print(f'[audit] AppState API audit skipped (missing runtime dependency: {exc})')
        return True
    AppState = mod.AppState
    state = AppState()
    required = ['to_payload', 'from_payload', 'save_project', 'load_project', 'apply_layout']
    ok = True
    for name in required:
        if not hasattr(state if name != 'from_payload' and name != 'load_project' else AppState, name):
            print(f'[audit] AppState API missing: {name}')
            ok = False
    if ok:
        payload = state.to_payload()
        if not isinstance(payload, dict) or 'nodes' not in payload:
            print('[audit] AppState.to_payload returned invalid payload')
            ok = False
        else:
            restored = AppState.from_payload(payload)
            if not isinstance(restored, AppState):
                print('[audit] AppState.from_payload returned invalid object')
                ok = False
    print('[audit] AppState API:', 'passed' if ok else 'failed')
    return ok


def main() -> int:
    results = [compile_audit(), qtwidgets_import_audit(), appstate_api_audit()]
    return 0 if all(results) else 1


if __name__ == '__main__':
    raise SystemExit(main())
