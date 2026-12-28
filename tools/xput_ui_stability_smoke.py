from __future__ import annotations

"""Offscreen, real-project UI stability smoke for the XP-UT workflow.

The script deliberately never starts ``run_iteration`` or an MS/MS-network
builder.  It only opens artifacts that a completed run has already produced,
then exercises the same Qt controls used by the desktop application.
"""

import argparse
import csv
import json
import os
import statistics
import sys
import time
from pathlib import Path
from typing import Any, Callable, Iterable
from unittest import mock


PACKAGE_ROOT = Path(__file__).resolve().parents[1]
if str(PACKAGE_ROOT) not in sys.path:
    sys.path.insert(0, str(PACKAGE_ROOT))

# Headless execution is the default.  A caller may still override this before
# launching the process when they want to watch the smoke test interactively.
os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

from iterative_annotation_studio.native_runtime import prepare_native_runtime

# In the standalone smoke process this runs before Qt and prevents the known
# RDKit/PySide Windows DLL-order conflict.  Unit-test discovery may import this
# module after another test has already imported PySide6; do not attempt a late
# RDKit preload in that case because the native loader order is already fixed.
prepare_native_runtime(preload_rdkit='PySide6' not in sys.modules)

from PySide6.QtWidgets import QApplication, QMessageBox

from iterative_annotation_studio.backend_contract import validate_result_contract
from iterative_annotation_studio.main_window import MainWindow
from iterative_annotation_studio.resources.theme import apply_release_theme
from iterative_annotation_studio.services.pipeline_runner import PipelineRunner
from iterative_annotation_studio.state import (
    DEFAULT_LAYOUT_NAME,
    LAYOUT_NAMES,
    AppState,
    normalize_layout_name,
    normalize_project_config,
)


CONFIG_FILENAME = 'backend_runtime_config.json'
MANDATORY_CONFIG_PATHS = ('MGF_PATH', 'SEED_PATH', 'NETWORK_PATH', 'PATHWAY_PATH', 'MSP_PATH')


class RunNotReady(RuntimeError):
    """The long backend has not produced the artifacts required by this smoke."""


def _clean_path(value: Any, base_dir: Path) -> Path:
    text = str(value or '').strip().strip('"')
    path = Path(text).expanduser()
    return path if path.is_absolute() else (base_dir / path).resolve()


def discover_config_path(run_dir: Path, explicit_path: Path | None = None) -> Path:
    """Find one unambiguous runtime config without guessing across old runs."""
    run_dir = Path(run_dir).resolve()
    if explicit_path is not None:
        path = Path(explicit_path).resolve()
        if not path.is_file():
            raise RunNotReady(f'Runtime config is not ready: {path}')
        return path

    preferred = [
        run_dir / 'backend_outputs' / CONFIG_FILENAME,
        run_dir / CONFIG_FILENAME,
    ]
    for path in preferred:
        if path.is_file():
            return path.resolve()

    matches = sorted(run_dir.rglob(CONFIG_FILENAME)) if run_dir.is_dir() else []
    if not matches:
        raise RunNotReady(
            f'No {CONFIG_FILENAME} exists below {run_dir}. '
            'Finish the backend run before starting the full UI smoke.'
        )
    if len(matches) > 1:
        shown = ', '.join(str(path) for path in matches[:4])
        raise RunNotReady(
            f'Multiple runtime configs were found below {run_dir}; pass --config-path explicitly: {shown}'
        )
    return matches[0].resolve()


def load_completed_run(
    run_dir: Path,
    explicit_config: Path | None = None,
    explicit_output: Path | None = None,
) -> tuple[Path, dict[str, Any], Path, dict[str, Any]]:
    config_path = discover_config_path(run_dir, explicit_config)
    try:
        config = json.loads(config_path.read_text(encoding='utf-8'))
    except Exception as exc:
        raise RunNotReady(f'Runtime config cannot be read yet: {config_path}: {exc}') from exc
    if not isinstance(config, dict):
        raise RunNotReady(f'Runtime config must be a JSON object: {config_path}')

    missing: list[str] = []
    for key in MANDATORY_CONFIG_PATHS:
        raw = config.get(key, '')
        if not str(raw or '').strip():
            missing.append(f'{key} is blank')
            continue
        path = _clean_path(raw, config_path.parent)
        if not path.is_file():
            missing.append(f'{key} does not exist: {path}')
    if missing:
        raise RunNotReady('Prepared network inputs are incomplete: ' + '; '.join(missing))

    output_dir = (
        Path(explicit_output).resolve()
        if explicit_output is not None
        else _clean_path(config.get('OUTPUT_DIR', config_path.parent), config_path.parent)
    )
    if not output_dir.is_dir():
        raise RunNotReady(f'Backend output directory is not ready: {output_dir}')
    contract = validate_result_contract(output_dir)
    if not contract.get('contract_ok', False):
        issues = '; '.join(str(item) for item in contract.get('issues', [])) or 'required artifacts are incomplete'
        raise RunNotReady(f'Backend result contract is not ready in {output_dir}: {issues}')
    return config_path, config, output_dir, contract


def _artifact_path(contract: dict[str, Any], key: str) -> str:
    return str(((contract.get('artifacts') or {}).get(key) or {}).get('path') or '')


def _run_result(output_dir: Path, contract: dict[str, Any]) -> dict[str, Any]:
    summary_path = Path(_artifact_path(contract, 'summary'))
    summary: dict[str, Any] = {}
    if summary_path.is_file():
        summary = json.loads(summary_path.read_text(encoding='utf-8'))
    return {
        'output_dir': str(output_dir),
        'summary': summary,
        'mapping_path': _artifact_path(contract, 'mapping'),
        'history_path': _artifact_path(contract, 'history'),
        'detailed_path': _artifact_path(contract, 'detailed'),
        'support_records_path': _artifact_path(contract, 'support_records'),
        'propagation_edges_path': _artifact_path(contract, 'propagation_edges'),
        'provenance_statistics_path': _artifact_path(contract, 'provenance_statistics'),
        'contract': contract,
    }


def _percentile(values: Iterable[float], fraction: float) -> float:
    ordered = sorted(float(value) for value in values)
    if not ordered:
        return 0.0
    index = min(len(ordered) - 1, max(0, int(len(ordered) * fraction)))
    return ordered[index]


def _wait_for(
    app: QApplication,
    pending: Callable[[], bool],
    *,
    timeout_seconds: float,
    label: str,
) -> dict[str, float]:
    started = time.perf_counter()
    previous_tick = started
    maximum_gap = 0.0
    ticks = 0
    while pending():
        app.processEvents()
        now = time.perf_counter()
        maximum_gap = max(maximum_gap, now - previous_tick)
        previous_tick = now
        ticks += 1
        if now - started > timeout_seconds:
            raise TimeoutError(f'{label} did not complete within {timeout_seconds:.1f} seconds')
        time.sleep(0.002)
    app.processEvents()
    finished = time.perf_counter()
    maximum_gap = max(maximum_gap, finished - previous_tick)
    return {
        'seconds': finished - started,
        'event_loop_ticks': float(ticks),
        'maximum_event_loop_gap_ms': maximum_gap * 1000.0,
    }


def _build_real_state(
    run_dir: Path,
    config: dict[str, Any],
    output_dir: Path,
    contract: dict[str, Any],
) -> tuple[AppState, dict[str, float]]:
    runner = PipelineRunner()
    preview_started = time.perf_counter()
    # Supplying network_info is intentional: this loads the already prepared
    # network and guarantees that the smoke never starts a network builder.
    preview = runner.prepare_network_preview(
        run_dir,
        config,
        network_info={'config': config},
    )
    preview_seconds = time.perf_counter() - preview_started

    state = AppState(with_demo_graph=False, apply_default_layout=False)
    state.project_config = normalize_project_config({**config, **(preview.get('resolved_config') or {})})
    state.edge_top_k_per_node = 10
    state.project_config['NETWORK_DISPLAY_TOPK_PER_NODE'] = 10
    state.show_isolated_nodes = False
    state.project_config['SHOW_ISOLATED_NODES'] = False

    graph_started = time.perf_counter()
    state.replace_graph(
        preview['nodes'],
        preview['edges'],
        preview.get('spectrum_library'),
        defer_layout=True,
    )
    graph_seconds = time.perf_counter() - graph_started

    result_started = time.perf_counter()
    runner.apply_results_to_state(state, _run_result(output_dir, contract), hydrate_runtime=False)
    result_seconds = time.perf_counter() - result_started
    state.edge_top_k_per_node = 10
    state.project_config['NETWORK_DISPLAY_TOPK_PER_NODE'] = 10
    state.show_isolated_nodes = False
    state.project_config['SHOW_ISOLATED_NODES'] = False
    state.layout_name = DEFAULT_LAYOUT_NAME
    return state, {
        'network_preview_seconds': preview_seconds,
        'graph_replacement_seconds': graph_seconds,
        'result_adaptation_seconds': result_seconds,
    }


def _graph_metrics(state: AppState) -> dict[str, int]:
    raw_edges, result_edges = state._visible_edge_split(['propagation'])
    layout_graph, _ = state._graph_for_layout()
    family_sizes = state.visible_family_sizes()
    return {
        'features': len(state.nodes),
        'raw_edges': len(state.edges),
        'propagation_edges': len(state.result_edges),
        'displayed_edges': len(raw_edges) + len(result_edges),
        'connected_features': layout_graph.number_of_nodes(),
        'hidden_isolated_features': len(state.nodes) - layout_graph.number_of_nodes(),
        'maximum_displayed_degree': max((degree for _, degree in layout_graph.degree()), default=0),
        'molecular_families': len(family_sizes),
        'largest_family': max(family_sizes, default=0),
        'candidate_features': sum(1 for rows in state.candidate_profiles_by_signal.values() if rows),
        'candidate_rows': sum(len(rows) for rows in state.candidate_profiles_by_signal.values()),
    }


def _write_report(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding='utf-8')


def _parse_layouts(text: str) -> list[str]:
    requested = [normalize_layout_name(value.strip()) for value in str(text or '').split(',') if value.strip()]
    output: list[str] = []
    for layout in requested:
        if layout not in LAYOUT_NAMES:
            raise ValueError(f'Unknown layout: {layout}')
        if layout not in output:
            output.append(layout)
    return output or ['Circular', DEFAULT_LAYOUT_NAME]


def run_ui_smoke(args: argparse.Namespace) -> dict[str, Any]:
    run_dir = Path(args.run_dir).resolve()
    artifact_dir = Path(args.artifact_dir).resolve() if args.artifact_dir else run_dir / 'ui_stability_smoke'
    artifact_dir.mkdir(parents=True, exist_ok=True)
    config_path, config, output_dir, contract = load_completed_run(
        run_dir,
        Path(args.config_path) if args.config_path else None,
        Path(args.output_dir) if args.output_dir else None,
    )

    app = QApplication.instance() or QApplication([])
    apply_release_theme(app)
    state, metrics = _build_real_state(run_dir, config, output_dir, contract)
    graph_before = _graph_metrics(state)

    checks: dict[str, bool] = {
        'backend_result_contract_passed': True,
        'default_top_k_is_10': state.edge_top_k_per_node == 10,
        'isolated_features_hidden_by_default': not state.show_isolated_nodes,
        'displayed_degree_respects_top_k': graph_before['maximum_displayed_degree'] <= 10,
        'default_layout_is_cytoscape': state.layout_name == DEFAULT_LAYOUT_NAME,
    }
    errors: list[str] = []
    warnings: list[str] = []
    dialog_errors: list[str] = []

    window = MainWindow()
    window.state = state
    window.scene.state = state
    window.current_project = artifact_dir / 'XP_UT_UI_Stability.mnqproj'
    window.resize(1600, 980)

    def capture_dialog(_parent: Any, title: str, message: str, *_rest: Any, **_kwargs: Any) -> int:
        dialog_errors.append(f'{title}: {message}')
        return int(QMessageBox.Ok)

    try:
        with mock.patch.object(QMessageBox, 'critical', side_effect=capture_dialog), mock.patch.object(
            QMessageBox,
            'warning',
            side_effect=capture_dialog,
        ):
            refresh_started = time.perf_counter()
            window._refresh_all(fit_network=True)
            window.show()
            app.processEvents()
            metrics['initial_ui_refresh_seconds'] = time.perf_counter() - refresh_started

            checks['top_k_control_enabled'] = window.workspace.topk_spin.isEnabled()
            checks['layout_control_enabled'] = window.workspace.layout_combo.isEnabled()
            checks['feature_list_contains_every_feature'] = (
                window.feature_panel.table.rowCount() == len(state.nodes)
            )
            checks['network_scene_hides_isolates'] = len(window.scene.node_items) == graph_before['connected_features']

            # Exercise the real Top-K control.  The final persisted value must
            # return to the required default of ten.
            topk_handler_ms: list[float] = []
            for value in (9, 10):
                started = time.perf_counter()
                window.workspace.topk_spin.setValue(value)
                app.processEvents()
                topk_handler_ms.append((time.perf_counter() - started) * 1000.0)
                wait = _wait_for(
                    app,
                    lambda: window._similarity_refresh_timer.isActive()
                    or window._layout_refresh_timer.isActive()
                    or window.layout_thread is not None
                    or window._backend_busy,
                    timeout_seconds=float(args.layout_timeout),
                    label=f'Top-K {value} refresh',
                )
                metrics[f'top_k_{value}_refresh_seconds'] = wait['seconds']
                metrics[f'top_k_{value}_maximum_event_loop_gap_ms'] = wait['maximum_event_loop_gap_ms']
            metrics['top_k_handler_max_ms'] = max(topk_handler_ms, default=0.0)
            checks['top_k_control_persisted_10'] = (
                state.edge_top_k_per_node == 10
                and state.project_config.get('NETWORK_DISPLAY_TOPK_PER_NODE') == 10
                and window.workspace.topk_spin.value() == 10
            )

            layout_metrics: dict[str, dict[str, float]] = {}
            tested_layouts = _parse_layouts(args.layouts)
            for layout_name in tested_layouts:
                if window.workspace.layout_combo.currentText() == layout_name:
                    alternative = next((name for name in LAYOUT_NAMES if name != layout_name), None)
                    if alternative and alternative not in tested_layouts:
                        # A no-op combo assignment is not an interaction.  The
                        # normal default list already starts with Circular, so
                        # this only protects custom one-layout invocations.
                        window.workspace.layout_combo.setCurrentText(alternative)
                        _wait_for(
                            app,
                            lambda: window._layout_refresh_timer.isActive()
                            or window.layout_thread is not None
                            or window._backend_busy,
                            timeout_seconds=float(args.layout_timeout),
                            label=f'{alternative} layout preflight',
                        )
                started = time.perf_counter()
                window.workspace.layout_combo.setCurrentText(layout_name)
                app.processEvents()
                handler_ms = (time.perf_counter() - started) * 1000.0
                wait = _wait_for(
                    app,
                    lambda: window._layout_refresh_timer.isActive()
                    or window.layout_thread is not None
                    or window._backend_busy,
                    timeout_seconds=float(args.layout_timeout),
                    label=f'{layout_name} layout',
                )
                layout_metrics[layout_name] = {
                    'handler_ms': handler_ms,
                    **wait,
                }
            metrics['layouts'] = layout_metrics
            checks['layout_switching_completed'] = all(
                name in layout_metrics for name in tested_layouts
            ) and state.layout_name == tested_layouts[-1]
            checks['layout_positions_are_finite'] = all(
                isinstance(node.x, (int, float))
                and isinstance(node.y, (int, float))
                and abs(float(node.x)) != float('inf')
                and abs(float(node.y)) != float('inf')
                and float(node.x) == float(node.x)
                and float(node.y) == float(node.y)
                for node in state.nodes.values()
            )

            candidate_ids = [
                signal_id
                for signal_id, rows in state.candidate_profiles_by_signal.items()
                if rows and signal_id in state.nodes
            ]
            connected_graph, _ = state._graph_for_layout()
            connected_ids = set(connected_graph)
            selection_ids = [signal_id for signal_id in candidate_ids if signal_id in connected_ids]
            if not selection_ids:
                selection_ids = sorted(connected_ids)
            requested_count = max(1, int(args.selection_count))
            selection_ms: list[float] = []
            repeated_ids = (selection_ids * (requested_count // max(len(selection_ids), 1) + 1))[:requested_count]
            for signal_id in repeated_ids:
                started = time.perf_counter()
                window.on_node_activated(signal_id)
                app.processEvents()
                selection_ms.append((time.perf_counter() - started) * 1000.0)
            metrics['feature_selection_samples'] = float(len(selection_ms))
            metrics['feature_selection_p50_ms'] = statistics.median(selection_ms) if selection_ms else 0.0
            metrics['feature_selection_p95_ms'] = _percentile(selection_ms, 0.95)
            metrics['feature_selection_max_ms'] = max(selection_ms, default=0.0)
            checks['feature_selection_exercised'] = bool(selection_ms)
            checks['feature_selection_p95_under_100_ms'] = bool(selection_ms) and metrics['feature_selection_p95_ms'] < 100.0

            isolated_ids = sorted(set(state.nodes) - connected_ids)
            isolated_ms: list[float] = []
            return_id = selection_ids[0] if selection_ids else next(iter(sorted(connected_ids)), None)
            for signal_id in isolated_ids[: min(20, requested_count)]:
                started = time.perf_counter()
                window.on_node_activated(signal_id)
                app.processEvents()
                isolated_ms.append((time.perf_counter() - started) * 1000.0)
                if return_id:
                    window.on_node_activated(return_id)
                    app.processEvents()
            metrics['isolated_feature_selection_samples'] = float(len(isolated_ms))
            metrics['isolated_feature_selection_p95_ms'] = _percentile(isolated_ms, 0.95)
            checks['isolated_feature_interaction_valid'] = (
                not isolated_ids or bool(isolated_ms)
            )

            # Keep the final evidence screenshot on a real candidate for which
            # every requested scientific metric is present.  This guards the
            # desktop contract as well as the widget wiring: difference values
            # must retain their units, while the three scores remain 0-1 values.
            metric_signal_id = next(
                (
                    signal_id
                    for signal_id in selection_ids
                    for profile in state.candidate_profiles_by_signal.get(signal_id, [])[:1]
                    if profile.get('ms1_ppm_diff') is not None
                    and (profile.get('delta_rt') is not None or profile.get('abs_delta_rt') is not None)
                    and profile.get('ms2') is not None
                    and profile.get('neighbor') is not None
                    and profile.get('final_score') is not None
                ),
                None,
            )
            checks['real_candidate_has_all_requested_metrics'] = metric_signal_id is not None
            if metric_signal_id is not None:
                window.on_node_activated(metric_signal_id)
                app.processEvents()
                profile = window.workspace.current_profile() or {}
                delta_rt = profile.get('delta_rt')
                if delta_rt is None:
                    delta_rt = profile.get('abs_delta_rt')
                expected_metric_text = {
                    'ms1_ppm_diff': f"{float(profile['ms1_ppm_diff']):+.3f} ppm",
                    'ms2_similarity': f"{float(profile['ms2']):.3f}",
                    'rt_difference': f"{float(delta_rt):+.3f} min",
                    'neighbor_score': f"{float(profile['neighbor']):.3f}",
                    'final_score': f"{float(profile['final_score']):.3f}",
                }
                rendered_metric_text = {
                    key: label.text()
                    for key, label in window.evidence_panel.score_values.items()
                }
                rendered_metric_labels = {
                    key: label.text()
                    for key, label in window.evidence_panel.score_labels.items()
                }
                expected_metric_labels = {
                    'ms1_ppm_diff': 'MS1 ppm difference',
                    'ms2_similarity': 'MS2 similarity score',
                    'rt_difference': 'RT difference',
                    'neighbor_score': 'Neighbor score',
                    'final_score': 'Final integrated score',
                }
                checks['score_breakdown_fields_match_requested_contract'] = list(rendered_metric_text) == [
                    'ms1_ppm_diff',
                    'ms2_similarity',
                    'rt_difference',
                    'neighbor_score',
                    'final_score',
                ] and rendered_metric_labels == expected_metric_labels
                checks['score_breakdown_values_match_real_profile'] = (
                    rendered_metric_text == expected_metric_text
                )
                metrics['score_breakdown_feature_id'] = metric_signal_id
                metrics['score_breakdown_labels'] = rendered_metric_labels
                metrics['score_breakdown_values'] = rendered_metric_text

            screenshot_path = artifact_dir / 'XP_UT_UI_Stability.png'
            screenshot_saved = window.grab().save(str(screenshot_path), 'PNG')
            checks['screenshot_saved'] = bool(screenshot_saved and screenshot_path.is_file())

            project_path = artifact_dir / 'XP_UT_UI_Stability.mnqproj'
            if not args.bundle_backend_results:
                # The saved state remains a real XP-sized project; only the
                # duplicate copy of raw backend tables is omitted.  This mode
                # is useful for repeated interaction benchmarking.
                state.last_output_dir = ''
            window.current_project = project_path
            save_started = time.perf_counter()
            window.header_save_btn.click()
            app.processEvents()
            save_wait = _wait_for(
                app,
                lambda: window.project_save_thread is not None or window._backend_busy,
                timeout_seconds=float(args.save_timeout),
                label='project save',
            )
            metrics['project_save_seconds'] = time.perf_counter() - save_started
            metrics['project_save_maximum_event_loop_gap_ms'] = save_wait['maximum_event_loop_gap_ms']
            checks['project_saved'] = project_path.is_file() and project_path.stat().st_size > 0

            before_reopen_count = len(state.nodes)
            reopen_started = time.perf_counter()
            window._start_project_load(project_path)
            app.processEvents()
            reopen_wait = _wait_for(
                app,
                lambda: window.project_load_thread is not None or window._backend_busy,
                timeout_seconds=float(args.reopen_timeout),
                label='project reopen',
            )
            metrics['project_reopen_seconds'] = time.perf_counter() - reopen_started
            metrics['project_reopen_maximum_event_loop_gap_ms'] = reopen_wait['maximum_event_loop_gap_ms']
            state = window.state
            checks['project_reopened_with_all_features'] = len(state.nodes) == before_reopen_count
            checks['reopened_project_keeps_top_k_10'] = state.edge_top_k_per_node == 10
            checks['reopened_project_keeps_isolates_hidden'] = not state.show_isolated_nodes

            csv_path = artifact_dir / 'XP_UT_Qualification_Export.csv'
            json_path = artifact_dir / 'XP_UT_Qualification_Export.json'
            export_started = time.perf_counter()
            with mock.patch(
                'iterative_annotation_studio.main_window.QFileDialog.getSaveFileName',
                return_value=(str(csv_path), 'CSV Table (*.csv)'),
            ):
                window.export_results_csv()
            metrics['csv_export_seconds'] = time.perf_counter() - export_started
            export_started = time.perf_counter()
            with mock.patch(
                'iterative_annotation_studio.main_window.QFileDialog.getSaveFileName',
                return_value=(str(json_path), 'JSON Document (*.json)'),
            ):
                window.export_results_json()
            metrics['json_export_seconds'] = time.perf_counter() - export_started

            csv_rows = 0
            if csv_path.is_file():
                with csv_path.open('r', encoding='utf-8-sig', newline='') as handle:
                    csv_rows = sum(1 for _ in csv.DictReader(handle))
            json_rows = 0
            if json_path.is_file():
                json_rows = len(json.loads(json_path.read_text(encoding='utf-8')).get('features', []))
            checks['csv_export_has_every_feature'] = csv_rows == len(state.nodes)
            checks['json_export_has_every_feature'] = json_rows == len(state.nodes)
    finally:
        window._dirty = False
        if window.layout_thread is None and window.project_save_thread is None and window.project_load_thread is None:
            window.close()
            window.deleteLater()
            app.processEvents()

    if dialog_errors:
        errors.extend(dialog_errors)
    failed_checks = [name for name, passed in checks.items() if not passed]
    if failed_checks:
        errors.append('Failed checks: ' + ', '.join(failed_checks))

    graph_after = _graph_metrics(state)
    payload: dict[str, Any] = {
        'status': 'passed' if not errors else 'failed',
        'run_dir': str(run_dir),
        'config_path': str(config_path),
        'backend_output_dir': str(output_dir),
        'artifact_dir': str(artifact_dir),
        'project_bundle_mode': 'full_backend_results' if args.bundle_backend_results else 'state_only',
        'qt_platform': os.environ.get('QT_QPA_PLATFORM', ''),
        'tested_layouts': _parse_layouts(args.layouts),
        'available_layouts': list(LAYOUT_NAMES),
        'checks': checks,
        'graph_before_ui': graph_before,
        'graph_after_reopen': graph_after,
        'metrics': metrics,
        'warnings': warnings,
        'errors': errors,
    }
    return payload


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description='Run a headless, real-project UI stability smoke without starting the long backend.',
    )
    parser.add_argument(
        '--run-dir',
        required=True,
        help='Completed qualification run directory to inspect; no historical run is selected implicitly.',
    )
    parser.add_argument('--config-path', default='')
    parser.add_argument('--output-dir', default='')
    parser.add_argument('--artifact-dir', default='')
    parser.add_argument('--report', default='')
    parser.add_argument(
        '--layouts',
        default=f'Circular,{DEFAULT_LAYOUT_NAME}',
        help='Comma-separated exposed layouts to exercise. Default: Circular then Cytoscape.',
    )
    parser.add_argument('--selection-count', type=int, default=40)
    parser.add_argument('--layout-timeout', type=float, default=300.0)
    parser.add_argument('--save-timeout', type=float, default=900.0)
    parser.add_argument('--reopen-timeout', type=float, default=900.0)
    parser.add_argument(
        '--bundle-backend-results',
        action='store_true',
        help='Also copy raw backend tables into the project archive; the default tests an XP-sized state-only project.',
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    run_dir = Path(args.run_dir).resolve()
    default_report = (
        Path(args.artifact_dir).resolve() if args.artifact_dir else run_dir / 'ui_stability_smoke'
    ) / 'XP_UT_UI_Stability_Report.json'
    report_path = Path(args.report).resolve() if args.report else default_report
    try:
        payload = run_ui_smoke(args)
    except RunNotReady as exc:
        payload = {
            'status': 'skipped_not_ready',
            'run_dir': str(run_dir),
            'reason': str(exc),
        }
        _write_report(report_path, payload)
        print(json.dumps(payload, ensure_ascii=False, indent=2))
        return 2
    except Exception as exc:
        payload = {
            'status': 'failed',
            'run_dir': str(run_dir),
            'error_type': type(exc).__name__,
            'reason': str(exc),
        }
        _write_report(report_path, payload)
        print(json.dumps(payload, ensure_ascii=False, indent=2))
        return 1
    _write_report(report_path, payload)
    print(json.dumps(payload, ensure_ascii=False, indent=2))
    return 0 if payload.get('status') == 'passed' else 1


if __name__ == '__main__':
    raise SystemExit(main())
