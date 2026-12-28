from __future__ import annotations

import json
import os
import shutil
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import numpy as np
import pandas as pd

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

from PySide6.QtWidgets import QApplication, QGroupBox, QLabel

from iterative_annotation_studio.backend_contract import build_default_project_config
from iterative_annotation_studio.backends.gork_pipeline_backend import Config, DataLoader
from iterative_annotation_studio.dialogs.project_config_dialog import ProjectConfigDialog
from iterative_annotation_studio.services.relational_network import (
    PRPN_REACTION_TYPES,
    _candidate_correlations,
    _correlation_shrinkage_intensity,
    _discover_rscript,
    _load_mgf_feature_ids,
    _load_prpn_graph,
    _r_environment_for,
    _row_normalize,
    build_relational_abundance_network,
)
from iterative_annotation_studio.services.pipeline_runner import PipelineRunner
from iterative_annotation_studio.relational_profile import (
    RELATIONAL_PROFILE_ID,
    apply_locked_relational_profile,
)
from iterative_annotation_studio.state import normalize_project_config


class RelationalAbundanceUiTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.app = QApplication.instance() or QApplication([])

    def test_optional_network_is_disabled_by_default_and_persists_real_inputs(self) -> None:
        config = build_default_project_config()
        dialog = ProjectConfigDialog(config=config)
        try:
            self.assertEqual(
                [dialog.tabs.tabText(index) for index in range(dialog.tabs.count())],
                ['Input Files', 'Build Network', 'Qualification'],
            )
            self.assertFalse(dialog.use_abundance_network.isChecked())
            self.assertFalse(dialog.abundance_group.isEnabled())
            dialog.use_abundance_network.setChecked(True)
            dialog.path_fields['ABUNDANCE_MATRIX_PATH'].edit.setText('abundance.xlsx')
            dialog.abundance_sheet.setText('Area')
            dialog.abundance_feature_id_column.setText('Alignment ID')
            dialog.abundance_include_regex.setText(r'_P$')
            values = dialog.values()
            self.assertTrue(values['ABUNDANCE_NETWORK_ENABLED'])
            self.assertEqual(values['ABUNDANCE_MATRIX_PATH'], 'abundance.xlsx')
            self.assertEqual(values['ABUNDANCE_MATRIX_SHEET'], 'Area')
            self.assertEqual(values['ABUNDANCE_SAMPLE_INCLUDE_REGEX'], r'_P$')
            self.assertEqual(values['RELATIONAL_PROFILE_ID'], RELATIONAL_PROFILE_ID)
            self.assertEqual(values['ABUNDANCE_CORRELATION_MIN_ABS_R'], 0.0)
            self.assertFalse(values['ABUNDANCE_CORRELATION_SHRINKAGE'])
            self.assertEqual(values['ABUNDANCE_CANDIDATE_TOPK_PER_FEATURE'], 0)
            self.assertEqual(values['ABUNDANCE_POST_MODEL_TOPK_PER_FEATURE'], 200)
            self.assertFalse(hasattr(dialog, 'abundance_min_abs_r'))
            self.assertFalse(hasattr(dialog, 'abundance_candidate_topk'))
            self.assertFalse(hasattr(dialog, 'abundance_model_group'))
            visible_group_titles = {
                widget.title()
                for widget in dialog.findChildren(QGroupBox)
                if widget.isVisibleTo(dialog)
            }
            visible_label_text = {
                widget.text()
                for widget in dialog.findChildren(QLabel)
                if widget.isVisibleTo(dialog)
            }
            self.assertNotIn('Locked Relational Workflow', visible_group_titles)
            self.assertNotIn('NTD32-WT2 final abundance network', visible_label_text)
            self.assertNotIn('RELATIONAL_MODEL_PROJECT_DIR', dialog.path_fields)
            self.assertNotIn('ABUNDANCE_RSCRIPT_PATH', dialog.path_fields)
        finally:
            dialog.close()


class RelationalAbundanceContractTests(unittest.TestCase):
    def test_legacy_and_tampered_settings_are_replaced_by_locked_profile(self) -> None:
        normalized = normalize_project_config(
            {
                'ABUNDANCE_NETWORK_ENABLED': True,
                'ABUNDANCE_MATRIX_PATH': 'keep-this.xlsx',
                'ABUNDANCE_CORRELATION_MIN_ABS_R': 0.30,
                'ABUNDANCE_CORRELATION_SHRINKAGE': True,
                'ABUNDANCE_CANDIDATE_TOPK_PER_FEATURE': 10,
                'ABUNDANCE_POST_MODEL_TOPK_PER_FEATURE': 7,
                'ABUNDANCE_RF_TREES': 15,
                'ABUNDANCE_RF_FINAL_TREES': 16,
                'RELATIONAL_MODEL_PROJECT_DIR': r'C:\external\workflow',
                'ABUNDANCE_RSCRIPT_PATH': r'C:\external\Rscript.exe',
            }
        )
        self.assertTrue(normalized['ABUNDANCE_NETWORK_ENABLED'])
        self.assertEqual(normalized['ABUNDANCE_MATRIX_PATH'], 'keep-this.xlsx')
        self.assertEqual(normalized['RELATIONAL_PROFILE_ID'], RELATIONAL_PROFILE_ID)
        self.assertEqual(normalized['ABUNDANCE_CORRELATION_MIN_ABS_R'], 0.0)
        self.assertFalse(normalized['ABUNDANCE_CORRELATION_SHRINKAGE'])
        self.assertEqual(normalized['ABUNDANCE_CANDIDATE_TOPK_PER_FEATURE'], 0)
        self.assertEqual(normalized['ABUNDANCE_POST_MODEL_TOPK_PER_FEATURE'], 200)
        self.assertEqual(normalized['ABUNDANCE_RF_TREES'], 800)
        self.assertEqual(normalized['ABUNDANCE_RF_FINAL_TREES'], 1200)
        self.assertEqual(normalized['RELATIONAL_MODEL_PROJECT_DIR'], '')
        self.assertEqual(normalized['ABUNDANCE_RSCRIPT_PATH'], '')

    def test_locked_no_prefilter_profile_generates_the_full_pair_universe(self) -> None:
        rng = np.random.default_rng(91)
        matrix = rng.normal(size=(12, 16))
        ranked = pd.DataFrame(matrix).rank(axis=1, method='average').to_numpy(float)
        normalized = _row_normalize(ranked)
        left, right, _, _, summary = _candidate_correlations(
            normalized,
            min_abs_r=0.0,
            fdr=1.0,
            shrinkage=False,
            topk_per_feature=0,
        )
        self.assertEqual(len(left), 12 * 11 // 2)
        self.assertEqual(len(right), 12 * 11 // 2)
        self.assertEqual(summary['candidate_universe'], 'all feature pairs without correlation prefilter')

    def test_rscript_discovery_prefers_environment_then_packaged_runtime(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            packaged = root / 'runtime' / 'R' / 'bin' / 'Rscript.exe'
            packaged.parent.mkdir(parents=True)
            packaged.write_bytes(b'')
            explicit = root / 'explicit' / 'Rscript.exe'
            explicit.parent.mkdir()
            explicit.write_bytes(b'')
            with mock.patch.dict(os.environ, {'IAS_RSCRIPT_PATH': str(explicit)}):
                self.assertEqual(
                    Path(_discover_rscript(package_root=root)),
                    explicit.resolve(),
                )
            with mock.patch.dict(os.environ, {'IAS_RSCRIPT_PATH': ''}):
                self.assertEqual(
                    Path(_discover_rscript(package_root=root)),
                    packaged.resolve(),
                )

    def test_bundled_r_environment_is_isolated_to_its_library(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            r_home = Path(temp_dir) / 'runtime' / 'R'
            rscript = r_home / 'bin' / 'Rscript.exe'
            rscript.parent.mkdir(parents=True)
            (r_home / 'library').mkdir()
            rscript.write_bytes(b'')
            environment = _r_environment_for(
                rscript,
                base_environment={'PATH': 'system-path', 'R_LIBS_USER': 'ambient'},
            )
            self.assertEqual(environment['R_HOME'], str(r_home.resolve()))
            self.assertEqual(environment['R_LIBS_USER'], str((r_home / 'library').resolve()))
            self.assertTrue(environment['PATH'].startswith(str(r_home / 'bin' / 'x64')))

    def test_mgf_feature_universe_reader_uses_title_and_name(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            path = Path(temp_dir) / 'features.mgf'
            path.write_text(
                'BEGIN IONS\nTITLE=42\nPEPMASS=100\n50 100\n60 50\nEND IONS\n'
                'BEGIN IONS\nNAME=77\nPEPMASS=120\n70 100\n80 50\nEND IONS\n',
                encoding='utf-8',
            )
            self.assertEqual(_load_mgf_feature_ids(path), {'42', '77'})

    def test_learned_probability_edges_are_not_refiltered_as_correlations(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            path = Path(temp_dir) / 'network.tsv'
            pd.DataFrame(
                {
                    'signal_a': ['1', '3'],
                    'signal_b': ['2', '4'],
                    'edge_score': [0.20, 0.20],
                    'network_type': ['abundance_ml', 'correlation'],
                    'n_matched_peaks': [0, 0],
                }
            ).to_csv(path, sep='\t', index=False)
            frame = DataLoader.load_network_data(
                str(path),
                Config(CORRELATION_NETWORK_MIN_ABS_SCORE=0.30),
            )
            self.assertEqual(len(frame), 1)
            self.assertEqual(frame.iloc[0]['network_type'], 'abundance_ml')

    def test_shrinkage_and_endpoint_topk_are_deterministic_and_bounded(self) -> None:
        rng = np.random.default_rng(8128)
        latent = rng.normal(size=(4, 18))
        matrix = np.vstack(
            [
                latent[index // 10] + rng.normal(scale=0.12, size=18)
                for index in range(40)
            ]
        )
        ranked = pd.DataFrame(matrix).rank(axis=1, method='average').to_numpy(float)
        normalized = _row_normalize(ranked)
        shrinkage = _correlation_shrinkage_intensity(normalized)
        self.assertGreaterEqual(shrinkage, 0.0)
        self.assertLessEqual(shrinkage, 1.0)

        first = _candidate_correlations(
            normalized,
            min_abs_r=0.05,
            fdr=0.05,
            shrinkage=True,
            topk_per_feature=4,
            block_rows=7,
        )
        second = _candidate_correlations(
            normalized,
            min_abs_r=0.05,
            fdr=0.05,
            shrinkage=True,
            topk_per_feature=4,
            block_rows=11,
        )
        for left, right in zip(first[:4], second[:4]):
            np.testing.assert_array_equal(left, right)
        self.assertLessEqual(len(first[0]), 40 * 4)
        self.assertEqual(
            first[4]['candidate_edges_after_endpoint_topk_union'],
            len(first[0]),
        )

    def test_prpn_graph_uses_only_r_and_c_layers(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            path = Path(temp_dir) / 'reaction_edge.tsv'
            pd.DataFrame(
                {
                    'substrate_compound_id': ['PRPN1', 'PRPN2', 'PRPN3'],
                    'product_compound_id': ['PRPN2', 'PRPN3', 'PRPN4'],
                    'reaction_type': ['PRPN-R', 'PRPN-C', 'PRPN-D'],
                }
            ).to_csv(path, sep='\t', index=False)
            adjacency, _, edge_count = _load_prpn_graph(path)
            self.assertEqual(PRPN_REACTION_TYPES, ('PRPN-R', 'PRPN-C'))
            self.assertEqual(edge_count, 2)
            self.assertIn('PRPN3', adjacency['PRPN2'])
            self.assertNotIn('PRPN4', adjacency)

    def test_complete_training_and_screening_produces_contract_network(self) -> None:
        if shutil.which('Rscript') is None and not Path(
            r'C:\Program Files\R\R-4.4.1\bin\x64\Rscript.exe'
        ).is_file():
            self.skipTest('Rscript is not installed')
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            pmd_dir = root / 'prpn'
            pmd_dir.mkdir()
            rng = np.random.default_rng(2025)
            feature_count = 30
            sample_count = 20
            feature_ids = [str(index + 1) for index in range(feature_count)]
            prpn_ids = [f'PRPN{index + 1:09d}' for index in range(feature_count)]

            reaction_rows = []
            for group_start in (0, 10, 20):
                for offset in range(9):
                    reaction_rows.append(
                        {
                            'substrate_compound_id': prpn_ids[group_start + offset],
                            'product_compound_id': prpn_ids[group_start + offset + 1],
                            'reaction_type': 'PRPN-R' if offset % 2 == 0 else 'PRPN-C',
                        }
                    )
            reaction_rows.append(
                {
                    'substrate_compound_id': prpn_ids[0],
                    'product_compound_id': prpn_ids[-1],
                    'reaction_type': 'PRPN-D',
                }
            )
            pd.DataFrame(reaction_rows).to_csv(
                pmd_dir / 'reaction_edge.tsv', sep='\t', index=False
            )

            latent = rng.normal(size=(3, sample_count))
            abundance_rows = []
            for index, feature_id in enumerate(feature_ids):
                profile = np.exp(
                    4.0
                    + latent[index // 10] * (1.0 if index % 2 == 0 else 0.85)
                    + rng.normal(scale=0.18, size=sample_count)
                )
                abundance_rows.append(
                    {
                        'Alignment ID': feature_id,
                        **{
                            f'Sample_{sample + 1:02d}': float(profile[sample])
                            for sample in range(sample_count)
                        },
                    }
                )
            abundance_path = root / 'abundance.csv'
            pd.DataFrame(abundance_rows).to_csv(abundance_path, index=False)

            seed_path = root / 'seed.tsv'
            pd.DataFrame(
                {
                    'feature_id': feature_ids,
                    'pmd_compound_id': prpn_ids,
                    'seed_confidence': np.linspace(0.99, 0.80, feature_count),
                }
            ).to_csv(seed_path, sep='\t', index=False)

            config = build_default_project_config()
            config.update(
                {
                    'ABUNDANCE_NETWORK_ENABLED': True,
                    'ABUNDANCE_MATRIX_PATH': str(abundance_path),
                    'ABUNDANCE_FEATURE_ID_COLUMN': 'Alignment ID',
                    'ABUNDANCE_CORRELATION_MIN_ABS_R': 0.30,
                    'ABUNDANCE_CORRELATION_FDR': 0.10,
                    'ABUNDANCE_RF_TREES': 100,
                    'ABUNDANCE_RF_TOP_FEATURES': 12,
                    'ABUNDANCE_RF_CV_FOLDS': 3,
                    'ABUNDANCE_RF_CV_REPEATS': 16,
                    'ABUNDANCE_RF_RANDOM_SEED': 2025,
                    'SEED_PATH': str(seed_path),
                    'PMD_DB_DIR': str(pmd_dir),
                    'NUM_PROCESSES': 1,
                }
            )
            result = build_relational_abundance_network(
                config,
                run_dir=root / 'run',
                input_signature='synthetic-contract-fixture',
            )

            self.assertTrue(result['ok'])
            self.assertGreater(result['network_edge_count'], 0)
            network = pd.read_csv(result['network_path'], sep='\t', dtype=str)
            self.assertEqual(
                set(network.columns),
                {
                    'signal_a',
                    'signal_b',
                    'edge_score',
                    'network_type',
                    'n_matched_peaks',
                },
            )
            self.assertEqual(set(network['network_type']), {'abundance_ml'})
            self.assertTrue(network['signal_a'].str.fullmatch(r'\d+').all())
            self.assertTrue(network['signal_b'].str.fullmatch(r'\d+').all())
            self.assertEqual(
                result['preparation']['prpn_knowledge_graph']['reaction_types'],
                ['PRPN-R', 'PRPN-C'],
            )
            self.assertEqual(result['relational_profile_id'], RELATIONAL_PROFILE_ID)
            self.assertEqual(result['model']['cv_strategy'], 'stratified_pair_oof')
            self.assertEqual(result['model']['cv_num_trees'], 800)
            self.assertEqual(result['model']['final_num_trees'], 1200)
            self.assertEqual(result['model']['post_model_topk_per_feature'], 200)
            self.assertEqual(result['model']['total_all_pairs'], 30 * 29 // 2)
            self.assertIn('pearson_mr', result['model']['selected_features'])
            self.assertIn('spearman_mr', result['model']['selected_features'])
            self.assertNotIn('mutual_rank', result['model']['selected_features'])
            self.assertTrue(Path(result['training_features_path']).is_file())
            self.assertTrue(Path(result['threshold_passing_path']).is_file())
            self.assertNotIn('candidate_features_path', result)
            locked = result['relational_config_audit']['fixed_parameters']
            self.assertEqual(locked['seed'], 2025)
            self.assertEqual(locked['cv_folds'], 5)
            self.assertEqual(locked['cv_num_trees'], 800)
            self.assertEqual(locked['final_num_trees'], 1200)
            self.assertEqual(locked['post_model_topk_per_endpoint'], 200)

    def test_build_network_unions_ms2_and_abundance_and_reuses_only_matching_manifest(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            pmd_dir = root / 'prpn'
            pmd_dir.mkdir()
            mgf_path = root / 'query.mgf'
            seed_path = root / 'seed.tsv'
            abundance_path = root / 'abundance.tsv'
            mgf_path.write_text('BEGIN IONS\nTITLE=1\nEND IONS\n', encoding='utf-8')
            seed_path.write_text(
                'feature_id\tpmd_compound_id\n1\tPRPN000000001\n',
                encoding='utf-8',
            )
            abundance_path.write_text(
                'Alignment ID\tS1\tS2\tS3\tS4\n1\t1\t2\t3\t4\n',
                encoding='utf-8',
            )
            (pmd_dir / 'reaction_edge.tsv').write_text(
                'substrate_compound_id\tproduct_compound_id\treaction_type\n'
                'PRPN000000001\tPRPN000000002\tPRPN-R\n',
                encoding='utf-8',
            )

            config = build_default_project_config()
            config.update(
                {
                    'MGF_PATH': str(mgf_path),
                    'SEED_PATH': str(seed_path),
                    'PMD_DB_DIR': str(pmd_dir),
                    'ABUNDANCE_NETWORK_ENABLED': True,
                    'ABUNDANCE_MATRIX_PATH': str(abundance_path),
                    'OUTPUT_DIR': str(root / 'output'),
                }
            )
            runner = PipelineRunner()

            def fake_builder(command, **_kwargs):
                output_path = Path(command[command.index('--out') + 1])
                output_path.parent.mkdir(parents=True, exist_ok=True)
                pd.DataFrame(
                    {
                        'signal_a': ['1'],
                        'signal_b': ['2'],
                        'edge_score': [0.88],
                        'network_type': ['ms2_similarity'],
                        'n_matched_peaks': [5],
                    }
                ).to_csv(output_path, sep='\t', index=False)
                return SimpleNamespace(returncode=0, stdout='built', stderr='')

            relational_calls = []

            def fake_relational(_config, *, run_dir, input_signature):
                relational_calls.append(input_signature)
                run_dir.mkdir(parents=True, exist_ok=True)
                network_path = run_dir / 'ml_abundance_network.tsv'
                pd.DataFrame(
                    {
                        'signal_a': ['1'],
                        'signal_b': ['3'],
                        'edge_score': [0.79],
                        'network_type': ['abundance_ml'],
                        'n_matched_peaks': [0],
                    }
                ).to_csv(network_path, sep='\t', index=False)
                manifest_path = run_dir / 'relational_run_manifest.json'
                manifest_path.write_text('{"ok": true}', encoding='utf-8')
                return {
                    'ok': True,
                    'network_path': str(network_path),
                    'network_edge_count': 1,
                }

            with (
                mock.patch(
                    'iterative_annotation_studio.services.pipeline_runner.subprocess.run',
                    side_effect=fake_builder,
                ) as builder,
                mock.patch(
                    'iterative_annotation_studio.services.pipeline_runner.build_relational_abundance_network',
                    side_effect=fake_relational,
                ),
            ):
                first = runner.ensure_network_file(root, config)
                builder_commands = [
                    call.args[0]
                    for call in builder.call_args_list
                    if call.args and isinstance(call.args[0], list) and '--out' in call.args[0]
                ]
                self.assertEqual(len(builder_commands), 1)
                self.assertTrue(first['merged_network'])
                self.assertEqual(first['source_network_count'], 2)
                fused = pd.read_csv(first['network_path'], sep='\t')
                self.assertEqual(set(fused['network_type']), {'ms2_similarity', 'abundance_ml'})
                self.assertTrue(Path(first['network_build_manifest_path']).is_file())
                manifest = json.loads(
                    Path(first['network_build_manifest_path']).read_text(encoding='utf-8')
                )
                current_signature, current_fingerprint = runner._network_build_fingerprint(
                    first['config'], root
                )
                self.assertEqual(
                    manifest['input_signature'],
                    current_signature,
                    (manifest['fingerprint'], current_fingerprint),
                )
                self.assertIsNotNone(
                    runner._resolved_network_info(first['config'], root)
                )

                reused = runner.ensure_network_file(root, first['config'])
                self.assertTrue(reused['reused_resolved_network'])
                builder_commands = [
                    call.args[0]
                    for call in builder.call_args_list
                    if call.args and isinstance(call.args[0], list) and '--out' in call.args[0]
                ]
                self.assertEqual(len(builder_commands), 1)
                self.assertEqual(len(relational_calls), 1)

                abundance_path.write_text(
                    'Alignment ID\tS1\tS2\tS3\tS4\n1\t4\t3\t2\t1\n',
                    encoding='utf-8',
                )
                rebuilt = runner.ensure_network_file(root, first['config'])
                self.assertTrue(rebuilt['generated'])
                builder_commands = [
                    call.args[0]
                    for call in builder.call_args_list
                    if call.args and isinstance(call.args[0], list) and '--out' in call.args[0]
                ]
                self.assertEqual(len(builder_commands), 2)
                self.assertEqual(len(relational_calls), 2)
                self.assertNotEqual(relational_calls[0], relational_calls[1])


if __name__ == '__main__':
    unittest.main()
