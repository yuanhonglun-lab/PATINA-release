from __future__ import annotations

import json
import tempfile
import unittest

import pandas as pd

from iterative_annotation_studio.backends.gork_pipeline_backend import (
    Config,
    IterativeAnnotationManager,
    IterativeMetabolitePipeline,
    MappingRecord,
    ScoringResult,
    SpectrumData,
)


def _manager(output_dir: str, unknown_ids: list[str]) -> IterativeAnnotationManager:
    config = Config(
        OUTPUT_DIR=output_dir,
        AUTO_ACCEPT_SCORE_THRESHOLD=0.20,
        AUTO_ACCEPT_MIN_MS2_SCORE=0.0,
        AUTO_ACCEPT_SCORE_MARGIN=0.0,
        AUTO_ACCEPT_EVIDENCE_POLICY='any',
        AUTO_ACCEPT_REQUIRE_UNPRUNED_TOP1=False,
        NAM_ENABLED=False,
        RESOLVE_CONFLICTS=True,
        MAX_ITERATIONS=20,
        MIN_NEW_EFFECTIVE_ANNOTATIONS=1,
        PMD_DB_DIR='',
        PMD_COMPOUND_ID_MAP_PATH='',
        PATHWAY_PATH='',
    )
    manager = IterativeAnnotationManager(config)
    manager._annotation_lookup_cache = {}
    manager.initialize_authoritative_runtime_state(
        pd.DataFrame([{
            'compound_id': '1',
            'annotation_primary_id': 'PRPN000000001',
            'seed_confidence': 1.0,
        }]),
        pd.DataFrame({'compound_id': unknown_ids}),
    )
    return manager


def _record(signal_id: str,
            annotation_key: str,
            score: float,
            *,
            query_rt: float,
            annotation_rt: float = 10.0,
            iteration: int = 0,
            support_seed_id: str = '1') -> MappingRecord:
    support_rows = [{
        'unknown_id': signal_id,
        'source_seed_id': support_seed_id,
        'support_mode': 'direct',
        'support_hop': 1,
    }]
    return MappingRecord(
        signal_id=signal_id,
        annotation_key=annotation_key,
        final_score=score,
        iteration=iteration,
        ms1_score=0.7,
        ms2_score=0.7,
        rt_score=0.7,
        neighbor_score=0.4,
        support_mode='direct',
        source_seed_id=support_seed_id,
        winning_support_count=1,
        winning_support_records_json=json.dumps(support_rows),
        support_seed_ids_all_json=json.dumps([support_seed_id]),
        root_seed_ids='1',
        propagation_depth=1,
        query_rt=query_rt,
        annotation_rt=annotation_rt,
    )


def _result(signal_id: str,
            annotation_key: str,
            score: float,
            *,
            query_rt: float,
            annotation_rt: float = 10.0,
            support_seed_id: str = '1') -> ScoringResult:
    support_rows = [{
        'unknown_id': signal_id,
        'source_seed_id': support_seed_id,
        'support_mode': 'direct',
        'support_hop': 1,
    }]
    return ScoringResult(
        unknown_id=signal_id,
        annotation_key=annotation_key,
        final_score=score,
        ms1_score=0.7,
        ms2_score=0.7,
        rt_score=0.7,
        neighbor_score=0.4,
        associated_seeds=[(support_seed_id, 'direct')],
        support_mode='direct',
        source_seed_id=support_seed_id,
        winning_support_count=1,
        winning_support_records_json=json.dumps(support_rows),
        support_seed_ids_all_json=json.dumps([support_seed_id]),
        root_seed_ids='1',
        propagation_depth=1,
        query_rt=query_rt,
        annotation_rt=annotation_rt,
    )


class AtomicConflictConvergenceTests(unittest.TestCase):
    def test_ineligible_conflict_winner_cannot_prune_eligible_contender(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            manager = _manager(temp_dir, ['10', '11'])
            manager.config.AUTO_ACCEPT_BLOCK_HUB_ANY_PATH = True
            key = 'PRPN000000990'
            blocked = _result('10', key, 0.95, query_rt=10.0)
            blocked.hub_status = 'hub_blocked'
            eligible = _result('11', key, 0.90, query_rt=12.0)
            spectra = {
                '10': SpectrumData('10', 100.0, 10.0),
                '11': SpectrumData('11', 101.0, 12.0),
            }

            updates = manager.auto_annotate_signals(
                {'10': [blocked], '11': [eligible]},
                0,
                spectra,
                {},
            )

            self.assertEqual(updates, {'11': key})
            self.assertEqual(manager.mapping_manager.get_current_annotations(), {'11': key})
            self.assertEqual(
                manager.mapping_manager.last_batch_summary['filtered_by_auto_accept_global_block'],
                1,
            )
            self.assertTrue(manager.last_conflict_precheck_summary['conflict_precheck_gate_aware'])

    def test_residual_global_conflict_never_uses_partially_gated_fallback(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            manager = _manager(temp_dir, ['10', '11'])
            manager.config.AUTO_ACCEPT_BLOCK_HUB_ANY_PATH = True
            shared_key = 'PRPN000000991'
            blocked_fallback_key = 'PRPN000000992'
            manager.mapping_manager.update_mapping(
                '10', _record('10', shared_key, 0.90, query_rt=10.0)
            )
            manager.mapping_manager.update_mapping(
                '11', _record('11', shared_key, 0.80, query_rt=30.0)
            )
            conflicting = _result('11', shared_key, 0.80, query_rt=30.0)
            blocked_fallback = _result(
                '11', blocked_fallback_key, 0.70, query_rt=30.0, annotation_rt=30.0
            )
            blocked_fallback.hub_status = 'hub_blocked'
            manager.mapping_manager.signal_candidates['11'] = [conflicting, blocked_fallback]
            spectra = {
                '10': SpectrumData('10', 100.0, 10.0),
                '11': SpectrumData('11', 101.0, 30.0),
            }

            updates = manager.resolve_global_conflicts(spectra, {})

            self.assertEqual(updates, {})
            self.assertEqual(manager.mapping_manager.get_current_annotations(), {'10': shared_key})
            self.assertNotIn('11', manager.mapping_manager.mapping_table)
            self.assertEqual(manager.last_conflict_summary['conflict_reassignment_count'], 0)
            self.assertEqual(manager.last_conflict_summary['conflict_removed_without_reassignment'], 1)

    def test_incumbent_winner_is_never_committed_then_withdrawn(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            manager = _manager(temp_dir, ['10', '11'])
            key = 'PRPN000001000'
            manager.mapping_manager.update_mapping(
                '10', _record('10', key, 0.80, query_rt=10.0)
            )
            manager.reconcile_authoritative_runtime_state(iteration=0)
            before = manager.authoritative_state_fingerprint()
            spectra = {
                '10': SpectrumData('10', 100.0, 10.0),
                '11': SpectrumData('11', 101.0, 30.0),
            }

            updates = manager.auto_annotate_signals(
                {'11': [_result('11', key, 0.90, query_rt=30.0)]},
                1,
                spectra,
                {},
            )
            residual_updates = manager.resolve_global_conflicts(spectra, {})
            manager.reconcile_authoritative_runtime_state(iteration=1)
            after = manager.authoritative_state_fingerprint()

            self.assertEqual(updates, {})
            self.assertEqual(residual_updates, {})
            self.assertEqual(before, after)
            self.assertEqual(manager.mapping_manager.get_current_annotations(), {'10': key})
            self.assertEqual(manager.last_conflict_precheck_summary['conflict_precheck_pruned_proposal_count'], 1)
            self.assertEqual(manager.last_conflict_summary['conflict_removed_count'], 0)
            self.assertFalse(any(row.get('event_type') == 'withdraw_conflict' for row in manager.mapping_manager.history))
            self.assertFalse(
                manager.should_continue_iteration(
                    1,
                    0,
                    state_changed_requires_revalidation=True,
                    authoritative_state_changed=False,
                )
            )
            self.assertEqual(manager.last_iteration_decision_reason, 'converged_no_authoritative_change')

    def test_better_rt_challenger_can_atomically_replace_incumbent(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            manager = _manager(temp_dir, ['10', '11'])
            key = 'PRPN000001001'
            manager.mapping_manager.update_mapping(
                '10', _record('10', key, 0.80, query_rt=30.0)
            )
            manager.reconcile_authoritative_runtime_state(iteration=0)
            before = manager.authoritative_state_fingerprint()
            spectra = {
                '10': SpectrumData('10', 100.0, 30.0),
                '11': SpectrumData('11', 101.0, 10.0),
            }

            updates = manager.auto_annotate_signals(
                {'11': [_result('11', key, 0.70, query_rt=10.0)]},
                1,
                spectra,
                {},
            )
            manager.resolve_global_conflicts(spectra, {})
            seeds, unknowns = manager.reconcile_authoritative_runtime_state(iteration=1)
            after = manager.authoritative_state_fingerprint()

            self.assertEqual(updates, {'11': key})
            self.assertNotEqual(before, after)
            self.assertEqual(manager.mapping_manager.get_current_annotations(), {'11': key})
            self.assertIn('11', set(seeds['compound_id']))
            self.assertIn('10', set(unknowns['compound_id']))
            self.assertEqual(manager.last_conflict_summary['atomic_conflict_removed_count'], 1)
            self.assertEqual(manager.last_conflict_summary['residual_conflict_removed_count'], 0)
            self.assertEqual(
                manager.last_state_reconciliation['revalidation_reentered_unknown_signal_ids'],
                ['10'],
            )
            conflict_events = [
                row for row in manager.mapping_manager.history
                if row.get('event_type') == 'withdraw_conflict'
            ]
            self.assertEqual(len(conflict_events), 1)
            self.assertEqual(conflict_events[0]['signal_id'], '10')
            self.assertEqual(conflict_events[0]['replacement_signal_id'], '11')

    def test_support_cannibalizing_challenger_is_rejected_atomically(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            manager = _manager(temp_dir, ['10', '11'])
            key = 'PRPN000001005'
            manager.mapping_manager.update_mapping(
                '10', _record('10', key, 0.80, query_rt=30.0)
            )
            manager.reconcile_authoritative_runtime_state(iteration=0)
            before = manager.authoritative_state_fingerprint()
            history_before = len(manager.mapping_manager.history)
            spectra = {
                '10': SpectrumData('10', 100.0, 30.0),
                '11': SpectrumData('11', 101.0, 10.0),
            }

            updates = manager.auto_annotate_signals(
                {'11': [_result(
                    '11', key, 0.95, query_rt=10.0, support_seed_id='10'
                )]},
                1,
                spectra,
                {},
            )
            manager.resolve_global_conflicts(spectra, {})
            seeds, unknowns = manager.reconcile_authoritative_runtime_state(iteration=1)
            after = manager.authoritative_state_fingerprint()

            self.assertEqual(updates, {})
            self.assertEqual(before, after)
            self.assertEqual(manager.mapping_manager.get_current_annotations(), {'10': key})
            self.assertEqual(len(manager.mapping_manager.history), history_before)
            self.assertEqual(set(seeds['compound_id']), {'1', '10'})
            self.assertEqual(set(unknowns['compound_id']), {'11'})
            self.assertEqual(manager.last_state_reconciliation['dependency_withdrawn_count'], 0)
            self.assertEqual(
                manager.last_conflict_summary['conflict_precheck_dependency_pruned_proposal_count'],
                1,
            )
            self.assertEqual(
                manager.last_conflict_summary['conflict_precheck_dependency_pruned_signal_ids'],
                ['11'],
            )
            self.assertEqual(
                manager.last_conflict_summary['conflict_precheck_dependency_pruned_pairs'][0]['reason'],
                'support_cannibalized_by_conflict',
            )
            self.assertEqual(
                manager.last_conflict_summary['conflict_precheck_dependency_pruned_pairs'][0]['invalidated_support_ids'],
                ['10'],
            )

    def test_support_cannibalizing_top1_can_use_rooted_fallback(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            manager = _manager(temp_dir, ['10', '11'])
            occupied_key = 'PRPN000001006'
            fallback_key = 'PRPN000001007'
            manager.mapping_manager.update_mapping(
                '10', _record('10', occupied_key, 0.80, query_rt=30.0)
            )
            manager.reconcile_authoritative_runtime_state(iteration=0)
            spectra = {
                '10': SpectrumData('10', 100.0, 30.0),
                '11': SpectrumData('11', 101.0, 10.0),
            }

            updates = manager.auto_annotate_signals(
                {'11': [
                    _result(
                        '11', occupied_key, 0.95, query_rt=10.0,
                        support_seed_id='10',
                    ),
                    _result(
                        '11', fallback_key, 0.80, query_rt=10.0,
                        annotation_rt=10.0, support_seed_id='1',
                    ),
                ]},
                1,
                spectra,
                {},
            )
            manager.resolve_global_conflicts(spectra, {})
            manager.reconcile_authoritative_runtime_state(iteration=1)

            self.assertEqual(updates, {'11': fallback_key})
            self.assertEqual(
                manager.mapping_manager.get_current_annotations(),
                {'10': occupied_key, '11': fallback_key},
            )
            self.assertFalse(any(
                str(row.get('event_type', '')).startswith('withdraw_')
                for row in manager.mapping_manager.history
            ))
            self.assertEqual(
                manager.last_conflict_summary['conflict_precheck_dependency_pruned_signal_ids'],
                ['11'],
            )

    def test_unrooted_mutual_dependency_proposals_are_rejected_deterministically(self) -> None:
        fingerprints = []
        for reverse_order in (False, True):
            with tempfile.TemporaryDirectory() as temp_dir:
                manager = _manager(temp_dir, ['10', '11'])
                items = [
                    ('10', [_result(
                        '10', 'PRPN000001008', 0.90, query_rt=10.0,
                        support_seed_id='11',
                    )]),
                    ('11', [_result(
                        '11', 'PRPN000001009', 0.90, query_rt=11.0,
                        support_seed_id='10',
                    )]),
                ]
                if reverse_order:
                    items.reverse()
                spectra = {
                    '10': SpectrumData('10', 100.0, 10.0),
                    '11': SpectrumData('11', 101.0, 11.0),
                }

                updates = manager.auto_annotate_signals(dict(items), 0, spectra, {})
                manager.resolve_global_conflicts(spectra, {})
                seeds, unknowns = manager.reconcile_authoritative_runtime_state(iteration=0)

                self.assertEqual(updates, {})
                self.assertEqual(manager.mapping_manager.get_current_annotations(), {})
                self.assertEqual(set(seeds['compound_id']), {'1'})
                self.assertEqual(set(unknowns['compound_id']), {'10', '11'})
                self.assertEqual(manager.mapping_manager.history, [])
                self.assertEqual(
                    manager.last_conflict_summary['conflict_precheck_dependency_pruned_signal_ids'],
                    ['10', '11'],
                )
                fingerprints.append(manager.authoritative_state_fingerprint())
        self.assertEqual(fingerprints[0], fingerprints[1])

    def test_run07_length_three_cycle_closing_proposal_is_prevented(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            manager = _manager(temp_dir, ['1113', '1114', '1618', '2486'])
            key_a = 'PRPN000425253'
            key_b = 'PRPN000356577'
            key_c = 'PRPN000005194'
            spectra = {
                '1113': SpectrumData('1113', 271.24064, 30.0),
                '1114': SpectrumData('1114', 271.24128, 10.0),
                '1618': SpectrumData('1618', 307.26212, 10.0),
                '2486': SpectrumData('2486', 347.23680, 15.0),
            }

            manager.auto_annotate_signals({
                '1113': [_result('1113', key_a, 0.80, query_rt=30.0)],
                '1114': [_result('1114', key_b, 0.80, query_rt=30.0)],
            }, 0, spectra, {})
            manager.resolve_global_conflicts(spectra, {})
            manager.reconcile_authoritative_runtime_state(iteration=0)

            manager.auto_annotate_signals({
                '1618': [_result(
                    '1618', key_b, 0.90, query_rt=10.0,
                    support_seed_id='1113',
                )],
            }, 1, spectra, {})
            manager.resolve_global_conflicts(spectra, {})
            manager.reconcile_authoritative_runtime_state(iteration=1)
            self.assertEqual(
                manager.mapping_manager.get_current_annotations(),
                {'1113': key_a, '1618': key_b},
            )

            updates = manager.auto_annotate_signals({
                '1114': [_result(
                    '1114', key_a, 0.95, query_rt=10.0,
                    support_seed_id='1113',
                )],
                '2486': [_result(
                    '2486', key_c, 0.75, query_rt=15.0,
                    support_seed_id='1113',
                )],
            }, 2, spectra, {})
            manager.resolve_global_conflicts(spectra, {})
            manager.reconcile_authoritative_runtime_state(iteration=2)

            expected = {'1113': key_a, '1618': key_b, '2486': key_c}
            self.assertEqual(updates, {'2486': key_c})
            self.assertEqual(manager.mapping_manager.get_current_annotations(), expected)
            self.assertNotIn('1114', manager.mapping_manager.mapping_table)
            self.assertEqual(
                manager.last_conflict_summary['conflict_precheck_dependency_pruned_signal_ids'],
                ['1114'],
            )
            self.assertEqual(
                manager.last_conflict_summary['conflict_precheck_dependency_pruned_pairs'][0]['reason'],
                'support_cannibalized_by_conflict',
            )

            stable_before = manager.authoritative_state_fingerprint()
            repeat_updates = manager.auto_annotate_signals({
                '1114': [_result(
                    '1114', key_a, 0.95, query_rt=10.0,
                    support_seed_id='1113',
                )],
                '2486': [_result(
                    '2486', key_c, 0.75, query_rt=15.0,
                    support_seed_id='1113',
                )],
            }, 3, spectra, {})
            manager.resolve_global_conflicts(spectra, {})
            manager.reconcile_authoritative_runtime_state(iteration=3)
            stable_after = manager.authoritative_state_fingerprint()

            self.assertEqual(repeat_updates, {})
            self.assertEqual(stable_before, stable_after)
            self.assertEqual(manager.mapping_manager.get_current_annotations(), expected)
            self.assertFalse(manager.should_continue_iteration(
                3,
                0,
                authoritative_state_changed=False,
            ))
            self.assertEqual(
                manager.last_iteration_decision_reason,
                'converged_no_authoritative_change',
            )

    def test_losing_top1_can_fall_back_to_unoccupied_candidate(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            manager = _manager(temp_dir, ['10', '11'])
            occupied_key = 'PRPN000001010'
            fallback_key = 'PRPN000001011'
            manager.mapping_manager.update_mapping(
                '10', _record('10', occupied_key, 0.80, query_rt=10.0)
            )
            manager.reconcile_authoritative_runtime_state(iteration=0)
            spectra = {
                '10': SpectrumData('10', 100.0, 10.0),
                '11': SpectrumData('11', 101.0, 30.0),
            }
            results = {'11': [
                _result('11', occupied_key, 0.90, query_rt=30.0),
                _result('11', fallback_key, 0.65, query_rt=30.0, annotation_rt=30.0),
            ]}

            updates = manager.auto_annotate_signals(results, 1, spectra, {})
            manager.resolve_global_conflicts(spectra, {})
            manager.reconcile_authoritative_runtime_state(iteration=1)

            self.assertEqual(updates, {'11': fallback_key})
            self.assertEqual(
                manager.mapping_manager.get_current_annotations(),
                {'10': occupied_key, '11': fallback_key},
            )
            self.assertGreaterEqual(manager.last_conflict_precheck_summary['conflict_precheck_pass_count'], 2)
            self.assertEqual(manager.last_conflict_summary['conflict_removed_count'], 0)

    def test_run06_style_164_losers_converge_without_history_churn(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            owner_ids = [str(1000 + index) for index in range(164)]
            loser_ids = [str(2000 + index) for index in range(164)]
            manager = _manager(temp_dir, owner_ids + loser_ids)
            spectra: dict[str, SpectrumData] = {}
            results: dict[str, list[ScoringResult]] = {}
            for index, (owner_id, loser_id) in enumerate(zip(owner_ids, loser_ids), start=1):
                key = f'PRPN{100000 + index:09d}'
                manager.mapping_manager.update_mapping(
                    owner_id,
                    _record(owner_id, key, 0.80, query_rt=10.0),
                )
                spectra[owner_id] = SpectrumData(owner_id, 100.0 + index, 10.0)
                spectra[loser_id] = SpectrumData(loser_id, 300.0 + index, 30.0)
                results[loser_id] = [_result(loser_id, key, 0.90, query_rt=30.0)]
            manager.reconcile_authoritative_runtime_state(iteration=0)
            before = manager.authoritative_state_fingerprint()
            history_before = len(manager.mapping_manager.history)

            updates = manager.auto_annotate_signals(results, 1, spectra, {})
            manager.resolve_global_conflicts(spectra, {})
            manager.reconcile_authoritative_runtime_state(iteration=1)
            after = manager.authoritative_state_fingerprint()

            self.assertEqual(updates, {})
            self.assertEqual(before, after)
            self.assertEqual(manager.last_conflict_precheck_summary['conflict_precheck_pruned_proposal_count'], 164)
            self.assertEqual(manager.last_conflict_summary['conflict_removed_count'], 0)
            self.assertEqual(len(manager.mapping_manager.history), history_before)
            self.assertEqual(manager.last_state_reconciliation['same_round_transient_withdrawal_count'], 0)

    def test_state_fingerprint_excludes_timestamp_but_detects_score_change(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            manager = _manager(temp_dir, ['10'])
            manager.mapping_manager.update_mapping(
                '10', _record('10', 'PRPN000001020', 0.80, query_rt=10.0)
            )
            manager.reconcile_authoritative_runtime_state(iteration=0)
            baseline = manager.authoritative_state_fingerprint()
            manager.mapping_manager.mapping_table['10'].timestamp = '2099-01-01T00:00:00'
            self.assertEqual(manager.authoritative_state_fingerprint(), baseline)
            manager.mapping_manager.mapping_table['10'].final_score = 0.8000000000000002
            self.assertNotEqual(manager.authoritative_state_fingerprint(), baseline)

    def test_transition_guard_distinguishes_fixed_point_and_two_cycle(self) -> None:
        seen = {'STATE_A': -1}
        fixed = IterativeMetabolitePipeline._evaluate_authoritative_state_transition(
            iteration=0,
            before_fingerprint='STATE_A',
            after_fingerprint='STATE_A',
            seen_fingerprints=seen,
        )
        self.assertEqual(fixed['status'], 'converged_no_authoritative_change')

        changed = IterativeMetabolitePipeline._evaluate_authoritative_state_transition(
            iteration=0,
            before_fingerprint='STATE_A',
            after_fingerprint='STATE_B',
            seen_fingerprints=seen,
        )
        self.assertEqual(changed['status'], 'authoritative_state_changed')
        cycle = IterativeMetabolitePipeline._evaluate_authoritative_state_transition(
            iteration=1,
            before_fingerprint='STATE_B',
            after_fingerprint='STATE_A',
            seen_fingerprints=seen,
        )
        self.assertEqual(cycle['status'], 'authoritative_state_cycle_detected')
        self.assertEqual(cycle['cycle_first_seen_iteration'], -1)

    def test_real_mapping_cycle_projection_ignores_audit_iteration_but_tracks_frontier(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            manager = _manager(temp_dir, ['10'])
            key_a = 'PRPN000001030'
            key_b = 'PRPN000001031'
            manager.mapping_manager.mapping_table['10'] = _record(
                '10', key_a, 0.80, query_rt=10.0, iteration=0
            )
            full_a0 = manager.authoritative_state_fingerprint()
            cycle_a_empty = manager.authoritative_cycle_state_fingerprint(set())
            cycle_a_frontier = manager.authoritative_cycle_state_fingerprint({'10'})
            self.assertNotEqual(cycle_a_empty, cycle_a_frontier)

            manager.mapping_manager.mapping_table['10'] = _record(
                '10', key_b, 0.80, query_rt=10.0, iteration=1
            )
            full_b1 = manager.authoritative_state_fingerprint()
            cycle_b_empty = manager.authoritative_cycle_state_fingerprint(set())
            seen = {cycle_a_empty: -1}
            changed = IterativeMetabolitePipeline._evaluate_authoritative_state_transition(
                iteration=0,
                before_fingerprint=full_a0,
                after_fingerprint=full_b1,
                seen_fingerprints=seen,
                before_cycle_fingerprint=cycle_a_empty,
                after_cycle_fingerprint=cycle_b_empty,
            )
            self.assertEqual(changed['status'], 'authoritative_state_changed')

            manager.mapping_manager.mapping_table['10'] = _record(
                '10', key_a, 0.80, query_rt=10.0, iteration=2
            )
            full_a2 = manager.authoritative_state_fingerprint()
            cycle_a2_empty = manager.authoritative_cycle_state_fingerprint(set())
            cycle_a2_frontier = manager.authoritative_cycle_state_fingerprint({'10'})
            self.assertNotEqual(full_a0, full_a2)
            self.assertEqual(cycle_a_empty, cycle_a2_empty)

            different_frontier = IterativeMetabolitePipeline._evaluate_authoritative_state_transition(
                iteration=1,
                before_fingerprint=full_b1,
                after_fingerprint=full_a2,
                seen_fingerprints=dict(seen),
                before_cycle_fingerprint=cycle_b_empty,
                after_cycle_fingerprint=cycle_a2_frontier,
            )
            self.assertEqual(different_frontier['status'], 'authoritative_state_changed')

            same_frontier = IterativeMetabolitePipeline._evaluate_authoritative_state_transition(
                iteration=1,
                before_fingerprint=full_b1,
                after_fingerprint=full_a2,
                seen_fingerprints=seen,
                before_cycle_fingerprint=cycle_b_empty,
                after_cycle_fingerprint=cycle_a2_empty,
            )
            self.assertEqual(same_frontier['status'], 'authoritative_state_cycle_detected')
            self.assertEqual(same_frontier['cycle_first_seen_iteration'], -1)


if __name__ == '__main__':
    unittest.main()
