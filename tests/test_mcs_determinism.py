from __future__ import annotations

import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from rdkit import rdBase

from iterative_annotation_studio.backends.gork_pipeline_backend import (
    Config,
    MetaboliteIdentifier,
    SimilarityCalculator,
)


class DeterministicMcsTests(unittest.TestCase):
    def test_canceled_partial_result_is_discarded_and_cached_for_reversed_pair(self) -> None:
        calculator = SimilarityCalculator()
        partial = SimpleNamespace(canceled=True, numAtoms=5, numBonds=4)

        with patch(
            "iterative_annotation_studio.backends.gork_pipeline_backend.rdFMCS.FindMCS",
            return_value=partial,
        ) as find_mcs:
            first = calculator.calculate_mcs_substructure_ratio_optional(
                "CCCCCC",
                "CCCCO",
                timeout=1,
                max_progress_steps=7,
            )
            second = calculator.calculate_mcs_substructure_ratio_optional(
                "CCCCO",
                "CCCCCC",
                timeout=99,
                max_progress_steps=7,
            )

        self.assertIsNone(first)
        self.assertIsNone(second)
        find_mcs.assert_called_once()
        parameters = find_mcs.call_args.args[1]
        self.assertEqual(parameters.Timeout, 0)
        self.assertTrue(parameters.ProgressCallback(SimpleNamespace(seedProcessed=0), parameters))
        for _ in range(5):
            parameters.ProgressCallback(SimpleNamespace(seedProcessed=0), parameters)
        self.assertFalse(parameters.ProgressCallback(SimpleNamespace(seedProcessed=0), parameters))

    def test_completed_result_is_cached_but_minimum_atom_policy_has_own_key(self) -> None:
        calculator = SimilarityCalculator()
        completed = SimpleNamespace(canceled=False, numAtoms=4, numBonds=3)

        with patch(
            "iterative_annotation_studio.backends.gork_pipeline_backend.rdFMCS.FindMCS",
            return_value=completed,
        ) as find_mcs:
            score = calculator.calculate_mcs_substructure_ratio_optional(
                "CCCCCC",
                "CCCCO",
                min_atoms=3,
                max_progress_steps=20,
            )
            cached = calculator.calculate_mcs_substructure_ratio_optional(
                "CCCCO",
                "CCCCCC",
                min_atoms=3,
                max_progress_steps=20,
            )
            below_minimum = calculator.calculate_mcs_substructure_ratio_optional(
                "CCCCCC",
                "CCCCO",
                min_atoms=5,
                max_progress_steps=20,
            )

        self.assertAlmostEqual(score, 4.0 / 5.0)
        self.assertEqual(cached, score)
        self.assertEqual(below_minimum, 0.0)
        self.assertEqual(find_mcs.call_count, 2)

    def test_canceled_mcs_falls_back_to_existing_fingerprint_similarity(self) -> None:
        calculator = SimilarityCalculator()
        config = Config()
        config.NEIGHBOR_MCS_MAX_PROGRESS_STEPS = 10
        expected_fingerprint = calculator.calculate_structural_similarity_optional("CCCO", "CCCN")

        with patch(
            "iterative_annotation_studio.backends.gork_pipeline_backend.rdFMCS.FindMCS",
            return_value=SimpleNamespace(canceled=True, numAtoms=3, numBonds=2),
        ):
            detail = MetaboliteIdentifier._combined_structural_compatibility(
                similarity_calc=calculator,
                candidate_smiles="CCCO",
                seed_smiles="CCCN",
                config=config,
            )

        self.assertIsNone(detail["mcs_substructure_ratio"])
        self.assertAlmostEqual(detail["full_struct_sim"], expected_fingerprint)
        self.assertAlmostEqual(detail["combined_struct"], expected_fingerprint)

    def test_real_rdkit_boundary_budget_is_order_invariant_without_cache(self) -> None:
        structure_a = "CCC(C)C(NC1OC(CO)C(O)C(O)C1O)C(=O)O"
        structure_b = "CC(C)(CCC(=O)O)NCC1(O)OCC(O)C(O)C1O"
        calculator = SimilarityCalculator()

        forward = calculator.calculate_mcs_substructure_ratio_optional(
            structure_a,
            structure_b,
            cache_enabled=False,
            max_progress_steps=55,
        )
        reverse = calculator.calculate_mcs_substructure_ratio_optional(
            structure_b,
            structure_a,
            cache_enabled=False,
            max_progress_steps=55,
        )

        self.assertAlmostEqual(forward, 0.5)
        self.assertEqual(reverse, forward)
        self.assertEqual(calculator._mcs_cache, {})

    def test_runtime_provenance_and_dependency_files_pin_the_qualified_rdkit(self) -> None:
        config = Config()
        self.assertEqual(config.RDKIT_RUNTIME_VERSION, rdBase.rdkitVersion)
        self.assertEqual(config.NEIGHBOR_MCS_POLICY, "deterministic_progress_budget_v1")
        self.assertEqual(config.NEIGHBOR_MCS_MAX_PROGRESS_STEPS, 20000)

        package_root = Path(__file__).resolve().parents[1]
        requirements = (package_root / "requirements.txt").read_text(encoding="utf-8")
        environment = (package_root / "environment.yml").read_text(encoding="utf-8")
        self.assertIn("rdkit==2026.3.1", requirements)
        self.assertIn("rdkit=2026.03.1", environment)


if __name__ == "__main__":
    unittest.main()
