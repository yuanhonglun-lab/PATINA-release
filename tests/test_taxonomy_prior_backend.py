from __future__ import annotations

import json
import sqlite3
import tempfile
import unittest
from pathlib import Path

from iterative_annotation_studio.backends import gork_pipeline_backend as backend
from iterative_annotation_studio.services.pipeline_runner import PipelineRunner


class TaxonomyOccurrencePriorTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temp_dir = tempfile.TemporaryDirectory()
        self.db_path = Path(self.temp_dir.name) / "prior.sqlite"
        with sqlite3.connect(self.db_path) as connection:
            connection.executescript(
                """
                CREATE TABLE metadata(key TEXT PRIMARY KEY, value TEXT);
                CREATE TABLE plant_support(
                    inchikey14 TEXT PRIMARY KEY,
                    support_count INTEGER NOT NULL,
                    source_count INTEGER NOT NULL
                );
                CREATE TABLE species(
                    species_id INTEGER PRIMARY KEY,
                    species_name TEXT UNIQUE,
                    taxon_id TEXT,
                    taxon_source TEXT
                );
                CREATE TABLE species_support(
                    species_id INTEGER NOT NULL,
                    inchikey14 TEXT NOT NULL,
                    support_count INTEGER NOT NULL,
                    source_count INTEGER NOT NULL,
                    PRIMARY KEY(species_id, inchikey14)
                );
                INSERT INTO metadata VALUES('dataset_name', 'unit-test occurrence evidence');
                INSERT INTO plant_support VALUES('AAAAAAAAAAAAAA', 1, 1);
                INSERT INTO plant_support VALUES('BBBBBBBBBBBBBB', 100, 4);
                INSERT INTO species VALUES(1, 'Oryza sativa', 'WFO:0000599600', 'WFO');
                INSERT INTO species_support VALUES(1, 'BBBBBBBBBBBBBB', 20, 2);
                """
            )
        backend._TAXONOMY_PRIOR_CACHE.clear()

    def tearDown(self) -> None:
        backend._TAXONOMY_PRIOR_CACHE.clear()
        self.temp_dir.cleanup()

    def _config(self, db_path: Path | None = None) -> backend.Config:
        return backend.Config(
            TAXONOMY_PRIOR_ENABLED=True,
            TAXONOMY_PRIOR_MODE="plant_plus_species",
            TAXONOMY_PRIOR_DB_PATH=str(db_path or self.db_path),
            TAXONOMY_PRIOR_SELECTED_ACCEPTED_NAME="Oryza sativa",
            TAXONOMY_PRIOR_SELECTED_TAXON_ID="WFO:0000599600",
            TAXONOMY_PRIOR_MAX_RANK_BOOST=0.05,
        )

    @staticmethod
    def _results() -> list[backend.ScoringResult]:
        return [
            backend.ScoringResult("F1", "A", 0.60),
            backend.ScoringResult("F1", "B", 0.58),
        ]

    @staticmethod
    def _metadata() -> dict[str, dict[str, str]]:
        return {
            "A": {"inchikey14": "AAAAAAAAAAAAAA"},
            "B": {"inchikey14": "BBBBBBBBBBBBBB"},
        }

    def test_soft_prior_changes_rank_but_not_final_score_or_membership(self) -> None:
        results = self._results()
        original_scores = {result.annotation_key: result.final_score for result in results}

        backend.MetaboliteIdentifier._apply_taxonomy_occurrence_prior(
            results, self._config(), self._metadata()
        )
        backend.MetaboliteIdentifier._sort_with_taxonomy_occurrence_prior(results)

        self.assertEqual([result.annotation_key for result in results], ["B", "A"])
        self.assertEqual({result.annotation_key for result in results}, {"A", "B"})
        self.assertEqual(
            {result.annotation_key: result.final_score for result in results},
            original_scores,
        )
        winner = results[0]
        self.assertTrue(winner.taxonomy_prior_plant_reported)
        self.assertTrue(winner.taxonomy_prior_target_reported)
        self.assertEqual(winner.taxonomy_prior_plant_support_count, 100)
        self.assertEqual(winner.taxonomy_prior_target_support_count, 20)
        self.assertGreater(winner.taxonomy_prior_log1p_target_support, 0.0)
        self.assertAlmostEqual(winner.taxonomy_prior_boost, 0.05, places=8)
        self.assertIn("unit-test occurrence evidence", winner.taxonomy_prior_source)

    def test_rank_only_reranker_remains_primary(self) -> None:
        results = self._results()
        backend.MetaboliteIdentifier._apply_taxonomy_occurrence_prior(
            results, self._config(), self._metadata()
        )
        results[0].rerank_score = 0.90
        results[1].rerank_score = 0.10
        backend.MetaboliteIdentifier._sort_with_taxonomy_occurrence_prior(
            results, reranker_rank_only_active=True
        )
        self.assertEqual([result.annotation_key for result in results], ["A", "B"])
        self.assertTrue(all(result.taxonomy_prior_rank_score is not None for result in results))

    def test_missing_database_fails_open(self) -> None:
        results = self._results()
        scores_before = [result.final_score for result in results]
        missing = Path(self.temp_dir.name) / "missing.sqlite"
        backend.MetaboliteIdentifier._apply_taxonomy_occurrence_prior(
            results, self._config(missing), self._metadata()
        )
        backend.MetaboliteIdentifier._sort_with_taxonomy_occurrence_prior(results)
        self.assertEqual([result.annotation_key for result in results], ["A", "B"])
        self.assertEqual([result.final_score for result in results], scores_before)
        self.assertTrue(all(result.taxonomy_prior_rank_score is None for result in results))

    def test_manifest_records_non_filtering_contract(self) -> None:
        path = backend.write_taxonomy_prior_manifest(self._config(), self.temp_dir.name)
        payload = json.loads(path.read_text(encoding="utf-8"))
        self.assertTrue(payload["loaded"])
        self.assertEqual(payload["effective_mode"], "plant_plus_species")
        self.assertFalse(payload["hard_filter"])
        self.assertFalse(payload["creates_candidates"])
        self.assertFalse(payload["changes_final_score"])


class SpeciesPriorDesktopAdapterTests(unittest.TestCase):
    def test_desktop_species_strategy_maps_to_backend_contract(self) -> None:
        adapted = PipelineRunner()._apply_species_prior_contract(
            {
                "SPECIES_PRIOR_STRATEGY": "plant_target_soft",
                "SPECIES_PRIOR_TARGET_NAME": "Oryza sativa",
                "SPECIES_PRIOR_TARGET_TAXON_ID": "WFO:0000599600",
            }
        )
        self.assertTrue(adapted["TAXONOMY_PRIOR_ENABLED"])
        self.assertEqual(adapted["TAXONOMY_PRIOR_MODE"], "plant_plus_species")
        self.assertEqual(adapted["TAXONOMY_PRIOR_SELECTED_ACCEPTED_NAME"], "Oryza sativa")
        self.assertFalse(adapted["TAXONOMY_PRIOR_HARD_FILTER"])
        self.assertFalse(adapted["TAXONOMY_PRIOR_CREATES_CANDIDATES"])
        self.assertTrue(adapted["TAXONOMY_PRIOR_DB_PATH"].endswith("plant_occurrence_prior.sqlite"))


if __name__ == "__main__":
    unittest.main()
