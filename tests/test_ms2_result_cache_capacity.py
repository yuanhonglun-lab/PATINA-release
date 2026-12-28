from __future__ import annotations

import unittest

import numpy as np

from iterative_annotation_studio.backends.gork_pipeline_backend import (
    Config,
    MetaboliteIdentifier,
    SimilarityCalculator,
)


class Ms2ResultCacheCapacityTests(unittest.TestCase):
    def setUp(self) -> None:
        MetaboliteIdentifier.reset_ms2_result_cache()

    def tearDown(self) -> None:
        MetaboliteIdentifier.reset_ms2_result_cache()

    @staticmethod
    def _config(*, enabled: bool, max_entries: int) -> Config:
        config = Config()
        config.MS2_RESULT_CACHE_ENABLED = enabled
        config.MS2_RESULT_CACHE_MAX_ENTRIES = max_entries
        config.MS2_SCORE_MODE = "msdial-like"
        return config

    @staticmethod
    def _prepared_spectra():
        unknown = SimilarityCalculator.prepare_spectrum_payload(
            np.asarray([50.0, 75.0, 100.0], dtype=float),
            np.asarray([100.0, 50.0, 25.0], dtype=float),
        )
        candidate = SimilarityCalculator.prepare_spectrum_payload(
            np.asarray([50.005, 75.005, 100.005], dtype=float),
            np.asarray([90.0, 55.0, 20.0], dtype=float),
        )
        if unknown is None or candidate is None:
            raise AssertionError("The minimal regression spectra must be valid.")
        return unknown, candidate

    def _score(self, config: Config, candidate_id: str):
        unknown, candidate = self._prepared_spectra()
        return MetaboliteIdentifier._score_prepared_spectrum_match(
            unknown,
            None,
            candidate,
            None,
            config,
            unknown_precursor_mz=150.0,
            ref_precursor_mz=150.0,
            cache_unknown_id="1",
            cache_candidate_id=candidate_id,
            cache_context="capacity_regression",
        )

    def test_finite_cache_obeys_capacity_and_evicts_least_recently_used_entry(self) -> None:
        config = self._config(enabled=True, max_entries=2)

        self._score(config, "candidate-a")
        self._score(config, "candidate-b")
        self._score(config, "candidate-a")  # Refresh A; B is now least recently used.
        self._score(config, "candidate-c")

        stats = MetaboliteIdentifier.get_ms2_result_cache_stats()
        self.assertEqual(stats["entries"], 2)
        self.assertLessEqual(stats["entries"], config.MS2_RESULT_CACHE_MAX_ENTRIES)
        self.assertEqual(stats["eviction"], 1)
        self.assertEqual(stats["single_spec_eviction"], 1)
        self.assertEqual(stats["hit"], 1)
        self.assertEqual(stats["miss"], 3)

        self._score(config, "candidate-a")
        after_a = MetaboliteIdentifier.get_ms2_result_cache_stats()
        self.assertEqual(after_a["entries"], 2)
        self.assertEqual(after_a["hit"], 2, "Recently used A must survive insertion of C.")
        self.assertEqual(after_a["miss"], 3)

        self._score(config, "candidate-b")
        after_b = MetaboliteIdentifier.get_ms2_result_cache_stats()
        self.assertEqual(after_b["entries"], 2)
        self.assertLessEqual(after_b["entries"], config.MS2_RESULT_CACHE_MAX_ENTRIES)
        self.assertEqual(after_b["miss"], 4, "Least recently used B must have been evicted.")
        self.assertEqual(after_b["eviction"], 2)

    def test_finite_cache_and_disabled_cache_produce_identical_scores(self) -> None:
        disabled = self._config(enabled=False, max_entries=0)
        uncached_result = self._score(disabled, "candidate-a")
        disabled_stats = MetaboliteIdentifier.get_ms2_result_cache_stats()
        self.assertEqual(disabled_stats["entries"], 0)
        self.assertEqual(disabled_stats.get("lookup", 0), 0)

        MetaboliteIdentifier.reset_ms2_result_cache()
        finite = self._config(enabled=True, max_entries=1)
        finite_first = self._score(finite, "candidate-a")
        finite_hit = self._score(finite, "candidate-a")

        self.assertEqual(finite_first, uncached_result)
        self.assertEqual(finite_hit, uncached_result)
        finite_stats = MetaboliteIdentifier.get_ms2_result_cache_stats()
        self.assertEqual(finite_stats["entries"], 1)
        self.assertEqual(finite_stats["miss"], 1)
        self.assertEqual(finite_stats["hit"], 1)
        self.assertEqual(finite_stats.get("eviction", 0), 0)


if __name__ == "__main__":
    unittest.main()
