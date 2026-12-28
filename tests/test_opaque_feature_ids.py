from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path
from zipfile import ZipFile

import pandas as pd

from iterative_annotation_studio.backends.gork_pipeline_backend import (
    Config,
    DataLoader,
)
from iterative_annotation_studio.feature_ids import (
    DEFAULT_SPECTRUM_KEY,
    FEATURE_ID_POLICY,
    FeatureIdError,
    feature_id_sort_key,
    require_feature_id,
)
from iterative_annotation_studio.models.network_models import EdgeData, NodeData
from iterative_annotation_studio.services.project_archive import (
    PROJECT_SCHEMA_VERSION,
    load_project_archive,
    save_project_archive,
)
from iterative_annotation_studio.services.relational_network import _prepare_abundance
from iterative_annotation_studio.state import AppState


MIXED_IDS = [
    "1",
    "001",
    "RMP0001",
    "M0032-p",
    "A",
    "a",
    "Feature_12-A",
    "sample:peak/7",
    "样本-七",
    "default",
]


def _node(feature_id: str, *, kind: str = "unknown") -> NodeData:
    return NodeData(
        node_id=feature_id,
        label=feature_id,
        mz=100.0,
        rt=1.0,
        intensity=10.0,
        formula="",
        status="confirmed" if kind == "seed" else "unknown",
        annotation="Unassigned",
        x=0.0,
        y=0.0,
        score=0.2,
        kind=kind,
    )


def _write_mgf(path: Path, feature_ids: list[str]) -> None:
    blocks: list[str] = []
    for index, feature_id in enumerate(feature_ids, start=1):
        blocks.append(
            "\n".join(
                [
                    "BEGIN IONS",
                    f"TITLE={feature_id}",
                    f"SCANS={index}",
                    f"PEPMASS={100 + index}",
                    "RTINMINUTES=1.5",
                    "50 100",
                    "75 50",
                    "END IONS",
                ]
            )
        )
    path.write_text("\n".join(blocks) + "\n", encoding="utf-8")


class OpaqueFeatureIdUnitTests(unittest.TestCase):
    def test_common_string_formats_preserve_exact_identity(self) -> None:
        self.assertEqual([require_feature_id(value) for value in MIXED_IDS], MIXED_IDS)
        self.assertEqual(require_feature_id("  M0032-p  "), "M0032-p")
        self.assertNotEqual(require_feature_id("1"), require_feature_id("001"))
        self.assertNotEqual(require_feature_id("A"), require_feature_id("a"))
        ordered = sorted(["RMP10", "RMP2", "001", "1"], key=feature_id_sort_key)
        self.assertEqual(ordered, ["1", "001", "RMP2", "RMP10"])

    def test_empty_controls_and_internal_namespace_are_rejected(self) -> None:
        for value in ("", "nan", None, "A\nB", DEFAULT_SPECTRUM_KEY):
            with self.subTest(value=value), self.assertRaises(FeatureIdError):
                require_feature_id(value)


class OpaqueFeatureIdInputTests(unittest.TestCase):
    def test_mgf_seed_and_network_inputs_round_trip_mixed_ids(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            mgf_path = root / "mixed.mgf"
            _write_mgf(mgf_path, MIXED_IDS)
            spectra = DataLoader.load_mgf(str(mgf_path))
            self.assertEqual(list(spectra), MIXED_IDS)
            self.assertEqual(
                [spectrum.compound_id for spectrum in spectra.values()],
                MIXED_IDS,
            )

            seed_path = root / "seed.csv"
            pd.DataFrame(
                {
                    "compound_id": MIXED_IDS[:4],
                    "annotation_primary_id": [
                        "PRPN000000001",
                        "PRPN000000002",
                        "PRPN000000003",
                        "PRPN000000004",
                    ],
                }
            ).to_csv(seed_path, index=False)
            seeds, unknowns = DataLoader.load_seed_data(str(seed_path))
            self.assertTrue(unknowns.empty)
            self.assertEqual(seeds["compound_id"].tolist(), MIXED_IDS[:4])

            network_path = root / "network.csv"
            pd.DataFrame(
                [
                    {"signal_a": "1", "signal_b": "001", "edge_score": 0.91},
                    {"signal_a": "RMP0001", "signal_b": "1", "edge_score": 0.82},
                    {"signal_a": "M0032-p", "signal_b": "A", "edge_score": 0.73},
                    {"signal_a": "A", "signal_b": "a", "edge_score": 0.64},
                ]
            ).to_csv(network_path, index=False)
            edges = DataLoader.load_network_data(
                str(network_path),
                Config(
                    CORRELATION_NETWORK_MIN_ABS_SCORE=0.0,
                    MAX_NETWORK_NEIGHBORS_PER_SIGNAL=0,
                ),
            )
            observed = {
                frozenset((row.signal_a, row.signal_b))
                for row in edges.itertuples(index=False)
            }
            self.assertEqual(
                observed,
                {
                    frozenset(("1", "001")),
                    frozenset(("RMP0001", "1")),
                    frozenset(("M0032-p", "A")),
                    frozenset(("A", "a")),
                },
            )

    def test_relational_abundance_keeps_distinct_textual_ids(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            path = Path(temp_dir) / "abundance.csv"
            rows = []
            for index, feature_id in enumerate(MIXED_IDS):
                rows.append(
                    {
                        "feature_id": feature_id,
                        "S1": index + 1,
                        "S2": index + 2,
                        "S3": index + 4,
                        "S4": index + 7,
                    }
                )
            pd.DataFrame(rows).to_csv(path, index=False)
            _, feature_ids, samples, summary = _prepare_abundance(
                path,
                sheet="1",
                feature_id_column="feature_id",
                include_regex=r"^S\d+$",
                exclude_regex="",
                exclude_columns="",
                max_feature_missing=1.0,
                max_sample_missing=1.0,
            )
            self.assertEqual(set(feature_ids), set(MIXED_IDS))
            self.assertEqual(samples, ["S1", "S2", "S3", "S4"])
            self.assertEqual(summary["invalid_feature_id_rows"], 0)
            self.assertEqual(summary["duplicate_feature_id_rows_resolved"], 0)


class OpaqueFeatureIdProjectTests(unittest.TestCase):
    def test_project_archive_preserves_every_feature_reference(self) -> None:
        nodes = [_node(feature_id, kind="seed" if index == 0 else "unknown")
                 for index, feature_id in enumerate(MIXED_IDS)]
        edges = [
            EdgeData(
                edge_id=f"E{index}",
                source=MIXED_IDS[index],
                target=MIXED_IDS[index + 1],
                similarity=0.8,
                label="ms2",
                matched=5,
            )
            for index in range(len(MIXED_IDS) - 1)
        ]
        spectra = {
            feature_id: {
                "query": [(50.0, float(index + 1))],
                "simulated": [],
                "seed": [],
            }
            for index, feature_id in enumerate(MIXED_IDS)
        }
        state = AppState(with_demo_graph=False, apply_default_layout=False)
        state.replace_graph(nodes, edges, spectra, defer_layout=True)
        state.selected_nodes = {"001", "A", "a"}
        state.active_node_id = "RMP0001"
        state.candidate_profiles_by_signal = {
            "M0032-p": [
                {
                    "signal_id": "M0032-p",
                    "source_seed_id": "1",
                    "bridge_id": "001",
                    "candidate_id": "PRPN000000001",
                }
            ]
        }
        state.validate_feature_id_contract()
        self.assertIn(DEFAULT_SPECTRUM_KEY, state.spectrum_library)
        self.assertIn("default", state.spectrum_library)

        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            project_path = root / "mixed.mnqproj"
            save_project_archive(project_path, state)
            with ZipFile(project_path, "r") as archive:
                manifest = json.loads(archive.read("manifest.json"))
                self.assertEqual(manifest["schema_version"], PROJECT_SCHEMA_VERSION)
                self.assertEqual(manifest["feature_id_policy"], FEATURE_ID_POLICY)
            restored, _ = load_project_archive(project_path, root / "extract")

        self.assertEqual(list(restored.nodes), MIXED_IDS)
        self.assertEqual(restored.selected_nodes, {"001", "A", "a"})
        self.assertEqual(restored.active_node_id, "RMP0001")
        self.assertIn("default", restored.spectrum_library)
        self.assertIn(DEFAULT_SPECTRUM_KEY, restored.spectrum_library)
        self.assertEqual(
            restored.candidate_profiles_by_signal["M0032-p"][0]["source_seed_id"],
            "1",
        )
        restored.validate_feature_id_contract()


if __name__ == "__main__":
    unittest.main()
