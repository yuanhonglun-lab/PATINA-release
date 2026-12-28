#!/usr/bin/env python3
"""Build the compact occurrence-prior index used by the desktop application.

The source tables remain authoritative.  This script only materializes the
minimum lookup tables needed by Run Qualification so the UI and backend never
scan the million-row occurrence export interactively.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sqlite3
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd


DEFAULT_OUTPUT = (
    Path(__file__).resolve().parents[1]
    / "iterative_annotation_studio"
    / "resources"
    / "species_prior"
    / "plant_occurrence_prior.sqlite"
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def clean_inchikey14(value: object) -> str:
    if value is None or pd.isna(value):
        return ""
    text = str(value).strip().upper()
    return text[:14] if len(text) >= 14 else ""


def derive_missing_keys(master: pd.DataFrame) -> pd.DataFrame:
    missing = master["inchikey14"].eq("") & master["canonical_smiles"].ne("")
    if not missing.any():
        return master
    from rdkit import Chem
    from rdkit.Chem import inchi

    def smiles_to_key(smiles: object) -> str:
        text = str(smiles or "").strip()
        if not text:
            return ""
        try:
            mol = Chem.MolFromSmiles(text)
            return clean_inchikey14(inchi.MolToInchiKey(mol)) if mol is not None else ""
        except Exception:
            return ""

    master.loc[missing, "inchikey14"] = master.loc[missing, "canonical_smiles"].map(
        smiles_to_key
    )
    return master


def write_frame(connection: sqlite3.Connection, table: str, frame: pd.DataFrame) -> None:
    frame.to_sql(table, connection, if_exists="append", index=False, chunksize=25_000)


def build_index(
    registry_path: Path,
    occurrence_path: Path,
    compound_master_path: Path,
    output_path: Path,
) -> dict[str, object]:
    for path in (registry_path, occurrence_path, compound_master_path):
        if not path.is_file():
            raise FileNotFoundError(path)

    master = pd.read_parquet(
        compound_master_path,
        columns=["compound_id", "canonical_smiles", "inchikey14"],
    )
    master["compound_id"] = master["compound_id"].fillna("").astype(str).str.strip()
    master["canonical_smiles"] = (
        master["canonical_smiles"].fillna("").astype(str).str.strip()
    )
    master["inchikey14"] = master["inchikey14"].map(clean_inchikey14)
    master = derive_missing_keys(master)
    master = master[master["compound_id"].ne("") & master["inchikey14"].ne("")]
    master = master.sort_values(["compound_id", "inchikey14"], kind="stable").drop_duplicates(
        "compound_id", keep="first"
    )

    occurrence = pd.read_csv(
        occurrence_path,
        sep="\t",
        dtype=str,
        usecols=[
            "compound_id",
            "species_name_for_network",
            "taxon_id_for_network",
            "source_db",
        ],
        low_memory=False,
    )
    for column in occurrence.columns:
        occurrence[column] = occurrence[column].fillna("").astype(str).str.strip()
    occurrence = occurrence.merge(
        master[["compound_id", "inchikey14"]],
        on="compound_id",
        how="inner",
        validate="many_to_one",
    )
    occurrence = occurrence[
        occurrence["species_name_for_network"].ne("")
        & occurrence["inchikey14"].ne("")
    ].copy()

    plant = (
        occurrence.groupby("inchikey14", sort=True, dropna=False)
        .agg(
            support_count=("inchikey14", "size"),
            source_count=("source_db", "nunique"),
        )
        .reset_index()
    )
    species = (
        occurrence.groupby(
            ["species_name_for_network", "inchikey14"], sort=True, dropna=False
        )
        .agg(
            taxon_id=("taxon_id_for_network", lambda values: ";".join(sorted({v for v in values if v}))),
            support_count=("inchikey14", "size"),
            source_count=("source_db", "nunique"),
        )
        .reset_index()
        .rename(columns={"species_name_for_network": "species_name"})
    )

    registry = pd.read_csv(registry_path, sep="\t", dtype=str, low_memory=False).fillna("")
    registry["species_name"] = registry["species_name_for_network"].astype(str).str.strip()
    species_dimension = (
        registry[registry["species_name"].ne("")]
        .sort_values("species_name", kind="stable")
        .drop_duplicates("species_name", keep="first")
        .reset_index(drop=True)
    )
    species_dimension.insert(0, "species_id", species_dimension.index + 1)
    species_dimension = species_dimension.rename(
        columns={"taxon_id_for_network": "taxon_id", "taxon_source_for_network": "taxon_source"}
    )[["species_id", "species_name", "taxon_id", "taxon_source"]]
    species = species.merge(
        species_dimension[["species_id", "species_name"]],
        on="species_name",
        how="inner",
        validate="many_to_one",
    )
    # Taxon identity belongs in the dimension table.  Avoid repeating a long
    # WFO identifier across more than one million evidence rows.
    species = species[["species_id", "inchikey14", "support_count", "source_count"]]

    metadata = {
        "schema_version": "1",
        "created_at_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "registry_source": registry_path.name,
        "registry_sha256": sha256(registry_path),
        "occurrence_source": occurrence_path.name,
        "occurrence_sha256": sha256(occurrence_path),
        "compound_master_source": compound_master_path.name,
        "compound_master_sha256": sha256(compound_master_path),
        "taxonomy_backbone": "WFO_2025_12 with curated species-network additions",
        "policy": "Soft reranking evidence only; never creates or removes candidates.",
        "hard_filter": "false",
        "creates_candidates": "false",
        "registry_species": str(len(species_dimension)),
        "mapped_occurrence_rows": str(len(occurrence)),
        "plant_keys": str(len(plant)),
        "species_key_pairs": str(len(species)),
    }

    output_path.parent.mkdir(parents=True, exist_ok=True)
    temporary = output_path.with_suffix(output_path.suffix + ".tmp")
    if temporary.exists():
        temporary.unlink()
    connection = sqlite3.connect(temporary)
    try:
        connection.executescript(
            """
            PRAGMA journal_mode=OFF;
            PRAGMA synchronous=OFF;
            PRAGMA temp_store=MEMORY;
            CREATE TABLE metadata (key TEXT PRIMARY KEY, value TEXT NOT NULL);
            CREATE TABLE plant_support (
                inchikey14 TEXT PRIMARY KEY,
                support_count INTEGER NOT NULL,
                source_count INTEGER NOT NULL
            ) WITHOUT ROWID;
            CREATE TABLE species (
                species_id INTEGER PRIMARY KEY,
                species_name TEXT NOT NULL UNIQUE,
                taxon_id TEXT NOT NULL,
                taxon_source TEXT NOT NULL
            );
            CREATE TABLE species_support (
                species_id INTEGER NOT NULL,
                inchikey14 TEXT NOT NULL,
                support_count INTEGER NOT NULL,
                source_count INTEGER NOT NULL,
                PRIMARY KEY (species_id, inchikey14),
                FOREIGN KEY (species_id) REFERENCES species(species_id)
            ) WITHOUT ROWID;
            """
        )
        connection.executemany(
            "INSERT INTO metadata(key, value) VALUES (?, ?)", sorted(metadata.items())
        )
        write_frame(connection, "plant_support", plant)
        write_frame(connection, "species", species_dimension)
        write_frame(connection, "species_support", species)
        connection.execute("ANALYZE")
        connection.commit()
        integrity = connection.execute("PRAGMA integrity_check").fetchone()[0]
        if integrity != "ok":
            raise RuntimeError(f"SQLite integrity check failed: {integrity}")
    finally:
        connection.close()

    temporary.replace(output_path)
    result = {
        **metadata,
        "output_file": output_path.name,
        "output_bytes": output_path.stat().st_size,
        "output_sha256": sha256(output_path),
    }
    manifest_path = output_path.with_suffix(".manifest.json")
    manifest_path.write_text(
        json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    result["manifest_path"] = str(manifest_path.resolve())
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registry", type=Path, required=True)
    parser.add_argument("--occurrence", type=Path, required=True)
    parser.add_argument("--compound-master", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    result = build_index(
        args.registry.resolve(),
        args.occurrence.resolve(),
        args.compound_master.resolve(),
        args.output.resolve(),
    )
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
