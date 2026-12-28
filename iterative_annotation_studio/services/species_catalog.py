from __future__ import annotations

import csv
import os
import re
import unicodedata
from collections import Counter, defaultdict
from dataclasses import dataclass
from difflib import SequenceMatcher
from functools import lru_cache
from pathlib import Path
from threading import Lock, Thread
from typing import DefaultDict, Dict, Iterable, List, Sequence, Tuple


BUNDLED_SPECIES_REGISTRY_PATH = (
    Path(__file__).resolve().parents[1] / "resources" / "species_prior" / "species_registry.tsv"
)
DEFAULT_SPECIES_REGISTRY_PATH = BUNDLED_SPECIES_REGISTRY_PATH

_ALIAS_SEPARATOR = re.compile(r"[;|]+")
_SPACE = re.compile(r"\s+")


def default_species_registry_path() -> Path:
    """Return the curated occurrence registry used by the desktop application."""
    override = os.environ.get("IAS_SPECIES_REGISTRY_PATH", "").strip()
    if override:
        return Path(override)
    return BUNDLED_SPECIES_REGISTRY_PATH


def _normalise_search_text(value: str) -> str:
    value = unicodedata.normalize("NFKD", str(value or ""))
    value = "".join(character for character in value if not unicodedata.combining(character))
    value = re.sub(r"[^a-zA-Z0-9]+", " ", value.casefold())
    return _SPACE.sub(" ", value).strip()


def _normalise_display_key(value: str) -> str:
    """Normalize case/spacing while preserving punctuation that disambiguates taxa."""
    value = unicodedata.normalize("NFKC", str(value or "")).casefold()
    return _SPACE.sub(" ", value).strip()


def _split_multi_value(value: str) -> Tuple[str, ...]:
    parts = (_SPACE.sub(" ", part).strip() for part in _ALIAS_SEPARATOR.split(str(value or "")))
    return tuple(dict.fromkeys(part for part in parts if part))


def _safe_int(value: object) -> int:
    try:
        return int(float(str(value or "0").replace(",", "")))
    except (TypeError, ValueError):
        return 0


def _trigrams(value: str) -> set[str]:
    compact = value.replace(" ", "_")
    if len(compact) < 3:
        return {compact} if compact else set()
    return {compact[index : index + 3] for index in range(len(compact) - 2)}


@dataclass(frozen=True)
class SpeciesRecord:
    scientific_name: str
    genus: str = ""
    family: str = ""
    order: str = ""
    taxon_id: str = ""
    taxon_source: str = ""
    occurrence_rows: int = 0
    unique_compounds: int = 0
    source_databases: Tuple[str, ...] = ()
    aliases: Tuple[str, ...] = ()

    @property
    def display_text(self) -> str:
        context = self.family or self.genus or "Plant species"
        return f"{self.scientific_name}  ·  {context}  ·  {self.unique_compounds:,} compounds"

    @property
    def source_database_text(self) -> str:
        return ";".join(self.source_databases)

    def config_values(self) -> Dict[str, object]:
        return {
            "SPECIES_PRIOR_TARGET_NAME": self.scientific_name,
            "SPECIES_PRIOR_TARGET_TAXON_ID": self.taxon_id,
            "SPECIES_PRIOR_TARGET_GENUS": self.genus,
            "SPECIES_PRIOR_TARGET_FAMILY": self.family,
            "SPECIES_PRIOR_TARGET_ORDER": self.order,
            "SPECIES_PRIOR_TARGET_SOURCE": self.taxon_source,
            "SPECIES_PRIOR_TARGET_UNIQUE_COMPOUNDS": self.unique_compounds,
            "SPECIES_PRIOR_TARGET_OCCURRENCE_ROWS": self.occurrence_rows,
            "SPECIES_PRIOR_TARGET_SOURCE_DBS": self.source_database_text,
        }

    @classmethod
    def from_config(cls, config: Dict[str, object]) -> "SpeciesRecord | None":
        name = str(config.get("SPECIES_PRIOR_TARGET_NAME", "") or "").strip()
        if not name:
            return None
        return cls(
            scientific_name=name,
            genus=str(config.get("SPECIES_PRIOR_TARGET_GENUS", "") or ""),
            family=str(config.get("SPECIES_PRIOR_TARGET_FAMILY", "") or ""),
            order=str(config.get("SPECIES_PRIOR_TARGET_ORDER", "") or ""),
            taxon_id=str(config.get("SPECIES_PRIOR_TARGET_TAXON_ID", "") or ""),
            taxon_source=str(config.get("SPECIES_PRIOR_TARGET_SOURCE", "") or ""),
            occurrence_rows=_safe_int(config.get("SPECIES_PRIOR_TARGET_OCCURRENCE_ROWS", 0)),
            unique_compounds=_safe_int(config.get("SPECIES_PRIOR_TARGET_UNIQUE_COMPOUNDS", 0)),
            source_databases=_split_multi_value(
                str(config.get("SPECIES_PRIOR_TARGET_SOURCE_DBS", "") or "")
            ),
        )


class SpeciesCatalog:
    """Small in-memory search index for the curated WFO occurrence registry."""

    def __init__(self, registry_path: str | Path | None = None) -> None:
        self.registry_path = Path(registry_path) if registry_path else default_species_registry_path()
        self.records: Tuple[SpeciesRecord, ...] = ()
        self.load_error = ""
        self._normalised_names: Tuple[Tuple[str, ...], ...] = ()
        self._name_lookup: DefaultDict[str, List[int]] = defaultdict(list)
        self._display_lookup: Dict[str, int] = {}
        self._taxon_lookup: Dict[str, int] = {}
        self._prefix_index: DefaultDict[str, List[int]] = defaultdict(list)
        self._trigram_index: DefaultDict[str, List[int]] = defaultdict(list)
        self._load()

    @property
    def available(self) -> bool:
        return bool(self.records)

    @property
    def species_count(self) -> int:
        return len(self.records)

    @property
    def status_text(self) -> str:
        if self.available:
            return f"Curated occurrence registry ready · {self.species_count:,} species"
        if self.load_error:
            return f"Curated occurrence registry unavailable · {self.load_error}"
        return "Curated occurrence registry unavailable"

    def _load(self) -> None:
        if not self.registry_path.is_file():
            self.load_error = "file not found"
            return
        try:
            with self.registry_path.open("r", encoding="utf-8-sig", newline="") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                records = [record for row in reader if (record := self._record_from_row(row)) is not None]
        except (OSError, UnicodeError, csv.Error) as exc:
            self.load_error = str(exc)
            return

        self.records = tuple(records)
        names_by_record: List[Tuple[str, ...]] = []
        for index, record in enumerate(self.records):
            self._display_lookup[_normalise_display_key(record.scientific_name)] = index
            names = tuple(
                dict.fromkeys(
                    normalised
                    for name in (record.scientific_name, *record.aliases)
                    if (normalised := _normalise_search_text(name))
                )
            )
            names_by_record.append(names)
            for name in names:
                if index not in self._name_lookup[name]:
                    self._name_lookup[name].append(index)
            prefixes = {name[:size] for name in names for size in (1, 2) if len(name) >= size}
            for prefix in prefixes:
                self._prefix_index[prefix].append(index)
            for taxon_id in _split_multi_value(record.taxon_id):
                self._taxon_lookup.setdefault(taxon_id.casefold(), index)
            grams = set().union(*(_trigrams(name) for name in names)) if names else set()
            for gram in grams:
                self._trigram_index[gram].append(index)
        self._normalised_names = tuple(names_by_record)

    @staticmethod
    def _record_from_row(row: Dict[str, str]) -> SpeciesRecord | None:
        name = str(
            row.get("species_name_for_network")
            or row.get("species_name_consensus")
            or row.get("scientific_name")
            or ""
        ).strip()
        if not name:
            return None
        return SpeciesRecord(
            scientific_name=name,
            genus=str(row.get("genus_for_network") or row.get("genus_consensus") or "").strip(),
            family=str(row.get("family_for_network") or row.get("family_consensus") or "").strip(),
            order=str(row.get("order_for_network") or row.get("order_consensus") or "").strip(),
            taxon_id=str(
                row.get("taxon_id_for_network") or row.get("consensus_accepted_wfo_id") or ""
            ).strip(),
            taxon_source=str(row.get("taxon_source_for_network") or "").strip(),
            occurrence_rows=_safe_int(row.get("occurrence_rows")),
            unique_compounds=_safe_int(row.get("unique_compounds")),
            source_databases=_split_multi_value(str(row.get("source_dbs") or "")),
            aliases=_split_multi_value(str(row.get("alias_input_names") or "")),
        )

    def resolve(self, *, taxon_id: str = "", scientific_name: str = "") -> SpeciesRecord | None:
        for candidate_id in _split_multi_value(taxon_id):
            index = self._taxon_lookup.get(candidate_id.casefold())
            if index is not None:
                return self.records[index]
        name = _normalise_search_text(scientific_name)
        display_index = self._display_lookup.get(_normalise_display_key(scientific_name))
        if display_index is not None:
            return self.records[display_index]
        indices = self._name_lookup.get(name, ())
        return self.records[indices[0]] if len(indices) == 1 else None

    def search(self, query: str, *, limit: int = 12) -> List[SpeciesRecord]:
        normalised_query = _normalise_search_text(query)
        if not normalised_query or not self.records or limit <= 0:
            return []

        exact_indices = self._name_lookup.get(normalised_query, ())
        if exact_indices:
            display_key = _normalise_display_key(query)
            exact_records = [self.records[index] for index in exact_indices]
            exact_records.sort(
                key=lambda record: (
                    _normalise_display_key(record.scientific_name) != display_key,
                    -record.unique_compounds,
                    record.scientific_name.casefold(),
                )
            )
            return exact_records[:limit]
        candidate_indices: Iterable[int]
        if len(normalised_query) < 3:
            candidate_indices = self._prefix_index.get(normalised_query, ())
        else:
            overlap_counts: Counter[int] = Counter()
            for gram in _trigrams(normalised_query):
                overlap_counts.update(self._trigram_index.get(gram, ()))
            if overlap_counts:
                candidate_indices = (index for index, _ in overlap_counts.most_common(320))
            else:
                candidate_indices = self._prefix_index.get(normalised_query[:1], ())

        ranked: List[Tuple[float, int, str, SpeciesRecord]] = []
        query_tokens = normalised_query.split()
        query_grams = _trigrams(normalised_query)
        if len(normalised_query) <= 4:
            minimum_score = 68.0
        elif len(query_tokens) == 1:
            minimum_score = 58.0
        else:
            minimum_score = 52.0
        for index in candidate_indices:
            record = self.records[index]
            score = max(
                self._name_score(normalised_query, query_tokens, query_grams, candidate)
                for candidate in self._normalised_names[index]
            )
            if score >= minimum_score:
                ranked.append((score, record.unique_compounds, record.scientific_name.casefold(), record))

        ranked.sort(key=lambda item: (-item[0], -item[1], item[2]))
        return [item[3] for item in ranked[:limit]]

    @staticmethod
    def _name_score(
        query: str,
        query_tokens: Sequence[str],
        query_grams: set[str],
        candidate: str,
    ) -> float:
        if candidate == query:
            return 120.0
        if candidate.startswith(query):
            return 112.0 - min(10.0, (len(candidate) - len(query)) * 0.12)
        candidate_tokens = candidate.split()
        token_coverage = sum(
            1 for query_token in query_tokens if any(token.startswith(query_token) for token in candidate_tokens)
        ) / max(1, len(query_tokens))
        ratio = SequenceMatcher(None, query, candidate, autojunk=False).ratio()
        candidate_grams = _trigrams(candidate)
        gram_overlap = len(query_grams & candidate_grams) / max(1, len(query_grams | candidate_grams))
        return 100.0 * max(ratio * 0.92, (0.58 * gram_overlap) + (0.42 * token_coverage))


@lru_cache(maxsize=8)
def get_species_catalog(registry_path: str | Path | None = None) -> SpeciesCatalog:
    """Load each registry path once per process and reuse its search index."""
    resolved = str(Path(registry_path)) if registry_path else str(default_species_registry_path())
    return SpeciesCatalog(resolved)


_PRELOAD_LOCK = Lock()
_PRELOAD_THREAD: Thread | None = None


def preload_species_catalog_async() -> Thread:
    """Warm the default catalog cache without delaying the first dialog interaction."""
    global _PRELOAD_THREAD
    with _PRELOAD_LOCK:
        if _PRELOAD_THREAD is None or not _PRELOAD_THREAD.is_alive():
            _PRELOAD_THREAD = Thread(
                target=get_species_catalog,
                name="ias-species-catalog-preload",
                daemon=True,
            )
            _PRELOAD_THREAD.start()
        return _PRELOAD_THREAD


__all__ = [
    "BUNDLED_SPECIES_REGISTRY_PATH",
    "DEFAULT_SPECIES_REGISTRY_PATH",
    "SpeciesCatalog",
    "SpeciesRecord",
    "default_species_registry_path",
    "get_species_catalog",
    "preload_species_catalog_async",
]
