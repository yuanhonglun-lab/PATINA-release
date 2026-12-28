from __future__ import annotations

import csv
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from iterative_annotation_studio.services.species_catalog import SpeciesCatalog, get_species_catalog


FIELDS = (
    'species_name_for_network',
    'genus_for_network',
    'family_for_network',
    'order_for_network',
    'taxon_id_for_network',
    'taxon_source_for_network',
    'occurrence_rows',
    'unique_compounds',
    'source_dbs',
    'alias_input_names',
)


def write_registry(path: Path) -> None:
    rows = [
        {
            'species_name_for_network': 'Oryza sativa',
            'genus_for_network': 'Oryza',
            'family_for_network': 'Poaceae',
            'order_for_network': 'Poales',
            'taxon_id_for_network': 'wfo-rice',
            'taxon_source_for_network': 'WFO_2025_12',
            'occurrence_rows': '2636',
            'unique_compounds': '2373',
            'source_dbs': 'pcmd_occurrence;pmn17_occurrence',
            'alias_input_names': 'Oryza sativa japonica',
        },
        {
            'species_name_for_network': 'Glycine max',
            'genus_for_network': 'Glycine',
            'family_for_network': 'Fabaceae',
            'order_for_network': 'Fabales',
            'taxon_id_for_network': 'wfo-soy',
            'taxon_source_for_network': 'WFO_2025_12',
            'occurrence_rows': '4849',
            'unique_compounds': '2496',
            'source_dbs': 'pcmd_occurrence',
            'alias_input_names': '',
        },
        {
            'species_name_for_network': 'Neolitsea sericea',
            'genus_for_network': 'Neolitsea',
            'family_for_network': 'Lauraceae',
            'order_for_network': 'Laurales',
            'taxon_id_for_network': 'wfo-neolitsea',
            'taxon_source_for_network': 'WFO_2025_12',
            'occurrence_rows': '65',
            'unique_compounds': '63',
            'source_dbs': 'coconut2_occurrence',
            'alias_input_names': 'Neolisea sericea',
        },
        {
            'species_name_for_network': 'Citrus \u00d7',
            'genus_for_network': 'Citrus',
            'family_for_network': 'Rutaceae',
            'order_for_network': 'Sapindales',
            'taxon_id_for_network': 'wfo-corrupt-collision',
            'taxon_source_for_network': 'WFO_2025_12',
            'occurrence_rows': '2',
            'unique_compounds': '2',
            'source_dbs': 'coconut2_occurrence',
            'alias_input_names': '',
        },
        {
            'species_name_for_network': 'Citrus',
            'genus_for_network': 'Citrus',
            'family_for_network': 'Rutaceae',
            'order_for_network': 'Sapindales',
            'taxon_id_for_network': 'wfo-citrus',
            'taxon_source_for_network': 'WFO_2025_12',
            'occurrence_rows': '5',
            'unique_compounds': '5',
            'source_dbs': 'coconut2_occurrence',
            'alias_input_names': '',
        },
    ]
    with path.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)


class SpeciesCatalogTests(unittest.TestCase):
    def setUp(self) -> None:
        get_species_catalog.cache_clear()
        self.temporary_directory = TemporaryDirectory()
        self.registry_path = Path(self.temporary_directory.name) / 'species_registry.tsv'
        write_registry(self.registry_path)

    def tearDown(self) -> None:
        get_species_catalog.cache_clear()
        self.temporary_directory.cleanup()

    def test_loads_curated_fields_and_resolves_taxon(self) -> None:
        catalog = SpeciesCatalog(self.registry_path)

        self.assertTrue(catalog.available)
        self.assertEqual(catalog.species_count, 5)
        self.assertIn('5 species', catalog.status_text)
        rice = catalog.resolve(taxon_id='wfo-rice')
        self.assertIsNotNone(rice)
        self.assertEqual(rice.scientific_name, 'Oryza sativa')
        self.assertEqual(rice.unique_compounds, 2373)
        self.assertEqual(rice.source_databases, ('pcmd_occurrence', 'pmn17_occurrence'))

    def test_search_supports_aliases_and_typographical_errors(self) -> None:
        catalog = SpeciesCatalog(self.registry_path)

        self.assertEqual(catalog.search('Oryza sativa jap')[0].scientific_name, 'Oryza sativa')
        self.assertEqual(catalog.search('Neolisea sericea')[0].scientific_name, 'Neolitsea sericea')
        self.assertEqual(catalog.search('Orysa satifa')[0].scientific_name, 'Oryza sativa')

    def test_does_not_fabricate_common_name_matches_or_collapse_normalized_collisions(self) -> None:
        catalog = SpeciesCatalog(self.registry_path)

        self.assertEqual(catalog.search('rice'), [])
        citrus_matches = catalog.search('Citrus')
        self.assertEqual([record.scientific_name for record in citrus_matches], ['Citrus', 'Citrus \u00d7'])
        self.assertEqual(catalog.resolve(scientific_name='Citrus').taxon_id, 'wfo-citrus')

    def test_catalog_factory_reuses_the_loaded_index_for_a_path(self) -> None:
        first = get_species_catalog(self.registry_path)
        second = get_species_catalog(self.registry_path)

        self.assertIs(first, second)

    def test_missing_registry_reports_a_non_crashing_status(self) -> None:
        catalog = SpeciesCatalog(Path(self.temporary_directory.name) / 'missing.tsv')

        self.assertFalse(catalog.available)
        self.assertIn('unavailable', catalog.status_text)
        self.assertEqual(catalog.search('Oryza'), [])


if __name__ == '__main__':
    unittest.main()
