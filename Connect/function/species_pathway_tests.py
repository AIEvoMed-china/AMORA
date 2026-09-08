import unittest
import json
from pathlib import Path
import tempfile

from Connect.function.gene_ontology import GOAnnotationError, query_go_annotations
from Connect.function.species_manager import SpeciesManager
from Connect.function.species_support import species_profile


class _FakeMyGene:
    def __init__(self, payload=None, error=None):
        self.payload = payload or []
        self.error = error
        self.calls = []

    def querymany(self, identifiers, **kwargs):
        self.calls.append((list(identifiers), kwargs))
        if self.error:
            raise self.error
        return self.payload


class RatSpeciesAndGOTests(unittest.TestCase):
    def test_rat_aliases_resolve_without_human_fallback(self):
        for alias in ("rat", "Rattus norvegicus", "rno", "10116"):
            profile = species_profile(alias)
            self.assertEqual(profile.mygene_species, "rat")
            self.assertEqual(profile.taxid, "10116")
            self.assertEqual(profile.ensembl_gene_prefix, "ENSRNOG")

    def test_rat_symbol_and_ensrnog_use_native_species_go(self):
        client = _FakeMyGene([
            {
                "query": "Ccnd1",
                "symbol": "Ccnd1",
                "ensembl": {"gene": "ENSRNOG00000020918"},
                "go": {"BP": [{"id": "GO:0007049", "term": "cell cycle"}]},
            },
            {
                "query": "ENSRNOG00000015498",
                "symbol": "Il17rb",
                "ensembl": {"gene": "ENSRNOG00000015498"},
                "go": {"MF": {"id": "GO:0004896", "term": "cytokine receptor activity"}},
            },
        ])
        result = query_go_annotations(
            ["Ccnd1", "ENSRNOG00000015498"], species="rat", client=client
        )

        self.assertEqual(client.calls[0][1]["species"], "rat")
        self.assertIn("ensembl.gene", client.calls[0][1]["scopes"])
        self.assertEqual(result.provenance["human_fallback_used"], False)
        self.assertEqual(result.provenance["taxid"], "10116")
        self.assertIn("BP:GO:0007049 cell cycle", result.pathway_genes_map)
        self.assertIn("MF:GO:0004896 cytokine receptor activity", result.pathway_genes_map)
        self.assertTrue(all(row["species"] == "Rattus norvegicus" for row in result.mapping_rows))
        self.assertTrue(all(row["gene_name"] and row["source"] == "GO" for row in result.mapping_rows))

    def test_rat_go_failure_is_explicit_and_never_falls_back_to_human(self):
        client = _FakeMyGene(error=RuntimeError("offline"))
        with self.assertRaises(GOAnnotationError) as caught:
            query_go_annotations(["Ccnd1"], species="rat", client=client)
        self.assertIn("no Human fallback was used", str(caught.exception))

    def test_old_user_registry_inherits_new_bundled_rat_without_overwrite(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            user_registry = Path(temp_dir) / "species_registry.json"
            user_registry.write_text(json.dumps({"species": [{
                "name": "My Human", "code": "hsa", "kegg_file": "custom.keg"
            }]}), encoding="utf-8")
            manager = SpeciesManager(config_path=str(user_registry))

            species = manager.load_registry()

            self.assertEqual(species[0]["name"], "My Human")
            self.assertIn("rno", {item["code"] for item in species})
            self.assertTrue(manager.get_kegg_file("rat").endswith("rno00001.keg"))


if __name__ == "__main__":
    unittest.main()
