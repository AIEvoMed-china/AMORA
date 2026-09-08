import json
from pathlib import Path
import tempfile
import unittest

from Connect.function.pathway_annotation import (
    PathwayAnnotationError,
    query_reactome_annotations,
    query_reactome_annotations_batched,
)
from Connect.function.reactome_api import ReactomeAPIError


class _OnlineClient:
    def __init__(self, payload=None, error=None, hit_payload=None):
        self.payload = payload or {"summary": {"token": "token-1"}, "pathways": []}
        self.error = error
        self.hit_payload = hit_payload
        self.calls = []

    def analyze_identifiers(self, identifiers, **kwargs):
        self.calls.append((list(identifiers), kwargs))
        if self.error:
            raise self.error
        return self.payload

    def found_entities_for_pathways(self, token, pathway_ids, **kwargs):
        self.calls.append(("hit_entities", token, list(pathway_ids), kwargs))
        return self.hit_payload or {"value": [], "Count": 0}


class ReactomePathwayAnnotationTests(unittest.TestCase):
    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        root = Path(self.temp_dir.name)
        self.gmt_file = root / "ReactomePathways.gmt"
        self.gmt_file.write_text(
            "Cell Cycle\tR-HSA-100\tTP53\tPTEN\tCDKN1A\n"
            "DNA Repair\tR-HSA-200\tTP53\tBRCA1\n"
            "PI3K signaling\tR-HSA-300\tPTEN\tAKT1\n",
            encoding="utf-8",
        )
        (root / "manifest.json").write_text(
            json.dumps({"release": 97, "release_date": "2026-06-30"}),
            encoding="utf-8",
        )

    def tearDown(self):
        self.temp_dir.cleanup()

    def test_bundled_query_is_case_insensitive_and_preserves_stable_ids(self):
        result = query_reactome_annotations(
            ["tp53", "PTEN", "tp53"],
            gmt_file=str(self.gmt_file),
        )

        self.assertEqual([row["pathway_id"] for row in result.pathway_rows], ["R-HSA-100", "R-HSA-200", "R-HSA-300"])
        self.assertEqual(result.pathway_rows[0]["hit_count"], 2)
        self.assertEqual(result.pathway_rows[0]["source_release"], 97)
        self.assertEqual(result.pathway_genes_map["R-HSA-100|Cell Cycle"]["genes"], ["tp53", "PTEN"])
        self.assertEqual(result.provenance["genes_requested"], 2)

    def test_keyword_and_minimum_hit_filters_apply_to_id_and_name(self):
        by_name = query_reactome_annotations(
            ["TP53", "PTEN", "BRCA1"],
            gmt_file=str(self.gmt_file),
            keywords=["repair"],
            min_hits=2,
        )
        self.assertEqual([row["pathway_id"] for row in by_name.pathway_rows], ["R-HSA-200"])

        by_id = query_reactome_annotations(
            ["TP53"],
            gmt_file=str(self.gmt_file),
            keywords=["r-hsa-100"],
        )
        self.assertEqual([row["pathway_name"] for row in by_id.pathway_rows], ["Cell Cycle"])

    def test_non_human_bundled_query_requires_online_mode(self):
        with self.assertRaises(PathwayAnnotationError) as caught:
            query_reactome_annotations(
                ["Trp53"],
                gmt_file=str(self.gmt_file),
                species="Mus musculus",
            )
        self.assertEqual(caught.exception.code, "unsupported_species")

    def test_rat_online_native_mode_returns_rno_pathways_without_projection(self):
        client = _OnlineClient({
            "summary": {"token": "rat-native"},
            "pathways": [
                {
                    "stId": "R-RNO-1640170",
                    "name": "Cell Cycle",
                    "species": {"name": "Rattus norvegicus"},
                    "entities": {"found": 1, "total": 20, "pValue": 0.01, "fdr": 0.02},
                    "reactions": {},
                },
                {
                    "stId": "R-HSA-1640170",
                    "name": "Cell Cycle",
                    "species": {"name": "Homo sapiens"},
                    "entities": {"found": 1, "total": 20, "pValue": 0.01, "fdr": 0.02},
                    "reactions": {},
                },
            ],
        }, hit_payload={
            "value": [{
                "pathway": "R-RNO-1640170",
                "entities": [{"id": "ENSRNOG00000020918"}],
            }],
            "Count": 1,
        })
        result = query_reactome_annotations(
            ["ENSRNOG00000020918"],
            gmt_file=str(self.gmt_file),
            species="Rattus norvegicus",
            mode="online",
            project_to_human=False,
            client=client,
        )

        self.assertEqual(result.pathway_rows[0]["pathway_id"], "R-RNO-1640170")
        self.assertEqual(result.pathway_rows[0]["mapping_mode"], "native_species")
        self.assertFalse(client.calls[0][1]["project_to_human"])
        self.assertEqual(result.provenance["requested_species"], "Rattus norvegicus")
        self.assertEqual(result.provenance["source_mode"], "official_analysis_service")
        self.assertEqual(result.pathway_rows[0]["source_mode"], "official_analysis_service")
        self.assertEqual(result.provenance["online_pathways_before_species_filter"], 2)
        self.assertEqual(result.provenance["online_pathways_after_species_filter"], 1)
        self.assertEqual(result.provenance["membership_rows_returned"], 1)
        self.assertEqual(result.membership_rows[0]["gene_name"], "ENSRNOG00000020918")
        self.assertEqual(
            result.pathway_genes_map["R-RNO-1640170|Cell Cycle"]["genes"],
            ["ENSRNOG00000020918"],
        )

    def test_rat_online_projection_is_explicit_and_returns_human_pathways(self):
        client = _OnlineClient({
            "summary": {"token": "rat-human"},
            "pathways": [{
                "stId": "R-HSA-1640170",
                "name": "Cell Cycle",
                "species": {"name": "Homo sapiens"},
                "entities": {"found": 1, "total": 20, "pValue": 0.01, "fdr": 0.02},
                "reactions": {},
            }],
        })
        result = query_reactome_annotations(
            ["ENSRNOG00000020918"],
            gmt_file=str(self.gmt_file),
            species="rat",
            mode="online",
            project_to_human=True,
            client=client,
        )

        self.assertEqual(result.pathway_rows[0]["pathway_id"], "R-HSA-1640170")
        self.assertEqual(result.pathway_rows[0]["mapping_mode"], "project_to_human")
        self.assertTrue(client.calls[0][1]["project_to_human"])

    def test_batch_annotation_splits_at_official_limit_and_removes_statistics(self):
        client = _OnlineClient({
            "summary": {"token": "batch-token"},
            "pathways": [{
                "stId": "R-RNO-1640170",
                "name": "Cell Cycle",
                "species": {"name": "Rattus norvegicus"},
                "entities": {"found": 2, "total": 20, "pValue": 0.01, "fdr": 0.02},
                "reactions": {},
            }],
        })

        result = query_reactome_annotations_batched(
            [f"ENSRNOG{i:011d}" for i in range(5001)],
            gmt_file=str(self.gmt_file),
            species="Rattus norvegicus",
            client=client,
        )

        analysis_calls = [call for call in client.calls if isinstance(call[0], list)]
        self.assertEqual([len(call[0]) for call in analysis_calls], [5000, 1])
        self.assertEqual(result.provenance["batch_count"], 2)
        self.assertFalse(result.provenance["global_enrichment_statistics"])
        self.assertEqual(result.pathway_rows[0]["pvalue"], None)
        self.assertEqual(result.pathway_rows[0]["fdr"], None)
        self.assertEqual(result.pathway_rows[0]["analysis_token"], "")
        self.assertIn("annotation", result.warnings[0].lower())

    def test_online_mode_merges_statistics_and_token(self):
        client = _OnlineClient({
            "summary": {"token": "abc123"},
            "pathways": [{
                "stId": "R-HSA-100",
                "name": "Cell Cycle",
                "species": {"name": "Homo sapiens"},
                "entities": {"found": 2, "total": 3, "pValue": 0.01, "fdr": 0.02},
                "reactions": {"found": 1, "total": 2},
            }],
        })

        result = query_reactome_annotations(
            ["TP53", "PTEN"],
            gmt_file=str(self.gmt_file),
            mode="online",
            client=client,
        )

        cell_cycle = next(row for row in result.pathway_rows if row["pathway_id"] == "R-HSA-100")
        self.assertEqual(cell_cycle["pvalue"], 0.01)
        self.assertEqual(cell_cycle["fdr"], 0.02)
        self.assertEqual(cell_cycle["analysis_token"], "abc123")
        self.assertEqual(result.provenance["online_status"], "ok")
        self.assertEqual(client.calls[0][0], ["TP53", "PTEN"])

    def test_online_failure_returns_local_membership_without_statistics(self):
        client = _OnlineClient(error=ReactomeAPIError("offline"))
        result = query_reactome_annotations(
            ["TP53"],
            gmt_file=str(self.gmt_file),
            mode="online",
            client=client,
            fallback_local=True,
        )

        self.assertEqual(result.provenance["online_status"], "error")
        self.assertTrue(result.warnings)
        self.assertTrue(all(row["pvalue"] is None and row["fdr"] is None for row in result.pathway_rows))
        self.assertTrue(all(row["source_mode"] == "bundled_gmt_fallback" for row in result.pathway_rows))

    def test_online_mode_can_run_when_bundled_resource_is_missing(self):
        client = _OnlineClient({
            "summary": {"token": "online-only"},
            "pathways": [{
                "stId": "R-HSA-400",
                "name": "Online pathway",
                "entities": {"found": 1, "total": 10, "pValue": 0.03, "fdr": 0.04},
                "reactions": {},
            }],
        })
        missing_gmt = str(Path(self.temp_dir.name) / "missing.gmt")

        result = query_reactome_annotations(
            ["TP53"],
            gmt_file=missing_gmt,
            mode="online",
            client=client,
        )

        self.assertEqual(result.pathway_rows[0]["pathway_id"], "R-HSA-400")
        self.assertEqual(result.provenance["online_status"], "ok")
        self.assertEqual(result.membership_rows, [])
        self.assertTrue(result.warnings)

    def test_bundled_project_resource_smoke_query(self):
        bundled_gmt = Path(__file__).resolve().parents[1] / "resources" / "reactome" / "ReactomePathways.gmt"
        result = query_reactome_annotations(
            ["TP53", "PTEN"],
            gmt_file=str(bundled_gmt),
            keywords=["cell cycle"],
        )

        self.assertTrue(result.pathway_rows)
        self.assertTrue(all(str(row["pathway_id"]).startswith("R-HSA-") for row in result.pathway_rows))
        self.assertEqual(result.provenance["release"], 97)


if __name__ == "__main__":
    unittest.main()
