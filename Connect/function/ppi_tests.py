import unittest
import gzip
import tempfile

import matplotlib

matplotlib.use("Agg", force=True)
import matplotlib.pyplot as plt
import pandas as pd

from Connect.function.ppi import PPIQueryError, query_string_ppi_network
from Connect.function.vis import plot_four_method_hub_network


class _FakeResponse:
    def __init__(self, payload, status_code=200, text=""):
        self._payload = payload
        self.status_code = status_code
        self.text = text

    def json(self):
        return self._payload

    def iter_content(self, chunk_size=1024 * 1024):
        payload = self._payload if isinstance(self._payload, bytes) else bytes(self._payload)
        for start in range(0, len(payload), chunk_size):
            yield payload[start:start + chunk_size]


class _FakeStringSession:
    def __init__(self, network_rows=None, bulk_bytes=None, bulk_info_bytes=None):
        self.calls = []
        self.bulk_bytes = bulk_bytes
        self.bulk_info_bytes = bulk_info_bytes
        self.network_rows = network_rows if network_rows is not None else [
            {
                "stringId_A": "9606.ENSP_TP53",
                "stringId_B": "9606.ENSP_MDM2",
                "preferredName_A": "TP53",
                "preferredName_B": "MDM2",
                "ncbiTaxonId": 9606,
                "score": 0.91,
                "nscore": 0.1,
                "fscore": 0.0,
                "pscore": 0.0,
                "ascore": 0.2,
                "escore": 0.7,
                "dscore": 0.8,
                "tscore": 0.4,
            },
            {
                "stringId_A": "9606.ENSP_TP53",
                "stringId_B": "9606.ENSP_CDK1",
                "preferredName_A": "TP53",
                "preferredName_B": "CDK1",
                "ncbiTaxonId": 9606,
                "score": 0.84,
                "escore": 0.6,
            },
            {
                "stringId_A": "9606.ENSP_MDM2",
                "stringId_B": "9606.ENSP_CDK1",
                "preferredName_A": "MDM2",
                "preferredName_B": "CDK1",
                "ncbiTaxonId": 9606,
                "score": 0.72,
                "dscore": 0.5,
            },
        ]

    def post(self, url, data=None, timeout=None):
        self.calls.append({"method": "POST", "url": url, "data": dict(data or {}), "timeout": timeout})
        if url.endswith("/get_string_ids"):
            identifiers = str(data.get("identifiers") or "").split("\r")
            payload = []
            for index, identifier in enumerate(identifiers):
                if identifier == "UNMAPPED":
                    continue
                is_string_id = identifier.startswith("9606.")
                preferred_name = identifier.rsplit("_", 1)[-1] if is_string_id else identifier
                payload.append({
                    "queryItem": identifier,
                    "queryIndex": index,
                    "stringId": identifier if is_string_id else f"9606.ENSP_{identifier}",
                    "ncbiTaxonId": 9606,
                    "taxonName": "Homo sapiens",
                    "preferredName": preferred_name,
                    "annotation": f"Protein information for {preferred_name}",
                })
            return _FakeResponse(payload)
        if url.endswith("/network"):
            return _FakeResponse(self.network_rows)
        return _FakeResponse([], status_code=404, text="unknown endpoint")

    def get(self, url, stream=None, timeout=None):
        self.calls.append({"method": "GET", "url": url, "stream": stream, "timeout": timeout})
        if "/protein.info." in url and self.bulk_info_bytes is not None:
            return _FakeResponse(self.bulk_info_bytes)
        if self.bulk_bytes is not None:
            return _FakeResponse(self.bulk_bytes)
        return _FakeResponse(b"", status_code=404, text="unknown bulk endpoint")


class StringPPIQueryTests(unittest.TestCase):
    def test_string_query_maps_identifiers_and_preserves_ppi_scores(self):
        session = _FakeStringSession()
        result = query_string_ppi_network(
            ["TP53", "MDM2", "CDK1", "UNMAPPED"],
            species="Human",
            required_score=700,
            network_type="physical",
            add_nodes=0,
            session=session,
            rate_limit_seconds=0,
        )

        self.assertEqual(2, len(session.calls))
        self.assertTrue(session.calls[0]["url"].endswith("/json/get_string_ids"))
        self.assertTrue(session.calls[1]["url"].endswith("/json/network"))
        self.assertEqual("9606", str(session.calls[1]["data"]["species"]))
        self.assertEqual(700, session.calls[1]["data"]["required_score"])
        self.assertEqual("physical", session.calls[1]["data"]["network_type"])
        self.assertEqual(3, len(result.edges))
        self.assertEqual("protein_protein_interaction", result.edges.iloc[0]["relation"])
        self.assertEqual(910, int(result.edges.iloc[0]["combined_score_1000"]))
        self.assertIn("protein_annotation", result.proteins.columns)
        self.assertEqual(["UNMAPPED"], result.unmapped["query_identifier"].tolist())
        self.assertEqual("12.0", result.metadata["provider_release"])

    def test_string_query_annotates_added_interactors(self):
        session = _FakeStringSession(network_rows=[{
            "stringId_A": "9606.ENSP_TP53",
            "stringId_B": "9606.ENSP_EXTRA",
            "preferredName_A": "TP53",
            "preferredName_B": "EXTRA",
            "ncbiTaxonId": 9606,
            "score": 0.81,
        }])
        result = query_string_ppi_network(
            ["TP53", "MDM2"],
            add_nodes=1,
            session=session,
            rate_limit_seconds=0,
        )

        added = result.proteins[result.proteins["mapping_status"].eq("added_interactor")]
        submitted = result.proteins[result.proteins["mapping_status"].eq("mapped")]
        self.assertEqual(["9606.ENSP_EXTRA"], added["string_id"].tolist())
        self.assertEqual(["EXTRA"], added["preferred_name"].tolist())
        self.assertEqual(["Protein information for EXTRA"], added["protein_annotation"].tolist())
        self.assertEqual(1, result.metadata["added_interactor_count"])
        self.assertEqual("retrieved", result.metadata["added_interactor_annotation_status"])
        self.assertFalse(bool(submitted.loc[submitted["preferred_name"].eq("MDM2"), "used_for_network"].iloc[0]))
        self.assertEqual(3, len(session.calls))

    def test_string_query_reports_no_interactions(self):
        session = _FakeStringSession(network_rows=[])
        with self.assertRaises(PPIQueryError) as raised:
            query_string_ppi_network(
                ["TP53", "MDM2"],
                session=session,
                rate_limit_seconds=0,
            )
        self.assertEqual("NO_INTERACTIONS", raised.exception.code)

    def test_large_list_auto_mode_uses_bulk_links_without_losing_cross_batch_edges(self):
        bulk_text = "\n".join([
            "protein1 protein2 combined_score",
            "9606.ENSP_TP53 9606.ENSP_MDM2 910",
            "9606.ENSP_TP53 9606.ENSP_CDK1 840",
            "9606.ENSP_MDM2 9606.ENSP_CDK1 300",
        ]) + "\n"
        info_text = "\n".join([
            "#string_protein_id\tpreferred_name\tprotein_size\tannotation",
            "9606.ENSP_TP53\tTP53\t393\tTumor protein p53",
            "9606.ENSP_MDM2\tMDM2\t491\tE3 ubiquitin-protein ligase MDM2",
            "9606.ENSP_CDK1\tCDK1\t297\tCyclin-dependent kinase 1",
        ]) + "\n"
        session = _FakeStringSession(
            bulk_bytes=gzip.compress(bulk_text.encode("utf-8")),
            bulk_info_bytes=gzip.compress(info_text.encode("utf-8")),
        )
        with tempfile.TemporaryDirectory() as cache_dir:
            result = query_string_ppi_network(
                ["TP53", "MDM2", "CDK1"],
                required_score=400,
                mapping_batch_size=2,
                max_online_identifiers=2,
                large_list_mode="auto",
                bulk_cache_dir=cache_dir,
                session=session,
                rate_limit_seconds=0,
            )

        self.assertEqual("bulk_links", result.metadata["retrieval_mode"])
        self.assertFalse(result.metadata["score_components_available"])
        self.assertEqual(2, len(result.edges))
        self.assertEqual({"TP53", "MDM2", "CDK1"}, set(result.edges["source"]).union(result.edges["target"]))
        self.assertEqual(0, sum(call["method"] == "POST" for call in session.calls))
        self.assertEqual(2, sum(call["method"] == "GET" for call in session.calls))
        self.assertFalse(any(call["url"].endswith("/network") for call in session.calls))
        self.assertTrue(all(call["method"] != "POST" for call in session.calls))

    def test_gene_count_cap_is_disabled_by_default_and_topology_guards_are_recorded(self):
        bulk_text = "\n".join([
            "protein1 protein2 combined_score",
            "9606.ENSP_TP53 9606.ENSP_MDM2 910",
            "9606.ENSP_TP53 9606.ENSP_CDK1 840",
        ]) + "\n"
        info_text = "\n".join([
            "#string_protein_id\tpreferred_name\tprotein_size\tannotation",
            "9606.ENSP_TP53\tTP53\t393\tTumor protein p53",
            "9606.ENSP_MDM2\tMDM2\t491\tE3 ubiquitin-protein ligase MDM2",
            "9606.ENSP_CDK1\tCDK1\t297\tCyclin-dependent kinase 1",
        ]) + "\n"
        identifiers = ["TP53", "MDM2", "CDK1"] + [
            f"UNMAPPED_{index}" for index in range(9998)
        ]
        session = _FakeStringSession(
            bulk_bytes=gzip.compress(bulk_text.encode("utf-8")),
            bulk_info_bytes=gzip.compress(info_text.encode("utf-8")),
        )
        with tempfile.TemporaryDirectory() as cache_dir:
            result = query_string_ppi_network(
                identifiers,
                max_online_identifiers=2,
                large_list_mode="auto",
                bulk_cache_dir=cache_dir,
                session=session,
                rate_limit_seconds=0,
            )

        self.assertEqual(10001, result.metadata["input_identifier_count"])
        self.assertEqual(0, result.metadata["max_identifiers"])
        self.assertFalse(result.metadata["identifier_limit_enabled"])
        self.assertEqual(30000, result.metadata["max_network_nodes"])
        self.assertEqual(500000, result.metadata["max_network_edges"])
        self.assertEqual(2, len(result.edges))

    def test_bulk_mode_stops_when_topology_guards_are_exceeded(self):
        bulk_text = "\n".join([
            "protein1 protein2 combined_score",
            "9606.ENSP_TP53 9606.ENSP_MDM2 910",
            "9606.ENSP_TP53 9606.ENSP_CDK1 840",
        ]) + "\n"
        info_text = "\n".join([
            "#string_protein_id\tpreferred_name\tprotein_size\tannotation",
            "9606.ENSP_TP53\tTP53\t393\tTumor protein p53",
            "9606.ENSP_MDM2\tMDM2\t491\tE3 ubiquitin-protein ligase MDM2",
            "9606.ENSP_CDK1\tCDK1\t297\tCyclin-dependent kinase 1",
        ]) + "\n"
        cases = [
            ({"max_network_edges": 1}, "NETWORK_EDGE_LIMIT_EXCEEDED"),
            ({"max_network_nodes": 2}, "NETWORK_NODE_LIMIT_EXCEEDED"),
        ]
        for limits, expected_code in cases:
            with self.subTest(expected_code=expected_code), tempfile.TemporaryDirectory() as cache_dir:
                session = _FakeStringSession(
                    bulk_bytes=gzip.compress(bulk_text.encode("utf-8")),
                    bulk_info_bytes=gzip.compress(info_text.encode("utf-8")),
                )
                with self.assertRaises(PPIQueryError) as raised:
                    query_string_ppi_network(
                        ["TP53", "MDM2", "CDK1"],
                        max_online_identifiers=2,
                        large_list_mode="auto",
                        bulk_cache_dir=cache_dir,
                        session=session,
                        rate_limit_seconds=0,
                        **limits,
                    )
                self.assertEqual(expected_code, raised.exception.code)

    def test_four_method_auto_queries_string_for_pathway_membership(self):
        memberships = pd.DataFrame([
            {"gene_name": "TP53", "pathway": "Cell cycle"},
            {"gene_name": "MDM2", "pathway": "Cell cycle"},
            {"gene_name": "CDK1", "pathway": "Cell cycle"},
        ])
        fig = plot_four_method_hub_network(
            memberships,
            ppi_query="auto",
            ppi_species="Human",
            ppi_required_score=400,
            ppi_network_type="physical",
            ppi_session=_FakeStringSession(),
            ppi_rate_limit_seconds=0,
            top_n=3,
            hub_top_n=2,
        )
        try:
            self.assertTrue(fig._four_method_filter_audit["ppi_query_performed"])
            self.assertEqual(
                {"protein_protein_interaction"},
                set(fig._functional_network_edges["relation"]),
            )
            self.assertEqual(3, len(fig._four_method_ppi_proteins))
            self.assertEqual("STRING", fig._four_method_ppi_query_metadata["provider"])
            self.assertEqual(3, len(fig._functional_network_edges))
            self.assertTrue(fig._four_method_hub_score_all_nodes)
            layout = fig._four_method_layout_profile
            self.assertEqual("expanded_v2", layout["layout_version"])
            self.assertEqual(
                "expanded_v2",
                fig._four_method_layout_profile_table.iloc[0]["layout_version"],
            )
            self.assertLess(layout["wspace"], 0.20)
            self.assertLess(layout["hspace"], 0.30)
            self.assertLess(layout["small_axis_padding"], 0.35)
            self.assertGreater(layout["width_ratios"][1], 1.08)
        finally:
            plt.close(fig)

    def test_four_method_rejects_feature_to_omics_edges_without_ppi_query(self):
        non_ppi = pd.DataFrame({
            "source": ["TP53", "EGFR"],
            "target": ["transcriptome", "proteome"],
            "source_type": ["feature", "feature"],
            "target_type": ["omics_layer", "omics_layer"],
            "weight": [1.0, 1.0],
        })
        with self.assertRaisesRegex(ValueError, "requires gene-gene edges"):
            plot_four_method_hub_network(non_ppi, ppi_query=False)

    def test_four_method_applies_topology_guards_to_supplied_ppi_edges(self):
        supplied_ppi = pd.DataFrame({
            "source": ["TP53", "TP53", "MDM2"],
            "target": ["MDM2", "CDK1", "CDK1"],
            "weight": [0.9, 0.8, 0.7],
        })
        with self.assertRaisesRegex(ValueError, "NETWORK_EDGE_LIMIT_EXCEEDED"):
            plot_four_method_hub_network(
                supplied_ppi,
                ppi_query=False,
                ppi_max_network_edges=2,
            )


if __name__ == "__main__":
    unittest.main()
