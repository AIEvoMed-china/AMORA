import unittest

from Connect.agent.schemas import AGENT_TOOL_SCHEMAS
from Connect.agent.task_understanding import assess_task_feasibility, understand_user_request
from Connect.function.reactome_api import (
    ReactomeClient,
    analysis_pathway_rows,
    flatten_search_results,
)


class _FakeResponse:
    def __init__(self, payload=None, *, text="", status_code=200):
        self._payload = payload
        self.text = text
        self.status_code = status_code

    def json(self):
        return self._payload


class _FakeSession:
    def __init__(self, responses):
        self.responses = list(responses)
        self.headers = {}
        self.calls = []

    def request(self, method, url, **kwargs):
        self.calls.append((method, url, kwargs))
        return self.responses.pop(0)


class ReactomeClientTests(unittest.TestCase):
    def test_pathway_query_validates_and_uses_content_service(self):
        session = _FakeSession([_FakeResponse({"stId": "R-HSA-6791312"})])
        client = ReactomeClient(session=session)
        result = client.pathway("r-hsa-6791312")
        self.assertEqual(result["stId"], "R-HSA-6791312")
        self.assertEqual(session.calls[0][0], "GET")
        self.assertTrue(session.calls[0][1].endswith("/data/query/R-HSA-6791312"))

    def test_search_flattens_highlight_markup(self):
        payload = {
            "results": [{
                "name": "Pathway",
                "entries": [{
                    "stId": "R-HSA-1",
                    "name": "<span>Cell</span> cycle",
                    "type": "Pathway",
                    "species": ["Homo sapiens"],
                }],
            }]
        }
        rows = flatten_search_results(payload)
        self.assertEqual(rows[0]["name"], "Cell cycle")
        self.assertEqual(rows[0]["stable_id"], "R-HSA-1")

    def test_identifier_analysis_deduplicates_body_and_sets_parameters(self):
        session = _FakeSession([_FakeResponse({"summary": {"token": "abc"}, "pathways": []})])
        client = ReactomeClient(session=session)
        client.analyze_identifiers(["TP53", "tp53", "PTEN"], page_size=5)
        method, url, kwargs = session.calls[0]
        self.assertEqual(method, "POST")
        self.assertTrue(url.endswith("/identifiers/projection/"))
        self.assertEqual(kwargs["data"].decode("utf-8"), "#Genes\nTP53\nPTEN")
        self.assertEqual(kwargs["params"]["pageSize"], 5)
        self.assertEqual(kwargs["params"]["includeDisease"], "true")

    def test_rat_native_analysis_uses_non_projection_endpoint(self):
        session = _FakeSession([_FakeResponse({"summary": {"token": "rat"}, "pathways": []})])
        client = ReactomeClient(session=session)

        client.analyze_identifiers(
            ["ENSRNOG00000020918"], project_to_human=False
        )

        self.assertTrue(session.calls[0][1].endswith("/identifiers/"))
        self.assertFalse(session.calls[0][1].endswith("/identifiers/projection/"))

    def test_batch_found_entities_uses_token_detail_endpoint(self):
        session = _FakeSession([_FakeResponse([
            {"pathway": "R-RNO-1", "entities": [{"id": "Ccnd1"}]}
        ])])
        client = ReactomeClient(session=session)

        result = client.found_entities_for_pathways("abc=", ["R-RNO-1"])

        method, url, kwargs = session.calls[0]
        self.assertEqual(method, "POST")
        self.assertTrue(url.endswith("/token/abc%3D/found/all"))
        self.assertEqual(kwargs["data"].decode("utf-8"), "R-RNO-1")
        self.assertEqual(result["value"][0]["entities"][0]["id"], "Ccnd1")

    def test_analysis_rows_preserve_token_statistics_and_links(self):
        rows = analysis_pathway_rows({
            "summary": {"token": "abc123"},
            "pathways": [{
                "stId": "R-HSA-6791312",
                "name": "TP53 Regulates Transcription of Cell Cycle Genes",
                "species": {"name": "Homo sapiens"},
                "entities": {"found": 2, "total": 10, "ratio": 0.2, "pValue": 0.01, "fdr": 0.02},
                "reactions": {"found": 1, "total": 4, "ratio": 0.25},
            }],
        })
        self.assertEqual(rows[0]["analysis_token"], "abc123")
        self.assertEqual(rows[0]["pvalue"], 0.01)
        self.assertIn("ANALYSIS=abc123", rows[0]["reactome_url"])

    def test_percent_encoded_analysis_token_is_not_double_encoded(self):
        token = "MjAyNjA4MDcwMjEyNDlfNTcyMTg%3D"
        rows = analysis_pathway_rows({
            "summary": {"token": token},
            "pathways": [{"stId": "R-HSA-1", "entities": {}, "reactions": {}}],
        })
        self.assertIn(f"ANALYSIS={token}", rows[0]["reactome_url"])
        self.assertNotIn("%253D", rows[0]["reactome_url"])

        session = _FakeSession([_FakeResponse({"summary": {"token": token}, "pathways": []})])
        ReactomeClient(session=session).token_result(token)
        self.assertTrue(session.calls[0][1].endswith(f"/token/{token}"))

    def test_agent_schema_and_requirement_routing_include_reactome(self):
        self.assertIn("query_reactome", AGENT_TOOL_SCHEMAS)
        understanding = understand_user_request(user_request="接入 Reactome API，让其进行查询")
        self.assertIn("query_reactome", understanding["intent_summary"]["recommended_tools"])
        feasibility = assess_task_feasibility(question_text="查询 Reactome API 当前数据库版本")
        self.assertTrue(feasibility["can_run_any"])
        self.assertIn("query_reactome", feasibility["recommended_tools"])


if __name__ == "__main__":
    unittest.main()
