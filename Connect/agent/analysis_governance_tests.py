from __future__ import annotations

import inspect
import tempfile
import unittest
from pathlib import Path

import pandas as pd

from Connect.agent.analysis_spec import build_analysis_spec
from Connect.agent.answer_verifier import compare_answers
from Connect.agent.result_audit import finalize_solver_result
from Connect.agent.task_solver import (
    STRICT_GENERAL_SOLVERS,
    _records_to_frame,
    _retain_legacy_candidate_answer,
    solve_task_bundle,
)


class AnalysisSpecificationTests(unittest.TestCase):
    def test_specific_percentage_population_is_explicit(self):
        spec = build_analysis_spec(
            "What percent of hypermethylated genes show increased expression?"
        )
        self.assertEqual(spec["spec_status"], "sufficient")
        self.assertIn("hypermethylated genes", spec["fields"]["percentage_denominator"]["value"])

    def test_bare_gene_percentage_is_ambiguous(self):
        spec = build_analysis_spec(
            "What is the total percentage of genes that are uniquely differentially expressed?"
        )
        self.assertEqual(spec["spec_status"], "ambiguous")
        self.assertTrue(spec["ambiguities"])

    def test_apeglm_request_is_marked_as_backend_mismatch(self):
        result = finalize_solver_result(
            "Calculate the log2 fold change using lfc shrinkage type=apeglm.",
            {
                "status": "answered",
                "answer": "1.2",
                "method": "pydeseq2",
                "files_used": [],
                "details": {
                    "analysis_contract": {
                        "shrinkage_method": "pydeseq2_MAP",
                        "engine_capabilities": {"apeglm_shrinkage": False},
                    }
                },
                "limitations": [],
            },
        )
        self.assertEqual(result["status"], "needs_clarification")
        self.assertEqual(result["candidate_answer"], "1.2")
        self.assertEqual(result["verification_status"], "requested_method_not_executed")

    def test_contradiction_moves_answer_to_candidate(self):
        result = finalize_solver_result(
            "Report the shrunken log2 fold change.",
            {
                "status": "answered",
                "answer": "-0.36",
                "method": "example",
                "files_used": [],
                "details": {"_audit": {"result_lfc_source": "raw"}},
                "limitations": [],
            },
        )
        self.assertEqual(result["status"], "needs_clarification")
        self.assertEqual(result["answer"], "")
        self.assertEqual(result["candidate_answer"], "-0.36")

    def test_no_significant_result_retains_completed_analysis_with_assumption(self):
        result = finalize_solver_result(
            "Which process is most enriched?",
            {
                "status": "no_significant_result",
                "answer": "",
                "method": "ora",
                "files_used": [],
                "details": {
                    "analysis_contract": {
                        "operation": "overrepresentation_analysis",
                        "background": "all mapped genes",
                    }
                },
                "limitations": ["No term passed FDR."],
            },
        )
        self.assertEqual(result["status"], "no_significant_result")
        self.assertEqual(result["execution_status"], "success")
        self.assertEqual(result["verification_status"], "no_significant_result_with_assumptions")
        self.assertTrue(result["audit_manifest"]["assumptions"])

    def test_declared_inference_keeps_answer_and_records_reason(self):
        result = finalize_solver_result(
            "Calculate Pearson correlation between length and expression.",
            {
                "status": "answered",
                "answer": "0.42",
                "method": "example",
                "files_used": [],
                "details": {
                    "analysis_contract": {
                        "strict_parameter_provenance": True,
                        "parameters": {
                            "sample_aggregation": {
                                "value": "arithmetic mean",
                                "source": "inferred_default",
                                "assumption": "The arithmetic mean was used because aggregation was omitted.",
                            },
                        },
                    }
                },
                "limitations": [],
            },
        )
        self.assertEqual(result["status"], "answered_with_assumptions")
        self.assertEqual(result["answer"], "0.42")
        self.assertNotIn("candidate_answer", result)
        self.assertIn("arithmetic mean", result["audit_manifest"]["assumptions"][0])

    def test_unapproved_parameter_source_withholds_final_answer(self):
        result = finalize_solver_result(
            "Calculate Pearson correlation from mean expression.",
            {
                "status": "answered",
                "answer": "0.9",
                "method": "example",
                "files_used": [],
                "details": {
                    "analysis_contract": {
                        "strict_parameter_provenance": True,
                        "parameters": {
                            "expression_filter": {"value": "sum >= 10", "source": "solver_default"},
                        },
                    }
                },
                "limitations": [],
            },
        )
        self.assertEqual(result["status"], "needs_clarification")
        self.assertEqual(result["answer"], "")
        self.assertEqual(result["candidate_answer"], "0.9")


class GeneralSolverRoutingTests(unittest.TestCase):
    def test_compatibility_candidate_is_retained_unless_spec_is_contradictory(self):
        base = {
            "status": "needs_clarification",
            "answer": "",
            "candidate_answer": "1.23",
            "execution_status": "success",
            "spec_status": "incomplete",
            "limitations": ["version differs"],
            "audit_manifest": {"assumptions": []},
        }
        restored = _retain_legacy_candidate_answer(base)
        self.assertEqual(restored["status"], "answered_with_assumptions")
        self.assertEqual(restored["answer"], "1.23")
        contradictory = _retain_legacy_candidate_answer({**base, "spec_status": "contradictory"})
        self.assertEqual(contradictory["status"], "needs_clarification")
        self.assertEqual(contradictory["answer"], "")

    @staticmethod
    def _write_correlation_bundle(root: Path, names: tuple[str, str, str]) -> None:
        (root / "question.txt").write_text(
            "# Collection Task arbitrary-17\n\n"
            "For protein-coding genes in Gamma, what is the Pearson correlation "
            "between gene length and mean expression across samples?\n\n"
            "Data directory: C:\\irrelevant\\copied\\path\n",
            encoding="utf-8",
        )
        pd.DataFrame({
            "feature_id": ["g1", "g2", "g3", "g4"],
            "span_bp": [1.0, 2.0, 3.0, 4.0],
            "feature_type": ["protein_coding"] * 4,
        }).to_csv(root / names[0], index=False)
        pd.DataFrame({
            "specimen_id": ["b1", "b2", "a1", "a2"],
            "cohort": ["Gamma", "Gamma", "Alpha", "Alpha"],
        }).to_csv(root / names[1], index=False)
        pd.DataFrame({
            "feature_id": ["g1", "g2", "g3", "g4"],
            "b1": [0.0, 10.0, 20.0, 5.0],
            "b2": [0.0, 10.0, 20.0, 5.0],
            "a1": [8.0, 6.0, 4.0, 2.0],
            "a2": [8.0, 6.0, 4.0, 2.0],
        }).to_csv(root / names[2], index=False)

    def test_active_registry_contains_only_reviewed_general_solvers(self):
        self.assertEqual(
            [solver.__name__ for solver in STRICT_GENERAL_SOLVERS],
            [
                "_solve_excel_replicate_spearman",
                "_solve_excel_replicate_reactome_enrichment",
                "_solve_methylation_expression_categories",
                "_solve_excel_worksheet_group_aggregation",
                "_solve_gene_length_expression_correlation",
                "_solve_ranked_differential_result",
                "_solve_gene_table_lookup",
                "_solve_pca_pc1",
                "_detect_external_enrichment_gap",
            ],
        )
        for solver in STRICT_GENERAL_SOLVERS:
            source = inspect.getsource(solver).casefold()
            self.assertNotRegex(source, r"bix-\d+")
            self.assertNotIn("answer_key", source)

    def test_schema_correlation_is_filename_invariant_and_has_no_hidden_filter(self):
        expected = pd.Series([1.0, 2.0, 3.0, 4.0]).corr(
            pd.Series([0.0, 10.0, 20.0, 5.0]), method="pearson"
        )
        answers = []
        with tempfile.TemporaryDirectory() as temp_dir:
            base = Path(temp_dir)
            for index, names in enumerate((
                ("alpha.csv", "beta.csv", "gamma.csv"),
                ("renamed_1.csv", "renamed_2.csv", "renamed_3.csv"),
            )):
                root = base / f"request_{index}"
                root.mkdir()
                self._write_correlation_bundle(root, names)
                result = solve_task_bundle(root, solver_policy="strict_general_v1")
                self.assertEqual(result["status"], "answered", result)
                self.assertEqual(result["method"], "schema_driven_feature_length_expression_pearson")
                self.assertEqual(result["details"]["feature_counts"]["Gamma"], 4)
                self.assertEqual(result["details"]["expression_filter"], "none")
                self.assertAlmostEqual(float(result["answer"]), float(expected), places=6)
                answers.append(result["answer"])
        self.assertEqual(answers[0], answers[1])

    def test_missing_expression_aggregation_emits_a_traced_inferred_answer(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            self._write_correlation_bundle(root, ("one.csv", "two.csv", "three.csv"))
            (root / "question.txt").write_text(
                "For protein-coding genes in Gamma, what is the Pearson correlation "
                "between gene length and expression?",
                encoding="utf-8",
            )
            result = solve_task_bundle(root, solver_policy="strict_general_v1")
        self.assertEqual(result["status"], "answered_with_assumptions")
        self.assertNotEqual(result["answer"], "")
        self.assertEqual(result["method"], "schema_driven_feature_length_expression_pearson")
        parameter = result["details"]["analysis_contract"]["parameters"]["sample_aggregation"]
        self.assertEqual(parameter["source"], "inferred_default")

    def test_missing_group_and_aggregation_defaults_to_all_linked_samples(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            self._write_correlation_bundle(root, ("one.csv", "two.csv", "three.csv"))
            (root / "question.txt").write_text(
                "For protein-coding genes, what is the Pearson correlation between gene length and expression?",
                encoding="utf-8",
            )
            result = solve_task_bundle(root, solver_policy="strict_general_v1")
        self.assertEqual(result["status"], "answered_with_assumptions", result)
        self.assertNotEqual(result["answer"], "")
        parameters = result["details"]["analysis_contract"]["parameters"]
        self.assertEqual(parameters["sample_scope"]["source"], "inferred_default")
        self.assertEqual(parameters["sample_aggregation"]["source"], "inferred_default")
        self.assertGreaterEqual(len(result["audit_manifest"]["assumptions"]), 2)
        exported = _records_to_frame([result]).iloc[0]
        self.assertIn("sample_scope", exported["inferred_parameters"])
        self.assertIn("all samples", exported["inference_reasons"])

    def test_repeated_group_query_reuses_compact_expression_summary(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            base = Path(temp_dir)
            roots = [base / "first", base / "second"]
            names = ("cache_annotation.csv", "cache_metadata.csv", "cache_expression.csv")
            for root in roots:
                root.mkdir()
                self._write_correlation_bundle(root, names)
            (roots[1] / "question.txt").write_text(
                (roots[1] / "question.txt").read_text(encoding="utf-8") + "\n",
                encoding="utf-8",
            )
            first = solve_task_bundle(roots[0])
            second = solve_task_bundle(roots[1])
        self.assertEqual(first["answer"], second["answer"])
        self.assertEqual(second["details"]["group_summary_cache"]["Gamma"], "memory_hit")

    def test_pca_uses_ranked_expression_schema_instead_of_stopping_on_numeric_metadata(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            (root / "question.txt").write_text(
                "Apply log10(x+1), run PCA with samples as rows and genes as columns, "
                "and report the percentage of total variance explained by PC1.",
                encoding="utf-8",
            )
            pd.DataFrame({
                "gene": ["g1", "g2", "g3", "g4", "g5"],
                "s1": [1, 2, 3, 4, 5],
                "s2": [2, 2, 4, 4, 6],
                "s3": [8, 6, 4, 2, 1],
                "s4": [9, 7, 4, 3, 1],
            }).to_csv(root / "measurements.csv", index=False)
            pd.DataFrame({
                "sample_id": ["s1", "s2", "s3", "s4"],
                "age": [60, 61, 72, 73],
                "score_a": [1, 2, 3, 4],
                "score_b": [4, 3, 2, 1],
                "score_c": [0, 1, 0, 1],
            }).to_csv(root / "subjects.csv", index=False)
            result = solve_task_bundle(root)
        self.assertEqual(result["status"], "answered_with_assumptions", result)
        self.assertNotEqual(result["answer"], "")
        self.assertEqual(Path(result["details"]["expression_file"]).name, "measurements.csv")
        self.assertEqual(result["details"]["expression_selection_source"], "inferred_from_data")
        self.assertEqual(len(result["details"]["expression_candidate_ranking"]), 2)
        self.assertIn("expression-schema ranking", result["audit_manifest"]["assumptions"][0])


class AnswerVerifierTests(unittest.TestCase):
    def test_scientific_notation_and_case(self):
        self.assertTrue(compare_answers("6.50e-01", "0.65")["matched"])
        self.assertTrue(compare_answers("Increases", "increases")["matched"])

    def test_numeric_interval(self):
        result = compare_answers("-0.36", "(-0.45, -0.35)")
        self.assertTrue(result["matched"])
        self.assertEqual(result["comparison"], "numeric_interval")

    def test_small_pvalues_do_not_match_via_absolute_tolerance(self):
        self.assertFalse(compare_answers("8.51e-26", "7.04e-26")["matched"])

    def test_expected_rounding_and_inequality(self):
        self.assertTrue(compare_answers("15.59%", "15.6%")["matched"])
        self.assertTrue(compare_answers("8.1e-194", "p < 2.2e-16")["matched"])

    def test_interval_containment_and_numeric_prefix(self):
        self.assertTrue(compare_answers("(0.0310, 0.0354)", "(0.03, 0.04)")["matched"])
        self.assertTrue(compare_answers("4.81", "4.81-fold increase in tumor")["matched"])


if __name__ == "__main__":
    unittest.main()
