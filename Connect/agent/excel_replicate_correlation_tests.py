from __future__ import annotations

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pandas as pd

from Connect.agent.task_solver import (
    _most_significantly_enriched_pathway,
    _replicate_pair_columns,
    _select_excel_replicate_pair,
    _significant_pathway_intersection,
    solve_task_bundle,
)


class ExcelReplicateCorrelationTests(unittest.TestCase):
    def setUp(self):
        self.catalog = {
            "sheets": [
                {
                    "sheet_index": 1,
                    "sheet_name": "sgRNA enrichment",
                    "replicate_pairs": _replicate_pair_columns(
                        ["Chronic Round1 S1", "Chronic Round1 S2"]
                    ),
                },
                {
                    "sheet_index": 2,
                    "sheet_name": "MAGeCK P-values",
                    "replicate_pairs": _replicate_pair_columns(
                        [
                            "Acute noTcells S1",
                            "Acute noTcells S2",
                            "Acute Tcells S1",
                            "Acute Tcells S2",
                            "Chronic Round1 S1",
                            "Chronic Round1 S2",
                        ]
                    ),
                },
            ]
        }

    def test_chronic_gene_question_prefers_gene_level_mageck_sheet(self):
        selected = _select_excel_replicate_pair(
            "What is the Spearman correlation coefficient between replicates for genes "
            "identified in chronic round 1 of T cell exposure?",
            self.catalog,
        )
        self.assertIsNotNone(selected)
        self.assertEqual(selected["sheet_name"], "MAGeCK P-values")
        self.assertEqual(selected["base_key"], "chronicround1")

    def test_acute_tcell_question_excludes_no_tcell_control(self):
        selected = _select_excel_replicate_pair(
            "What is the Spearman correlation coefficient between replicates S1 and S2 "
            "for the acute T cell screen MAGeCK p-values?",
            self.catalog,
        )
        self.assertIsNotNone(selected)
        self.assertEqual(selected["sheet_name"], "MAGeCK P-values")
        self.assertEqual(selected["base_key"], "acutetcells")
        self.assertEqual(selected["s1"], "Acute Tcells S1")
        self.assertEqual(selected["s2"], "Acute Tcells S2")

    def test_general_solver_routes_schema_selected_replicates(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            (root / "question.txt").write_text(
                "What is the Spearman correlation coefficient between replicates S1 and S2 "
                "for the acute T cell screen MAGeCK p-values?",
                encoding="utf-8",
            )
            frame = pd.DataFrame({
                "Gene": ["g1", "g2", "g3", "g4"],
                "Acute noTcells S1": [4.0, 3.0, 2.0, 1.0],
                "Acute noTcells S2": [1.0, 2.0, 3.0, 4.0],
                "Acute Tcells S1": [1.0, 2.0, 3.0, 4.0],
                "Acute Tcells S2": [10.0, 20.0, 30.0, 40.0],
            })
            with pd.ExcelWriter(root / "renamed_input.xlsx") as writer:
                frame.to_excel(writer, sheet_name="MAGeCK P-values", index=False)
            result = solve_task_bundle(root)
        self.assertEqual(result["status"], "answered")
        self.assertEqual(result["method"], "excel_replicate_pairwise_spearman")
        self.assertEqual(result["answer"], "1")
        self.assertEqual(result["details"]["s1_column"], "Acute Tcells S1")

    def test_most_significant_pathway_and_intersection_are_reusable_operations(self):
        rows_a = [
            {"stable_id": "R-HSA-2", "pathway_name": "Second", "fdr": 0.02, "pvalue": 0.001},
            {"stable_id": "R-HSA-1", "pathway_name": "First", "fdr": 0.01, "pvalue": 0.02},
        ]
        rows_b = [
            {"stable_id": "R-HSA-1", "pathway_name": "First", "fdr": 0.03, "pvalue": 0.01},
            {"stable_id": "R-HSA-3", "pathway_name": "Third", "fdr": 0.2, "pvalue": 0.001},
        ]
        top = _most_significantly_enriched_pathway(rows_a)
        shared = _significant_pathway_intersection(
            {"A": rows_a, "B": rows_b},
            fdr_threshold=0.05,
        )
        self.assertEqual(top["stable_id"], "R-HSA-1")
        self.assertEqual([row["stable_id"] for row in shared], ["R-HSA-1"])

    def test_general_replicate_reactome_solver_handles_best_top_and_intersection(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            frame = pd.DataFrame({
                "RefSeq ID": ["g1", "g2", "g3", "g4", "g5"],
                "Chronic Round1 S1": [0.01, 0.02, 0.5, 0.5, 0.5],
                "Chronic Round1 S2": [0.02, 0.01, 0.6, 0.6, 0.6],
                "Chronic Round2 S1": [0.5, 0.01, 0.02, 0.5, 0.5],
                "Chronic Round2 S2": [0.6, 0.02, 0.01, 0.6, 0.6],
                "Chronic Round3 S1": [0.5, 0.01, 0.5, 0.02, 0.5],
                "Chronic Round3 S2": [0.6, 0.02, 0.6, 0.01, 0.6],
            })
            with pd.ExcelWriter(root / "renamed_screen.xlsx") as writer:
                frame.to_excel(writer, sheet_name="MAGeCK P-values", index=False)

            def fake_reactome(identifiers):
                marker = next(iter(set(identifiers) - {"g2"}))
                fdr = {"g1": 0.03, "g3": 0.01, "g4": 0.02}[marker]
                return {
                    "engine": "fake Reactome ORA",
                    "analysis_token": f"token-{marker}",
                    "rows": [
                        {
                            "stable_id": "R-HSA-SHARED",
                            "pathway_name": "Shared pathway",
                            "fdr": fdr,
                            "pvalue": fdr / 2,
                            "entities_ratio": 0.5,
                        },
                        {
                            "stable_id": f"R-HSA-{marker.upper()}",
                            "pathway_name": f"Unique {marker}",
                            "fdr": 0.04,
                            "pvalue": 0.03,
                            "entities_ratio": 0.2,
                        },
                    ],
                }

            with patch(
                "Connect.agent.task_solver._reactome_ora_rows_for_identifiers",
                side_effect=fake_reactome,
            ):
                (root / "question.txt").write_text(
                    "How many pathways maintain significant enrichment (adjusted p-value < 0.05) "
                    "across all three rounds of chronic exposure?",
                    encoding="utf-8",
                )
                intersection = solve_task_bundle(root, solver_policy="strict_general_v1")
                (root / "question.txt").write_text(
                    "In chronic screen round 2, which pathway is the most significantly enriched pathway?",
                    encoding="utf-8",
                )
                top = solve_task_bundle(root, solver_policy="strict_general_v1")
                (root / "question.txt").write_text(
                    "Which condition showed the strongest evidence of pathway enrichment when using "
                    "the minimum p-value across replicates in over-representation analysis?",
                    encoding="utf-8",
                )
                strongest = solve_task_bundle(root, solver_policy="strict_general_v1")

        self.assertEqual(intersection["answer"], "1")
        self.assertEqual(
            intersection["method"],
            "replicate_reactome_significant_pathway_intersection",
        )
        self.assertEqual(top["answer"], "Shared pathway")
        self.assertEqual(top["method"], "replicate_reactome_most_significant_pathway")
        self.assertEqual(strongest["answer"], "Chronic Round 2")
        self.assertEqual(
            strongest["method"],
            "replicate_reactome_strongest_enrichment_condition",
        )
        self.assertNotEqual(intersection["status"], "unsupported")
        self.assertNotEqual(top["status"], "unsupported")
        self.assertNotEqual(strongest["status"], "unsupported")

    def test_immune_condition_percentage_uses_hierarchy_and_explicit_exclusion(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            data_dir = root / "data"
            data_dir.mkdir()
            (root / "question.txt").write_text(
                "What percentage of screening conditions, excluding no T cells control, "
                "showed significant enrichment (adjusted p-value < 0.05) of "
                "immune-relevant pathways?",
                encoding="utf-8",
            )
            frame = pd.DataFrame({
                "Gene": ["G1", "G2", "G3", "G4", "G5"],
                "Acute noTcells S1": [0.01, 0.5, 0.5, 0.5, 0.5],
                "Acute noTcells S2": [0.01, 0.5, 0.5, 0.5, 0.5],
                "Acute Tcells S1": [0.5, 0.01, 0.5, 0.5, 0.5],
                "Acute Tcells S2": [0.5, 0.01, 0.5, 0.5, 0.5],
                "Chronic Round1 S1": [0.5, 0.5, 0.01, 0.5, 0.5],
                "Chronic Round1 S2": [0.5, 0.5, 0.01, 0.5, 0.5],
                "Chronic Round2 S1": [0.5, 0.5, 0.5, 0.01, 0.5],
                "Chronic Round2 S2": [0.5, 0.5, 0.5, 0.01, 0.5],
                "Chronic Round3 S1": [0.5, 0.5, 0.5, 0.5, 0.01],
                "Chronic Round3 S2": [0.5, 0.5, 0.5, 0.5, 0.01],
            })
            with pd.ExcelWriter(data_dir / "screen.xlsx") as writer:
                frame.to_excel(writer, sheet_name="MAGeCK P-values", index=False)
            (data_dir / "ReactomePathways.gmt").write_text(
                "Immune System\tR-HSA-ROOT\tG1\tG2\n"
                "Immune child\tR-HSA-IMMUNE\tG1\tG2\n"
                "Other pathway\tR-HSA-OTHER\tG3\tG4\n",
                encoding="utf-8",
            )
            (data_dir / "ReactomePathwaysRelation.txt").write_text(
                "R-HSA-ROOT\tR-HSA-IMMUNE\n",
                encoding="utf-8",
            )

            def fake_local_ora(foreground, _background, _gene_sets):
                marker = next(iter(foreground))
                immune_fdr = 0.01 if marker == "G4" else 0.2
                return {
                    "engine": "fake local Reactome ORA",
                    "rows": [
                        {
                            "stable_id": "R-HSA-IMMUNE",
                            "pathway_name": "Immune child",
                            "fdr": immune_fdr,
                            "pvalue": immune_fdr / 2,
                        },
                        {
                            "stable_id": "R-HSA-OTHER",
                            "pathway_name": "Other pathway",
                            "fdr": 0.01,
                            "pvalue": 0.005,
                        },
                    ],
                    "analysis_token": "",
                }

            with patch(
                "Connect.agent.task_solver._local_reactome_ora_rows",
                side_effect=fake_local_ora,
            ):
                result = solve_task_bundle(root, solver_policy="strict_general_v1")

        self.assertEqual(result["answer"], "25%")
        self.assertEqual(
            result["method"],
            "replicate_reactome_immune_condition_percentage",
        )
        self.assertEqual(result["details"]["included_condition_count"], 4)
        self.assertEqual(result["details"]["immune_enriched_condition_count"], 1)
        self.assertEqual(result["details"]["immune_hierarchy"]["root_id"], "R-HSA-ROOT")
        self.assertFalse(any("denominator" in item.casefold() for item in result["limitations"]))


if __name__ == "__main__":
    unittest.main()
