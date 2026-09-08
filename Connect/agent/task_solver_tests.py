from __future__ import annotations

import tempfile
import unittest
import os
from pathlib import Path
from unittest.mock import patch

import pandas as pd

from Connect.agent.task_solver import solve_task_bundle, _read_custom_go_gmt_gene_sets
from Connect.agent.answer_verifier import compare_answers
from Connect.agent.task_understanding import find_task_instruction_files
from Connect.function.pca_variance import _duplicate_aware_sample_order


METHYLATION_ROWS = """GeneID,m6A,DEG
g1,m6A Hyper,Up
g2,m6A Hyper,Up
g3,m6A Hyper,Down
g4,m6A Hyper,no-DEGs
g5,m6A Hypo,Down
g6,m6A Hypo,no-DEGs
g7,m6A no sig,Up
g8,m6A no sig,Down
g9,m6A no sig,no-DEGs
g10,m6A no sig,no-DEGs
"""


MIRNA_ROWS = """miRNA,P_1,P_2,P_3,C_4,C_5,C_6
mir-1,10,11,9,1,2,1
mir-2,20,21,19,2,3,2
mir-3,5,6,4,5,6,4
mir-4,1,3,2,2,1,3
"""


class TaskSolverSimpleStatisticsTests(unittest.TestCase):
    def _solve(self, question: str, table_text: str):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        root = Path(temp.name)
        (root / "question.txt").write_text(question, encoding="utf-8")
        (root / "data.csv").write_text(table_text, encoding="utf-8")
        return solve_task_bundle(root)

    def _solve_strict(self, question: str, table_text: str):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        root = Path(temp.name)
        (root / "question.txt").write_text(question, encoding="utf-8")
        (root / "data.csv").write_text(table_text, encoding="utf-8")
        return solve_task_bundle(root, solver_policy="strict_general_v1")

    def test_methylation_hyper_up_percentage(self):
        result = self._solve(
            "What percent of hypermethylated genes (m6A = m6A Hyper) show increased expression (DEG = Up)?",
            METHYLATION_ROWS,
        )
        self.assertEqual(result["status"], "answered")
        self.assertEqual(result["answer"], "50.00%")
        self.assertEqual(result["details"]["hypermethylated_count"], 4)
        self.assertEqual(result["details"]["hypermethylated_and_up_count"], 2)

    def test_methylation_hyper_hypo_ratio_and_counts(self):
        ratio = self._solve(
            "What is the ratio of hypermethylated to hypomethylated genes among all differentially methylated genes?",
            METHYLATION_ROWS,
        )
        hyper = self._solve("How many genes show significant hypermethylation?", METHYLATION_ROWS)
        both = self._solve(
            "How many genes exhibit both m6A hypermethylation and increased expression?",
            METHYLATION_ROWS,
        )
        self.assertEqual(ratio["answer"], "2.00")
        self.assertEqual(hyper["answer"], "4")
        self.assertEqual(both["answer"], "2")

    def test_methylation_chi_square_statistic_and_scientific_pvalue(self):
        statistic = self._solve(
            "What is the chi-square statistic for a test of independence between m6A methylation status and differential gene expression status?",
            METHYLATION_ROWS,
        )
        pvalue = self._solve(
            "Perform a statistical test to examine the independence between m6A methylation status and differential expression status. What is the p-value? Report in scientific notation.",
            METHYLATION_ROWS,
        )
        self.assertEqual(statistic["status"], "answered")
        self.assertEqual(statistic["details"]["degrees_of_freedom"], 4)
        self.assertEqual(pvalue["status"], "answered")
        self.assertRegex(pvalue["answer"], r"^\d\.\d{6}e[+-]\d+$")
        assessment = pvalue["details"]["significance_assessment"]
        self.assertTrue(assessment["query_was_not_filtered"])
        self.assertAlmostEqual(assessment["actual_value"], float(pvalue["answer"]))

    def test_duplicate_gene_rows_are_aggregated_transparently(self):
        rows = """gene_id,m6A,DEG
g1,m6A Hyper,Up
g1,m6A Hyper,Up
g2,m6A Hyper,Down
g3,m6A Hypo,Down
"""
        result = self._solve_strict(
            "How many genes show significant hypermethylation?",
            rows,
        )
        self.assertEqual(result["status"], "answered_with_assumptions")
        self.assertEqual(result["answer"], "2")
        self.assertEqual(result["details"]["analysis_unit"], "unique gene_id")
        self.assertEqual(result["details"]["duplicate_identifier_rows"], 1)
        self.assertTrue(result["audit_manifest"]["assumptions"])

    def test_default_compatibility_preserves_historical_row_unit(self):
        rows = """gene_id,m6A,DEG
g1,m6A Hyper,Up
g1,m6A Hyper,Up
g2,m6A Hyper,Down
g3,m6A Hypo,Down
"""
        result = self._solve(
            "How many genes show significant hypermethylation?",
            rows,
        )
        self.assertEqual(result["status"], "answered")
        self.assertEqual(result["answer"], "3")
        self.assertEqual(result["details"]["analysis_unit"], "paired input row")
        self.assertEqual(result["solver_policy"], "restored_compatibility_v1")

    def test_unspecified_two_by_two_chi_square_uses_disclosed_default(self):
        rows = """gene_id,m6A,DEG
g1,m6A Hyper,Up
g2,m6A Hyper,Down
g3,m6A Hypo,Up
g4,m6A Hypo,Down
g5,m6A Hypo,Down
"""
        result = self._solve(
            "What is the chi-square statistic for a test of independence between m6A methylation status and differential expression status?",
            rows,
        )
        self.assertEqual(result["status"], "answered_with_assumptions")
        self.assertTrue(result["details"]["yates_correction"])
        self.assertTrue(result["audit_manifest"]["assumptions"])

    def test_worksheet_significance_uses_disclosed_default_when_omitted(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            (root / "question.txt").write_text(
                "Which immune cell type has the highest number of significantly differentially expressed genes?",
                encoding="utf-8",
            )
            with pd.ExcelWriter(root / "immune_results.xlsx") as writer:
                pd.DataFrame({
                    "gene": ["g1", "g2", "g3"],
                    "adjusted p-value": [0.001, 0.02, 0.2],
                }).to_excel(writer, sheet_name="Alpha", index=False)
                pd.DataFrame({
                    "gene": ["g1", "g2", "g3"],
                    "adjusted p-value": [0.01, 0.2, 0.3],
                }).to_excel(writer, sheet_name="Beta", index=False)
            result = solve_task_bundle(root)
        self.assertEqual(result["status"], "answered_with_assumptions")
        self.assertEqual(result["answer"], "Alpha")
        self.assertEqual(result["details"]["significance_rule"]["threshold"], 0.05)
        self.assertTrue(result["audit_manifest"]["assumptions"])

    def test_unrestricted_nonsignificant_pvalue_is_returned_with_warning(self):
        result = self._solve(
            "What is the adjusted p-value for ENO1?",
            "gene,adj.P.Val\nENO1,0.2\n",
        )
        self.assertEqual(result["status"], "answered")
        self.assertEqual(result["answer"], "0.2")
        assessment = result["details"]["significance_assessment"]
        self.assertTrue(assessment["outside_significant_range"])
        self.assertTrue(assessment["query_was_not_filtered"])
        self.assertEqual(assessment["actual_value"], 0.2)
        self.assertIn("outside the conventional significance range", result["evidence"])
        self.assertIn("0.2", result["evidence"])

    def test_unrestricted_ranking_keeps_nonsignificant_rows_and_reports_values(self):
        result = self._solve(
            "What are the top 2 most downregulated genes by statistical significance?",
            "gene,log2fc,pvalue,padj\nG1,-2.0,0.08,0.16\nG2,-1.0,0.20,0.30\n",
        )
        self.assertEqual(result["status"], "answered")
        self.assertEqual(result["answer"], "G1, G2")
        self.assertFalse(result["details"]["significance_range_was_explicit"])
        self.assertEqual(result["details"]["non_significant_rows_in_report"], 2)
        self.assertIn("without an implicit significance filter", result["evidence"])
        self.assertIn(
            "outside the conventional significance range",
            result["details"]["answer_text"],
        )

    def test_explicit_pvalue_range_remains_a_strict_filter(self):
        result = self._solve(
            "Return ENO1 only if its adjusted p-value < 0.05.",
            "gene,adj.P.Val\nENO1,0.2\n",
        )
        self.assertEqual(result["status"], "no_significant_result")
        self.assertEqual(result["answer"], "")
        assessment = result["details"]["significance_assessment"]
        self.assertTrue(assessment["range_was_explicitly_requested"])
        self.assertTrue(assessment["outside_requested_range"])
        self.assertEqual(assessment["actual_value"], 0.2)

    def test_unparameterized_mirna_workflow_is_not_routed(self):
        percentage = self._solve_strict(
            "What percentage of miRNAs show significant differential expression between patient and control groups before multiple testing correction?",
            MIRNA_ROWS,
        )
        count = self._solve_strict(
            "After log2 transformation and t-test, but before multiple testing correction, how many miRNAs show a significant difference between patients and controls?",
            MIRNA_ROWS,
        )
        self.assertEqual(percentage["status"], "unsupported")
        self.assertEqual(percentage["answer"], "")
        self.assertEqual(count["status"], "unsupported")
        self.assertEqual(count["answer"], "")

    def test_lowercase_adjective_is_not_misrouted_as_a_gene_symbol(self):
        result = self._solve(
            "In which tissue type do bad responders show the highest number of significantly "
            "differentially expressed (lfc>0.5 and basemean>10) genes compared to controls?",
            "gene,foldChange\nBAD,0.936932\nOTHER,0.2\n",
        )
        self.assertEqual(result["status"], "unsupported")
        self.assertEqual(result["answer"], "")
        self.assertNotEqual(result["method"], "schema_table_lookup_fold_change")

    def test_unparameterized_mirna_corrections_are_not_routed(self):
        ratio = self._solve_strict(
            "What is the ratio of significant (p <= 0.05) differentially expressed miRNAs between patient and control groups identified following Bonferroni correction compared to Benjamini-Yekutieli correction? Provide your answer as a ratio in the format Bonferroni:Benjamini-Yekutieli.",
            MIRNA_ROWS,
        )
        intersection = self._solve_strict(
            "How many miRNAs remain statistically significant (p <= 0.05) between patient and control groups after applying all three methods of multiple testing correction (Benjamini-Hochberg, Benjamini-Yekutieli, and Bonferroni)?",
            MIRNA_ROWS,
        )
        self.assertEqual(ratio["status"], "unsupported")
        self.assertEqual(ratio["answer"], "")
        self.assertEqual(intersection["status"], "unsupported")
        self.assertEqual(intersection["answer"], "")

    def test_simple_statistics_solvers_do_not_read_answer_keys(self):
        result = self._solve(
            "How many genes show significant hypermethylation?",
            METHYLATION_ROWS,
        )
        self.assertFalse(result["read_answer_keys"])

    def test_custom_go_gmt_reader_preserves_exact_user_resource(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            gmt = Path(temp_dir) / "GO_Biological_Process_2021.gmt"
            gmt.write_text(
                "negative regulation of epithelial cell proliferation (GO:0050680)\t\tCDKN1C\tCDKN2B\n",
                encoding="utf-8",
            )
            path, gene_sets = _read_custom_go_gmt_gene_sets([gmt])
            self.assertEqual(path, gmt)
            self.assertEqual(gene_sets["negative regulation of epithelial cell proliferation (GO:0050680)"], ["CDKN1C", "CDKN2B"])

    def test_result_cache_reuses_content_and_rebinds_current_files(self):
        with tempfile.TemporaryDirectory() as cache_dir, tempfile.TemporaryDirectory() as first_dir, tempfile.TemporaryDirectory() as second_dir:
            first_root = Path(first_dir)
            second_root = Path(second_dir)
            question = "How many genes show significant hypermethylation?"
            for root in (first_root, second_root):
                (root / "question.txt").write_text(question, encoding="utf-8")
                (root / "data.csv").write_text(METHYLATION_ROWS, encoding="utf-8")
            first_stat = (first_root / "data.csv").stat()
            os.utime(
                second_root / "data.csv",
                ns=(first_stat.st_atime_ns, first_stat.st_mtime_ns),
            )
            with patch.dict(os.environ, {"GENE2DISEASE_CACHE_DIR": cache_dir}):
                first = solve_task_bundle(first_root)
                second = solve_task_bundle(second_root)
                (second_root / "data.csv").write_text(
                    METHYLATION_ROWS + "g11,m6A Hyper,Down\n",
                    encoding="utf-8",
                )
                changed = solve_task_bundle(second_root)
            self.assertEqual(first["answer"], second["answer"])
            self.assertEqual(first["details"]["task_result_cache"], "computed")
            self.assertEqual(second["details"]["task_result_cache"], "disk_hit")
            self.assertEqual(second["files_used"], [str(second_root / "data.csv")])
            self.assertEqual(changed["details"]["task_result_cache"], "computed")
            self.assertEqual(changed["answer"], "5")

    def test_instruction_priority_is_deterministic(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            (root / "question.md").write_text("Markdown copy", encoding="utf-8")
            (root / "question.txt").write_text("Text copy", encoding="utf-8")
            (root / "task.json").write_text('{"question": "JSON copy"}', encoding="utf-8")
            (root / "answer.md").write_text("Must not be read", encoding="utf-8")
            names = [Path(path).name for path in find_task_instruction_files(root)]
            self.assertEqual(names[:3], ["question.txt", "question.md", "task.json"])
            self.assertNotIn("answer.md", names)

    def test_duplicate_sample_ids_map_to_underscore_mangled_columns(self):
        columns = ["id1", "id1_2", "id2"]
        order = ["id1", "id1", "id2"]
        self.assertEqual(_duplicate_aware_sample_order(columns, order), columns)

    def test_filename_selected_chromosome_workflow_is_not_routed(self):
        table = (
            "Pos,Chromosome,StartPosition,MethylationPercentage\n"
            "1_10,1,10,95\n"
            "1_10,1,10,50\n"
            "W_20,W,20,20\n"
        )
        lengths = "Chromosome,Length\n1,100\nW,50\n"
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            (root / "question.txt").write_text(
                "How many sites are removed when filtering sites that do not show >90% or <10% methylation in Zebra Finch?",
                encoding="utf-8",
            )
            (root / "ZF_AgeRelated_CpG_noMT_Final.csv").write_text(table, encoding="utf-8")
            (root / "ZF_Chromosome_Length.csv").write_text(lengths, encoding="utf-8")
            result = solve_task_bundle(root, solver_policy="strict_general_v1")
        self.assertEqual(result["status"], "unsupported")
        self.assertEqual(result["answer"], "")

    def test_filename_selected_chromosome_ratio_is_not_routed(self):
        table = (
            "Pos,Chromosome,StartPosition,MethylationPercentage\n"
            "1_10,1,10,95\n"
            "W_20,W,20,5\n"
        )
        lengths = "Chromosome,Length\n1,100\nW,50\n"
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            (root / "question.txt").write_text(
                "What is the ratio of filtered CpG density between chromosome W and chromosome 1 in the Zebra Finch genome?",
                encoding="utf-8",
            )
            (root / "ZF_AgeRelated_CpG_noMT_Final.csv").write_text(table, encoding="utf-8")
            (root / "ZF_Chromosome_Length.csv").write_text(lengths, encoding="utf-8")
            result = solve_task_bundle(root, solver_policy="strict_general_v1")
        self.assertEqual(result["status"], "unsupported")
        self.assertEqual(result["answer"], "")

    def test_answer_review_treats_thousands_separator_as_a_number(self):
        comparison = compare_answers("19159", "19,159")
        self.assertTrue(comparison["matched"])
        self.assertEqual(comparison["comparison"], "numeric")

    def test_answer_review_extracts_approximate_odds_ratio_from_prose(self):
        comparison = compare_answers("0.9907", "No significant interaction effect (OR≈1.0)")
        self.assertTrue(comparison["matched"])
        self.assertEqual(comparison["comparison"], "approximate_odds_ratio_in_text")

    def test_fixed_swarming_groups_are_not_routed(self):
        rows = (
            "Genotype,Area,Circularity\n"
            "Wildtype,100,0.1\nWildtype,100,0.1\n"
            "ΔlasR,25,0.4\nΔlasR,25,0.4\n"
        )
        result = self._solve_strict(
            "What is the percent reduction in mean colony area for the ΔlasR mutant compared to wildtype?",
            rows,
        )
        self.assertEqual(result["status"], "unsupported")
        self.assertEqual(result["answer"], "")

    def test_fixed_neun_groups_are_not_routed(self):
        rows = (
            "Sample,Hemispere,NeuN,Sex\n"
            "1,KD,10,M\n2,KD,12,F\n1,CTRL,8,M\n2,CTRL,10,F\n"
        )
        result = self._solve_strict(
            "What is the Cohen's d effect size for the difference in NeuN counts between KD and CTRL conditions?",
            rows,
        )
        self.assertEqual(result["status"], "unsupported")
        self.assertEqual(result["answer"], "")

    def test_dataset_layout_selected_workbook_workflow_is_not_routed(self):
        import pandas as pd

        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            data_dir = root / "data"
            variant_dir = data_dir / "CHIP_DP10_GQ20_PASS"
            variant_dir.mkdir(parents=True)
            (root / "question.txt").write_text(
                "How many CHIP variants remain after removing reference calls from the dataset?",
                encoding="utf-8",
            )
            metadata = pd.DataFrame({
                "Sample ID": ["1"], "Status": ["Father"], "Sex": ["M"],
                "BLM Mutation Status": ["Carrier"], "Age": [40], "Cancer": ["N"],
            })
            metadata.to_excel(data_dir / "230215_Trio_Status.xlsx", index=False)
            variants = pd.DataFrame({
                "Zygosity": ["Reference", "Heterozygous"],
                "Variant Allele Freq": [None, 0.2],
                "Gene Names": ["ASXL1", "NOTCH1"],
                "Sequence Ontology (Combined)": ["synonymous_variant", "missense_variant"],
                "Classification": ["Benign", "Benign"],
            })
            variants.to_excel(
                variant_dir / "230209_Exome_GRCh38_CHIP_1-P.xlsx",
                index=False,
                startrow=1,
            )
            result = solve_task_bundle(root, solver_policy="strict_general_v1")
        self.assertEqual(result["status"], "unsupported")
        self.assertEqual(result["answer"], "")

    def test_fixed_swarming_spline_semantics_are_not_routed(self):
        rows = (
            "StrainNumber,Ratio,Area,Circularity\n"
            "287_98,1:3,10,0.1\n287_98,1:3,11,0.1\n"
            "287_98,1:2,20,0.1\n287_98,1:2,21,0.1\n"
            "287_98,1:1,35,0.1\n287_98,1:1,36,0.1\n"
            "287_98,2:1,50,0.1\n287_98,2:1,49,0.1\n"
            "287_98,4:1,40,0.1\n287_98,4:1,41,0.1\n"
        )
        result = self._solve_strict(
            "At what frequency ratio of ΔrhlI:ΔlasI does the bacterial colony achieve its maximum area when predicted with a natural spline model?",
            rows,
        )
        self.assertEqual(result["status"], "unsupported")
        self.assertEqual(result["answer"], "")

    def test_fixed_vcf_sample_identity_is_not_routed(self):
        vcf = (
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr1\t1\t.\tA\tG\t.\t.\t.\n"
            "chr1\t2\t.\tA\tC\t.\t.\t.\n"
            "chr1\t3\t.\tA\tAT\t.\t.\t.\n"
            "chr1\t4\t.\tAT\tA\t.\t.\t.\n"
        )
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            (root / "variants.vcf").write_text(vcf, encoding="utf-8")
            (root / "question.txt").write_text(
                "What is the total number of indel mutations (insertions + deletions) in the MDR sample?",
                encoding="utf-8",
            )
            indel = solve_task_bundle(root, solver_policy="strict_general_v1")
            (root / "question.txt").write_text(
                "What is the Ts/Tv ratio for the MDR sample rounded to 2 decimal places?",
                encoding="utf-8",
            )
            ratio = solve_task_bundle(root, solver_policy="strict_general_v1")
        self.assertEqual(indel["status"], "unsupported")
        self.assertEqual(indel["answer"], "")
        self.assertEqual(ratio["status"], "unsupported")
        self.assertEqual(ratio["answer"], "")

    def test_collection_request_does_not_reactivate_inactive_adapter(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            (root / "question.txt").write_text(
                "How many miRNAs remain significant after all three methods: Benjamini-Hochberg, Benjamini-Yekutieli, and Bonferroni, between patient and control groups?",
                encoding="utf-8",
            )
            (root / "mirna.csv").write_text(MIRNA_ROWS, encoding="utf-8")
            result = solve_task_bundle(
                root,
                user_request="Report a ratio in the collection summary",
                solver_policy="strict_general_v1",
            )
        self.assertEqual(result["status"], "unsupported")
        self.assertEqual(result["method"], "no_matching_local_solver")
        self.assertEqual(result["answer"], "")


if __name__ == "__main__":
    unittest.main()
