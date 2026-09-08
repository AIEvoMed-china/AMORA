import os
import tempfile
import unittest

import numpy as np
import pandas as pd

from Connect.function.multiomics_gsea import (
    canonical_omics_type,
    combine_layer_gsea_results,
    map_ranked_features,
    omics_layers,
    pick_numeric_rank_column,
    read_identifier_mapping,
    run_metabolite_msea,
)


class MultiomicsGSEAHelperTests(unittest.TestCase):
    def test_layers_are_classified_without_collapsing_mixed_input(self):
        self.assertEqual(canonical_omics_type("RNA-seq"), "transcriptome")
        self.assertEqual(canonical_omics_type("Protein intensity"), "proteome")
        self.assertEqual(canonical_omics_type("metabolite"), "metabolome")
        self.assertEqual(
            omics_layers(["metabolome", "Transcriptome", "Proteome"]),
            ["transcriptome", "proteome", "metabolome"],
        )

    def test_rank_picker_prefers_signed_log2fc_over_positive_fisher_stat(self):
        data = pd.DataFrame({
            "stat": [4.0, 8.0, 12.0],
            "rank_score": [np.nan, np.nan, np.nan],
            "log2fc": [-1.5, 0.2, 2.0],
        })
        selected = pick_numeric_rank_column(
            data, ["signed_rank_score", "rank_score", "log2fc", "stat"]
        )
        self.assertEqual(selected, "log2fc")

    def test_mixed_mapping_table_maps_gene_and_metabolite_spaces_separately(self):
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "mapping.csv")
            pd.DataFrame([
                {"source_id": "ENSRNOG1", "canonical_id": "A2M", "mapping_type": "rat_gene"},
                {"source_id": "metab::x", "canonical_id": "KEGG_COMPOUND:C00031", "mapping_type": "metabolite"},
            ]).to_csv(path, index=False)
            self.assertEqual(read_identifier_mapping(path, "gene")["ensrnog1"], "A2M")
            self.assertEqual(read_identifier_mapping(path, "metabolite")["metab::x"], "C00031")

    def test_rank_mapping_collapses_duplicate_targets_by_absolute_rank(self):
        ranked = pd.DataFrame({
            "gene_name": ["a", "b", "c"],
            "log2fc": [0.5, -2.0, 1.0],
        })
        mapped, audit = map_ranked_features(ranked, {"a": "X", "b": "X", "c": "Y"})
        self.assertEqual(dict(zip(mapped.gene_name, mapped.log2fc)), {"Y": 1.0, "X": -2.0})
        self.assertEqual(audit["mapped_target_count"], 2)

    def test_layer_results_are_fisher_combined_by_kegg_pathway_id(self):
        combined = combine_layer_gsea_results({
            "transcriptome": [{"Term": "00010 Glycolysis", "NES": 1.5, "pval": 0.01, "fdr": 0.1, "hits": 4}],
            "proteome": [{"Term": "00010 Glycolysis", "NES": 1.2, "pval": 0.02, "fdr": 0.2, "hits": 3}],
            "metabolome": [{"Term": "rno00010 Glycolysis", "NES": -0.8, "pval": 0.03, "fdr": 0.3, "hits": 2}],
        })
        self.assertEqual(len(combined), 1)
        self.assertEqual(combined[0]["supporting_omics"], 3)
        self.assertEqual(combined[0]["direction_consistency"], "mixed")
        self.assertLess(combined[0]["pval"], 0.01)
        self.assertIn("metabolome_NES", combined[0])

    def test_zero_permutation_pvalues_use_add_one_floor(self):
        combined = combine_layer_gsea_results({
            "transcriptome": [{"Term": "00010 Glycolysis", "NES": 1.0, "pval": 0.0}],
            "proteome": [{"Term": "00010 Glycolysis", "NES": 1.0, "pval": 0.0}],
        }, permutation_num=19)
        self.assertGreater(combined[0]["pval"], 0.0)
        self.assertGreaterEqual(combined[0]["pval"], 0.01)

    def test_msea_uses_all_mapped_tested_compounds_as_background(self):
        statistics = pd.DataFrame({
            "gene_name": ["C00001", "C00002", "C00003", "C00004", "C00005", "C00006"],
            "log2fc": [2.0, 1.5, -2.2, 0.2, -0.1, 0.4],
            "padj": [0.01, 0.02, 0.03, 0.8, 0.9, 0.7],
        })
        pathways = {
            "00010 Up pathway": ["C00001", "C00002", "C00004"],
            "00020 Down pathway": ["C00003", "C00005"],
        }
        rows, audit = run_metabolite_msea(
            statistics, pathways, min_size=2, abs_rank_threshold=1.0,
        )
        self.assertEqual(audit["mapped_tested_compounds"], 6)
        self.assertEqual(audit["foreground_counts"], {"up": 2, "down": 1})
        self.assertTrue(all(row["background_N"] == 6 for row in rows))
        up = next(row for row in rows if row["Term"].startswith("00010") and row["direction"] == "up")
        down = next(row for row in rows if row["Term"].startswith("00020") and row["direction"] == "down")
        self.assertEqual(up["hit_genes"], ["C00001", "C00002"])
        self.assertEqual(down["hit_genes"], ["C00003"])
        self.assertGreater(up["NES"], 0)
        self.assertLess(down["NES"], 0)
        self.assertTrue(all(0 <= row["fdr"] <= 1 for row in rows))

    def test_msea_requires_real_significance_and_nonempty_foreground(self):
        missing = pd.DataFrame({"gene_name": ["C00001"], "log2fc": [2.0]})
        with self.assertRaisesRegex(ValueError, "missing required"):
            run_metabolite_msea(missing, {"00010": ["C00001"]}, min_size=1)

        nonsignificant = missing.assign(padj=0.9)
        with self.assertRaisesRegex(ValueError, "no foreground"):
            run_metabolite_msea(
                nonsignificant, {"00010": ["C00001"]}, min_size=1,
                significance_threshold=0.05,
            )


if __name__ == "__main__":
    unittest.main()
