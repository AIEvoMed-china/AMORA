import unittest

import pandas as pd
import matplotlib.pyplot as plt

from Connect.function.multiomics_result_analysis import (
    build_feature_result_analysis,
    build_pathway_result_analysis,
)
from Connect.function.vis import plot_omics_correlation


class MultiomicsResultAnalysisTests(unittest.TestCase):
    def test_gene_name_column_is_used_as_feature_identity(self):
        table = pd.DataFrame({
            'gene_name': ['A', 'B'],
            'log2fc': [1.0, -1.0],
            'pvalue': [0.01, 0.02],
            'padj': [0.03, 0.04],
        })
        result = build_feature_result_analysis({
            'transcriptome': table,
            'proteome': table,
        })
        stats = result['pairwise_statistics'].iloc[0]
        self.assertEqual(stats['shared_tested_universe'], 2)
        self.assertEqual(set(result['four_state_matrix']['feature_key']), {'A', 'B'})

    def test_feature_result_analysis_has_formal_tests_and_four_states(self):
        def table(effects, padj):
            return pd.DataFrame({
                'feature_id': ['A', 'B', 'C', 'D'],
                'log2fc': effects,
                'pvalue': [0.001, 0.002, 0.3, 0.5],
                'padj': padj,
                'analysis_scope': 'independent_per_omics',
            }).set_index('feature_id', drop=False)

        result = build_feature_result_analysis({
            'transcriptome': table([2.0, -2.0, 0.2, 0.1], [0.01, 0.02, 0.4, 0.7]),
            'proteome': table([1.5, -1.2, -0.1, 0.2], [0.02, 0.03, 0.6, 0.8]),
            'metabolome': table([1.3, 1.1, 0.2, -0.2], [0.03, 0.04, 0.7, 0.9]),
        })
        self.assertEqual(len(result['pairwise_statistics']), 3)
        self.assertEqual(set(result['formal_tests']['test_family']), {
            'fisher_candidate_overlap',
            'spearman_effect_concordance',
            'binomial_direction_concordance',
        })
        self.assertTrue(result['formal_tests']['global_cross_omics_fdr'].notna().any())
        states = result['four_state_matrix'].set_index('feature_key')
        self.assertEqual(states.loc['A', 'transcriptome_state'], 'up')
        self.assertEqual(
            states.loc['A', 'transcriptome_four_state'], 'up_significant'
        )
        self.assertEqual(states.loc['B', 'proteome_state'], 'down')
        self.assertEqual(states.loc['B', 'metabolome_state'], 'missing')
        self.assertEqual(states.loc['METABOLITE::B', 'metabolome_state'], 'up')
        self.assertEqual(states.loc['METABOLITE::C', 'metabolome_state'], 'no_change')
        self.assertEqual(
            states.loc['METABOLITE::C', 'metabolome_four_state'],
            'up_nonsignificant',
        )
        self.assertIn('spearman_rho', result['pairwise_statistics'].columns)
        metabolome_pairs = result['pairwise_statistics'][
            result['pairwise_statistics']['omics_pair'].str.contains('metabolome')
        ]
        self.assertEqual(
            set(metabolome_pairs['comparison_status']),
            {'not_tested_incompatible_id_space'},
        )
        self.assertIn('mapping_information_loss_x', result['pairwise_statistics'].columns)

    def test_pathway_result_analysis_combines_pvalues_and_keeps_msea_separate(self):
        layers = {
            'transcriptome': [
                {'Term': '00010 Glycolysis', 'NES': 1.4, 'pval': 0.01, 'fdr': 0.02, 'details': ['A', 'B']},
                {'Term': '00020 Citrate cycle', 'NES': -1.2, 'pval': 0.04, 'fdr': 0.08, 'details': ['C']},
            ],
            'proteome': [
                {'Term': '00010 Glycolysis', 'NES': 1.1, 'pval': 0.02, 'fdr': 0.03, 'details': ['A', 'D']},
            ],
            'metabolome': [
                {'Term': 'rno00010 Glycolysis', 'NES': 0.9, 'pval': 0.03, 'fdr': 0.04, 'details': ['C00031']},
            ],
        }
        msea = [{
            'Term': 'rno00010 Glycolysis', 'NES': 1.0, 'pval': 0.02,
            'fdr': 0.03, 'hit_genes': ['C00031'], 'analysis_method': 'msea',
        }]
        result = build_pathway_result_analysis(layers, msea_results=msea, fdr_threshold=0.05)
        combined = result['pathway_combined_tests'].set_index('pathway_key')
        self.assertEqual(combined.loc['00010', 'supporting_omics'], 3)
        self.assertIn('stouffer_pvalue', combined.columns)
        self.assertIn('fisher_fdr', combined.columns)
        self.assertIn('binomial_direction_fdr', combined.columns)
        self.assertIn(
            'metabolome_msea',
            set(result['pathway_long_results']['omics_type']),
        )
        self.assertEqual(len(result['pathway_overlap_tests']), 3)
        self.assertEqual(
            set(result['pathway_set_sizes']['omics_type']),
            {'transcriptome', 'proteome', 'metabolome', 'metabolome_msea'},
        )
        self.assertNotIn(
            'metabolome_msea',
            set(result['pathway_omics_enrichment_matrix'].loc[
                result['pathway_omics_enrichment_matrix']['layer'] == 'combined',
                'layer',
            ]),
        )

    def test_pathway_result_analysis_accepts_exported_gsea_column_names(self):
        result = build_pathway_result_analysis({
            'GSE31210': [{
                'Term': 'hsa00010 Glycolysis', 'NES': 1.5,
                'p-value': 0.01, 'FDR q-val': 0.02,
            }],
            'CPTAC_pro': [{
                'Term': 'hsa00010 Glycolysis', 'NES': -1.2,
                'p-value': 0.03, 'FDR q-val': 0.04,
            }],
        }, fdr_threshold=0.05)

        self.assertEqual(
            result['pathway_set_sizes'].set_index('omics_type')['set_size'].to_dict(),
            {'CPTAC_pro': 1, 'GSE31210': 1},
        )
        intersections = result['pathway_overlap_intersections']
        self.assertEqual(intersections.loc[0, 'intersection_size'], 1)
        self.assertEqual(
            set(intersections.loc[0, 'signature'].split(';')),
            {'GSE31210', 'CPTAC_pro'},
        )

    def test_existing_omics_correlation_plot_can_display_spearman(self):
        pairs = pd.DataFrame({
            'feature_key': ['A', 'B', 'C'],
            'omics_pair': ['transcriptome vs proteome'] * 3,
            'omics_x': ['transcriptome'] * 3,
            'omics_y': ['proteome'] * 3,
            'log2fc_x': [1.0, 2.0, 3.0],
            'log2fc_y': [2.0, 4.0, 8.0],
            'direction_pair': ['same_up'] * 3,
        })
        figure = plot_omics_correlation(
            pairs, correlation_method='spearman', show_labels=False
        )
        summary = figure._omics_correlation_summary
        self.assertEqual(summary.loc[0, 'correlation_method'], 'spearman')
        self.assertAlmostEqual(summary.loc[0, 'spearman_rho'], 1.0)
        plt.close(figure)


if __name__ == '__main__':
    unittest.main()
