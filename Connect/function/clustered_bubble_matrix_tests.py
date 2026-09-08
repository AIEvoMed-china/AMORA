import os
import tempfile
import unittest

import matplotlib.pyplot as plt
import pandas as pd

from Connect.function.vis import plot_multi_dataset_clustered_bubble_matrix


class ClusteredBubbleMatrixTests(unittest.TestCase):
    def _gene_table(self):
        rows = []
        for gene_index, gene in enumerate(('G1', 'G2', 'G3', 'G4')):
            for dataset_index, dataset in enumerate(('A', 'B', 'C', 'D')):
                pvalue = (0.001, 0.02, 0.05, 0.20)[dataset_index]
                rows.append({
                    'feature_name': gene,
                    'dataset_label': dataset,
                    'log2fc': (1 if gene_index % 2 == 0 else -1) * (dataset_index + 1) / 2,
                    'pvalue': pvalue,
                    'omics_type': 'transcriptome' if dataset_index < 2 else 'proteome',
                })
        return pd.DataFrame(rows)

    def test_raw_p_strict_operator_and_audit_tables(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            output_path = os.path.join(tmpdir, 'gene_matrix.png')
            fig = plot_multi_dataset_clustered_bubble_matrix(
                self._gene_table(),
                output_path=output_path,
                label_col='feature_name',
                dataset_col='dataset_label',
                effect_col='log2fc',
                significance_col='pvalue',
                significant_col=None,
                dataset_order=['A', 'B', 'C', 'D'],
                significance_threshold=0.05,
                significance_operator='<',
                top_n=4,
                cluster_rows=True,
            )
            try:
                self.assertTrue(os.path.isfile(output_path))
                audit = fig._clustered_bubble_long_table
                exact_boundary = audit[audit['significance'] == 0.05]
                self.assertFalse(exact_boundary['is_significant'].any())
                manifest = fig._clustered_bubble_render_manifest.iloc[0]
                self.assertEqual(int(manifest['dataset_count']), 4)
                self.assertTrue(bool(manifest['row_clustering_applied']))
                self.assertEqual(manifest['significance_operator'], '<')
                self.assertEqual(len(fig._clustered_bubble_row_order), 4)
                self.assertEqual(
                    fig._clustered_bubble_effect_matrix.columns.tolist(),
                    ['label', 'A', 'B', 'C', 'D'],
                )
            finally:
                plt.close(fig)

    def test_pathway_defaults_infer_nes_and_fdr(self):
        rows = []
        for pathway in ('Cell cycle', 'Apoptosis', 'DNA repair'):
            for index, dataset in enumerate(('A', 'B', 'C', 'D')):
                rows.append({
                    'mechanism_name': pathway,
                    'dataset_label': dataset,
                    'NES': (-1 if index % 2 else 1) * (1.5 + index / 10),
                    'padj': 0.01 * (index + 1),
                    'is_significant': True,
                })
        fig = plot_multi_dataset_clustered_bubble_matrix(
            pd.DataFrame(rows), dataset_order=['A', 'B', 'C', 'D'], top_n=3
        )
        try:
            manifest = fig._clustered_bubble_render_manifest.iloc[0]
            self.assertEqual(manifest['effect_col'], 'NES')
            self.assertEqual(manifest['significance_col'], 'padj')
            self.assertEqual(int(manifest['displayed_entities']), 3)
        finally:
            plt.close(fig)

    def test_nullable_pathway_columns_with_missing_dataset_cells(self):
        table = pd.DataFrame([
            {'mechanism_name': 'Cell cycle', 'dataset_label': 'A', 'NES': 2.0, 'padj': 0.01, 'is_significant': 'True'},
            {'mechanism_name': 'Cell cycle', 'dataset_label': 'B', 'NES': 1.5, 'padj': 0.02, 'is_significant': 'True'},
            {'mechanism_name': 'Apoptosis', 'dataset_label': 'A', 'NES': -1.8, 'padj': 0.03, 'is_significant': 'True'},
            {'mechanism_name': 'Apoptosis', 'dataset_label': 'C', 'NES': -1.2, 'padj': 0.04, 'is_significant': 'True'},
        ]).convert_dtypes()

        fig = plot_multi_dataset_clustered_bubble_matrix(
            table,
            label_col='mechanism_name',
            dataset_col='dataset_label',
            effect_col='NES',
            significance_col='padj',
            significant_col='is_significant',
            dataset_order=['A', 'B', 'C', 'D'],
            top_n=2,
        )
        try:
            manifest = fig._clustered_bubble_render_manifest.iloc[0]
            self.assertEqual(int(manifest['displayed_entities']), 2)
            self.assertEqual(int(manifest['dataset_count']), 4)
            matrix = fig._clustered_bubble_effect_matrix
            self.assertTrue(matrix[['B', 'C', 'D']].isna().any().any())
        finally:
            plt.close(fig)

    def test_mean_abs_effect_selection_matches_heatmap_feature_choice(self):
        rows = []
        for gene, effect, padj in (
            ('FDR_STRONG_SMALL_EFFECT', 0.2, 1e-12),
            ('LARGE_EFFECT', 3.0, 0.01),
        ):
            for dataset in ('A', 'B', 'C'):
                rows.append({
                    'feature_name': gene,
                    'dataset_label': dataset,
                    'log2fc': effect,
                    'padj': padj,
                    'is_significant': True,
                    'omics_type': 'transcriptome',
                })

        fig = plot_multi_dataset_clustered_bubble_matrix(
            pd.DataFrame(rows),
            significance_col='padj',
            significant_col='is_significant',
            dataset_order=['A', 'B', 'C'],
            top_n=1,
            selection_strategy='mean_abs_effect',
            show_annotation=False,
        )
        try:
            matrix = fig._clustered_bubble_effect_matrix
            self.assertEqual(matrix['label'].tolist(), ['LARGE_EFFECT'])
            manifest = fig._clustered_bubble_render_manifest.iloc[0]
            self.assertEqual(manifest['selection_strategy'], 'mean_abs_effect')
            self.assertFalse(bool(manifest['annotation_track_shown']))
        finally:
            plt.close(fig)

    def test_sixty_row_matrix_uses_readable_label_layout(self):
        rows = []
        for index in range(60):
            for dataset_index, dataset in enumerate(('A', 'B', 'C')):
                rows.append({
                    'feature_name': f'GENE_{index:02d}',
                    'dataset_label': dataset,
                    'log2fc': ((index % 9) - 4) + dataset_index / 10,
                    'padj': 0.01,
                    'is_significant': True,
                })
        fig = plot_multi_dataset_clustered_bubble_matrix(
            pd.DataFrame(rows),
            significance_col='padj',
            significant_col='is_significant',
            dataset_order=['A', 'B', 'C'],
            top_n=60,
            selection_strategy='mean_abs_effect',
        )
        try:
            manifest = fig._clustered_bubble_render_manifest.iloc[0]
            self.assertEqual(int(manifest['displayed_entities']), 60)
            self.assertGreaterEqual(float(manifest['row_label_fontsize']), 7.0)
            self.assertGreaterEqual(float(manifest['row_pitch_inches']), 0.33)
        finally:
            plt.close(fig)


if __name__ == '__main__':
    unittest.main()
