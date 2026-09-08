import os
import tempfile
import unittest

import matplotlib.pyplot as plt
import pandas as pd

from Connect.function.multiomics import (
    assign_multiomics_dataset_axes,
    build_multiomics_feature_intersection_tables,
    build_multiomics_pathway_result_intersection_tables,
    integrate_multiomics_result_files,
    read_omics_result_table,
    standardize_omics_result_table,
)
from Connect.function.vis import plot_multiomics_evidence_heatmap


def _feature_row(source_file, feature, effect, *, candidate=True, omics='transcriptome', comparison=''):
    return {
        'source_file': source_file,
        'source_table': os.path.splitext(os.path.basename(source_file))[0],
        'comparison': comparison,
        'omics_type': omics,
        'feature_key': feature,
        'feature_name': feature,
        'log2fc': effect,
        'pvalue': 0.01 if candidate else 0.5,
        'padj': 0.02 if candidate else 0.6,
        'direction': 'up' if effect > 0 else 'down' if effect < 0 else 'unchanged_or_unknown',
        'is_candidate': candidate,
        'is_significant': candidate,
        'evidence_score': 20.0 if candidate else 0.0,
    }


class MultiomicsIntersectionTests(unittest.TestCase):
    def test_strict_less_than_does_not_include_boundary_pvalue(self):
        frame = pd.DataFrame({
            'gene_name': ['BELOW', 'BOUNDARY'],
            'log2fc': [1.0, -1.0],
            'pvalue': [0.049, 0.05],
        })

        strict = standardize_omics_result_table(
            'result.csv', df=frame, pvalue_threshold=0.05,
            log2fc_threshold=0.0, significance_col='pvalue',
            significance_operator='<',
        ).set_index('feature_key')
        inclusive = standardize_omics_result_table(
            'result.csv', df=frame, pvalue_threshold=0.05,
            log2fc_threshold=0.0, significance_col='pvalue',
            significance_operator='<=',
        ).set_index('feature_key')

        self.assertTrue(strict.loc['BELOW', 'is_significant'])
        self.assertFalse(strict.loc['BOUNDARY', 'is_significant'])
        self.assertTrue(inclusive.loc['BOUNDARY', 'is_significant'])
        self.assertEqual(strict.loc['BELOW', 'candidate_rule'], 'pvalue<0.05;abs_log2fc>=0')

    def test_wide_differential_result_reader_skips_sample_columns(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, 'wide_result.csv')
            pd.DataFrame({
                'gene_name': ['G1', 'G2'],
                'pvalue': [0.01, 0.20],
                'padj': [0.02, 0.30],
                'log2fc': [1.0, -1.0],
                **{f'sample_{index}': [index, index + 1] for index in range(25)},
            }).to_csv(path, index=False)

            loaded = read_omics_result_table(path)

            self.assertEqual(
                set(loaded.columns), {'gene_name', 'pvalue', 'padj', 'log2fc'}
            )

    def test_explicit_raw_p_significance_does_not_silently_use_padj(self):
        frame = pd.DataFrame({
            'gene_name': ['RAW_P_ONLY', 'PADJ_ONLY'],
            'log2fc': [1.0, -1.0],
            'pvalue': [0.01, 0.20],
            'padj': [0.20, 0.01],
        })

        raw_p = standardize_omics_result_table(
            'result.csv',
            df=frame,
            pvalue_threshold=0.05,
            log2fc_threshold=0.0,
            significance_col='pvalue',
        ).set_index('feature_key')
        adjusted = standardize_omics_result_table(
            'result.csv',
            df=frame,
            pvalue_threshold=0.05,
            log2fc_threshold=0.0,
            significance_col='padj',
        ).set_index('feature_key')

        self.assertTrue(raw_p.loc['RAW_P_ONLY', 'is_significant'])
        self.assertFalse(raw_p.loc['PADJ_ONLY', 'is_significant'])
        self.assertFalse(adjusted.loc['RAW_P_ONLY', 'is_significant'])
        self.assertTrue(adjusted.loc['PADJ_ONLY', 'is_significant'])
        self.assertEqual(raw_p.loc['RAW_P_ONLY', 'significance_col'], 'pvalue')

    def test_strict_intersection_keeps_same_omics_datasets_separate(self):
        rows = [
            _feature_row('rna_a.csv', 'G1', 1.5),
            _feature_row('rna_a.csv', 'G2', 2.0),
            _feature_row('rna_b.csv', 'G1', -1.2),
        ]
        standardized = assign_multiomics_dataset_axes(
            pd.DataFrame(rows),
            {'rna_a.csv': 'Cohort A', 'rna_b.csv': 'Cohort B'},
        )
        matrix, selection, members = build_multiomics_feature_intersection_tables(
            standardized,
            intersection_mode='all',
            intersection_basis='candidate',
        )

        self.assertEqual(matrix['feature_key'].tolist(), ['G1'])
        self.assertEqual(float(matrix.loc[0, 'Cohort A_log2fc']), 1.5)
        self.assertEqual(float(matrix.loc[0, 'Cohort B_log2fc']), -1.2)
        self.assertEqual(matrix.loc[0, 'direction_consistency'], 'mixed_direction')
        selected = selection.set_index('feature_key')['selected'].to_dict()
        self.assertEqual(selected, {'G1': True, 'G2': False})
        self.assertEqual(set(members['dataset_label']), {'Cohort A', 'Cohort B'})

    def test_at_least_k_and_comparison_axes_are_auditable(self):
        rows = [
            _feature_row('same.csv', 'G1', 1.0, comparison='A vs C'),
            _feature_row('same.csv', 'G1', 0.8, comparison='B vs C'),
            _feature_row('third.csv', 'G2', -1.1),
            _feature_row('same.csv', 'G2', -0.7, comparison='A vs C'),
        ]
        standardized = assign_multiomics_dataset_axes(pd.DataFrame(rows))
        matrix, selection, _ = build_multiomics_feature_intersection_tables(
            standardized,
            intersection_mode='at_least_k',
            intersection_basis='candidate',
            min_support_count=2,
        )

        self.assertEqual(set(matrix['feature_key']), {'G1', 'G2'})
        self.assertIn('same | A vs C_log2fc', matrix.columns)
        self.assertIn('same | B vs C_log2fc', matrix.columns)
        support = selection.set_index('feature_key')['dataset_support_count'].to_dict()
        self.assertEqual(support, {'G1': 2, 'G2': 2})

    def test_pathway_intersection_prefers_signed_gsea_nes(self):
        first = pd.DataFrame({
            'Term': ['00010 Glycolysis', '00020 Citrate cycle'],
            'NES': [1.4, -1.1],
            'FDR': [0.01, 0.02],
        })
        second = pd.DataFrame({
            'Term': ['rno00010 Glycolysis'],
            'NES': [-1.2],
            'FDR': [0.03],
        })
        matrix, selection, _ = build_multiomics_pathway_result_intersection_tables(
            [('first.csv', first), ('second.csv', second)],
            dataset_label_by_file={'first.csv': 'RNA', 'second.csv': 'Protein'},
            intersection_mode='all',
            intersection_basis='significant',
        )

        self.assertEqual(matrix['mechanism_id'].tolist(), ['kegg:00010'])
        self.assertEqual(float(matrix.loc[0, 'RNA_NES']), 1.4)
        self.assertEqual(float(matrix.loc[0, 'Protein_NES']), -1.2)
        self.assertEqual(matrix.loc[0, 'direction_source'], 'GSEA_NES')
        self.assertFalse(selection.set_index('mechanism_id').loc['kegg:00020', 'selected'])

        figure = plot_multiomics_evidence_heatmap(matrix, show_values=True)
        self.assertEqual(
            figure._multiomics_evidence_heatmap_matrix.attrs['value_label'],
            'GSEA NES',
        )
        self.assertEqual(
            figure._multiomics_evidence_heatmap_matrix.attrs['row_label'],
            'Intersecting pathway',
        )
        plt.close(figure)

    def test_integration_writes_intersection_matrix_and_audits(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            first_path = os.path.join(tmpdir, 'first.csv')
            second_path = os.path.join(tmpdir, 'second.csv')
            output_dir = os.path.join(tmpdir, 'out')
            pd.DataFrame({
                'gene_name': ['G1', 'G2'],
                'log2fc': [1.5, 2.0],
                'padj': [0.01, 0.02],
                'pathway': ['00010 Glycolysis', '00020 Citrate cycle'],
            }).to_csv(first_path, index=False)
            pd.DataFrame({
                'gene_name': ['G1', 'G3'],
                'log2fc': [-1.3, 1.8],
                'padj': [0.03, 0.01],
                'pathway': ['00010 Glycolysis', '00030 Pentose phosphate'],
            }).to_csv(second_path, index=False)

            result = integrate_multiomics_result_files(
                [first_path, second_path],
                output_dir,
                omics_type_by_file={first_path: 'transcriptome', second_path: 'proteome'},
                dataset_label_by_file={first_path: 'RNA', second_path: 'Protein'},
                intersection_mode='all',
                intersection_basis='candidate',
                species='Rat',
            )

            files = result['files']
            for key in (
                'intersection_evidence_matrix',
                'intersection_feature_selection',
                'intersection_feature_members',
                'intersection_pathway_matrix',
                'intersection_pathway_selection',
                'intersection_pathway_members',
            ):
                self.assertTrue(os.path.isfile(files[key]), key)
            feature_matrix = pd.read_csv(files['intersection_evidence_matrix'])
            self.assertEqual(feature_matrix['feature_key'].tolist(), ['G1'])
            self.assertEqual(
                set(['RNA_log2fc', 'Protein_log2fc']).issubset(feature_matrix.columns),
                True,
            )
            pathway_matrix = pd.read_csv(files['intersection_pathway_matrix'])
            self.assertEqual(pathway_matrix['mechanism_id'].tolist(), ['kegg:00010'])
            standardized = pd.read_csv(files['standardized_results'])
            self.assertEqual(set(standardized['dataset_label']), {'RNA', 'Protein'})

    def test_row_clustered_intersection_heatmap_preserves_dataset_order_and_dendrogram(self):
        matrix = pd.DataFrame({
            'representative_feature': ['G1', 'G2', 'G3', 'G4'],
            'intersection_mode': ['all'] * 4,
            'dataset_support_count': [3] * 4,
            'CPTAC_Trans_log2fc': [2.0, -1.0, 0.5, -2.0],
            'GSE50081_log2fc': [1.5, -0.8, -0.4, -1.7],
            'GSE31210_log2fc': [1.0, -1.2, 0.7, -1.4],
        })

        figure = plot_multiomics_evidence_heatmap(
            matrix,
            top_n=100,
            omics_layers=['CPTAC_Trans', 'GSE50081', 'GSE31210'],
            cluster_rows=True,
        )

        plotted = figure._multiomics_evidence_heatmap_matrix
        self.assertEqual(
            plotted.columns.tolist(),
            ['CPTAC_Trans', 'GSE50081', 'GSE31210'],
        )
        manifest = figure._multiomics_evidence_heatmap_render_manifest.iloc[0]
        self.assertTrue(manifest['row_clustering_applied'])
        self.assertEqual(manifest['cluster_method'], 'average')
        self.assertEqual(manifest['cluster_metric'], 'euclidean')
        self.assertEqual(
            len(figure._multiomics_evidence_heatmap_row_order), 4
        )
        self.assertGreaterEqual(len(figure.axes), 3)
        plt.close(figure)

    def test_large_row_clustered_heatmap_uses_matched_adaptive_ticks(self):
        row_count = 1103
        matrix = pd.DataFrame({
            'representative_feature': [f'G{index:04d}' for index in range(row_count)],
            'intersection_mode': ['all'] * row_count,
            'dataset_support_count': [3] * row_count,
            'CPTAC_Trans_log2fc': [((index % 17) - 8) / 2 for index in range(row_count)],
            'GSE50081_log2fc': [((index % 13) - 6) / 2 for index in range(row_count)],
            'GSE31210_log2fc': [((index % 11) - 5) / 2 for index in range(row_count)],
        })

        figure = plot_multiomics_evidence_heatmap(
            matrix,
            top_n=10000,
            omics_layers=['CPTAC_Trans', 'GSE50081', 'GSE31210'],
            cluster_rows=True,
        )
        try:
            manifest = figure._multiomics_evidence_heatmap_render_manifest.iloc[0]
            self.assertEqual(int(manifest['displayed_rows']), row_count)
            self.assertEqual(int(manifest['visible_row_label_count']), 0)
            self.assertFalse(bool(manifest['row_labels_shown']))
            self.assertEqual(float(manifest['cell_linewidth']), 0.0)
        finally:
            plt.close(figure)

    def test_short_row_clustered_heatmap_keeps_labels_and_cell_borders(self):
        matrix = pd.DataFrame({
            'representative_feature': ['G1', 'G2', 'G3'],
            'intersection_mode': ['all'] * 3,
            'dataset_support_count': [3] * 3,
            'A_log2fc': [1.0, -2.0, 0.5],
            'B_log2fc': [1.5, -1.0, 0.2],
            'C_log2fc': [0.7, -1.5, -0.3],
        })

        figure = plot_multiomics_evidence_heatmap(
            matrix,
            top_n=80,
            omics_layers=['A', 'B', 'C'],
            cluster_rows=True,
        )
        try:
            manifest = figure._multiomics_evidence_heatmap_render_manifest.iloc[0]
            self.assertEqual(int(manifest['visible_row_label_count']), 3)
            self.assertTrue(bool(manifest['row_labels_shown']))
            self.assertGreater(float(manifest['cell_linewidth']), 0.0)
            self.assertEqual(manifest['row_label_layout'], 'dedicated_gutter')
            self.assertGreaterEqual(
                float(manifest['row_label_left']),
                float(manifest['dendrogram_right']),
            )
            self.assertGreaterEqual(
                float(manifest['heatmap_left']),
                float(manifest['row_label_right']),
            )
            label_axis = figure._multiomics_evidence_heatmap_row_label_axis
            self.assertIsNotNone(label_axis)
            self.assertEqual(len(label_axis.texts), 3)
            self.assertTrue(all(text.get_clip_on() for text in label_axis.texts))
        finally:
            plt.close(figure)

    def test_long_pathway_labels_are_isolated_from_row_dendrogram(self):
        matrix = pd.DataFrame({
            'mechanism_name': [
                'KEGG cytokine-cytokine receptor interaction',
                'KEGG antigen processing and presentation',
                'KEGG primary immunodeficiency signaling pathway',
                'KEGG natural killer cell mediated cytotoxicity',
            ],
            'pathway_type': ['KEGG'] * 4,
            'intersection_mode': ['all'] * 4,
            'dataset_support_count': [3] * 4,
            'A_NES': [1.8, -1.4, 0.7, -0.6],
            'B_NES': [1.2, -0.9, 1.1, -1.3],
            'C_NES': [0.8, -1.8, 0.4, -0.7],
        })

        figure = plot_multiomics_evidence_heatmap(
            matrix,
            feature_col='mechanism_name',
            label_col='mechanism_name',
            top_n=20,
            omics_layers=['A', 'B', 'C'],
            value_suffix='_NES',
            cluster_rows=True,
            max_label_length=42,
        )
        try:
            manifest = figure._multiomics_evidence_heatmap_render_manifest.iloc[0]
            self.assertEqual(manifest['row_label_layout'], 'dedicated_gutter')
            self.assertGreater(
                float(manifest['row_label_left']),
                float(manifest['dendrogram_right']),
            )
            self.assertGreater(
                float(manifest['heatmap_left']),
                float(manifest['row_label_right']),
            )
        finally:
            plt.close(figure)

    def test_duplicate_feature_prefers_smallest_selected_significance_value(self):
        records = pd.DataFrame([
            {
                **_feature_row('a.csv', 'G1', 4.0),
                'dataset_label': 'A', 'dataset_id': 'dataset_1',
                'significance_value': 0.04, 'padj': 0.04,
                'evidence_score': 100.0,
            },
            {
                **_feature_row('a.csv', 'G1', 1.0),
                'dataset_label': 'A', 'dataset_id': 'dataset_1',
                'significance_value': 0.01, 'padj': 0.01,
                'evidence_score': 20.0,
            },
            {
                **_feature_row('b.csv', 'G1', -1.0),
                'dataset_label': 'B', 'dataset_id': 'dataset_2',
                'significance_value': 0.02, 'padj': 0.02,
            },
        ])

        _, _, members = build_multiomics_feature_intersection_tables(
            records,
            intersection_mode='all',
            intersection_basis='significant',
            dataset_universe=['A', 'B'],
        )

        selected = members[
            (members['feature_key'] == 'G1') & (members['dataset_label'] == 'A')
        ].iloc[0]
        self.assertAlmostEqual(float(selected['padj']), 0.01)
        self.assertAlmostEqual(float(selected['log2fc']), 1.0)

    def test_direct_gsea_integration_uses_dataset_labels_for_pathway_upset(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            paths = []
            labels = ['GSE31210', 'GSE10799', 'CPTAC_pro', 'CPTAC_Trans']
            for index, label in enumerate(labels):
                folder = os.path.join(tmpdir, label, 'Pathway_Analysis')
                os.makedirs(folder)
                path = os.path.join(folder, 'kegg_gsea_result_data.csv')
                pd.DataFrame({
                    'Term': ['hsa00010 Glycolysis', f'hsa000{20 + index} Unique'],
                    'NES': [1.5 if index % 2 == 0 else -1.2, 0.8],
                    'p-value': [0.01, 0.20],
                    'FDR q-val': [0.02, 0.30],
                }).to_csv(path, index=False)
                paths.append(path)
            label_map = dict(zip(paths, labels))

            result = integrate_multiomics_result_files(
                paths,
                os.path.join(tmpdir, 'out'),
                dataset_label_by_file=label_map,
                pathway_result_files=paths,
                pathway_dataset_label_by_file=label_map,
                pvalue_threshold=0.05,
                log2fc_threshold=0.0,
                intersection_mode='at_least_k',
                intersection_basis='significant',
                intersection_min_datasets=2,
                pathway_intersection_basis='significant',
            )

            set_sizes = pd.read_csv(result['files']['pathway_set_sizes'])
            self.assertEqual(set(set_sizes['omics_type']), set(labels))
            self.assertTrue((set_sizes['set_size'] == 1).all())
            intersections = pd.read_csv(
                result['files']['pathway_overlap_intersections']
            )
            self.assertEqual(intersections.loc[0, 'intersection_size'], 1)
            self.assertEqual(
                set(intersections.loc[0, 'signature'].split(';')), set(labels)
            )


if __name__ == '__main__':
    unittest.main()
