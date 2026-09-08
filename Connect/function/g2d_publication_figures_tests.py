import os
from pathlib import Path
import tempfile
import unittest

os.environ.setdefault('MPLBACKEND', 'Agg')

import matplotlib.pyplot as plt
import pandas as pd

from Connect.function.g2d_publication_figures import (
    plot_g2d_publication_figure,
    publication_plot_names,
    publication_secondary_label,
)


ROOT = Path(__file__).resolve().parents[2]
BUNDLE = ROOT / 'G2D_selected_figure_reproduction_Arial_20260824'


class G2dPublicationFigureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.inputs = {
            'multiomics_pathway_state_marker_matrix': (
                '01_partial_rat_paper/01_figure2c_node_bh/data/g2d_native_bh_liver_markers.csv',
                '01_partial_rat_paper/01_figure2c_node_bh/data/paper_figure2c_selected_pathways.csv',
            ),
            'multiomics_state_trajectory': (
                '01_partial_rat_paper/02_figure6a_all_assay/data/g2d_liver_mitocarta_state_wide.csv', None,
            ),
            'protein_acetylation_logfc_scatter_male': (
                '01_partial_rat_paper/03_figure6bc_protein_acetyl/data/figure6b_male_paired_sites.csv', None,
            ),
            'protein_acetylation_logfc_scatter_female': (
                '01_partial_rat_paper/03_figure6bc_protein_acetyl/data/figure6c_female_paired_sites.csv', None,
            ),
            'protein_acetylation_logfc_scatter_sex_panels': (
                '01_partial_rat_paper/03_figure6bc_protein_acetyl/data/figure6b_male_paired_sites.csv',
                '01_partial_rat_paper/03_figure6bc_protein_acetyl/data/figure6c_female_paired_sites.csv',
            ),
            'sirt3_sirt4_timecourse_with_significance': (
                '01_partial_rat_paper/04_figure6e_sirt3_sirt4/data/figure6e_sirt3_sirt4_summary.csv', None,
            ),
            'nad_nadh_ratio_timecourse': (
                '01_partial_rat_paper/05_supplement_figure7d/data/figure7d_summary_mean_sd.csv', None,
            ),
            'common_direction_metabolome_transcriptome_scatter': (
                '01_partial_rat_paper/06_pathway_scatter_common_direction/data/metabolome_vs_transcriptome_displayed_common_direction_points.csv', None,
            ),
            'common_direction_proteome_acetylome_scatter': (
                '01_partial_rat_paper/06_pathway_scatter_common_direction/data/proteome_vs_acetylome_displayed_common_direction_points.csv', None,
            ),
            'ptmsea_enrichment_bubble_matrix': (
                '02_nature_full_paper/01_figure3b/data/figure3b_independently_recomputed_ptmsea_values.csv.gz', None,
            ),
            'multi_tissue_differential_gene_upset': (
                '02_nature_full_paper/02_figure2a/data/figure2_independent_intersection_counts.csv', None,
            ),
            'assay_tissue_differential_analyte_matrix': (
                '02_nature_full_paper/03_figure1c/data/figure1c_recomputed_populated_cells.csv', None,
            ),
        }

    def test_registry_contains_all_packaged_publication_outputs(self):
        self.assertEqual(set(publication_plot_names()), set(self.inputs))
        self.assertIsNotNone(publication_secondary_label('multiomics_pathway_state_marker_matrix'))
        self.assertIsNotNone(publication_secondary_label('protein_acetylation_logfc_scatter_sex_panels'))
        self.assertTrue(all('figure' not in name for name in publication_plot_names()))

    def test_all_real_tables_render_to_editable_arial_svg(self):
        with tempfile.TemporaryDirectory(prefix='g2d_publication_figures_') as temp_dir:
            for plot_type, (primary_rel, secondary_rel) in self.inputs.items():
                with self.subTest(plot_type=plot_type):
                    primary = pd.read_csv(BUNDLE / primary_rel, low_memory=False)
                    secondary = (
                        pd.read_csv(BUNDLE / secondary_rel, low_memory=False)
                        if secondary_rel else None
                    )
                    figure = plot_g2d_publication_figure(plot_type, primary, secondary)
                    self.assertTrue(getattr(figure, '_g2d_publication_tables', {}))
                    output = Path(temp_dir) / f'{plot_type}.svg'
                    figure.savefig(output, bbox_inches='tight', facecolor='white')
                    plt.close(figure)
                    self.assertGreater(output.stat().st_size, 1000)
                    svg = output.read_text(encoding='utf-8')
                    self.assertIn('Arial', svg)


if __name__ == '__main__':
    unittest.main()
