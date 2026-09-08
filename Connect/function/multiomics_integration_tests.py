import unittest

import pandas as pd

from Connect.function.multiomics import (
    SUPPORTED_OMICS,
    canonical_omics_type,
    standardize_omics_result_table,
)


class MultiomicsLayerIdentityTests(unittest.TestCase):
    def test_all_supported_layers_keep_distinct_explicit_identity(self):
        for layer in SUPPORTED_OMICS:
            with self.subTest(layer=layer):
                self.assertEqual(canonical_omics_type(layer), layer)

    def test_gene_level_ptm_and_epigenome_tables_do_not_collapse_to_transcriptome(self):
        result = pd.DataFrame({
            'gene_name': ['A', 'B'],
            'log2fc': [1.0, -1.0],
            'pvalue': [0.01, 0.02],
            'padj': [0.05, 0.06],
        })

        for layer in ('acetylome', 'phosphoproteome', 'ubiquitinome', 'atac', 'methylation'):
            with self.subTest(layer=layer):
                standardized = standardize_omics_result_table(
                    'pvalue_result.csv',
                    df=result,
                    omics_type=layer,
                    log2fc_threshold=0.0,
                )
                self.assertEqual(set(standardized['omics_type']), {layer})
                self.assertEqual(set(standardized['feature_key']), {'A', 'B'})


if __name__ == '__main__':
    unittest.main()
