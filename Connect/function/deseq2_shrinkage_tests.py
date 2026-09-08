import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from Connect.agent.differential_analysis import (
    PYDESEQ2_ENGINE_CAPABILITIES,
    run_pydeseq2_model,
)
from Connect.agent.schemas import get_tool_schema
from Connect.function.GetInfo import GetPValue
from Connect.function.deseq2_shrinkage import (
    LFC_SHRINKAGE_PYDESEQ2_ADAPTIVE_MAP,
    resolve_deseq2_shrinkage_coefficient,
)


def _synthetic_counts():
    rng = np.random.default_rng(20260828)
    samples = [f'control_{i}' for i in range(4)] + [f'treated_{i}' for i in range(4)]
    counts = rng.negative_binomial(20, 0.35, size=(24, len(samples))) + 2
    counts[:8, 4:] *= 4
    counts[8:12, 4:] = np.maximum(1, counts[8:12, 4:] // 3)
    return pd.DataFrame(
        counts,
        index=[f'gene_{i}' for i in range(len(counts))],
        columns=samples,
    )


class Deseq2ShrinkageTests(unittest.TestCase):
    def test_coefficient_resolution_is_exact_and_ambiguity_safe(self):
        available = ['Intercept', 'condition[T.treated]', 'batch[T.B]']
        self.assertEqual(
            resolve_deseq2_shrinkage_coefficient(
                available,
                factor='condition',
                numerator='treated',
                denominator='control',
            ),
            'condition[T.treated]',
        )
        with self.assertRaisesRegex(ValueError, 'available coefficients'):
            resolve_deseq2_shrinkage_coefficient(
                ['condition_treated_alpha', 'condition_treated_beta'],
                factor='condition',
                numerator='treated',
                denominator='control',
            )

    def test_get_pvalue_shrinkage_preserves_wald_inference(self):
        data = _synthetic_counts()
        samples = list(data.columns)
        kwargs = {
            'conditions': {'control': samples[:4], 'treated': samples[4:]},
            'contrast': ['condition', 'treated', 'control'],
        }
        raw = GetPValue(data, **kwargs)
        shrunk = GetPValue(
            data,
            lfc_shrinkage=LFC_SHRINKAGE_PYDESEQ2_ADAPTIVE_MAP,
            lfc_shrinkage_adapt=True,
            **kwargs,
        )
        common = raw.index.intersection(shrunk.index)
        np.testing.assert_allclose(
            raw.loc[common, 'pvalue'], shrunk.loc[common, 'pvalue'], equal_nan=True
        )
        np.testing.assert_allclose(
            raw.loc[common, 'padj'], shrunk.loc[common, 'padj'], equal_nan=True
        )
        np.testing.assert_allclose(
            raw.loc[common, 'wald_stat'], shrunk.loc[common, 'wald_stat'], equal_nan=True
        )
        np.testing.assert_allclose(
            shrunk.loc[common, 'log2fc'],
            shrunk.loc[common, 'log2fc_shrunk'],
            equal_nan=True,
        )
        np.testing.assert_allclose(
            raw.loc[common, 'log2fc'], raw.loc[common, 'log2fc_raw'], equal_nan=True
        )
        finite = (
            shrunk.loc[common, ['log2fc_raw', 'log2fc_shrunk']]
            .dropna()
        )
        self.assertTrue(
            (np.abs(finite['log2fc_raw'] - finite['log2fc_shrunk']) > 1e-8).any()
        )
        self.assertEqual(
            set(shrunk['lfc_shrinkage_method'].dropna()),
            {LFC_SHRINKAGE_PYDESEQ2_ADAPTIVE_MAP},
        )
        self.assertEqual(
            set(shrunk['lfc_shrinkage_coefficient'].dropna()),
            {'condition[T.treated]'},
        )
        self.assertEqual(
            set(shrunk['pvalue_source'].dropna()),
            {'unshrunk PyDESeq2 Wald test'},
        )

    def test_agent_schema_and_specialized_runner_use_same_method(self):
        schema = get_tool_schema('run_pvalue_analysis')['inputSchema']['properties']
        self.assertEqual(
            schema['lfc_shrinkage']['enum'],
            [
                'none',
                LFC_SHRINKAGE_PYDESEQ2_ADAPTIVE_MAP,
                'limma_predfcm_style',
            ],
        )
        self.assertEqual(
            PYDESEQ2_ENGINE_CAPABILITIES['lfc_shrinkage'],
            LFC_SHRINKAGE_PYDESEQ2_ADAPTIVE_MAP,
        )

        data = _synthetic_counts()
        metadata = pd.DataFrame(
            {
                'condition': pd.Categorical(
                    ['control'] * 4 + ['treated'] * 4,
                    categories=['control', 'treated'],
                )
            },
            index=data.columns,
        )
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / 'source.txt'
            source.write_text('synthetic DESeq2 shrinkage test', encoding='utf-8')
            result = run_pydeseq2_model(
                counts=data.T,
                metadata=metadata,
                design='~condition',
                contrasts={
                    'treated_vs_control': ['condition', 'treated', 'control']
                },
                source_files=[source],
                cache_namespace='deseq2_shrinkage_test',
                shrink_coefficients={
                    'treated_vs_control': 'condition[T.treated]'
                },
            )
        raw = result['raw_results']['treated_vs_control']
        shrunk = result['shrunk_results']['treated_vs_control']
        np.testing.assert_allclose(raw['pvalue'], shrunk['pvalue'], equal_nan=True)
        self.assertEqual(
            result['analysis_contract']['shrinkage_method'],
            LFC_SHRINKAGE_PYDESEQ2_ADAPTIVE_MAP,
        )
        self.assertEqual(
            result['analysis_contract']['shrinkage_coefficients_resolved'],
            {'treated_vs_control': 'condition[T.treated]'},
        )
        self.assertIn('log2fc_raw', shrunk.columns)
        self.assertIn('log2fc_shrunk', shrunk.columns)


if __name__ == '__main__':
    unittest.main()
