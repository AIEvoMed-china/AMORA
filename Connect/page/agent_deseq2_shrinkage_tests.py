import json
import os
import tempfile
import unittest

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

import numpy as np
import pandas as pd
from PyQt5.QtWidgets import QApplication

from Connect.page.MainWindow import GeneDiseaseApp, PValueCalculationWorker


class AgentDeseq2ShrinkageTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self):
        self.window = GeneDiseaseApp()

    def tearDown(self):
        self.window.close()

    def test_gui_control_defaults_off_and_is_deseq2_only(self):
        self.assertFalse(self.window.deseq2_lfc_shrinkage_checkbox.isChecked())
        self.window.two_group_test_combo.setCurrentIndex(1)
        self.assertFalse(self.window.deseq2_lfc_shrinkage_widget.isHidden())
        self.window.two_group_test_combo.setCurrentIndex(2)
        self.assertTrue(self.window.deseq2_lfc_shrinkage_widget.isHidden())

    def test_gui_main_export_compacts_shrinkage_audit_to_one_flag(self):
        result = pd.DataFrame(
            {
                'pvalue': [0.01],
                'padj': [0.02],
                'log2fc': [1.25],
                'log2fc_raw': [2.0],
                'log2fc_shrunk': [1.25],
                'lfcSE_raw': [0.7],
                'lfcSE_shrunk': [0.5],
                'wald_stat': [2.8],
                'lfc_shrinkage_method': ['pydeseq2_adaptive_map'],
                'lfc_shrinkage_coefficient': ['condition[T.treated]'],
                'lfc_shrinkage_adapt': [True],
                'lfc_shrink_converged': [True],
                'pvalue_source': ['unshrunk PyDESeq2 Wald test'],
                'log2fc_source': ['PyDESeq2 adaptive MAP'],
            },
            index=pd.Index(['gene_1'], name='geneid'),
        )
        self.window.gene_name_mapping = {'gene_1': 'GENE1'}
        full_export = self.window._build_raw_analysis_standard_save_dataframe(result)
        exported = self.window._compact_pvalue_result_export(full_export)
        self.assertTrue(
            {'gene_name', 'gene_id', 'pvalue', 'padj', 'log2fc', 'shrink'}
            .issubset(exported.columns)
        )
        self.assertFalse({
            'log2fc_raw', 'log2fc_shrunk', 'lfcSE_raw', 'lfcSE_shrunk',
            'wald_stat', 'lfc_shrinkage_method', 'lfc_shrinkage_coefficient',
            'lfc_shrinkage_adapt', 'lfc_shrink_converged', 'pvalue_source',
            'log2fc_source',
        } & set(exported.columns))
        self.assertEqual(exported.loc[0, 'log2fc'], 1.25)
        self.assertTrue(bool(exported.loc[0, 'shrink']))

    def test_gui_worker_forwards_checked_shrinkage_to_get_pvalue(self):
        rng = np.random.default_rng(271828)
        samples = [f'control_{i}' for i in range(4)] + [f'treated_{i}' for i in range(4)]
        counts = rng.negative_binomial(20, 0.35, size=(18, len(samples))) + 2
        counts[:6, 4:] *= 4
        data = pd.DataFrame(counts, columns=samples)
        data.insert(0, 'GeneID', [f'gene_{i}' for i in range(len(data))])
        worker = PValueCalculationWorker(
            data,
            {'control': samples[:4], 'treated': samples[4:]},
            ['condition', 'treated', 'control'],
            test_method='deseq2',
            lfc_shrinkage='pydeseq2_adaptive_map',
            lfc_shrinkage_adapt=True,
        )
        results = []
        errors = []
        worker.result_signal.connect(results.append)
        worker.error_signal.connect(errors.append)
        worker.run()

        self.assertEqual(errors, [])
        self.assertEqual(len(results), 1)
        result = results[0]
        self.assertEqual(
            set(result['lfc_shrinkage_method']), {'pydeseq2_adaptive_map'}
        )
        self.assertEqual(
            set(result['lfc_shrinkage_coefficient']), {'condition[T.treated]'}
        )
        np.testing.assert_allclose(
            result['log2fc'], result['log2fc_shrunk'], equal_nan=True
        )

    def test_generic_agent_saves_compact_shrunk_effects(self):
        rng = np.random.default_rng(314159)
        samples = [f'control_{i}' for i in range(4)] + [f'treated_{i}' for i in range(4)]
        counts = rng.negative_binomial(20, 0.35, size=(20, len(samples))) + 2
        counts[:7, 4:] *= 4
        matrix = pd.DataFrame(counts, columns=samples)
        matrix.insert(0, 'feature_id', [f'gene_{i}' for i in range(len(matrix))])
        metadata = pd.DataFrame(
            {
                'sample_id': samples,
                'group': ['control'] * 4 + ['treated'] * 4,
            }
        )

        with tempfile.TemporaryDirectory() as directory:
            matrix_path = os.path.join(directory, 'counts.csv')
            metadata_path = os.path.join(directory, 'metadata.csv')
            matrix.to_csv(matrix_path, index=False)
            metadata.to_csv(metadata_path, index=False)
            outcome = self.window._ai_tool_run_pvalue_analysis(
                {
                    'file_path': matrix_path,
                    'gene_col': 'feature_id',
                    'metadata_file': metadata_path,
                    'metadata_sample_col': 'sample_id',
                    'metadata_group_col': 'group',
                    'test_group': 'treated',
                    'control_group': 'control',
                    'test_method': 'deseq2',
                    'data_scale': 'raw_count',
                    'is_log2': False,
                    'lfc_shrinkage': 'pydeseq2_adaptive_map',
                    'lfc_shrinkage_adapt': True,
                    'run_pca': False,
                    'write_xlsx': False,
                },
                {'task_dir': directory},
                lambda _message: None,
            )
            result_path = next(
                path for path in outcome['files'] if path.endswith('pvalue_result.csv')
            )
            params_path = next(
                path for path in outcome['files'] if path.endswith('pvalue_parameters.json')
            )
            result = pd.read_csv(result_path)
            with open(params_path, 'r', encoding='utf-8') as handle:
                params = json.load(handle)

        self.assertTrue(
            {'gene_name', 'gene_id', 'pvalue', 'padj', 'log2fc', 'shrink'}
            .issubset(result.columns)
        )
        self.assertTrue(any('_normalized' in str(col) for col in result.columns))
        self.assertFalse({
            'log2fc_raw', 'log2fc_shrunk', 'lfcSE_raw', 'lfcSE_shrunk',
            'wald_stat', 'lfc_shrinkage_coefficient', 'lfc_shrink_converged',
            'lfc_shrinkage_method', 'pvalue_source', 'log2fc_source',
        } & set(result.columns))
        self.assertTrue(result['shrink'].dropna().isin([True, False]).all())
        self.assertEqual(params['lfc_shrinkage_method'], 'pydeseq2_adaptive_map')
        self.assertEqual(params['lfc_shrinkage_coefficient'], 'condition[T.treated]')
        self.assertTrue(params['lfc_shrinkage_adapt'])
        self.assertEqual(
            params['lfc_shrinkage_success_count']
            + params['lfc_shrinkage_failure_count']
            + params['lfc_shrinkage_not_estimable_count'],
            len(result),
        )
        self.assertIn('unshrunk fit', params['lfc_shrinkage_inference_policy'])

    def test_generic_agent_can_export_model_statistics_for_meta(self):
        rng = np.random.default_rng(161803)
        samples = [f'control_{i}' for i in range(4)] + [f'treated_{i}' for i in range(4)]
        counts = rng.negative_binomial(20, 0.35, size=(18, len(samples))) + 2
        counts[:6, 4:] *= 3
        matrix = pd.DataFrame(counts, columns=samples)
        matrix.insert(0, 'feature_id', [f'gene_{i}' for i in range(len(matrix))])

        with tempfile.TemporaryDirectory() as directory:
            matrix_path = os.path.join(directory, 'counts.csv')
            matrix.to_csv(matrix_path, index=False)
            outcome = self.window._ai_tool_run_pvalue_analysis(
                {
                    'file_path': matrix_path,
                    'gene_col': 'feature_id',
                    'conditions': {
                        'control': samples[:4], 'treated': samples[4:]
                    },
                    'test_group': 'treated',
                    'control_group': 'control',
                    'test_method': 'deseq2',
                    'data_scale': 'raw_count',
                    'is_log2': False,
                    'lfc_shrinkage': 'pydeseq2_adaptive_map',
                    'export_model_statistics': True,
                    'run_pca': False,
                    'write_xlsx': False,
                },
                {'task_dir': directory},
                lambda _message: None,
            )
            compact_path = outcome['state_updates']['last_pvalue_result']
            model_path = outcome['state_updates']['last_pvalue_model_statistics']
            compact = pd.read_csv(compact_path)
            model = pd.read_csv(model_path)

        self.assertNotIn('lfcSE_raw', compact.columns)
        self.assertTrue(
            {'gene_name', 'pvalue', 'padj', 'log2fc', 'log2fc_raw', 'lfcSE_raw'}
            .issubset(model.columns)
        )
        self.assertFalse(any('_normalized' in str(col) for col in model.columns))


if __name__ == '__main__':
    unittest.main()
