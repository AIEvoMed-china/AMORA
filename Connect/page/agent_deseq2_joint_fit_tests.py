import json
import os
import tempfile
import unittest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pandas as pd
from PyQt5.QtWidgets import QApplication

from Connect.function.GetInfo import _DESEQ2_MODEL_CACHE
from Connect.page.MainWindow import GeneDiseaseApp


class AgentDeseq2JointFitTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self):
        self.window = GeneDiseaseApp()
        _DESEQ2_MODEL_CACHE.clear()

    def tearDown(self):
        self.window.close()

    def test_agent_uses_all_metadata_groups_and_reuses_joint_model(self):
        rng = np.random.default_rng(77)
        samples = [
            *[f'c{i}' for i in range(4)],
            *[f'w1_{i}' for i in range(4)],
            *[f'w8_{i}' for i in range(4)],
        ]
        groups = ['control'] * 4 + ['1w'] * 4 + ['8w'] * 4
        counts = rng.negative_binomial(18, 0.48, size=(20, len(samples)))
        counts[0, 4:8] += 35
        counts[1, 8:12] += 80
        matrix = pd.DataFrame(counts, columns=samples)
        matrix.insert(0, 'feature_id', [f'g{index}' for index in range(len(matrix))])
        metadata = pd.DataFrame({'sample_id': samples, 'group': groups})

        with tempfile.TemporaryDirectory() as temp_dir:
            matrix_path = os.path.join(temp_dir, 'counts.csv')
            metadata_path = os.path.join(temp_dir, 'metadata.csv')
            matrix.to_csv(matrix_path, index=False)
            metadata.to_csv(metadata_path, index=False)

            common = {
                'file_path': matrix_path,
                'gene_col': 'feature_id',
                'metadata_file': metadata_path,
                'metadata_sample_col': 'sample_id',
                'metadata_group_col': 'group',
                'control_group': 'control',
                'test_method': 'deseq2',
                'data_scale': 'raw_count',
                'is_log2': False,
                'deseq2_fit_groups': ['control', '1w', '8w'],
                'deseq2_joint_model_id': 'agent-joint-time-test',
                'write_xlsx': False,
            }
            first = self.window._ai_tool_run_pvalue_analysis(
                {**common, 'test_group': '1w', 'output_subdir': 'first'},
                {'task_dir': temp_dir},
                lambda _message: None,
            )
            second = self.window._ai_tool_run_pvalue_analysis(
                {**common, 'test_group': '8w', 'output_subdir': 'second'},
                {'task_dir': temp_dir},
                lambda _message: None,
            )

            def result_frame(outcome):
                path = next(
                    item for item in outcome['files']
                    if item.endswith('pvalue_result.csv')
                )
                return pd.read_csv(path)

            first_result = result_frame(first)
            second_result = result_frame(second)
            self.assertNotIn('deseq2_fit_group_count', first_result.columns)
            self.assertNotIn('deseq2_model_cache_status', first_result.columns)
            self.assertNotIn('deseq2_model_cache_status', second_result.columns)

            def parameter_record(outcome):
                path = next(
                    item for item in outcome['files']
                    if item.endswith('pvalue_parameters.json')
                )
                with open(path, 'r', encoding='utf-8') as handle:
                    return json.load(handle)

            first_parameters = parameter_record(first)
            second_parameters = parameter_record(second)
            self.assertTrue(second_parameters['deseq2_joint_fit'])
            self.assertEqual(
                second_parameters['deseq2_fit_groups'], ['control', '1w', '8w']
            )
            self.assertEqual(second_parameters['deseq2_fit_group_count'], 3)
            self.assertEqual(first_parameters['deseq2_model_cache_status'], 'miss')
            self.assertEqual(second_parameters['deseq2_model_cache_status'], 'hit')
            self.assertEqual(set(second_parameters['conditions']), {'control', '8w'})


if __name__ == '__main__':
    unittest.main()
