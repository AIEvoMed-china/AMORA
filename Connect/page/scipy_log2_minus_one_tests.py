import os
import unittest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pandas as pd

from Connect.page.MainWindow import PValueCalculationWorker


class ScipyLog2MinusOneTests(unittest.TestCase):
    def test_valid_log2_minus_one_does_not_drop_feature(self):
        data = pd.DataFrame(
            {
                "GeneID": ["contains_minus_one", "ordinary"],
                "A1": [-1.0, 2.0],
                "A2": [0.0, 2.5],
                "B1": [1.0, 3.0],
                "B2": [2.0, 3.5],
            }
        )
        worker = PValueCalculationWorker(
            data,
            {"A": ["A1", "A2"], "B": ["B1", "B2"]},
            ["condition", "A", "B"],
            is_log2_scale=True,
            test_method="ttest_ind",
            p_adjust_method="BH",
        )
        results = []
        errors = []
        worker.result_signal.connect(results.append)
        worker.error_signal.connect(errors.append)
        worker.run()
        self.assertEqual(errors, [])
        self.assertEqual(len(results), 1)
        result = results[0]
        self.assertEqual(set(result.index), {"contains_minus_one", "ordinary"})
        self.assertEqual(len(result), 2)


if __name__ == "__main__":
    unittest.main()
