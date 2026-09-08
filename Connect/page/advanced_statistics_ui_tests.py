import os
import tempfile
import unittest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pandas as pd
from PyQt5.QtWidgets import QApplication
from Connect.page.MainWindow import (
    GeneDiseaseApp,
    MultiGroupPValueWorker,
    StratifiedFisherPValueWorker,
)


class AdvancedStatisticsUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self):
        self.window = GeneDiseaseApp()

    def tearDown(self):
        self.window.close()

    def test_existing_omnibus_methods_remain_without_r_methods(self):
        methods = [
            self.window.omnibus_test_combo.itemText(index)
            for index in range(self.window.omnibus_test_combo.count())
        ]
        self.assertEqual(len(methods), 3)
        self.assertTrue(any("ANOVA" in method for method in methods))
        self.assertTrue(any("Kruskal" in method for method in methods))
        self.assertFalse(any("LRT" in method for method in methods))

    def test_both_selectors_expose_bh_and_by_only(self):
        for combo in (
            self.window.p_adjust_method_combo,
            self.window.two_group_p_adjust_method_combo,
        ):
            values = [combo.itemData(index) for index in range(combo.count())]
            self.assertEqual(values, ["BH", "BY"])

    def test_group_metadata_exposes_optional_covariate_selectors(self):
        metadata = pd.DataFrame({
            'sample': ['a1', 'a2', 'b1', 'b2'],
            'group': ['A', 'A', 'B', 'B'],
            'RIN': [7.1, 8.0, 7.5, 8.4],
            'sex': ['F', 'M', 'F', 'M'],
        })
        self.window._populate_covariate_selectors(metadata)
        self.assertTrue(self.window.covariate_options_group.isEnabled())
        self.assertEqual(
            [self.window.continuous_covariates_list.item(i).text()
             for i in range(self.window.continuous_covariates_list.count())],
            ['RIN', 'sex'],
        )
        self.window.enable_covariates_checkbox.setChecked(True)
        self.window.continuous_covariates_list.item(0).setSelected(True)
        self.window.categorical_covariates_list.item(1).setSelected(True)
        self.window._group_file_data = metadata
        config = self.window._selected_covariate_config(active_samples=metadata['sample'])
        self.assertEqual(config['continuous'], ['RIN'])
        self.assertEqual(config['categorical'], ['sex'])

    def test_worker_keeps_python_adjustment_setting(self):
        worker = MultiGroupPValueWorker(
            None, {}, omnibus_method="anova", p_adjust_method="BY"
        )
        self.assertEqual(worker.p_adjust_method, "BY")

    def test_fisher_controls_are_available_for_both_comparison_modes(self):
        self.assertFalse(self.window.fisher_combine_group.isHidden())
        self.assertEqual(
            [
                self.window.fisher_combine_method_combo.itemData(index)
                for index in range(self.window.fisher_combine_method_combo.count())
            ],
            ["", "fisher"],
        )
        self.window.comparison_mode_combo.setCurrentIndex(1)
        self.assertFalse(self.window.fisher_combine_group.isHidden())
        self.window.fisher_combine_method_combo.setCurrentIndex(1)
        self.assertFalse(self.window.fisher_details_widget.isHidden())

    def test_group_design_metadata_builds_valid_fisher_strata(self):
        conditions = {
            "treated": ["t1", "t2", "t3", "t4"],
            "control": ["c1", "c2", "c3", "c4"],
        }
        self.window._group_file_data = pd.DataFrame({
            "sample": ["t1", "t2", "c1", "c2", "t3", "t4", "c3", "c4"],
            "group": ["treated", "treated", "control", "control"] * 2,
            "sex": ["female"] * 4 + ["male"] * 4,
        })
        self.window.fisher_strata_combo.addItem("sex", "sex")
        self.window.fisher_strata_combo.setEnabled(True)
        self.window.fisher_combine_method_combo.setCurrentIndex(1)

        strata, column = self.window._build_fisher_strata(conditions)

        self.assertEqual(column, "sex")
        self.assertEqual(set(strata), {"female", "male"})
        self.assertEqual(len(strata["female"]), 4)
        self.assertEqual(len(strata["male"]), 4)

    def test_two_group_fisher_worker_combines_python_test_results(self):
        data = pd.DataFrame({
            "GeneID": ["gene1", "gene2", "gene3"],
            "t1": [32.0, 10.0, 7.0], "t2": [29.0, 12.0, 8.0],
            "c1": [10.0, 11.0, 7.0], "c2": [12.0, 9.0, 9.0],
            "t3": [28.0, 9.0, 6.0], "t4": [31.0, 11.0, 7.0],
            "c3": [9.0, 10.0, 8.0], "c4": [11.0, 12.0, 7.0],
        })
        conditions = {
            "treated": ["t1", "t2", "t3", "t4"],
            "control": ["c1", "c2", "c3", "c4"],
        }
        strata = {
            "female": ["t1", "t2", "c1", "c2"],
            "male": ["t3", "t4", "c3", "c4"],
        }
        worker = StratifiedFisherPValueWorker(
            data,
            conditions,
            strata,
            analysis_mode="two_group",
            contrast=["condition", "treated", "control"],
            test_method="ttest_ind",
            p_adjust_method="BY",
            strata_column="sex",
        )
        results = []
        errors = []
        worker.result_signal.connect(results.append)
        worker.error_signal.connect(errors.append)

        worker.run()

        self.assertEqual(errors, [])
        self.assertEqual(len(results), 1)
        result = results[0]
        self.assertEqual(set(worker.stratum_results), {"female", "male"})
        self.assertTrue({"fisher_pvalue", "fisher_padj", "pvalue", "padj"}.issubset(result.columns))
        self.assertTrue(np.allclose(result["pvalue"], result["fisher_pvalue"], equal_nan=True))
        self.assertTrue((result["p_adjust_method"] == "BY").all())
        self.assertEqual(result.loc["gene1", "direction_consistency"], "concordant_up")

    def test_multi_group_fisher_worker_combines_omnibus_pvalues(self):
        rng = np.random.default_rng(42)
        samples = [
            f"{group}{rep}_{stratum}"
            for stratum in ("s1", "s2")
            for group in ("a", "b", "c")
            for rep in (1, 2)
        ]
        data = pd.DataFrame(rng.normal(10, 1, size=(8, len(samples))), columns=samples)
        data.insert(0, "GeneID", [f"gene{index}" for index in range(8)])
        conditions = {
            group: [sample for sample in samples if sample.startswith(group)]
            for group in ("a", "b", "c")
        }
        strata = {
            stratum: [sample for sample in samples if sample.endswith(stratum)]
            for stratum in ("s1", "s2")
        }
        worker = StratifiedFisherPValueWorker(
            data,
            conditions,
            strata,
            analysis_mode="multi_group",
            omnibus_method="anova",
            do_posthoc=False,
            reference_group="a",
            p_adjust_method="BH",
            strata_column="cohort",
        )
        results = []
        errors = []
        worker.result_signal.connect(results.append)
        worker.error_signal.connect(errors.append)

        worker.run()

        self.assertEqual(errors, [])
        result = results[0]
        self.assertTrue({"omnibus_pvalue", "omnibus_padj", "fisher_pvalue"}.issubset(result.columns))
        self.assertTrue(np.allclose(result["omnibus_pvalue"], result["fisher_pvalue"], equal_nan=True))
        self.assertTrue((result["valid_strata"] == 2).all())

    def test_fisher_audit_export_writes_each_stratum_and_metadata(self):
        self.window.pvalue_stratum_results = {
            "female": pd.DataFrame({"geneid": ["g1"], "pvalue": [0.01]}),
            "male": pd.DataFrame({"geneid": ["g1"], "pvalue": [0.02]}),
        }
        self.window.pvalue_fisher_metadata = {
            "combine_method": "fisher",
            "strata_column": "sex",
            "stratum_sample_counts": {
                "female": {"treated": 5, "control": 5},
                "male": {"treated": 5, "control": 5},
            },
        }

        with tempfile.TemporaryDirectory() as temp_dir:
            files = self.window._write_fisher_audit_files(temp_dir)
            names = {os.path.basename(path) for path in files}
            self.assertEqual(
                names,
                {
                    "stratum_female.csv",
                    "stratum_male.csv",
                    "fisher_analysis_metadata.csv",
                },
            )
            metadata = pd.read_csv(
                os.path.join(
                    temp_dir,
                    "Raw_Data_Analysis",
                    "Fisher_Strata",
                    "fisher_analysis_metadata.csv",
                )
            )
            self.assertEqual(int((metadata["setting"] == "sample_count").sum()), 4)

    def test_covariate_audit_export_writes_metadata_and_settings(self):
        metadata = pd.DataFrame({
            'sample': ['a1', 'a2', 'b1', 'b2'],
            'group': ['A', 'A', 'B', 'B'],
            'RIN': [7.1, 8.0, 7.5, 8.4],
        })
        self.window._group_file_data = metadata
        self.window._populate_covariate_selectors(metadata)
        self.window.enable_covariates_checkbox.setChecked(True)
        self.window.continuous_covariates_list.item(0).setSelected(True)
        with tempfile.TemporaryDirectory() as temp_dir:
            files = self.window._write_covariate_audit_files(temp_dir)
            self.assertEqual(
                {os.path.basename(path) for path in files},
                {'model_metadata.csv', 'covariate_settings.csv'},
            )


if __name__ == "__main__":
    unittest.main()
