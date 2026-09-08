import os
import tempfile
import unittest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pandas as pd
from PyQt5.QtWidgets import QApplication

from Connect.page.MainWindow import GeneDiseaseApp


class MetaboliteMSEAAgentTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self):
        self.window = GeneDiseaseApp()

    def tearDown(self):
        self.window.close()

    def test_agent_msea_writes_separate_gsea_ready_artifacts_without_figures(self):
        with tempfile.TemporaryDirectory() as folder:
            stats_path = os.path.join(folder, "metabolomics_de.csv")
            mapping_path = os.path.join(folder, "metabolite_mapping.csv")
            gmt_path = os.path.join(folder, "metabolite_sets.gmt")
            pd.DataFrame({
                "feature_id": ["alanine", "lactate", "citrate", "glucose"],
                "log2fc": [2.0, -2.2, 0.2, 0.1],
                "padj": [0.01, 0.02, 0.8, 0.9],
            }).to_csv(stats_path, index=False)
            pd.DataFrame({
                "source_id": ["alanine", "lactate", "citrate", "glucose"],
                "canonical_id": ["C00041", "C00186", "C00158", "C00031"],
                "mapping_type": ["metabolite"] * 4,
            }).to_csv(mapping_path, index=False)
            with open(gmt_path, "w", encoding="utf-8") as handle:
                handle.write("amino acid\tKEGG compounds\tC00041\tC00031\n")
                handle.write("carbon metabolism\tKEGG compounds\tC00186\tC00158\n")

            result = self.window._ai_tool_run_metabolite_msea(
                {
                    "file_path": stats_path,
                    "feature_col": "feature_id",
                    "log2fc_col": "log2fc",
                    "padj_col": "padj",
                    "mapping_file": mapping_path,
                    "gmt_file": gmt_path,
                    "auto_query_names": False,
                    "min_size": 1,
                    "direction": "separate",
                },
                {"task_dir": folder},
                lambda *_args, **_kwargs: None,
            )

            updates = result["state_updates"]
            self.assertTrue(os.path.isfile(updates["last_metabolite_msea_result"]))
            self.assertTrue(os.path.isfile(updates["last_metabolite_msea_mapped_statistics"]))
            self.assertTrue(os.path.isfile(updates["last_metabolite_msea_gmt"]))
            mapped = pd.read_csv(updates["last_metabolite_msea_mapped_statistics"])
            self.assertEqual(set(mapped["compound_id"]), {"C00041", "C00186", "C00158", "C00031"})
            self.assertFalse(any(path.lower().endswith((".png", ".pdf", ".svg")) for path in result["files"]))


if __name__ == "__main__":
    unittest.main()
