import os
import tempfile
import unittest
from unittest.mock import patch

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

try:
    from function.sex_grouped_heatmap import (
        align_expression_samples_to_sex,
        fetch_pdc_sex_metadata,
        normalize_sex,
        plot_sex_grouped_expression_heatmap,
        read_geo_series_sex_metadata,
    )
except ImportError:
    from Connect.function.sex_grouped_heatmap import (
        align_expression_samples_to_sex,
        fetch_pdc_sex_metadata,
        normalize_sex,
        plot_sex_grouped_expression_heatmap,
        read_geo_series_sex_metadata,
    )


class SexGroupedHeatmapTests(unittest.TestCase):
    def test_pdc_case_metadata_is_deduplicated_across_studies(self):
        payload = (
            b'{"data":{"clinicalPerStudy":['
            b'{"case_id":"u1","case_submitter_id":"C3N-00001","gender":"male"},'
            b'{"case_id":"u2","case_submitter_id":"C3N-00002","gender":"female"}'
            b']}}'
        )

        class Response:
            def __enter__(self):
                return self

            def __exit__(self, *args):
                return False

            def read(self):
                return payload

        with patch("urllib.request.urlopen", return_value=Response()):
            frame = fetch_pdc_sex_metadata(["PDC000149", "PDC000153"])
        self.assertEqual(len(frame), 2)
        self.assertEqual(frame["sex"].tolist(), ["Male", "Female"])
        self.assertEqual(frame.loc[0, "study_id"], "PDC000149;PDC000153")

    def test_geo_series_parser_extracts_sex(self):
        content = (
            '!Sample_title\t"A"\t"B"\n'
            '!Sample_geo_accession\t"GSM1"\t"GSM2"\n'
            '!Sample_characteristics_ch1\t"tissue: tumor"\t"tissue: normal"\n'
            '!Sample_characteristics_ch1\t"Sex: M"\t"gender: female"\n'
            '!series_matrix_table_begin\n'
        )
        with tempfile.TemporaryDirectory() as temp_dir:
            path = os.path.join(temp_dir, "series.txt")
            with open(path, "w", encoding="utf-8") as handle:
                handle.write(content)
            frame = read_geo_series_sex_metadata(path)
        self.assertEqual(frame["sample_id"].tolist(), ["GSM1", "GSM2"])
        self.assertEqual(frame["sex"].tolist(), ["Male", "Female"])

    def test_explicit_map_is_required_for_anonymous_samples(self):
        expression = pd.DataFrame({"tumor1": [1, 2], "tumor2": [3, 4]}, index=["A", "B"])
        metadata = pd.DataFrame({
            "sample_id": ["GSM1", "GSM2"], "sex": ["Male", "Female"],
            "sex_raw": ["M", "F"], "metadata_row": [1, 2],
        })
        with self.assertRaisesRegex(ValueError, "row-order pairing is disabled"):
            align_expression_samples_to_sex(expression, metadata)

    def test_case_level_sex_can_map_to_tumor_and_normal_samples(self):
        expression = pd.DataFrame({"tumor1": [1, 2], "normal1": [3, 4]}, index=["A", "B"])
        metadata = pd.DataFrame({
            "sample_id": ["C3N-00001"], "sex": ["Male"],
            "sex_raw": ["male"], "metadata_row": [1],
        })
        with tempfile.TemporaryDirectory() as temp_dir:
            map_path = os.path.join(temp_dir, "map.csv")
            pd.DataFrame({
                "new_sample": ["tumor1", "normal1"],
                "original_sample": ["C3N-00001", "C3N-00001"],
            }).to_csv(map_path, index=False)
            audit = align_expression_samples_to_sex(
                expression, metadata, sample_map_file=map_path
            )
        self.assertEqual(audit["sex"].tolist(), ["Male", "Male"])
        self.assertEqual(audit["expression_samples_per_metadata_case"].tolist(), [2, 2])

    def test_fingerprint_mapping_and_grouped_plot(self):
        rng = np.random.default_rng(42)
        values = rng.normal(size=(60, 4))
        reference = pd.DataFrame(values, index=[f"G{i}" for i in range(60)], columns=["GSM1", "GSM2", "GSM3", "GSM4"])
        expression = reference[["GSM3", "GSM1", "GSM4", "GSM2"]].copy()
        expression.columns = ["tumor1", "tumor2", "normal1", "normal2"]
        metadata = pd.DataFrame({
            "sample_id": ["GSM1", "GSM2", "GSM3", "GSM4"],
            "sex": ["Male", "Female", "Male", "Female"],
            "sex_raw": ["M", "F", "M", "F"],
            "metadata_row": [1, 2, 3, 4],
        })
        audit = align_expression_samples_to_sex(
            expression, metadata, reference_expression=reference, min_correlation=0.999
        )
        self.assertEqual(audit["mapping_status"].unique().tolist(), ["matched"])
        self.assertTrue((audit["match_score"] > 0.999).all())
        figure = plot_sex_grouped_expression_heatmap(
            expression, audit, selected_genes=[f"G{i}" for i in range(12)],
        )
        try:
            order = figure._sex_sample_order
            self.assertEqual(order["sex"].tolist()[:2], ["Male", "Male"])
            self.assertEqual(order["sex"].tolist()[2:], ["Female", "Female"])
            self.assertEqual(figure._sex_heatmap_parameters["cluster_method"], "average")
        finally:
            plt.close(figure)

    def test_normalize_sex(self):
        self.assertEqual(normalize_sex("Sex: M"), "Male")
        self.assertEqual(normalize_sex("female"), "Female")
        self.assertEqual(normalize_sex("not reported"), "Unknown")


if __name__ == "__main__":
    unittest.main()
